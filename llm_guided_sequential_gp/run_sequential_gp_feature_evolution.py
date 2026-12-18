"""Run residual-driven additive GP feature evolution on a revealed sample sequence.

Use --data-dir, --feature-selection, and --output. By default evolution runs in
anomaly_or_milestones mode (t=32, 44 milestones plus 4-step blind anomaly checks
after cooldown) and records all four online arms (dynamic, frozen, shadow,
standard). Select --trigger-mode milestones for t=32, 44 only. The offline
runner pauses at a proposal step and saves steps/samples_NNNN/request/prompt.md.
Put a JSON reply named tNNNN.json in --replies-dir, then rerun to resume. Pass
--model to request missing proposals from an API.
"""

from __future__ import annotations

import argparse
import math
from importlib.metadata import version
from pathlib import Path
from platform import python_version
from tempfile import TemporaryDirectory

import numpy as np
from sklearn.gaussian_process.kernels import Kernel
from threadpoolctl import threadpool_limits

if __package__:
    from . import sequential_gp_additive as additive
    from . import sequential_gp_feature_archive as archive
    from . import sequential_gp_feature_candidates as candidates
    from . import sequential_gp_feature_evolution as evolution
    from . import sequential_gp_feature_evolution_policy as policy
    from . import sequential_gp_feature_selection as features
    from . import sequential_gp_llm as llm
    from . import sequential_gp_model as gp
    from . import sequential_gp_primitives as primitives
    from . import sequential_gp_validation as validation
else:
    import sequential_gp_additive as additive
    import sequential_gp_feature_archive as archive
    import sequential_gp_feature_candidates as candidates
    import sequential_gp_feature_evolution as evolution
    import sequential_gp_feature_evolution_policy as policy
    import sequential_gp_feature_selection as features
    import sequential_gp_llm as llm
    import sequential_gp_model as gp
    import sequential_gp_primitives as primitives
    import sequential_gp_validation as validation


ARMS = ("dynamic", "frozen", "shadow", "standard")
RUN_SCHEMA_VERSION = 6
FIT_THREAD_LIMIT = 1


def kernel_settings(kernel: Kernel) -> dict:
    parameters = {}
    for name, value in kernel.get_params(deep=False).items():
        if isinstance(value, Kernel):
            value = kernel_settings(value)
        elif isinstance(value, (np.ndarray, np.generic)):
            value = value.tolist()
        elif isinstance(value, tuple):
            value = list(value)
        parameters[name] = value
    return {"class": type(kernel).__name__, "parameters": parameters}


def model_settings() -> dict:
    return {
        "standard_8d": {
            "kernel": kernel_settings(gp.ard_kernel(len(gp.VARIABLES), gp.DEFAULT_PRIOR_CONFIG)),
            "fit_function": gp.fit_standard.__name__,
        },
        "baseline_8d": {
            "kernel": kernel_settings(additive.baseline_8d_kernel()),
            "optimizer": additive.OPTIMIZER_METHOD,
            "length_scale_log_prior_std": {
                "lower": additive.RESIDUAL_PRIOR_LOG_STD,
                "upper": additive.RESIDUAL_PRIOR_UPPER_LOG_STD,
            },
        },
        "additive": {
            "kernel_for_one_physical_feature": kernel_settings(additive.additive_kernel(1)),
            "optimizer": additive.OPTIMIZER_METHOD,
            "min_physical_signal_share": additive.MIN_PHYSICAL_SIGNAL_SHARE,
            "length_scale_log_prior_std": {
                "physical": additive.PHYSICAL_PRIOR_LOG_STD,
                "residual_lower": additive.RESIDUAL_PRIOR_LOG_STD,
                "residual_upper": additive.RESIDUAL_PRIOR_UPPER_LOG_STD,
            },
        },
        "numerical_jitter": gp.NUMERICAL_JITTER,
        "thread_limit": FIT_THREAD_LIMIT,
    }


def scaling_settings() -> dict:
    return {
        "design_bounds": {name: list(bounds) for name, bounds in gp.BOUNDS.items()},
        "physical": {
            **candidates.reference_scaling_settings(),
            "absolute_std_floor": features.ABS_STD_FLOOR,
            "relative_std_floor": features.REL_STD_FLOOR,
        },
    }


def implementation_sha256() -> dict[str, str]:
    local = Path(__file__).resolve().parent
    geometry = Path(primitives.geostudio_automation.__file__).resolve().parent
    hashes = {
        name: gp.file_sha256(local / name) for name in (
            "run_sequential_gp_feature_evolution.py", "sequential_gp_feature_archive.py", "sequential_gp_feature_evolution.py",
            "sequential_gp_feature_evolution_policy.py", "sequential_gp_feature_selection.py",
            "sequential_gp_feature_candidates.py", "sequential_gp_additive.py", "sequential_gp_validation.py", "sequential_gp_model.py",
            "sequential_gp_prior.py", "sequential_gp_primitives.py", "sequential_gp_data.py",
            "sequential_gp_prompt.py", "sequential_gp_llm.py",
        )
    }
    hashes.update({f"geostudio_automation/{name}": gp.file_sha256(geometry / name)
                   for name in ("geometry.py", "model.py", "template.py", "xml_model.py")})
    return hashes


def read_checkpoint(path: Path, signature: str) -> dict | None:
    if not path.exists():
        return None
    checkpoint = gp.read_json(path)
    if checkpoint.get("signature") != signature:
        raise ValueError(f"saved checkpoint does not match the current run settings or prefix: {path}")
    return checkpoint


def evolve_step(step, rows, x, y, namespace, active, scales, *, signature, replies_dir, api, settings, trigger, scaling,
                history_feedback):
    decision_path = step / "decision.json"
    saved = read_checkpoint(decision_path, signature)
    if saved is not None:
        return saved

    count = len(rows)
    val_path = step / "incumbent_validation.json"
    cache = read_checkpoint(val_path, signature)
    if cache is None:
        print(f"t={count}: evaluating Stage-B 4D incumbent baseline (MAP + AnaLOO + Clust-8 + Prequential)", flush=True)
        baselines = policy.incumbent_baseline(x, y, namespace, active, scales,
                                              restarts=settings["restarts"], seed=settings["seed"], scaling=scaling)
        evolution.write_json(val_path, {"signature": signature, "responses": baselines})
    else:
        baselines = cache["responses"]

    request = step / "request"
    manifest_path = request / "request_manifest.json"
    if not manifest_path.exists():
        if any((request / name).exists() for name in ("reply.json", "api_call.json", "provider_response.json")):
            raise ValueError(f"saved reply has no matching request manifest: {request}")
        context = evolution.make_context(
            rows, x, y, namespace, active, baselines,
            target_responses=trigger["target_responses"], history_feedback=history_feedback,
            reference=scaling.namespace,
        )
        context["trigger"] = trigger
        evolution.render_request(request, context, signature=signature)
    manifest = gp.read_json(manifest_path)
    if (manifest.get("schema_version") != evolution.REQUEST_SCHEMA_VERSION
            or manifest.get("stage") != "feature_evolution" or manifest.get("signature") != signature):
        raise ValueError(f"saved request does not match the current run settings or prefix: {request}")
    context = gp.read_json(request / "context.json")
    if (manifest.get("sample_count") != count
            or manifest.get("context_sha256") != gp.canonical_sha256(context)
            or manifest.get("prompt_sha256") != gp.file_sha256(request / "prompt.md")):
        raise ValueError(f"request files do not match the saved manifest: {request}")
    offline_name = f"t{count:04d}.json"
    offline = replies_dir / offline_name if replies_dir is not None else None
    raw, reply = evolution.request_reply(request, offline, api)
    if reply["status"] == "awaiting_reply":
        return {"status": "awaiting_reply", "sample_count": count, "prompt": str(request / "prompt.md"),
                "offline_reply": str(offline) if offline is not None else offline_name, "trigger": trigger, **reply}

    audit = {}
    options = dict.fromkeys(gp.RESPONSES, ())
    if raw is not None:
        options, audit, error = evolution.validate_reply(
            raw, x, namespace, active, scaling=scaling, target_responses=trigger["target_responses"],
        )
        reply.update(sha256=gp.file_sha256(request / "reply.json"), parse_error=error)
    print(f"t={count}: testing feature proposals against the incumbent", flush=True)
    results = policy.decide(x, y, namespace, active, options, baselines, scales,
                            min_gain=settings["min_gain"], restarts=settings["restarts"], seed=settings["seed"],
                            scaling=scaling, target_responses=trigger["target_responses"])
    decision = {"status": "evaluated", "signature": signature, "sample_count": count,
                "minimum_composite_gain": settings["min_gain"], "request": manifest,
                "trigger": trigger, "reply": reply, "proposal_validation": audit, "responses": results}
    evolution.write_json(decision_path, decision)
    return decision


def forecast(path, signature, x, y, point, namespace, target_namespace, target, sets, *, restarts, seed, scaling):
    saved = read_checkpoint(path, signature)
    if saved is not None:
        return saved["responses"]
    records = {}
    for j, response in enumerate(gp.RESPONSES):
        cache = {}
        records[response] = {}
        for arm, by_response in sets.items():
            formulas = by_response[response]
            key = gp.canonical_sha256(formulas)
            if key not in cache:
                fallback = None
                try:
                    x_use, point_use, used = additive.model_inputs(
                        x, point, formulas, namespace, target_namespace, scaling=scaling,
                    )
                except features.FORMULA_ERRORS as exc:
                    x_use, point_use, used, fallback = x, point, [], str(exc)
                fitted, params = additive.fit_response(x_use, y[:, j], response, restarts=restarts, seed=seed + j)
                mean, deviation, latent_std = gp.predict_one(fitted, point_use)
                cache[key] = {
                    "mean_m": float(mean[0]), "observed_std_m": float(deviation[0]),
                    "latent_std_m": float(latent_std[0]),
                    "model": params["model"], "active_features": [item["name"] for item in used],
                    "formula_ids": [archive.formula_id(item["expression"]) for item in used],
                    "physical_feature_bounds": {item["name"]: scaling.bounds(item) for item in used},
                    "physical_signal_share": params["fitted_signal_share"]["physical"],
                    "formula_fallback": fallback,
                }
            records[response][arm] = cache[key]
    evolution.write_json(path, {"signature": signature, "training_sample_count": len(y),
                                "sample_index": int(target["sample_index"]), "design_id": target["design_id"],
                                "responses": records})
    return records


def scored_rows(target, actual, blind, shadow_since):
    for j, response in enumerate(gp.RESPONSES):
        resp_shadow_since = shadow_since[response] if isinstance(shadow_since, dict) else shadow_since
        row = {"sample_index": int(target["sample_index"]), "design_id": target["design_id"],
               "response": response, "observed_m": float(actual[j]), "shadow_since": resp_shadow_since}
        for arm, prediction in blind[response].items():
            sigma = prediction["observed_std_m"]
            zscore = (row["observed_m"] - prediction["mean_m"]) / sigma if math.isfinite(sigma) and sigma > 0 else None
            row.update({
                f"{arm}_prediction_m": prediction["mean_m"],
                f"{arm}_absolute_error_m": abs(row["observed_m"] - prediction["mean_m"]),
                f"{arm}_observed_std_m": sigma,
                f"{arm}_z_score": zscore,
                f"{arm}_physical_signal_share": prediction.get("physical_signal_share", 0.0),
                f"{arm}_features": "|".join(prediction["active_features"]),
                f"{arm}_model": prediction["model"],
                f"{arm}_formula_fallback": prediction["formula_fallback"] or "",
            })
        row["dynamic_latent_std_m"] = blind[response]["dynamic"].get("latent_std_m")
        for control in ("frozen", "shadow", "standard"):
            if control in blind[response]:
                row[f"{control}_minus_dynamic_squared_error_m2"] = (
                    row[f"{control}_absolute_error_m"] ** 2 - row["dynamic_absolute_error_m"] ** 2
                )
        yield row


def recent_online_metrics(predictions, active_since_by_response: dict[str, int] | None = None):
    """Summarize each response's latest clean window strictly after its last feature change."""
    count = evolution.ONLINE_TRIGGER_WINDOW
    zscores, rmse_pairs, shares, indices_by_response = {}, {}, {}, {}
    for response in gp.RESPONSES:
        cutoff = (active_since_by_response or {}).get(response, 0)
        rows = [row for row in predictions if row["response"] == response and row["sample_index"] > cutoff]
        if len(rows) < count:
            continue
        window_rows = rows[-count:]
        zscores[response] = [row["dynamic_z_score"] for row in window_rows if row["dynamic_z_score"] is not None]
        shares[response] = [float(row.get("dynamic_physical_signal_share", 0.0)) for row in window_rows]
        if all(f"{arm}_absolute_error_m" in window_rows[0] for arm in ("dynamic", "standard")):
            rmse_pairs[response] = tuple(
                math.sqrt(sum(row[f"{arm}_absolute_error_m"] ** 2 for row in window_rows) / count)
                for arm in ("dynamic", "standard")
            )
        indices_by_response[response] = [int(row["sample_index"]) for row in window_rows]
    all_indices = sorted({idx for ids in indices_by_response.values() for idx in ids})
    return {
        "sample_indices": all_indices,
        "sample_indices_by_response": indices_by_response,
        "z_scores": zscores,
        "rmse_dynamic_vs_standard_m": rmse_pairs,
        "physical_signal_shares": shares,
    }


def metrics(rows, scales):
    result = {}
    for j, response in enumerate(gp.RESPONSES):
        pairs = [row for row in rows if row["response"] == response]
        if not pairs:
            continue
        actual = np.array([row["observed_m"] for row in pairs], dtype=float)
        arms = tuple(arm for arm in ARMS if f"{arm}_prediction_m" in pairs[0])
        scores = {}
        for arm in arms:
            pred = np.array([row[f"{arm}_prediction_m"] for row in pairs], dtype=float)
            arm_score = features.score(actual, pred, float(scales[j]))
            if f"{arm}_observed_std_m" in pairs[0]:
                obs_std = np.array([row[f"{arm}_observed_std_m"] for row in pairs], dtype=float)
                arm_score["nlpd"] = validation.compute_nlpd(actual, pred, obs_std)
                arm_score["nominal_95_coverage"] = float(np.mean(np.abs(actual - pred) <= 1.96 * obs_std))
            scores[arm] = arm_score
        dyn_err = np.array([row["dynamic_absolute_error_m"] for row in pairs], dtype=float)
        entry = {"count": len(pairs), **scores}
        for control in ("frozen", "shadow", "standard"):
            if control in scores:
                ctrl_err = np.array([row[f"{control}_absolute_error_m"] for row in pairs], dtype=float)
                entry[f"relative_nrmse_gain_vs_{control}"] = features.relative_gain(
                    scores[control]["nrmse"], scores["dynamic"]["nrmse"]
                )
                entry[f"win_rate_vs_{control}"] = float(np.mean(dyn_err < ctrl_err))
        result[response] = entry
    return result


def save_summary(output, predictions, scales, interventions, pending, feature_archive):
    if predictions:
        with TemporaryDirectory(dir=output, prefix=".online-") as staging:
            path = Path(staging) / "online_predictions.csv"
            gp.write_csv(path, list(predictions[0]), predictions)
            path.replace(output / path.name)
    window_counts = sorted({row["shadow_since"] for row in predictions})
    archive_path = output / "feature_archive.json"
    evolution.write_json(archive_path, feature_archive.export())
    report = {
        "status": "awaiting_reply" if pending is not None else "complete",
        "completed_predictions_per_response": len(predictions) // len(gp.RESPONSES),
        "pending": pending, "interventions": interventions, "online_metrics": metrics(predictions, scales),
        "feature_archive": archive_path.name,
        "online_metrics_by_window": {
            str(t): metrics([row for row in predictions if row["shadow_since"] == t], scales) for t in window_counts
        },
    }
    path = output / "run_summary.json"
    evolution.write_json(path, report)
    return path


def run(data_dir, selection_path, output, *, steps, interval=None, min_gain, restarts, seed, geometry_template,
        replies_dir, api, trigger_mode=None):
    if not 0 <= min_gain < 1 or restarts < 0 or not 0 <= seed <= 2**32 - len(gp.RESPONSES):
        raise ValueError("invalid relative gain threshold, restart count, or seed")
    mode = trigger_mode if trigger_mode is not None else "periodic" if interval is not None else "anomaly_or_milestones"
    if mode not in (*evolution.TRIGGER_MODES, "periodic"):
        raise ValueError(f"unknown evolution trigger mode: {mode}")
    if interval is not None and (mode != "periodic" or interval < 1):
        raise ValueError("--interval requires periodic mode and a positive value")
    use_online_trigger = mode in ("anomaly", "anomaly_or_milestones")
    if mode == "periodic":
        interval = 4 if interval is None else interval
        trigger_config = {"mode": mode, "interval": interval, "full_online_controls": list(ARMS)}
    else:
        trigger_config = {
            "mode": mode, "milestones": list(evolution.TRIGGER_MILESTONES) if mode != "anomaly" else [],
            "min_sample_count": evolution.TRIGGER_MIN_SAMPLE_COUNT, "cooldown": evolution.TRIGGER_COOLDOWN,
            "per_response_cooldown": True,
            "full_online_controls": list(ARMS),
        }
        if use_online_trigger:
            trigger_config.update(window=evolution.ONLINE_TRIGGER_WINDOW, z_threshold=evolution.ONLINE_Z_THRESHOLD,
                                  rmse_ratio=evolution.ONLINE_RMSE_RATIO,
                                  low_share_threshold=evolution.LOW_SHARE_PRUNE_THRESHOLD)
    selection = gp.read_json(selection_path)
    start = gp.INITIAL_COUNT
    if selection.get("train_count") != start:
        raise ValueError(f"provide a feature selection from the initial {start} samples")
    frozen = features.selected_formulas(selection)
    for response, items in frozen.items():
        if len(items) > features.FEATURE_CAP:
            template_arg = f' --geometry-template "{geometry_template}"' if geometry_template else ""
            raise ValueError(
                f"{response} has {len(items)} initial features. The current limit is {features.FEATURE_CAP}.\n"
                "Regenerate the report using the historical candidate pool in a new output directory:\n"
                f'python -m llm_guided_sequential_gp.sequential_gp_feature_selection --data-dir "{data_dir}" '
                f'--candidate-pool "<candidate_pool.json>" --previous-selection "{selection_path}" '
                f'--output "<new_t20_directory>" --restarts {restarts} --seed {seed}{template_arg}'
            )
    template = geometry_template or Path(selection["geometry_template"])
    geometry = primitives.DamGeometryConfig(template)
    train = additive.training_prefix(data_dir, start)
    x, y = gp.parse_rows(train, training=True)
    scales = y.std(axis=0, ddof=1)
    if not np.isfinite(scales).all() or np.any(scales <= 0):
        raise ValueError("initial response standard deviations must be finite and positive")
    design_rows, truth_rows = features.load_sequential_rows(data_dir)
    steps = len(design_rows) if steps is None else steps
    if steps < 1 or steps > len(design_rows):
        raise ValueError(f"requested steps must be in 1–{len(design_rows)}")
    design_rows = design_rows[:steps]
    blind_x, _ = gp.parse_rows(design_rows, training=False)
    if len({row["design_id"].strip() for row in train + design_rows}) != start + steps:
        raise ValueError("initial and sequential design IDs overlap")
    if np.unique(np.vstack((x, blind_x)), axis=0).shape[0] != start + steps:
        raise ValueError("initial and sequential design coordinates overlap")

    source_paths = [data_dir / name for name in ("initial20.csv", "sequential_designs.csv", "sequential_truth.csv")]
    expected_initial = [digest for path, digest in selection.get("inputs_sha256", {}).items()
                        if path.replace("\\", "/").endswith("/initial20.csv")]
    if expected_initial and gp.file_sha256(source_paths[0]) not in expected_initial:
        raise ValueError("the initial CSV differs from the source of the feature selection")
    settings = {"restarts": restarts, "seed": seed, "min_gain": min_gain}
    config = {
        "schema_version": RUN_SCHEMA_VERSION, "initial_count": start, "steps": steps, "trigger": trigger_config,
        "feature_archive_schema_version": archive.SCHEMA_VERSION,
        "fit_settings": settings, "decision_gate": policy.gate_settings(min_gain),
        "model_settings": model_settings(), "scaling": scaling_settings(),
        "geometry_template": str(template.resolve()),
        "geometry_template_sha256": candidates.geometry_template_sha256(template),
        "prompt_template_sha256": gp.file_sha256(evolution.PROMPT_TEMPLATE),
        "feasible_reference": candidates.FEASIBLE_REFERENCE_SETTINGS,
        "implementation_sha256": implementation_sha256(),
        "runtime_versions": {
            "python": python_version(),
            **{name: version(name) for name in ("numpy", "scipy", "scikit-learn", "pandas", "shapely", "threadpoolctl")},
        },
        "inputs_sha256": {str(path.resolve()): gp.file_sha256(path) for path in [selection_path, *source_paths]},
    }
    run_sha = gp.canonical_sha256(config)
    config_path = output / "run_config.json"
    if config_path.exists():
        saved = gp.read_json(config_path)
        if saved.get("schema_version") != RUN_SCHEMA_VERSION:
            raise ValueError(f"saved experiment uses an older or unsupported cache schema: {config_path}. "
                             "Use a new --output directory.")
        changed = sorted(key for key in saved.keys() | config.keys()
                         if key not in saved or key not in config or saved[key] != config[key])
        if changed:
            raise ValueError(f"saved experiment settings differ ({', '.join(changed)}): {config_path}. "
                             "Use a new --output directory.")
    elif output.exists() and any(output.iterdir()):
        raise ValueError(f"output directory is nonempty without a run configuration: {output}")
    else:
        evolution.write_json(config_path, config)

    namespace = features.design_namespace(train, geometry)
    scaling = candidates.ReferenceFeatureScaling(geometry)
    active = {response: list(items) for response, items in frozen.items()}
    shadow = {response: list(items) for response, items in frozen.items()}
    shadow_since_by_response = {response: start for response in gp.RESPONSES}
    active_since_by_response = {response: start for response in gp.RESPONSES}
    last_trigger_by_response = {response: None for response in gp.RESPONSES}
    feature_archive = archive.FeatureArchive(
        selection, selection_sha256=config["inputs_sha256"][str(selection_path.resolve())], run_sha256=run_sha,
    )
    standard = {response: [] for response in gp.RESPONSES}
    predictions, interventions, pending = [], [], None
    with threadpool_limits(limits=FIT_THREAD_LIMIT):
        for offset, target in enumerate(design_rows):
            t = start + offset
            prefix_sha = gp.canonical_sha256({"run_sha256": run_sha, "train": train})
            online = recent_online_metrics(predictions, active_since_by_response)
            if mode == "periodic":
                triggered = offset > 0 and offset % interval == 0
                targets = list(gp.RESPONSES) if triggered else []
            else:
                triggered, targets = evolution.should_trigger_evolution(
                    t, last_trigger_count=last_trigger_by_response, mode=mode,
                    recent_online_zscores=online["z_scores"] if use_online_trigger else None,
                    recent_online_rmse_vs_standard=online["rmse_dynamic_vs_standard_m"] if use_online_trigger else None,
                    recent_online_physical_shares=online["physical_signal_shares"] if use_online_trigger else None,
                    has_active_features={r: bool(active[r]) for r in gp.RESPONSES},
                )
            if triggered:
                trigger = {"mode": mode, "target_responses": targets}
                if online["sample_indices"]:
                    trigger["recent_online"] = online
                step = output / "steps" / f"samples_{t:04d}"
                history_feedback = {response: feature_archive.feedback(response, active[response], t) for response in targets}
                signature = gp.canonical_sha256({
                    "prefix_sha256": prefix_sha, "active": active, "trigger": trigger, "history_feedback": history_feedback,
                })
                decision = evolve_step(step, train, x, y, namespace, active, scales, signature=signature,
                                       replies_dir=replies_dir, api=api, settings=settings, trigger=trigger,
                                       scaling=scaling, history_feedback=history_feedback)
                if decision["status"] == "awaiting_reply":
                    pending = decision
                    print(f"t={t}: awaiting {pending['offline_reply']} for {pending['prompt']}", flush=True)
                    break
                prev_active = active
                active = {response: decision["responses"][response]["active_features"] for response in gp.RESPONSES}
                for response in targets:
                    last_trigger_by_response[response] = t
                    shadow[response] = prev_active[response]
                    shadow_since_by_response[response] = t
                    if active[response] != prev_active[response]:
                        active_since_by_response[response] = t
                feature_archive.record_decision(decision)
                interventions.append({
                    "sample_count": t, "decision": str(step / "decision.json"), "trigger": trigger,
                    "triggered_responses": targets,
                    "adopted_responses": [r for r in targets if active[r] != prev_active[r]],
                })

            sets = {"dynamic": active, "frozen": frozen, "shadow": shadow, "standard": standard}
            target_namespace = features.design_namespace([target], geometry)
            point = blind_x[offset:offset + 1]
            signature = gp.canonical_sha256({"prefix_sha256": prefix_sha, "target": target, "feature_sets": sets})
            blind = forecast(output / "forecasts" / f"sample_{t+1:04d}.json", signature, x, y, point, namespace,
                             target_namespace, target, sets, restarts=restarts, seed=seed, scaling=scaling)
            # Open this target's response values only after sealing all forecasts.
            observed = {r: truth_rows[offset][r] for r in gp.RESPONSES}
            actual = np.array([float(observed[r]) for r in gp.RESPONSES])
            if not np.isfinite(actual).all():
                raise ValueError(f"non-finite truth for sample {t+1}")
            predictions.extend(scored_rows(target, actual, blind, shadow_since_by_response))
            feature_archive.record_online(t + 1, target["design_id"], actual, blind)
            train.append({**target, **observed})
            x = np.vstack((x, point))
            y = np.vstack((y, actual))
            namespace = {name: np.concatenate((values, target_namespace[name])) for name, values in namespace.items()}
    return save_summary(output, predictions, scales, interventions, pending, feature_archive)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--feature-selection", type=Path, required=True, help="feature_selection.json from the initial 20 samples")
    parser.add_argument("--output", type=Path, required=True, help="experiment output directory (resumes an identical run)")
    parser.add_argument("--steps", type=int, help="number of sequential targets (default: all)")
    parser.add_argument("--trigger-mode", choices=(*evolution.TRIGGER_MODES, "periodic"),
                        help="feature evolution trigger (default: anomaly_or_milestones at t=32, 44 plus 4-step blind anomaly checks)")
    parser.add_argument("--interval", type=int, help="explicit legacy periodic interval (periodic mode default: 4)")
    parser.add_argument("--min-gain", type=float, default=0.02)
    parser.add_argument("--restarts", type=int, default=15)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--geometry-template", type=Path)
    parser.add_argument("--replies-dir", type=Path, help="directory for offline replies (default milestones: t0032.json, t0044.json)")
    parser.add_argument("--model", help="enable live feature proposals using this model")
    parser.add_argument("--provider", choices=tuple(llm.PROVIDER_DEFAULTS), default="openai")
    parser.add_argument("--base-url")
    parser.add_argument("--api-style", choices=("responses", "chat-completions"))
    parser.add_argument("--api-key-env")
    parser.add_argument("--timeout", type=float, default=120.0)
    args = parser.parse_args()
    try:
        api = None
        if args.model is not None:
            if not args.model.strip() or not math.isfinite(args.timeout) or args.timeout <= 0:
                raise ValueError("a nonempty model and positive timeout are required")
            url, style, key = llm.PROVIDER_DEFAULTS[args.provider]
            style = args.api_style or style
            api = evolution.ApiSettings(args.provider, llm.endpoint(args.base_url or url, style),
                                        args.model, style, args.api_key_env or key, args.timeout)
        summary = run(args.data_dir, args.feature_selection, args.output, steps=args.steps, interval=args.interval,
                      min_gain=args.min_gain, restarts=args.restarts, seed=args.seed,
                      geometry_template=args.geometry_template, replies_dir=args.replies_dir, api=api,
                      trigger_mode=args.trigger_mode)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(2, f"{exc}\n")
    print(summary)


if __name__ == "__main__":
    main()
