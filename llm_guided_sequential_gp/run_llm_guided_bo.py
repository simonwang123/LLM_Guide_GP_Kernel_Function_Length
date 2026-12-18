"""Tier-3 closed-loop DA-LCAF Bayesian optimization runner.

Connects all four modules into one strictly causal, resumable pipeline supporting:
1. ``pool_replay`` / ``ablation``: causal sequential optimization and multi-arm
   ablation replay over a real FEM pool (``20+40`` by default), with optional
   upstream GP feature evolution (``none``, ``static_t20``, ``evolving_offline``,
   ``evolving_live``) and Module 2 LLM guidance (``--bo-replies-dir`` or live API).
2. ``continuous_fem``: continuous 8D search using cached 2,000-point feasible grid,
   SCBO dynamic trust-region sizing/restarts, Powell local refinement, and No-Harm
   pre/post-FEM audit. Pauses atomically after exporting ``pending_candidate.json``
   and ``fem_result_template.json`` and resumes cleanly via ``--fem-result-json``.
3. geostudio: runs the same continuous BO steps with serial GeoStudio evaluation,
   persistent budget accounting, and cache-based recovery.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict, dataclass, field
from functools import partial
import json
import math
from pathlib import Path
import sys
import time
from typing import Any, Callable, Mapping, Sequence

import numpy as np
from scipy.linalg import cho_solve
from threadpoolctl import threadpool_limits

from geostudio_automation.optimization_config import Constraint
from geostudio_automation.sampling import point_key

if __package__:
    from . import generate_geostudio_feature_prompt as geostudio_feature_prompt
    from . import sequential_gp_acquisition as acq
    from . import sequential_gp_additive as additive
    from . import sequential_gp_bo_guidance as bo_guide
    from . import sequential_gp_feature_candidates as candidates
    from . import sequential_gp_feature_evolution as evolution
    from . import sequential_gp_feature_evolution_policy as evo_policy
    from . import sequential_gp_llm as llm
    from . import sequential_gp_model as gp
else:
    import generate_geostudio_feature_prompt as geostudio_feature_prompt
    import sequential_gp_acquisition as acq
    import sequential_gp_additive as additive
    import sequential_gp_bo_guidance as bo_guide
    import sequential_gp_feature_candidates as candidates
    import sequential_gp_feature_evolution as evolution
    import sequential_gp_feature_evolution_policy as evo_policy
    import sequential_gp_llm as llm
    import sequential_gp_model as gp


ROOT = Path(__file__).resolve().parents[1]
HERE = Path(__file__).resolve().parent
DEFAULT_DATASET_CSV = ROOT / "data" / "dataset.csv"
DEFAULT_HISTORY_CSV = ROOT / "data" / "optimization_history.csv"
DEFAULT_OUTPUT_ROOT = HERE / "outputs" / "experiments" / "llm_guided_bo"

DEFAULT_STATIC_ACTIVE: dict[str, list[dict[str, str]]] = {
    "crest_max_settlement_m": [],
    "dam_max_settlement_m": [{
        "name": "secondary_width_fraction",
        "expression": "W_sec_mean / B_bot",
        "physical_rationale": "Soft zone mean width normalized by dam base width.",
    }],
    "dam_max_horizontal_displacement_m": [],
}

DEFAULT_STATIC_CHALLENGERS: dict[str, list[dict[str, str]]] = {
    "crest_max_settlement_m": [{
        "name": "secondary_zone_area_fraction",
        "expression": "A_sec / A_tot",
        "physical_rationale": "Soft zone area fraction relative to total dam body.",
    }],
    "dam_max_settlement_m": [
        DEFAULT_STATIC_ACTIVE["dam_max_settlement_m"][0],
        {
            "name": "downstream_shell_area_fraction",
            "expression": "A_ds_shell / A_tot",
            "physical_rationale": "Downstream load-bearing rockfill shell fraction.",
        },
    ],
    "dam_max_horizontal_displacement_m": [{
        "name": "secondary_centroid_elevation_ratio",
        "expression": "Y_c_sec / H_dam",
        "physical_rationale": "Soft zone centroid elevation ratio governing horizontal shear slip.",
    }],
}


@dataclass(frozen=True)
class ArmConfig:
    """Policy bundle defining one closed-loop BO strategy / ablation arm."""

    name: str
    feature_mode: str = "static_t20"  # "none", "static_t20", "evolving_offline", "evolving_live"
    use_calibration: bool = True
    kappa_method: str = "loo_analytic"  # "loo_analytic" | "cv5"
    enable_module3: bool = True
    enable_module2_llm: bool = True
    enable_scbo_tr: bool = True
    restarts: int = 2
    base_mode_weights: dict[str, float] = field(
        default_factory=lambda: dict(bo_guide.DEFAULT_MODE_WEIGHTS)
    )
    trigger_config: bo_guide.BoTriggerConfig = field(default_factory=bo_guide.BoTriggerConfig)
    no_harm_config: bo_guide.NoHarmConfig = field(default_factory=bo_guide.NoHarmConfig)
    tr_config: acq.TrustRegionConfig = field(default_factory=acq.TrustRegionConfig)


def preset_arm(
    arm_name: str,
    *,
    feature_mode: str | None = None,
    kappa_method: str = "loo_analytic",
    restarts: int = 2,
    trigger_config: bo_guide.BoTriggerConfig | None = None,
    no_harm_config: bo_guide.NoHarmConfig | None = None,
    tr_config: acq.TrustRegionConfig | None = None,
) -> ArmConfig:
    """Build standardized ablation or production BO arm configuration."""
    trig = trigger_config or bo_guide.BoTriggerConfig()
    nh = no_harm_config or bo_guide.NoHarmConfig()
    tr = tr_config or acq.TrustRegionConfig()

    if arm_name == "std8d_cei":
        return ArmConfig(
            name="std8d_cei",
            feature_mode="none" if feature_mode is None else feature_mode,
            use_calibration=False,
            kappa_method=kappa_method,
            enable_module3=False,
            enable_module2_llm=False,
            enable_scbo_tr=False,
            restarts=restarts,
            base_mode_weights={"exploit": 1.0, "boundary": 0.0, "model": 0.0},
            trigger_config=bo_guide.BoTriggerConfig(mode="off"),
            no_harm_config=nh,
            tr_config=tr,
        )
    if arm_name == "da_lcaf_m1m3":
        return ArmConfig(
            name="da_lcaf_m1m3",
            feature_mode="static_t20" if feature_mode is None else feature_mode,
            use_calibration=True,
            kappa_method=kappa_method,
            enable_module3=True,
            enable_module2_llm=False,
            enable_scbo_tr=True,
            restarts=restarts,
            base_mode_weights=dict(bo_guide.DEFAULT_MODE_WEIGHTS),
            trigger_config=bo_guide.BoTriggerConfig(mode="off"),
            no_harm_config=nh,
            tr_config=tr,
        )
    if arm_name == "da_lcaf_full":
        return ArmConfig(
            name="da_lcaf_full",
            feature_mode="static_t20" if feature_mode is None else feature_mode,
            use_calibration=True,
            kappa_method=kappa_method,
            enable_module3=True,
            enable_module2_llm=True,
            enable_scbo_tr=True,
            restarts=restarts,
            base_mode_weights=dict(bo_guide.DEFAULT_MODE_WEIGHTS),
            trigger_config=trig,
            no_harm_config=nh,
            tr_config=tr,
        )
    raise ValueError(f"unknown arm preset: {arm_name}")


def corridor_rule_to_dict(rule: acq.CorridorRule) -> dict[str, Any]:
    return {
        "name": rule.name,
        "expression": rule.expression,
        "direction": rule.direction,
        "threshold": float(rule.threshold),
        "scale": float(rule.scale),
        "physical_rationale": rule.physical_rationale,
    }


def corridor_rule_from_dict(data: Mapping[str, Any]) -> acq.CorridorRule:
    return acq.CorridorRule(
        name=str(data["name"]),
        expression=str(data["expression"]),
        direction=str(data["direction"]),
        threshold=float(data["threshold"]),
        scale=float(data["scale"]),
        physical_rationale=str(data.get("physical_rationale", "")),
    )


def guidance_to_dict(guidance: acq.AcquisitionGuidance) -> dict[str, Any]:
    return {
        "corridor_rules": [corridor_rule_to_dict(r) for r in guidance.corridor_rules],
        "mode_weights": dict(guidance.mode_weights),
        "constraint_focus": dict(guidance.constraint_focus),
        "beta": float(guidance.beta),
        "step_age": int(guidance.step_age),
        "corridor_floor": float(guidance.corridor_floor),
        "cost_band_ratio": float(guidance.cost_band_ratio),
        "cost_tail_sigma_ratio": float(guidance.cost_tail_sigma_ratio),
        "pof_exponent": float(guidance.pof_exponent),
    }


def guidance_from_dict(data: Mapping[str, Any]) -> acq.AcquisitionGuidance:
    return acq.AcquisitionGuidance(
        corridor_rules=tuple(corridor_rule_from_dict(r) for r in data.get("corridor_rules", ())),
        mode_weights={str(k): float(v) for k, v in data["mode_weights"].items()},
        constraint_focus={str(k): float(v) for k, v in data["constraint_focus"].items()},
        beta=float(data["beta"]),
        step_age=int(data["step_age"]),
        corridor_floor=float(data.get("corridor_floor", acq.DEFAULT_CORRIDOR_FLOOR)),
        cost_band_ratio=float(data.get("cost_band_ratio", acq.DEFAULT_COST_BAND_RATIO)),
        cost_tail_sigma_ratio=float(data.get("cost_tail_sigma_ratio", acq.DEFAULT_COST_TAIL_SIGMA_RATIO)),
        pof_exponent=float(data.get("pof_exponent", acq.DEFAULT_POF_EXPONENT)),
    )


def guidance_state_to_dict(state: bo_guide.GuidanceState) -> dict[str, Any]:
    return {
        "guidance": guidance_to_dict(state.guidance),
        "semantic_seeds_unit": [list(row) for row in state.semantic_seeds_unit],
        "last_triggered_count": state.last_triggered_count,
        "consecutive_guided_violations": int(state.consecutive_guided_violations),
        "fallback_count": int(state.fallback_count),
        "fallback_locked": bool(state.fallback_locked),
        "last_fallback_reason": state.last_fallback_reason,
        "last_overall_rationale": state.last_overall_rationale,
        "audit_log": list(state.audit_log),
    }


def guidance_state_from_dict(data: Mapping[str, Any]) -> bo_guide.GuidanceState:
    return bo_guide.GuidanceState(
        guidance=guidance_from_dict(data["guidance"]),
        semantic_seeds_unit=tuple(tuple(float(v) for v in row) for row in data.get("semantic_seeds_unit", ())),
        last_triggered_count=data.get("last_triggered_count"),
        consecutive_guided_violations=int(data.get("consecutive_guided_violations", 0)),
        fallback_count=int(data.get("fallback_count", 0)),
        fallback_locked=bool(data.get("fallback_locked", False)),
        last_fallback_reason=data.get("last_fallback_reason"),
        last_overall_rationale=str(data.get("last_overall_rationale", "")),
        audit_log=tuple(data.get("audit_log", ())),
    )


def trust_region_to_dict(tr: acq.TrustRegionState) -> dict[str, Any]:
    return asdict(tr)


def trust_region_from_dict(data: Mapping[str, Any]) -> acq.TrustRegionState:
    return acq.TrustRegionState(
        half_width=float(data["half_width"]),
        success_count=int(data["success_count"]),
        failure_count=int(data["failure_count"]),
        restart_count=int(data["restart_count"]),
        best_feasible_cost=(
            float(data["best_feasible_cost"]) if data.get("best_feasible_cost") is not None else None
        ),
        last_event=str(data.get("last_event", "init")),
    )


def ensure_immutable_run_config(root: Path, config: Mapping[str, Any]) -> None:
    """Enforce consistent settings when resuming or extending an existing output directory."""
    path = root / "run_config.json"
    cfg_dict = dict(config)
    if path.exists():
        existing = gp.read_json(path)
        fixed_match = (
            set(existing.keys()) == set(cfg_dict.keys())
            and all(existing[k] == cfg_dict[k] for k in cfg_dict if k != "budget_steps")
        )
        valid_budget = (
            "budget_steps" not in cfg_dict
            or int(cfg_dict["budget_steps"]) >= int(existing["budget_steps"])
        )
        if not (fixed_match and valid_budget):
            raise ValueError(f"existing run has incompatible run_config.json in {root}")
        if "budget_steps" in cfg_dict and int(cfg_dict["budget_steps"]) > int(existing["budget_steps"]):
            evolution.write_json(path, cfg_dict)
    else:
        evolution.write_json(path, cfg_dict)


def load_ordered_observations(
    dataset_csv: Path,
    history_csv: Path | None,
    *,
    limit: int | None = None,
    use_dataset_cost: bool = True,
) -> list[dict[str, Any]]:
    """Load observations with design variables, responses, cost, and feasibility."""
    with Path(dataset_csv).open("r", encoding="utf-8-sig", newline="") as f:
        ds_rows = {r["design_id"].strip(): r for r in csv.DictReader(f)}

    if history_csv is not None and Path(history_csv).is_file():
        with Path(history_csv).open("r", encoding="utf-8-sig", newline="") as f:
            ordered_ids = [(r["design_id"].strip(), r.get("phase", ""), r.get("attempt", "")) for r in csv.DictReader(f)]
    else:
        ordered_ids = [(did, "dataset", str(idx)) for idx, did in enumerate(ds_rows)]

    records: list[dict[str, Any]] = []
    for did, phase, attempt in ordered_ids[:limit]:
        raw = ds_rows[did]
        rec: dict[str, Any] = {"design_id": did, "phase": phase, "attempt": attempt}
        for var in gp.VARIABLES:
            rec[var] = float(raw[var])
        for resp in gp.RESPONSES:
            rec[resp] = float(raw[resp])
        if use_dataset_cost:
            rec["cost_per_m"] = float(raw["cost_per_m"])
        feas = all(rec[resp] <= acq.DEFAULT_CONSTRAINT_LIMITS[resp] for resp in gp.RESPONSES)
        rec["feasible"] = feas
        records.append(rec)
    return records


def _observations_to_arrays(
    records: Sequence[Mapping[str, Any]],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    x_phys = np.asarray([[float(r[v]) for v in gp.VARIABLES] for r in records], dtype=float)
    x_unit = acq.physical_to_unit(x_phys)
    y = np.asarray([[float(r[resp]) for resp in gp.RESPONSES] for r in records], dtype=float)
    costs = np.asarray([float(r["cost_per_m"]) for r in records], dtype=float)
    feasible = np.asarray([bool(r["feasible"]) for r in records], dtype=bool)
    return x_phys, x_unit, y, costs, feasible


def _analytic_loo_stats(fitted: tuple, y_actual: np.ndarray, ref_scale: float) -> dict[str, float]:
    """Exact Rasmussen & Williams (Eq. 5.12) Cholesky Leave-One-Out predictive residual calibration."""
    model, _, y_scale, _ = fitted
    n = len(y_actual)
    if n < 5 or y_scale <= 0.0 or not hasattr(model, "L_") or not hasattr(model, "alpha_"):
        return {"kappa": 1.0, "coverage_95": 1.0, "nrmse": 0.0}
    k_inv = cho_solve((model.L_, True), np.eye(n))
    diag_k_inv = np.maximum(np.diag(k_inv), 1e-12)
    loo_err = float(y_scale) * (np.asarray(model.alpha_, dtype=float) / diag_k_inv)
    loo_std = np.maximum(float(y_scale) / np.sqrt(diag_k_inv), 1e-12)
    z = np.abs(loo_err) / loo_std
    z95 = 1.959963984540054
    kappa = max(1.0, float(np.quantile(z, 0.95) / z95))
    cov95 = float(np.mean(z <= z95))
    nrmse = float(np.sqrt(np.mean(loo_err**2)) / max(ref_scale, 1e-12))
    return {"kappa": kappa, "coverage_95": cov95, "nrmse": nrmse}


def _extract_ard_focus(fitted: tuple) -> tuple[list[str], list[str]]:
    model = fitted[0]
    params = model.kernel_.get_params()
    ls = params.get("k1__k2__k2__length_scale", params.get("k1__k2__length_scale"))
    if ls is None:
        return [], []
    arr = np.asarray(ls, dtype=float)
    if len(arr) != len(gp.VARIABLES):
        return [], []
    order = np.argsort(arr)
    focused = [gp.VARIABLES[int(i)] for i in order[:2] if arr[int(i)] < 10.0]
    relaxed = [gp.VARIABLES[int(i)] for i in order[::-1][:2] if arr[int(i)] >= 20.0]
    return focused, relaxed


def fit_calibrated_surrogates(
    *,
    x_unit: np.ndarray,
    y: np.ndarray,
    namespace: Mapping[str, np.ndarray],
    scaling: candidates.ReferenceFeatureScaling,
    active_map: Mapping[str, list[dict[str, str]]],
    challenger_map: Mapping[str, list[dict[str, str]]],
    arm: ArmConfig,
    seed: int = 2026,
    initial_ref_count: int = gp.INITIAL_COUNT,
) -> tuple[dict[str, acq.SurrogateSpec], dict[str, dict[str, Any]]]:
    """Fit three constraint GPs, optional challengers, and strictly causal health calibration."""
    n = len(x_unit)
    ref_n = min(n, max(2, int(initial_ref_count)))
    ref_scales = np.maximum(np.std(y[:ref_n], axis=0, ddof=1), 1e-9)

    specs: dict[str, acq.SurrogateSpec] = {}
    health: dict[str, dict[str, Any]] = {}

    with threadpool_limits(limits=1):
        for j, resp in enumerate(gp.RESPONSES):
            yj = y[:, j]
            formulas = list(active_map.get(resp, ())) if arm.feature_mode != "none" else []
            if not formulas:
                fitted = gp.fit_standard(x_unit, yj, resp, restarts=arm.restarts, seed=seed + j)
                active_used: list[dict] = []
            else:
                x_use, _, active_used = additive.model_inputs(
                    x_unit, None, formulas, namespace, None, scaling=scaling
                )
                fitted, _ = additive.fit_response(x_use, yj, resp, restarts=arm.restarts, seed=seed + j)

            if not arm.use_calibration:
                stats = {"kappa": 1.0, "coverage_95": 1.0, "nrmse": 0.0}
            elif arm.kappa_method == "cv5":
                z_phys = (
                    additive.scaled_physical_values(active_used, namespace, n, scaling=scaling)
                    if active_used else np.empty((n, 0), dtype=float)
                )
                cv_rep = additive.evaluate_stage_a_calibration(
                    x_unit, yj, z_phys, resp, float(ref_scales[j]),
                    restarts=max(1, arm.restarts), seed=seed + j, n_splits=5, n_repeats=1,
                )
                preds = np.asarray(cv_rep["predicted_m"], dtype=float)
                stds = np.maximum(np.asarray(cv_rep["predicted_std_m"], dtype=float), 1e-12)
                z_sc = np.abs(yj - preds) / stds
                z95 = 1.959963984540054
                stats = {
                    "kappa": max(1.0, float(np.quantile(z_sc, 0.95) / z95)),
                    "coverage_95": float(np.mean(z_sc <= z95)),
                    "nrmse": float(np.sqrt(np.mean((yj - preds) ** 2)) / float(ref_scales[j])),
                }
            else:
                stats = _analytic_loo_stats(fitted, yj, float(ref_scales[j]))

            chal_fitted = None
            chal_used: list[dict] = []
            cand_list = list(challenger_map.get(resp, ())) if (arm.feature_mode != "none" and arm.enable_module3) else []
            if cand_list and [f["name"] for f in cand_list] != [f["name"] for f in active_used]:
                x_c, _, chal_try = additive.model_inputs(
                    x_unit, None, cand_list, namespace, None, scaling=scaling
                )
                if [f["name"] for f in chal_try] != [f["name"] for f in active_used]:
                    chal_used = chal_try
                    chal_fitted, _ = additive.fit_response(
                        x_c, yj, resp, restarts=max(1, arm.restarts // 2), seed=seed + 100 + j
                    )

            x_tr_inputs = (
                additive.model_inputs(x_unit, None, active_used, namespace, None, scaling=scaling)[0]
                if active_used else x_unit
            )
            dec = acq.predict_decomposed(fitted, x_tr_inputs)
            phys_v = np.mean(dec["phys_std"] ** 2)
            res_v = np.mean(dec["res_std"] ** 2)
            phys_share = float(phys_v / max(phys_v + res_v, 1e-18)) if active_used else 0.0
            focused, relaxed = _extract_ard_focus(fitted)

            specs[resp] = acq.SurrogateSpec(
                response=resp,
                fitted=fitted,
                formulas=active_used,
                challenger_fitted=chal_fitted,
                challenger_formulas=chal_used,
                kappa=float(stats["kappa"]),
                boundary_width=0.15 * float(ref_scales[j]),
            )
            health[resp] = {
                "kappa": float(stats["kappa"]),
                "empirical_coverage_95": float(stats["coverage_95"]),
                "clust8_nrmse": float(stats["nrmse"]),
                "physical_signal_share": phys_share,
                "active_features": [f["name"] for f in active_used],
                "ard_focused_vars": focused,
                "ard_relaxed_vars": relaxed,
                "near_miss_notes": (
                    [f"Challenger ready: {', '.join(f['name'] for f in chal_used)}"]
                    if chal_used else []
                ),
            }
    return specs, health


def _default_feature_maps(feature_mode: str) -> tuple[dict[str, list[dict[str, str]]], dict[str, list[dict[str, str]]]]:
    if feature_mode == "none":
        return ({r: [] for r in gp.RESPONSES}, {r: [] for r in gp.RESPONSES})
    if feature_mode == "static_t20":
        return (
            {r: [dict(item) for item in DEFAULT_STATIC_ACTIVE[r]] for r in gp.RESPONSES},
            {r: [dict(item) for item in DEFAULT_STATIC_CHALLENGERS[r]] for r in gp.RESPONSES},
        )
    # Evolving modes start with empty or static_t20 seed and adapt via upstream GP feature evolution.
    return (
        {r: [dict(item) for item in DEFAULT_STATIC_ACTIVE[r]] for r in gp.RESPONSES},
        {r: [dict(item) for item in DEFAULT_STATIC_CHALLENGERS[r]] for r in gp.RESPONSES},
    )


def maybe_run_feature_evolution(
    *,
    step_dir: Path,
    revealed_rows: Sequence[Mapping[str, Any]],
    x_unit: np.ndarray,
    y: np.ndarray,
    namespace: Mapping[str, np.ndarray],
    scaling: candidates.ReferenceFeatureScaling,
    active_map: dict[str, list[dict[str, str]]],
    challenger_map: dict[str, list[dict[str, str]]],
    last_trigger_count: int | None,
    feature_mode: str,
    replies_dir: Path | None,
    api: evolution.ApiSettings | None,
    restarts: int,
    seed: int,
    prompt_renderer: Callable[[dict], str] | None = None,
    initial_count: int = gp.INITIAL_COUNT,
) -> tuple[dict[str, list[dict[str, str]]], dict[str, list[dict[str, str]]], bool, list[str], int | None]:
    """Run upstream causal GP feature evolution when enabled and update near-miss challengers."""
    if feature_mode not in {"evolving_offline", "evolving_live"}:
        return active_map, challenger_map, False, [], last_trigger_count

    n = len(x_unit)
    has_active = {r: bool(active_map.get(r)) for r in gp.RESPONSES}
    should_trig, reasons = evolution.should_trigger_evolution(
        n, last_trigger_count=last_trigger_count, has_active_features=has_active
    )
    if not should_trig:
        return active_map, challenger_map, False, [], last_trigger_count

    ref_scales = np.maximum(np.std(y[:min(n, gp.INITIAL_COUNT)], axis=0, ddof=1), 1e-9)
    baselines: dict[str, dict] = {}
    with threadpool_limits(limits=1):
        for j, resp in enumerate(gp.RESPONSES):
            z_phys = (
                additive.scaled_physical_values(active_map[resp], namespace, n, scaling=scaling)
                if active_map[resp] else np.empty((n, 0), dtype=float)
            )
            baselines[resp] = additive.evaluate_stage_b(
                x_unit, y[:, j], z_phys, resp, float(ref_scales[j]),
                restarts=max(1, restarts), seed=seed + j,
            )

    evo_dir = step_dir / "feature_evolution"
    offline_file = None
    if replies_dir is not None:
        cand_f = replies_dir / f"f_t{n:04d}.json"
        cand_t = replies_dir / f"t{n:04d}.json"
        offline_file = cand_f if cand_f.is_file() else cand_t
    manifest_path = evo_dir / "request_manifest.json"
    # Refresh only unsent legacy live prompts. Never detach a reply or a pending call from its request.
    needs_prompt = not manifest_path.is_file()
    if (not needs_prompt and feature_mode == "evolving_live" and api is not None
            and not (offline_file and offline_file.is_file())
            and not any((evo_dir / name).exists() for name in ("reply.json", "api_call.json", "provider_response.json"))):
        needs_prompt = gp.read_json(manifest_path).get("schema_version") != evolution.REQUEST_SCHEMA_VERSION
    if needs_prompt:
        rows_for_evo = [{"sample_index": idx + 1, **r} for idx, r in enumerate(revealed_rows)]
        ctx = evolution.make_context(
            rows_for_evo, x_unit, y, dict(namespace), active_map, baselines,
            initial_count=initial_count, reference=scaling.namespace,
        )
        prompt_text = prompt_renderer(ctx) if prompt_renderer is not None else None
        evolution.render_request(evo_dir, ctx, signature=f"bo_feat_t{n:04d}", prompt_text=prompt_text)

    api_arg = api if feature_mode == "evolving_live" else None
    raw_bytes, _ = evolution.request_reply(evo_dir, offline_file, api_arg)
    if raw_bytes is None:
        return active_map, challenger_map, False, [], last_trigger_count

    options, val_report, val_err = evolution.validate_reply(
        raw_bytes, x_unit, dict(namespace), active_map, scaling=scaling
    )
    evolution.write_json(evo_dir / "validation.json", {"error": val_err, "audit": val_report})
    if val_err is not None:
        return active_map, challenger_map, False, [f"feature_reply_rejected: {val_err}"], n
    decisions = evo_policy.decide(
        x_unit, y, dict(namespace), active_map, options, baselines, ref_scales,
        min_gain=0.002, restarts=max(1, restarts), seed=seed, scaling=scaling,
    )
    evolution.write_json(evo_dir / "policy_decisions.json", decisions)

    new_active = dict(active_map)
    new_chals = dict(challenger_map)
    notes: list[str] = []
    near_miss_flag = False
    for resp in gp.RESPONSES:
        dec = decisions[resp]
        new_active[resp] = list(dec["active_features"])
        trial = dec.get("best_trial")
        if trial and dec["decision"] == "below_threshold":
            # Register below-threshold Stage-B trial as a live near-miss challenger for Modules 2 & 3.
            chal_feats = list(trial.get("feature_set", ()))
            if chal_feats:
                new_chals[resp] = chal_feats
                near_miss_flag = True
                gain_val = trial.get("relative_gain")
                notes.append(f"{resp}: near_miss (below_threshold) rel_gain={gain_val}")
    return new_active, new_chals, near_miss_flag, notes, n


def _effective_guidance_state(arm: ArmConfig, raw_state: bo_guide.GuidanceState) -> bo_guide.GuidanceState:
    """Return effective guidance state respecting arm toggles (neutral/M1+M3 vs M2 LLM)."""
    if arm.enable_module2_llm:
        return raw_state
    return bo_guide.GuidanceState(
        guidance=acq.AcquisitionGuidance(
            corridor_rules=(),
            mode_weights=dict(arm.base_mode_weights),
            constraint_focus=dict(bo_guide.DEFAULT_CONSTRAINT_FOCUS),
            beta=0.0,
            step_age=0,
        ),
        semantic_seeds_unit=(),
    )


def _select_pool_candidate(
    *,
    pool_indices: Sequence[int],
    x_unit: np.ndarray,
    ns_pool: Mapping[str, np.ndarray],
    costs_pool: np.ndarray,
    surrogates: Mapping[str, acq.SurrogateSpec],
    geometry_eval: acq.GeometryEvaluator,
    scaling: candidates.ReferenceFeatureScaling,
    best_feasible_cost: float | None,
    arm: ArmConfig,
    guidance_state: bo_guide.GuidanceState,
    tr_centers: np.ndarray | None,
    tr_half_width: float,
) -> tuple[int, str, dict[str, Any]]:
    """Select next candidate from held-out pool under No-Harm guardrail against M1+M3 baseline."""
    pool_x = x_unit[list(pool_indices)]
    eff_state = _effective_guidance_state(arm, guidance_state)
    baseline_guide = acq.AcquisitionGuidance(
        corridor_rules=(),
        mode_weights=dict(arm.base_mode_weights),
        constraint_focus=dict(bo_guide.DEFAULT_CONSTRAINT_FOCUS),
        beta=0.0,
        step_age=0,
    )
    scores_base = acq.score_candidates(
        pool_x, surrogates, geometry_eval=geometry_eval, scaling=scaling,
        best_feasible_cost=best_feasible_cost, guidance=baseline_guide,
        precomputed_valid_mask=np.ones(len(pool_x), dtype=bool),
        precomputed_namespace=ns_pool,
        precomputed_cost=costs_pool,
    )
    idx_base_rel = int(np.argmax(scores_base.combined_score))
    u_base = pool_x[idx_base_rel]

    if not arm.enable_module2_llm or eff_state.fallback_locked:
        u_sel, source, audit = bo_guide.audit_candidate_selection(
            u_guided=u_base, u_baseline=u_base, surrogates=surrogates,
            geometry_eval=geometry_eval, scaling=scaling,
            best_feasible_cost=best_feasible_cost, state=eff_state,
            no_harm_config=arm.no_harm_config,
        )
        chosen_pos = int(pool_indices[idx_base_rel])
    else:
        scores_guided = acq.score_candidates(
            pool_x, surrogates, geometry_eval=geometry_eval, scaling=scaling,
            best_feasible_cost=best_feasible_cost, guidance=eff_state.guidance,
            precomputed_valid_mask=np.ones(len(pool_x), dtype=bool),
            precomputed_namespace=ns_pool,
            precomputed_cost=costs_pool,
        )
        idx_guided_rel = int(np.argmax(scores_guided.combined_score))
        u_guided = pool_x[idx_guided_rel]
        u_sel, source, audit = bo_guide.audit_candidate_selection(
            u_guided=u_guided, u_baseline=u_base, surrogates=surrogates,
            geometry_eval=geometry_eval, scaling=scaling,
            best_feasible_cost=best_feasible_cost, state=eff_state,
            no_harm_config=arm.no_harm_config,
        )
        chosen_pos = (
            int(pool_indices[idx_base_rel]) if source.startswith("baseline")
            else int(pool_indices[idx_guided_rel])
        )

    in_tr = False
    if tr_centers is not None and len(tr_centers) > 0:
        dists = np.max(np.abs(np.atleast_2d(tr_centers) - u_sel.reshape(1, -1)), axis=1)
        in_tr = bool(np.min(dists) <= tr_half_width)
    audit["pool_remaining"] = len(pool_indices)
    audit["in_scbo_tr_box"] = in_tr
    return chosen_pos, source, audit


def _run_bo_guidance_trigger(
    *,
    step_dir: Path,
    arm: ArmConfig,
    revealed_rows: Sequence[Mapping[str, Any]],
    x_phys: np.ndarray,
    y: np.ndarray,
    costs: np.ndarray,
    feasible: np.ndarray,
    ns_train: Mapping[str, np.ndarray],
    ref_ns: Mapping[str, np.ndarray],
    geometry_eval: acq.GeometryEvaluator,
    surrogate_health: Mapping[str, Mapping[str, Any]],
    new_near_miss: bool,
    near_miss_notes: Sequence[str],
    state: bo_guide.GuidanceState,
    bo_replies_dir: Path | None,
    api: evolution.ApiSettings | None,
    allow_missing_reply_skip: bool,
    tr_restarted: bool = False,
    constraint_limits: Mapping[str, float] = acq.DEFAULT_CONSTRAINT_LIMITS,
    strict_constraints: frozenset[str] = frozenset(),
    cost_weights: Mapping[str, float] = acq.DEFAULT_COST_WEIGHTS,
) -> tuple[bo_guide.GuidanceState, bool, list[str], dict[str, Any]]:
    """Run causal Module 2 trigger, prompt rendering, reply validation, and state update."""
    n = len(revealed_rows)
    if not arm.enable_module2_llm or arm.trigger_config.mode == "off":
        return state, False, [], {"status": "disabled"}

    trig_ok, reasons = bo_guide.should_trigger_bo_guidance(
        sample_count=n,
        feasible_flags=feasible,
        costs=costs,
        surrogate_health=surrogate_health,
        new_near_miss=new_near_miss,
        tr_restarted=tr_restarted,
        last_triggered_count=state.last_triggered_count,
        fallback_locked=state.fallback_locked,
        config=arm.trigger_config,
    )
    if not trig_ok:
        return state, False, [], {"status": "not_triggered"}

    guidance_dir = step_dir / "bo_guidance"
    if not (guidance_dir / "request_manifest.json").is_file():
        ctx = bo_guide.make_bo_context(
            sample_count=n,
            x_phys=x_phys,
            responses={r: y[:, j] for j, r in enumerate(gp.RESPONSES)},
            costs=costs,
            feasible_flags=feasible,
            train_namespace=ns_train,
            trigger_reasons=reasons,
            constraint_limits=constraint_limits,
            strict_constraints=strict_constraints,
            cost_weights=cost_weights,
            surrogate_health=surrogate_health,
            near_miss_notes=near_miss_notes,
            current_guidance=state.guidance,
            guidance_history_notes=(
                [f"Prior fallback reason: {state.last_fallback_reason}"]
                if state.last_fallback_reason else ()
            ),
            tr_restarted=tr_restarted,
        )
        bo_guide.render_bo_request(
            guidance_dir, ctx, signature={"arm": arm.name, "sample_count": n}
        )

    offline_file = (bo_replies_dir / f"bo_t{n:04d}.json") if bo_replies_dir is not None else None
    raw_bytes, reply_meta = bo_guide.request_bo_reply(guidance_dir, offline_file=offline_file, api=api)
    if raw_bytes is None:
        if allow_missing_reply_skip:
            return state, True, reasons, {"status": "skipped_missing_reply", "meta": reply_meta}
        return state, True, reasons, {"status": "awaiting_reply", "dir": str(guidance_dir), "meta": reply_meta}

    best_feas_cost = float(np.min(costs[feasible])) if np.any(feasible) else None
    new_state, apply_audit, err_msg = bo_guide.apply_bo_reply_safely(
        raw_bytes,
        state=state,
        sample_count=n,
        train_namespace=ns_train,
        ref_namespace=ref_ns,
        geometry_eval=geometry_eval,
        best_feasible_cost=best_feas_cost,
        cost_band_ratio=state.guidance.cost_band_ratio,
        cost_weights=cost_weights,
    )
    evolution.write_json(guidance_dir / "validation_audit.json", apply_audit)
    return new_state, True, reasons, {
        "status": "applied" if err_msg is None else "rejected_kept_incumbent",
        "meta": reply_meta,
        "audit": apply_audit,
    }


def _evaluate_arm_summary(records: Sequence[Mapping[str, Any]], *, global_best_cost: float | None = None) -> dict[str, Any]:
    feas_costs: list[float] = []
    first_improve_step: int | None = None
    best_step: int | None = None
    best_cost = math.inf
    initial_best = math.inf
    for idx, r in enumerate(records):
        if r.get("phase") == "initial":
            if r["feasible"] and float(r["cost_per_m"]) < initial_best:
                initial_best = float(r["cost_per_m"])
            continue
        seq_step = int(r["seq_step"])
        if r["feasible"]:
            c = float(r["cost_per_m"])
            feas_costs.append(c)
            if first_improve_step is None and c < initial_best - 1e-6:
                first_improve_step = seq_step
            if c < best_cost:
                best_cost = c
                best_step = seq_step

    seq_rows = [r for r in records if r.get("phase") != "initial"]
    n_seq = len(seq_rows)
    n_feas_seq = sum(1 for r in seq_rows if r["feasible"])
    regret = (
        round(best_cost - float(global_best_cost), 2)
        if global_best_cost is not None and math.isfinite(best_cost) else None
    )
    steps_to_global = None
    if global_best_cost is not None:
        for r in seq_rows:
            if r["feasible"] and abs(float(r["cost_per_m"]) - float(global_best_cost)) <= 1e-2:
                steps_to_global = int(r["seq_step"])
                break

    return {
        "initial_best_cost": round(initial_best, 2) if math.isfinite(initial_best) else None,
        "final_best_feasible_cost": round(best_cost, 2) if math.isfinite(best_cost) else None,
        "best_achieved_at_seq_step": best_step,
        "first_improvement_seq_step": first_improve_step,
        "steps_to_global_best": steps_to_global,
        "final_regret": regret,
        "sequential_steps_completed": n_seq,
        "sequential_feasible_count": n_feas_seq,
        "sequential_feasible_rate": round(n_feas_seq / max(1, n_seq), 4),
    }


def run_pool_replay_arm(
    *,
    arm: ArmConfig,
    all_records: Sequence[Mapping[str, Any]],
    initial_count: int,
    budget_steps: int,
    output_dir: Path,
    geom_eval: acq.GeometryEvaluator,
    ref_ns: dict[str, np.ndarray],
    scaling: candidates.ReferenceFeatureScaling,
    bo_replies_dir: Path | None = None,
    feat_replies_dir: Path | None = None,
    api: evolution.ApiSettings | None = None,
    seed: int = 2026,
) -> dict[str, Any]:
    """Run strictly causal sequential replay over a held-out real FEM candidate pool."""
    t_start = time.perf_counter()
    output_dir.mkdir(parents=True, exist_ok=True)
    ckpt_path = output_dir / "bo_state.json"

    n_total = len(all_records)
    x_phys_all, x_unit_all, y_all, costs_all, feas_all = _observations_to_arrays(all_records)
    _, ns_all, _ = geom_eval.evaluate_batch(x_unit_all, design_ids=[r["design_id"] for r in all_records])
    costs_all = acq.analytic_cost_per_m(ns_all)

    ensure_immutable_run_config(
        output_dir,
        {
            "mode": "pool_replay",
            "arm": arm.name,
            "feature_mode": arm.feature_mode,
            "initial_count": int(initial_count),
            "budget_steps": int(budget_steps),
            "kappa_method": arm.kappa_method,
            "enable_module2_llm": arm.enable_module2_llm,
            "enable_module3": arm.enable_module3,
            "enable_scbo_tr": arm.enable_scbo_tr,
        },
    )

    if ckpt_path.is_file():
        ckpt = gp.read_json(ckpt_path)
        revealed_indices = [int(i) for i in ckpt["revealed_indices"]]
        active_map = ckpt["active_features"]
        challenger_map = ckpt["challenger_features"]
        tr_state = trust_region_from_dict(ckpt["trust_region"])
        guidance_state = guidance_state_from_dict(ckpt["guidance_state"])
        last_feat_trigger = ckpt.get("last_feature_trigger")
        step_records = list(ckpt["step_records"])
    else:
        revealed_indices = list(range(int(initial_count)))
        active_map, challenger_map = _default_feature_maps(arm.feature_mode)
        tr_state = acq.init_trust_region(costs_all[:initial_count], feas_all[:initial_count], arm.tr_config)
        guidance_state = bo_guide.GuidanceState(
            guidance=acq.AcquisitionGuidance(
                corridor_rules=(),
                mode_weights=dict(arm.base_mode_weights),
                constraint_focus=dict(bo_guide.DEFAULT_CONSTRAINT_FOCUS),
                beta=0.0,
                step_age=0,
            )
        )
        last_feat_trigger = None
        step_records = [
            {
                "phase": "initial",
                "seq_step": 0,
                "revealed_index": i,
                "design_id": all_records[i]["design_id"],
                "cost_per_m": float(costs_all[i]),
                "feasible": bool(feas_all[i]),
            }
            for i in revealed_indices
        ]

    remaining_cap = min(int(budget_steps), n_total - int(initial_count))
    completed_seq = len(revealed_indices) - int(initial_count)

    for seq_step in range(completed_seq + 1, remaining_cap + 1):
        step_t0 = time.perf_counter()
        step_dir = output_dir / "steps" / f"step_{seq_step:04d}"
        step_dir.mkdir(parents=True, exist_ok=True)

        rev = np.asarray(revealed_indices, dtype=int)
        pool_indices = [i for i in range(n_total) if i not in set(revealed_indices)]
        if not pool_indices:
            break

        x_phys_tr = x_phys_all[rev]
        x_unit_tr = x_unit_all[rev]
        y_tr = y_all[rev]
        costs_tr = costs_all[rev]
        feas_tr = feas_all[rev]
        ns_tr = {k: v[rev] for k, v in ns_all.items()}
        ns_pool = {k: v[np.asarray(pool_indices, dtype=int)] for k, v in ns_all.items()}
        costs_pool = costs_all[np.asarray(pool_indices, dtype=int)]
        revealed_recs = [all_records[i] for i in revealed_indices]
        best_cost_tr = float(np.min(costs_tr[feas_tr])) if np.any(feas_tr) else None

        active_map, challenger_map, new_near_miss, near_miss_notes, last_feat_trigger = maybe_run_feature_evolution(
            step_dir=step_dir,
            revealed_rows=revealed_recs,
            initial_count=initial_count,
            x_unit=x_unit_tr,
            y=y_tr,
            namespace=ns_tr,
            scaling=scaling,
            active_map=active_map,
            challenger_map=challenger_map,
            last_trigger_count=last_feat_trigger,
            feature_mode=arm.feature_mode,
            replies_dir=feat_replies_dir,
            api=api,
            restarts=arm.restarts,
            seed=seed + seq_step,
        )

        specs, health = fit_calibrated_surrogates(
            x_unit=x_unit_tr,
            y=y_tr,
            namespace=ns_tr,
            scaling=scaling,
            active_map=active_map,
            challenger_map=challenger_map,
            arm=arm,
            seed=seed + seq_step,
            initial_ref_count=initial_count,
        )

        guidance_state, trig_fired, trig_reasons, trig_info = _run_bo_guidance_trigger(
            step_dir=step_dir,
            arm=arm,
            revealed_rows=revealed_recs,
            x_phys=x_phys_tr,
            y=y_tr,
            costs=costs_tr,
            feasible=feas_tr,
            ns_train=ns_tr,
            ref_ns=ref_ns,
            geometry_eval=geom_eval,
            surrogate_health=health,
            new_near_miss=new_near_miss,
            near_miss_notes=near_miss_notes,
            state=guidance_state,
            bo_replies_dir=bo_replies_dir,
            api=api,
            allow_missing_reply_skip=True,
            tr_restarted=(tr_state.last_event == "restart"),
        )

        tr_centers = (
            acq.select_tr_centers(x_unit_tr, y_tr, costs_tr, feas_tr, config=arm.tr_config)
            if arm.enable_scbo_tr else None
        )
        chosen_idx, source, audit = _select_pool_candidate(
            pool_indices=pool_indices,
            x_unit=x_unit_all,
            ns_pool=ns_pool,
            costs_pool=costs_pool,
            surrogates=specs,
            geometry_eval=geom_eval,
            scaling=scaling,
            best_feasible_cost=best_cost_tr,
            arm=arm,
            guidance_state=guidance_state,
            tr_centers=tr_centers,
            tr_half_width=tr_state.half_width,
        )

        chosen_cost = float(costs_all[chosen_idx])
        chosen_feas = bool(feas_all[chosen_idx])

        tr_state, tr_info = (
            acq.update_trust_region(tr_state, cost=chosen_cost, feasible=chosen_feas, config=arm.tr_config)
            if arm.enable_scbo_tr else (tr_state, {"event": "disabled", "half_width": tr_state.half_width})
        )
        if arm.enable_module2_llm:
            guidance_state, outcome_info = bo_guide.record_evaluation_outcome(
                guidance_state, feasible=chosen_feas, selected_source=source, no_harm_config=arm.no_harm_config
            )
        else:
            outcome_info = {"fallback_triggered": False, "effective_beta": 0.0}

        revealed_indices.append(chosen_idx)
        rec_step = {
            "phase": "sequential",
            "seq_step": seq_step,
            "sample_count_before": len(rev),
            "revealed_index": chosen_idx,
            "design_id": all_records[chosen_idx]["design_id"],
            "cost_per_m": round(chosen_cost, 2),
            "feasible": chosen_feas,
            "responses_m": {r: float(y_all[chosen_idx, j]) for j, r in enumerate(gp.RESPONSES)},
            "best_feasible_cost_after": (
                round(float(np.min(costs_all[np.asarray(revealed_indices)][feas_all[np.asarray(revealed_indices)]])), 2)
                if np.any(feas_all[np.asarray(revealed_indices)]) else None
            ),
            "selected_source": source,
            "trigger_fired": trig_fired,
            "trigger_reasons": trig_reasons,
            "trigger_status": trig_info.get("status"),
            "tr_event": tr_info["event"],
            "tr_half_width_after": tr_info["half_width"],
            "fallback_triggered": outcome_info["fallback_triggered"],
            "effective_beta_after": outcome_info["effective_beta"],
            "wall_seconds": round(time.perf_counter() - step_t0, 3),
        }
        step_records.append(rec_step)
        evolution.write_json(step_dir / "acquisition_decision.json", {**rec_step, "audit": audit})

        evolution.write_json(
            ckpt_path,
            {
                "revealed_indices": revealed_indices,
                "active_features": active_map,
                "challenger_features": challenger_map,
                "trust_region": trust_region_to_dict(tr_state),
                "guidance_state": guidance_state_to_dict(guidance_state),
                "last_feature_trigger": last_feat_trigger,
                "step_records": step_records,
            },
        )

    global_feas = costs_all[feas_all]
    global_best = float(np.min(global_feas)) if len(global_feas) > 0 else None
    summary = {
        "arm": arm.name,
        "elapsed_seconds": round(time.perf_counter() - t_start, 2),
        "fallback_count": guidance_state.fallback_count,
        "tr_restarts": tr_state.restart_count,
        **_evaluate_arm_summary(step_records, global_best_cost=global_best),
    }
    evolution.write_json(output_dir / "arm_summary.json", summary)
    return {"summary": summary, "steps": step_records}


def run_ablation(
    *,
    arms: Sequence[ArmConfig],
    all_records: Sequence[Mapping[str, Any]],
    initial_count: int,
    budget_steps: int,
    output_root: Path,
    geom_eval: acq.GeometryEvaluator,
    ref_ns: dict[str, np.ndarray],
    scaling: candidates.ReferenceFeatureScaling,
    bo_replies_dir: Path | None = None,
    feat_replies_dir: Path | None = None,
    api: evolution.ApiSettings | None = None,
    seed: int = 2026,
) -> dict[str, Any]:
    """Run multi-arm causal pool ablation and emit comparative JSON + Markdown reports."""
    output_root.mkdir(parents=True, exist_ok=True)
    arm_results: dict[str, Any] = {}
    for arm in arms:
        res = run_pool_replay_arm(
            arm=arm,
            all_records=all_records,
            initial_count=initial_count,
            budget_steps=budget_steps,
            output_dir=output_root / arm.name,
            geom_eval=geom_eval,
            ref_ns=ref_ns,
            scaling=scaling,
            bo_replies_dir=bo_replies_dir,
            feat_replies_dir=feat_replies_dir,
            api=api,
            seed=seed,
        )
        arm_results[arm.name] = res["summary"]

    report = {"initial_count": initial_count, "budget_steps": budget_steps, "arms": arm_results}
    evolution.write_json(output_root / "ablation_summary.json", report)

    md_lines = [
        "# DA-LCAF Tier-3 Closed-Loop Ablation Summary",
        "",
        "| Arm | Best Cost | Steps to Global Best | First Improve | Seq Feas Rate | Fallbacks | TR Restarts |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for name, s in arm_results.items():
        bc = f"{s['final_best_feasible_cost']:,.2f}" if s["final_best_feasible_cost"] is not None else "None"
        md_lines.append(
            f"| `{name}` | {bc} | {s['steps_to_global_best']} | {s['first_improvement_seq_step']} | "
            f"{s['sequential_feasible_rate']:.1%} | {s['fallback_count']} | {s['tr_restarts']} |"
        )
    evolution.write_bytes(output_root / "ablation_summary.md", ("\n".join(md_lines) + "\n").encode("utf-8"))
    return report


def _validate_fem_submission(raw: Mapping[str, Any], expected_design_id: str) -> dict[str, Any]:
    if str(raw.get("design_id", "")).strip() != expected_design_id:
        raise ValueError(f"FEM result design_id mismatch: expected {expected_design_id}, got {raw.get('design_id')!r}")
    parsed_resp: dict[str, float] = {}
    for resp in gp.RESPONSES:
        if resp not in raw:
            raise ValueError(f"missing FEM response field: {resp}")
        val = float(raw[resp])
        if not math.isfinite(val):
            raise ValueError(f"non-finite FEM response {resp}: {val}")
        parsed_resp[resp] = val
    return parsed_resp


def run_continuous_fem_step(
    *,
    arm: ArmConfig,
    seed_records: Sequence[Mapping[str, Any]],
    output_root: Path,
    geom_eval: acq.GeometryEvaluator,
    ref_ns: dict[str, np.ndarray],
    scaling: candidates.ReferenceFeatureScaling,
    fem_result_json: Path | None = None,
    fem_result: Mapping[str, Any] | None = None,
    fem_failure: str | None = None,
    propose_next: bool = True,
    run_settings: Mapping[str, Any] | None = None,
    constraint_limits: Mapping[str, float] = acq.DEFAULT_CONSTRAINT_LIMITS,
    strict_constraints: frozenset[str] = frozenset(),
    cost_weights: Mapping[str, float] = acq.DEFAULT_COST_WEIGHTS,
    bo_replies_dir: Path | None = None,
    feat_replies_dir: Path | None = None,
    api: evolution.ApiSettings | None = None,
    n_trust_region: int = 512,
    top_k_polish: int = 4,
    polish_maxfev: int = 40,
    seed: int = 2026,
) -> dict[str, Any]:
    """Commit an external FEM result and optionally propose the next design."""
    if sum(value is not None for value in (fem_result_json, fem_result, fem_failure)) > 1:
        raise ValueError("provide only one FEM result or failure")
    if fem_result_json is not None:
        fem_result = gp.read_json(fem_result_json)
    has_submission = fem_result is not None or fem_failure is not None
    automated = run_settings is not None
    output_root.mkdir(parents=True, exist_ok=True)
    ckpt_path = output_root / "bo_state.json"
    pending_path = output_root / "pending_candidate.json"
    template_path = output_root / "fem_result_template.json"

    ensure_immutable_run_config(
        output_root,
        {
            "mode": "geostudio" if automated else "continuous_fem",
            "arm": arm.name,
            "feature_mode": arm.feature_mode,
            "kappa_method": arm.kappa_method,
            "enable_module2_llm": arm.enable_module2_llm,
            "enable_module3": arm.enable_module3,
            "enable_scbo_tr": arm.enable_scbo_tr,
            **(run_settings or {}),
        },
    )

    if ckpt_path.is_file():
        ckpt = gp.read_json(ckpt_path)
        records = list(ckpt["records"])
        active_map = ckpt["active_features"]
        challenger_map = ckpt["challenger_features"]
        tr_state = trust_region_from_dict(ckpt["trust_region"])
        guidance_state = guidance_state_from_dict(ckpt["guidance_state"])
        last_feat_trigger = ckpt.get("last_feature_trigger")
        step_counter = int(ckpt["step_counter"])
        step_history = list(ckpt["step_history"])
        pending = ckpt.get("pending_candidate")
        if "pending_candidate" not in ckpt and pending_path.is_file():
            pending = gp.read_json(pending_path)
            step_counter = max(step_counter, int(pending["step_index"]))
    else:
        records = [dict(r) for r in seed_records]
        _, _, _, init_costs, init_feas = _observations_to_arrays(records)
        active_map, challenger_map = _default_feature_maps(arm.feature_mode)
        tr_state = acq.init_trust_region(init_costs, init_feas, arm.tr_config)
        guidance_state = bo_guide.GuidanceState(
            guidance=acq.AcquisitionGuidance(
                corridor_rules=(),
                mode_weights=dict(arm.base_mode_weights),
                constraint_focus=dict(bo_guide.DEFAULT_CONSTRAINT_FOCUS),
                beta=0.0,
                step_age=0,
            )
        )
        last_feat_trigger = None
        step_counter = 0
        step_history = []
        pending = None

    def save_checkpoint() -> None:
        evolution.write_json(
            ckpt_path,
            {
                "records": records,
                "active_features": active_map,
                "challenger_features": challenger_map,
                "trust_region": trust_region_to_dict(tr_state),
                "guidance_state": guidance_state_to_dict(guidance_state),
                "last_feature_trigger": last_feat_trigger,
                "step_counter": step_counter,
                "step_history": step_history,
                "pending_candidate": pending,
            },
        )

    def publish_pending(candidate: Mapping[str, Any]) -> dict[str, Any]:
        if not pending_path.is_file() or not template_path.is_file():
            evolution.write_json(template_path, {
                "design_id": candidate["design_id"],
                **{r: None for r in gp.RESPONSES},
                "_instructions": "Fill numeric FEM displacement responses (meters) and resume with --fem-result-json.",
            })
            evolution.write_json(pending_path, dict(candidate))
        return {
            "status": "awaiting_fem_evaluation",
            "step_index": int(candidate["step_index"]),
            "design_id": candidate["design_id"],
            "selected_source": candidate["selected_source"],
            "analytic_cost_per_m": round(float(candidate["analytic_cost_per_m"]), 2),
            "pending_candidate_path": str(pending_path),
            "fem_template_path": str(template_path),
        }

    if not ckpt_path.is_file():
        save_checkpoint()
    if pending is None:
        pending_path.unlink(missing_ok=True)
        if has_submission:
            raise ValueError(f"cannot submit a FEM result without a pending candidate at {pending_path}")
    elif not has_submission:
        return publish_pending(pending)
    else:
        step_index = int(pending["step_index"])
        step_dir = output_root / "steps" / f"step_{step_index:04d}"
        if fem_failure is not None:
            step_entry = {
                "step_index": step_index,
                "design_id": pending["design_id"],
                "selected_source": pending["selected_source"],
                "design_unit": pending["design_unit"],
                "status": "failed",
                "error": fem_failure,
            }
            evolution.write_json(step_dir / "fem_failure.json", step_entry)
        else:
            assert fem_result is not None
            fem_resps = _validate_fem_submission(fem_result, pending["design_id"])
            cand_cost = float(pending["analytic_cost_per_m"])
            cand_feas = all(
                fem_resps[r] < constraint_limits[r] if r in strict_constraints
                else fem_resps[r] <= constraint_limits[r]
                for r in gp.RESPONSES
            )
            new_rec: dict[str, Any] = {
                "design_id": pending["design_id"],
                "phase": "continuous_fem",
                "attempt": str(pending["step_index"]),
                **pending["design_physical"],
                **fem_resps,
                "cost_per_m": cand_cost,
                "feasible": cand_feas,
            }
            records.append(new_rec)
            tr_state, tr_info = acq.update_trust_region(
                tr_state, cost=cand_cost, feasible=cand_feas, config=arm.tr_config
            )
            guidance_state, outcome_info = (
                bo_guide.record_evaluation_outcome(
                    guidance_state,
                    feasible=cand_feas,
                    selected_source=pending["selected_source"],
                    no_harm_config=arm.no_harm_config,
                )
                if arm.enable_module2_llm
                else (guidance_state, {"fallback_triggered": False, "effective_beta": 0.0})
            )
            step_entry = {
                "step_index": step_index,
                "status": "succeeded",
                "design_id": pending["design_id"],
                "cost_per_m": round(cand_cost, 2),
                "feasible": cand_feas,
                "selected_source": pending["selected_source"],
                "tr_event": tr_info["event"],
                "tr_half_width_after": tr_info["half_width"],
                "fallback_triggered": outcome_info["fallback_triggered"],
                "effective_beta_after": outcome_info["effective_beta"],
            }
            evolution.write_json(step_dir / "fem_evaluation.json", {**new_rec, **tr_info, **outcome_info})
        step_history.append(step_entry)
        pending = None
        save_checkpoint()
        pending_path.unlink(missing_ok=True)

    if not propose_next:
        return {"status": "ready_for_candidate", "step_index": step_counter}

    ref_unit = acq.physical_to_unit(
        np.column_stack([ref_ns[var] for var in gp.VARIABLES])
    )
    ref_cost = acq.analytic_cost_per_m(ref_ns, weights=cost_weights)

    next_step = step_counter + 1
    step_dir = output_root / "steps" / f"step_{next_step:04d}"
    step_dir.mkdir(parents=True, exist_ok=True)

    x_phys, x_unit, y, costs, feas = _observations_to_arrays(records)
    _, ns_tr, _ = geom_eval.evaluate_batch(x_unit, design_ids=[r["design_id"] for r in records])
    costs = acq.analytic_cost_per_m(ns_tr, weights=cost_weights)
    best_feas_cost = float(np.min(costs[feas])) if np.any(feas) else None

    prompt_renderer = None
    if automated:
        constraints = {
            response: Constraint(constraint_limits[response], "<" if response in strict_constraints else "<=")
            for response in gp.RESPONSES
        }
        prompt_renderer = partial(
            geostudio_feature_prompt.render_prompt, step_dir=step_dir, records=records,
            initial_count=len(seed_records), constraints=constraints, x=x_unit, namespace=ns_tr,
            reference=ref_ns,
        )
    active_map, challenger_map, new_near_miss, near_miss_notes, last_feat_trigger = maybe_run_feature_evolution(
        step_dir=step_dir,
        revealed_rows=records,
        x_unit=x_unit,
        y=y,
        namespace=ns_tr,
        scaling=scaling,
        active_map=active_map,
        challenger_map=challenger_map,
        last_trigger_count=last_feat_trigger,
        feature_mode=arm.feature_mode,
        replies_dir=feat_replies_dir,
        api=api,
        restarts=arm.restarts,
        seed=seed + next_step,
        prompt_renderer=prompt_renderer,
        initial_count=len(seed_records),
    )

    specs, health = fit_calibrated_surrogates(
        x_unit=x_unit,
        y=y,
        namespace=ns_tr,
        scaling=scaling,
        active_map=active_map,
        challenger_map=challenger_map,
        arm=arm,
        seed=seed + next_step,
        initial_ref_count=min(len(records), gp.INITIAL_COUNT),
    )

    guidance_state, trig_fired, trig_reasons, trig_info = _run_bo_guidance_trigger(
        step_dir=step_dir,
        arm=arm,
        revealed_rows=records,
        x_phys=x_phys,
        y=y,
        costs=costs,
        feasible=feas,
        ns_train=ns_tr,
        ref_ns=ref_ns,
        geometry_eval=geom_eval,
        surrogate_health=health,
        new_near_miss=new_near_miss,
        near_miss_notes=near_miss_notes,
        state=guidance_state,
        bo_replies_dir=bo_replies_dir,
        api=api,
        allow_missing_reply_skip=False,
        tr_restarted=(tr_state.last_event == "restart"),
        constraint_limits=constraint_limits,
        strict_constraints=strict_constraints,
        cost_weights=cost_weights,
    )
    if trig_info.get("status") == "awaiting_reply":
        return {
            "status": "awaiting_bo_reply",
            "step_index": next_step,
            "trigger_reasons": trig_reasons,
            "reply_status": trig_info["meta"],
            "prompt_path": str(step_dir / "bo_guidance" / "prompt.md"),
            "reply_expected_path": str(step_dir / "bo_guidance" / "reply.json"),
        }

    tr_centers = (
        acq.select_tr_centers(x_unit, y, costs, feas, config=arm.tr_config, constraint_limits=constraint_limits)
        if arm.enable_scbo_tr else None
    )
    eff_state = _effective_guidance_state(arm, guidance_state)
    excluded_points = frozenset()
    if automated:
        excluded_points = frozenset(point_key(point) for point in x_unit) | frozenset(
            point_key(np.asarray(entry["design_unit"])) for entry in step_history
            if entry.get("status") == "failed"
        )
    u_sel, source, audit = bo_guide.select_with_no_harm_audit(
        surrogates=specs,
        geometry_eval=geom_eval,
        scaling=scaling,
        best_feasible_cost=best_feas_cost,
        state=eff_state,
        no_harm_config=arm.no_harm_config,
        tr_centers=tr_centers,
        tr_half_width=tr_state.half_width,
        n_global=0,
        n_trust_region=n_trust_region,
        top_k_polish=top_k_polish,
        polish_maxfev=polish_maxfev,
        seed=seed + next_step,
        cached_global_unit=ref_unit,
        cached_global_namespace=ref_ns,
        cached_global_cost=ref_cost,
        constraint_limits=constraint_limits,
        cost_weights=cost_weights,
        excluded_points=excluded_points,
    )
    valid_m, cand_ns, errs = geom_eval.evaluate_batch(u_sel.reshape(1, -1))
    if not valid_m[0]:
        raise RuntimeError(f"selected candidate unexpectedly invalid: {errs[0]}")

    phys_vec = acq.unit_to_physical(u_sel.reshape(1, -1))[0]
    design_phys = {
        v: float(phys_vec[j]) if automated else round(float(phys_vec[j]), 6)
        for j, v in enumerate(gp.VARIABLES)
    }
    cand_cost = float(acq.analytic_cost_per_m(cand_ns, weights=cost_weights)[0])
    design_id = f"bo_cand_{next_step:04d}"
    if automated:
        observed_ids = {row["design_id"] for row in records}
        while design_id in observed_ids:
            design_id += "_new"

    next_payload = {
        "step_index": next_step,
        "design_id": design_id,
        "selected_source": source,
        "design_unit": [float(v) if automated else round(float(v), 6) for v in u_sel],
        "design_physical": design_phys,
        "analytic_cost_per_m": cand_cost if automated else round(cand_cost, 4),
        "geometric_primitives": {k: round(float(v[0]), 6) for k, v in cand_ns.items() if k in acq.DEFAULT_COST_WEIGHTS or k in {"A_tot", "A_ds_shell", "B_bot", "W_sec_mean"}},
        "tr_half_width": float(tr_state.half_width),
        "trigger_fired": trig_fired,
        "trigger_reasons": trig_reasons,
        "audit": audit,
    }
    evolution.write_json(step_dir / "next_candidate.json", next_payload)
    evolution.write_json(step_dir / "acquisition_decision.json", {"audit": audit, "trigger": trig_info})
    pending = next_payload
    step_counter = next_step
    save_checkpoint()
    return publish_pending(pending)


def _build_api_settings(args: argparse.Namespace) -> evolution.ApiSettings | None:
    if not args.model:
        return None
    if args.provider == "custom":
        if not args.base_url or not args.api_key_env:
            raise ValueError("custom provider requires --base-url and --api-key-env")
        url, style, key_env = args.base_url, (args.api_style or "chat-completions"), args.api_key_env
    else:
        def_url, def_style, def_key = llm.PROVIDER_DEFAULTS[args.provider]
        url = args.base_url or def_url
        style = args.api_style or def_style
        key_env = args.api_key_env or def_key
    llm.endpoint(url, style)
    return evolution.ApiSettings(
        provider=args.provider,
        url=llm.endpoint(url, style),
        model=args.model,
        style=style,
        key_env=key_env,
        timeout=args.timeout,
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("pool_replay", "ablation", "continuous_fem", "geostudio"), default="ablation")
    parser.add_argument("--geostudio-config", type=Path, help="Engineering configuration JSON for GeoStudio mode")
    parser.add_argument("--simulate", action="store_true", help="Use synthetic FEM responses in GeoStudio mode")
    parser.add_argument("--dataset-csv", type=Path, default=DEFAULT_DATASET_CSV)
    parser.add_argument("--history-csv", type=Path)
    parser.add_argument("--output-root", type=Path)
    parser.add_argument("--initial-count", type=int)
    parser.add_argument("--budget-steps", type=int, help="Adaptive evaluation budget in GeoStudio mode")
    parser.add_argument("--arm", choices=("std8d_cei", "da_lcaf_m1m3", "da_lcaf_full"), default="da_lcaf_full")
    parser.add_argument(
        "--ablation-arms",
        nargs="+",
        choices=("std8d_cei", "da_lcaf_m1m3", "da_lcaf_full"),
        default=("std8d_cei", "da_lcaf_m1m3", "da_lcaf_full"),
    )
    parser.add_argument(
        "--feature-mode",
        choices=("none", "static_t20", "evolving_offline", "evolving_live"),
    )
    parser.add_argument("--kappa-method", choices=("loo_analytic", "cv5"), default="loo_analytic")
    parser.add_argument("--restarts", type=int, default=2)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--bo-replies-dir", type=Path)
    parser.add_argument("--feature-replies-dir", type=Path)
    parser.add_argument("--fem-result-json", type=Path)
    parser.add_argument("--provider", choices=("openai", "openrouter", "custom"), default="openai")
    parser.add_argument("--model")
    parser.add_argument("--base-url")
    parser.add_argument("--api-style", choices=("responses", "chat-completions"))
    parser.add_argument("--api-key-env")
    parser.add_argument("--timeout", type=float, default=300.0)
    args = parser.parse_args(argv)

    auto = args.mode == "geostudio"
    if args.feature_mode is None:
        args.feature_mode = "static_t20"
        if auto and args.model:
            args.feature_mode = "evolving_live"
        elif auto and args.feature_replies_dir:
            args.feature_mode = "evolving_offline"
    if args.history_csv is None and (not auto or args.dataset_csv == DEFAULT_DATASET_CSV):
        args.history_csv = DEFAULT_HISTORY_CSV
    api = _build_api_settings(args)
    if auto:
        if args.geostudio_config is None:
            parser.error("--mode geostudio requires --geostudio-config")
        if args.fem_result_json is not None:
            parser.error("--mode geostudio obtains FEM responses from its evaluator")
        if args.arm != "std8d_cei" and args.feature_mode == "evolving_live" and api is None:
            parser.error("evolving_live requires --model")
        if __package__:
            from .geostudio_bo import run_geostudio_loop
        else:
            from geostudio_bo import run_geostudio_loop
        from geostudio_automation.optimization_config import ExperimentConfig

        config = ExperimentConfig.from_json(args.geostudio_config)
        initial_count = config.initial_samples if args.initial_count is None else args.initial_count
        budget_steps = config.adaptive_budget if args.budget_steps is None else args.budget_steps
        if initial_count < 2 or budget_steps < 0:
            parser.error("GeoStudio mode requires at least two seed observations and a non-negative budget")
        seed_records = load_ordered_observations(
            args.dataset_csv, args.history_csv, limit=initial_count, use_dataset_cost=False
        )
        if len(seed_records) != initial_count:
            parser.error(f"expected {initial_count} seed observations, found {len(seed_records)}")
        arm = preset_arm(
            args.arm,
            feature_mode=args.feature_mode if args.arm != "std8d_cei" else "none",
            kappa_method=args.kappa_method,
            restarts=args.restarts,
        )
        status = run_geostudio_loop(
            config=config,
            advance=partial(
                run_continuous_fem_step, arm=arm, seed=args.seed,
                bo_replies_dir=args.bo_replies_dir, feat_replies_dir=args.feature_replies_dir, api=api,
            ),
            seed_records=seed_records,
            output_root=(args.output_root or DEFAULT_OUTPUT_ROOT / "geostudio").resolve(),
            budget_steps=budget_steps,
            run_settings={
                "seed": args.seed,
                "restarts": arm.restarts,
                "api": asdict(api) if api is not None else None,
                "bo_replies_dir": str(args.bo_replies_dir.resolve()) if args.bo_replies_dir else None,
                "feature_replies_dir": str(args.feature_replies_dir.resolve()) if args.feature_replies_dir else None,
            },
            simulate=args.simulate,
            progress=lambda line: print(line, file=sys.stderr, flush=True),
        )
        print(json.dumps(status, indent=2, ensure_ascii=False))
        return 0
    if args.geostudio_config is not None or args.simulate:
        parser.error("--geostudio-config and --simulate require --mode geostudio")
    args.initial_count = gp.INITIAL_COUNT if args.initial_count is None else args.initial_count
    args.budget_steps = 40 if args.budget_steps is None else args.budget_steps
    args.output_root = args.output_root or DEFAULT_OUTPUT_ROOT
    all_records = load_ordered_observations(args.dataset_csv, args.history_csv)
    geom_eval = acq.GeometryEvaluator()
    ref_ns = acq.load_or_build_feasible_reference(geom_eval)
    scaling = acq.make_cached_scaling(geom_eval)

    if args.mode == "pool_replay":
        arm = preset_arm(
            args.arm,
            feature_mode=args.feature_mode if args.arm != "std8d_cei" else "none",
            kappa_method=args.kappa_method,
            restarts=args.restarts,
        )
        res = run_pool_replay_arm(
            arm=arm,
            all_records=all_records,
            initial_count=args.initial_count,
            budget_steps=args.budget_steps,
            output_dir=args.output_root / arm.name,
            geom_eval=geom_eval,
            ref_ns=ref_ns,
            scaling=scaling,
            bo_replies_dir=args.bo_replies_dir,
            feat_replies_dir=args.feature_replies_dir,
            api=api,
            seed=args.seed,
        )
        print(json.dumps(res["summary"], indent=2, ensure_ascii=False))
        return 0

    if args.mode == "ablation":
        arms = [
            preset_arm(
                name,
                feature_mode="none" if name == "std8d_cei" else args.feature_mode,
                kappa_method=args.kappa_method,
                restarts=args.restarts,
            )
            for name in args.ablation_arms
        ]
        rep = run_ablation(
            arms=arms,
            all_records=all_records,
            initial_count=args.initial_count,
            budget_steps=args.budget_steps,
            output_root=args.output_root,
            geom_eval=geom_eval,
            ref_ns=ref_ns,
            scaling=scaling,
            bo_replies_dir=args.bo_replies_dir,
            feat_replies_dir=args.feature_replies_dir,
            api=api,
            seed=args.seed,
        )
        print(json.dumps(rep, indent=2, ensure_ascii=False))
        return 0

    arm = preset_arm(
        args.arm,
        feature_mode=args.feature_mode if args.arm != "std8d_cei" else "none",
        kappa_method=args.kappa_method,
        restarts=args.restarts,
    )
    status = run_continuous_fem_step(
        arm=arm,
        seed_records=all_records[:args.initial_count],
        output_root=args.output_root,
        geom_eval=geom_eval,
        ref_ns=ref_ns,
        scaling=scaling,
        fem_result_json=args.fem_result_json,
        bo_replies_dir=args.bo_replies_dir,
        feat_replies_dir=args.feature_replies_dir,
        api=api,
        seed=args.seed,
    )
    print(json.dumps(status, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
