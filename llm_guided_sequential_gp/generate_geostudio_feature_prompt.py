"""Render the GeoStudio BO feature proposal prompt for a live or saved prefix."""

from __future__ import annotations

import argparse
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from geostudio_automation.optimization_config import Constraint, ExperimentConfig
from geostudio_automation.optimization_evaluation import GeometryDomain

if __package__:
    from . import sequential_gp_acquisition as acq
    from . import sequential_gp_feature_evolution as evolution
    from . import sequential_gp_model as gp
    from . import sequential_gp_primitives as primitives
else:
    import sequential_gp_acquisition as acq
    import sequential_gp_feature_evolution as evolution
    import sequential_gp_model as gp
    import sequential_gp_primitives as primitives


RESPONSES = dict(zip(gp.RESPONSES, ("C1", "C2", "C3"), strict=True))
_filter_valid_signals = evolution.filter_valid_signals
WINDOW_MM = 5.0
BATCH_SIZE = 10
NLPD_GATE_KEYS = frozenset({"prequential_nlpd_increase", "cluster_nlpd_increase"})
GATE_LABELS = {
    "composite_gain": "综合预测误差",
    "composite_gain_vs_8d": "相对 8D 的综合预测误差",
    "prequential_nlpd_increase": "逐步 NLPD",
    "cluster_nlpd_increase": "空间留簇 NLPD",
    "cluster_gain": "空间留簇误差",
    "prequential_gain": "逐步预测误差",
    "ana_loo_gain": "解析留一误差",
    "delta_map": "ΔMAP",
    "delta_map_vs_8d": "相对 8D 的 ΔMAP",
    "physical_signal_share": "物理核占比",
}


@dataclass(frozen=True)
class Forecast:
    mean_mm: float
    std_mm: float
    probability: float
    observed_m: float

    @property
    def observed_mm(self) -> float:
        return 1000 * self.observed_m

    @property
    def error_mm(self) -> float:
        return self.observed_mm - self.mean_mm


@dataclass(frozen=True)
class OnlinePoint:
    step: int
    index: int
    forecasts: dict[str, Forecast]
    extraction: dict | None

    @property
    def label(self) -> str:
        return f"B{self.step:02d}"


def read_online_points(
    root: Path, records: Sequence[Mapping], cutoff_step: int, initial_count: int,
) -> list[OnlinePoint]:
    points = []
    for index, record in enumerate(records[initial_count:], start=initial_count):
        step = int(record["attempt"])
        if step >= cutoff_step:
            raise ValueError(f"Observation at step {step} falls outside the feature request prefix")
        path = root / "steps" / f"step_{step:04d}"
        candidate = gp.read_json(path / "next_candidate.json")
        design_id = record["design_id"]
        if candidate["design_id"] != design_id:
            raise ValueError(f"Candidate and observation differ at step {step}")
        source = candidate["selected_source"]
        audit = gp.read_json(path / "acquisition_decision.json")["audit"]
        meta = audit["guided_meta" if source == "guided" else "baseline_meta"]
        forecasts = {
            key: Forecast(
                mean_mm=1000 * meta["predicted_means"][key],
                std_mm=1000 * meta["calibrated_stds"][key],
                probability=meta["pof_by_constraint"][key],
                observed_m=record[key],
            )
            for key in RESPONSES
        }
        metrics_path = root / "runs" / design_id / "extracted" / "per_run" / design_id / "response_metrics.json"
        extraction = gp.read_json(metrics_path) if metrics_path.is_file() else None
        if extraction is not None and extraction["design_id"] != design_id:
            raise ValueError(f"Extraction does not match observation {design_id}")
        points.append(OnlinePoint(step, index, forecasts, extraction))
    return sorted(points, key=lambda point: point.step)


def window_stats(points: list[OnlinePoint], key: str, limit: Constraint) -> tuple[int, int, int, int]:
    values = [point.forecasts[key] for point in points]
    near = [f for f in values if abs(f.mean_mm - 1000 * limit.limit) <= WINDOW_MM]
    exceed = [f for f in near if not limit.satisfied(f.observed_m)]
    return (
        sum(not limit.satisfied(f.observed_m) for f in values),
        len(near),
        len(exceed),
        sum(f.probability > 0.5 for f in exceed),
    )


def contrast_pair(
    points: list[OnlinePoint], key: str, limit: Constraint, x: np.ndarray,
) -> list[tuple[OnlinePoint, float]]:
    """Select a recent boundary misjudgment/high-error point and its closest opposite-feasibility peer."""
    if not points:
        return []

    recent = points[-BATCH_SIZE:]

    def _select_anchor(pool: list[OnlinePoint]) -> OnlinePoint | None:
        near = [p for p in pool if abs(p.forecasts[key].mean_mm - 1000 * limit.limit) <= WINDOW_MM]
        misses = [
            p for p in near
            if not limit.satisfied(p.forecasts[key].observed_m) and p.forecasts[key].probability > 0.5
        ]
        if misses:
            return max(misses, key=lambda p: p.forecasts[key].probability)
        if near:
            return max(near, key=lambda p: abs(p.forecasts[key].error_mm))
        return None

    # Always prioritize the latest 10-step window so later rounds never repeat stale anchors.
    anchor = _select_anchor(recent)
    if anchor is None:
        anchor = _select_anchor(points) or max(recent, key=lambda p: abs(p.forecasts[key].error_mm))

    anchor_in_recent = anchor in recent
    primary_peers = [p for p in (recent if anchor_in_recent else points) if p != anchor]
    if not primary_peers:
        primary_peers = [p for p in points if p != anchor]

    feasible_anchor = limit.satisfied(anchor.forecasts[key].observed_m)
    opposite = [p for p in primary_peers if limit.satisfied(p.forecasts[key].observed_m) != feasible_anchor]
    if not opposite and anchor_in_recent:
        all_peers = [p for p in points if p != anchor]
        opposite = [p for p in all_peers if limit.satisfied(p.forecasts[key].observed_m) != feasible_anchor]

    def distance(p: OnlinePoint) -> float:
        return float(np.linalg.norm(x[p.index] - x[anchor.index]))

    pair = [(anchor, 0.0)]
    candidates_pool = opposite or primary_peers
    if candidates_pool:
        other = min(candidates_pool, key=distance)
        pair.append((other, distance(other)))
    return pair


def _incumbent_summary(
    records: Sequence[Mapping], constraints: Mapping[str, Constraint],
) -> tuple[float | None, dict[str, float]]:
    """Return incumbent feasible cost and per-response safety margins in mm."""
    feasible = [r for r in records if r.get("feasible")]
    if not feasible:
        return None, {}

    def _cost_key(rec: Mapping) -> float:
        for field in ("cost_per_m", "cost"):
            if field in rec and rec[field] is not None:
                return float(rec[field])
        return float("inf")

    best = min(feasible, key=_cost_key)
    best_cost = _cost_key(best)
    margins = {
        key: round(1000.0 * (constraints[key].limit - float(best[key])), 2)
        for key in RESPONSES
        if key in best
    }
    return (best_cost if np.isfinite(best_cost) else None), margins


def _material(point: OnlinePoint | None, key: str) -> str:
    if point is None or not point.extraction:
        return "未记录"
    location = (point.extraction.get("locations") or {}).get(key.removesuffix("_m")) or {}
    return "+".join(m["material_name"] for m in location.get("incident_materials", [])) or "未记录"


def _online_diagnostics(key, info, points, limit, margin, x, namespace):
    recent = points[-BATCH_SIZE:]
    constraint = f"（{limit.direction} {1000 * limit.limit:g} mm"
    if margin is not None:
        constraint += f"，当前最优可行断面余量 {margin:+.1f} mm"
    summary = []
    if recent:
        exceed, near, _, misses = window_stats(recent, key, limit)
        summary.append(f"近 {len(recent)} 步超限 {exceed} 次。预测距上限 ≤{WINDOW_MM:g} mm 的 {near} 个点中，"
                       f"预测可行概率过半且实际超限 {misses} 次。")
        locations = Counter(_material(p, key) for p in recent)
        if set(locations) != {"未记录"}:
            summary.append("本响应极值材料分布为 " + "、".join(f"{s} {count}例" for s, count in locations.most_common()) + "。")
    top_cases = info.get("top_residual_cases") or ()
    case = top_cases[0] if top_cases else None
    anchor = next((p for p in points if p.index == case["prefix_index"]), None) if case is not None else None
    fields = list(case["geometry"]) if case is not None else list((info.get("diagnostics") or {}).get("selected") or ())
    examples = []
    for point, dist in contrast_pair(points, key, limit, x):
        forecast = point.forecasts[key]
        examples.append({
            "label": point.label if point.step >= recent[0].step else "早期 " + point.label,
            "observed_mm": forecast.observed_mm,
            "mean_mm": forecast.mean_mm,
            "std_mm": round(float(forecast.std_mm), 2),
            "probability": round(float(forecast.probability), 4),
            "distance_8d": round(float(dist), 3),
            "error_mm": forecast.error_mm,
            "geometry": evolution.case_geometry(namespace, point.index, fields),
            "material": _material(point, key),
        })
    return {
        "constraint": constraint + "）", "summary": "".join(summary),
        "cluster_material": _material(anchor, key), "examples": examples,
    }


def history_section(requests: list[tuple[Path, dict]]) -> list[str]:
    """Use prior decisions only. Collapse add/replace retries and bound the history per response."""
    lines = ["## 4. 前轮高价值试验反馈", ""]
    best_by_key: dict[tuple[str, str], tuple[int, int, float, str]] = {}
    for path, context in requests[-2:]:
        sample_count = int(context["sample_count"])
        validation_path = path / "validation.json"
        validation = gp.read_json(validation_path) if validation_path.is_file() else {}
        policy_path = path / "policy_decisions.json"
        policy = gp.read_json(policy_path) if policy_path.is_file() else {}

        for key, label in RESPONSES.items():
            proposals = validation.get("audit", {}).get(key, [])
            for proposal in proposals:
                if proposal["status"] == "rejected" and proposal.get("expression"):
                    expr = proposal["expression"]
                    row = f"| {sample_count} | {label} | `{expr}` | 校验 | 拒绝，{proposal['reason']} |"
                    prev = best_by_key.get((label, expr))
                    if prev is None or (sample_count, 0, 0.0) > prev[:3]:
                        best_by_key[label, expr] = (sample_count, 0, 0.0, row)

            verdict = policy.get(key, {})
            expressions = {f["name"]: f["expression"] for f in verdict.get("shadow_features", [])}
            proposal_expressions = {p.get("name"): p.get("expression") for p in proposals if p.get("name")}
            best = verdict.get("best_trial") or {}

            for duplicate in verdict.get("redundant_proposals", []):
                expr = proposal_expressions.get(duplicate["name"])
                other = proposal_expressions.get(duplicate["retained_instead"])
                if expr and other:
                    rho = duplicate["candidate_pair_rho"]
                    row = f"| {sample_count} | {label} | `{expr}` | 去重 | 与 `{other}` 秩相关 {rho:+.3f}，未评分 |"
                    prev = best_by_key.get((label, expr))
                    if prev is None or (sample_count, 0, 0.0) > prev[:3]:
                        best_by_key[label, expr] = (sample_count, 0, 0.0, row)

            for trial in verdict.get("trials", []):
                action = trial["action"]
                if action not in {"add", "replace"}:
                    # Skip internal prune_to_standard_8d trials to avoid noise and false discouragement.
                    continue

                name = trial["added"]
                expression = proposal_expressions.get(name) or next(
                    (f["expression"] for f in trial.get("feature_set", []) if f["name"] == name), name
                )
                operation = "新增" if action == "add" else f"替换 `{expressions.get(trial['removed'], trial['removed'])}`"
                gate = trial.get("gate")

                if gate is None:
                    rank = 0
                    score_val = -1e9
                    result = trial.get("reason") or trial["status"]
                else:
                    adopted = verdict.get("decision") == "adopted" and all(
                        best.get(field) == trial.get(field) for field in ("action", "added", "removed")
                    )
                    gain = gate.get("composite_gain")
                    delta_map = float(gate.get("delta_map") or 0.0)
                    failed_keys = [k for k, metric in gate["checks"].items() if not metric["passed"]]
                    score_val = float(gain) if gain is not None else -1e9
                    gain_text = f"{gain:+.1%}" if gain is not None else "缺失"

                    if adopted:
                        rank = 4
                        status = "✓ 已采用"
                    elif gate["gate_passed"]:
                        rank = 3
                        status = "通过门控"
                    elif (
                        gain is not None
                        and gain >= 0.05
                        and delta_map >= 0.5
                        and failed_keys
                        and set(failed_keys).issubset(NLPD_GATE_KEYS)
                    ):
                        rank = 2
                        failed_cn = "、".join(GATE_LABELS.get(k, k) for k in failed_keys)
                        status = f"★高潜力近门控（仅卡 {failed_cn}，需检查校准）"
                    else:
                        rank = 1
                        failed_cn = "、".join(GATE_LABELS.get(k, k) for k in failed_keys[:2])
                        status = f"未通过（{failed_cn}）"
                    gains = [f"{title} {gate[k]:+.1%}" for k, title in (("cluster_gain", "留簇"), ("prequential_gain", "前向"))
                             if gate.get(k) is not None]
                    detail = "，".join(gains) or f"综合改善 {gain_text}"
                    result = f"{status}，{detail}，ΔMAP {delta_map:+.2f}"

                row_str = f"| {sample_count} | {label} | `{expression}` | {operation} | {result} |"
                prev = best_by_key.get((label, expression))
                if prev is None or (sample_count, rank, score_val) > prev[:3]:
                    best_by_key[label, expression] = (sample_count, rank, score_val, row_str)

    rows = []
    for label in RESPONSES.values():
        trials = [t for (resp, _), t in best_by_key.items() if resp == label]
        rows.extend(t[3] for t in sorted(trials, reverse=True)[:3])
    if not rows:
        return lines + ["暂无前轮试验记录。"]
    return lines + [
        "| 样本数 | 响应 | 公式 | 操作 | 结果 |",
        "|---:|---|---|---|---|",
        *rows,
    ]


def generate_prompt(root: Path, sample_count: int) -> str:
    config = gp.read_json(root / "run_config.json")
    if config["mode"] != "geostudio":
        raise ValueError("This generator expects a GeoStudio BO run")

    requests = [
        (p.parent, gp.read_json(p)) for p in sorted(root.glob("steps/step_*/feature_evolution/context.json"))
    ]
    matching = [(path, ctx) for path, ctx in requests if ctx["sample_count"] == sample_count]
    if len(matching) != 1:
        available = ", ".join(str(ctx["sample_count"]) for _, ctx in requests) or "none"
        raise ValueError(f"Expected one feature request at t={sample_count}. Available sample counts: {available}")
    request, context = matching[0]
    records = gp.read_json(root / "bo_state.json")["records"][:sample_count]
    if len(records) != sample_count:
        raise ValueError(f"Expected {sample_count} observations in bo_state.json")

    engineering = config["engineering"]
    template = Path(engineering["template"])
    constraints = {key: Constraint(**engineering["constraints"][key]) for key in RESPONSES}
    if any(c.direction not in {"<", "<="} for c in constraints.values()):
        raise ValueError("This generator expects upper-bound displacement constraints")
    engineering_config = ExperimentConfig(
        template=template,
        constraints=constraints,
        material_unit_costs={int(k): v for k, v in engineering["material_unit_costs"].items()},
    )
    if GeometryDomain(engineering_config).fingerprint != config["template_fingerprint"]:
        raise ValueError("GeoStudio template content differs from the saved run")

    designs = np.array([[r[key] for key in gp.VARIABLES] for r in records], dtype=float)
    x = acq.physical_to_unit(designs)
    geometry = acq.GeometryEvaluator(primitives.DamGeometryConfig(template_path=template))
    valid, namespace, errors = geometry.evaluate_batch(x, design_ids=[r["design_id"] for r in records])
    if not valid.all():
        raise ValueError(f"Could not rebuild historical geometry: {errors[int(np.flatnonzero(~valid)[0])]}")

    initial_count = next(
        (i for i, record in enumerate(records) if record["phase"] == "continuous_fem"), len(records)
    )
    reference = acq.load_or_build_feasible_reference(geometry)
    if "initial_count" not in context:
        # Older saved requests lack the correlation diagnostics. Use only the pre-proposal baseline.
        archived = gp.read_json(request / "policy_decisions.json")
        active = {key: archived[key]["shadow_features"] for key in RESPONSES}
        y = np.asarray([[row[key] for key in RESPONSES] for row in records], dtype=float)
        context = evolution.make_context(
            [{**r, "sample_index": i} for i, r in enumerate(records, 1)], x, y, namespace, active,
            {key: archived[key]["shadow_validation"] for key in RESPONSES},
            initial_count=initial_count, reference=reference,
        )
    return render_prompt(
        context, step_dir=request.parent, records=records, initial_count=initial_count,
        constraints=constraints, x=x, namespace=namespace,
        reference=reference,
    )


def render_prompt(
    context: dict,
    *,
    step_dir: Path,
    records: Sequence[Mapping],
    initial_count: int,
    constraints: Mapping[str, Constraint],
    x: np.ndarray,
    namespace: Mapping[str, np.ndarray],
    reference: Mapping[str, np.ndarray],
) -> str:
    """Add GeoStudio observations to the shared, prefix-only feature request."""
    root = step_dir.parent.parent
    sample_count = context["sample_count"]
    if sample_count != len(records) or context["initial_count"] != initial_count:
        raise ValueError("GeoStudio feature diagnostics must match the revealed prefix")
    cutoff_step = int(step_dir.name.removeprefix("step_"))
    points = read_online_points(root, records, cutoff_step, initial_count)
    _, margins = _incumbent_summary(records, constraints)
    for key in context["target_responses"]:
        info = context["responses"][key]
        info["online"] = _online_diagnostics(key, info, points, constraints[key], margins.get(key), x, namespace)

    past = []
    for path in sorted(root.glob("steps/step_*/feature_evolution/context.json")):
        if int(path.parent.parent.name.removeprefix("step_")) < cutoff_step:
            saved = gp.read_json(path)
            if saved["sample_count"] < sample_count:
                past.append((path.parent, saved))
    if not context.get("primitive_ranges") and reference is not None:
        context["primitive_ranges"] = evolution.primitive_ranges(reference)
    context["history_lines"] = history_section(past)
    return evolution.render_prompt_text(context)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True, type=Path, help="Saved GeoStudio run directory")
    parser.add_argument("--sample-count", required=True, type=int, help="Cumulative observations at a saved request")
    parser.add_argument("--output", type=Path, help="Write UTF-8 Markdown to a new file. Default writes to stdout.")
    args = parser.parse_args()
    try:
        prompt = generate_prompt(args.run_dir, args.sample_count)
        if args.output is None:
            print(prompt, end="")
        else:
            with args.output.open("x", encoding="utf-8", newline="\n") as stream:
                stream.write(prompt)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
