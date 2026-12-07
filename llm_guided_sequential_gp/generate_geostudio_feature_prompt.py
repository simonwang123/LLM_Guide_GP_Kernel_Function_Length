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
    from . import sequential_gp_feature_candidates as candidates
    from . import sequential_gp_model as gp
    from . import sequential_gp_primitives as primitives
else:
    import sequential_gp_acquisition as acq
    import sequential_gp_feature_candidates as candidates
    import sequential_gp_model as gp
    import sequential_gp_primitives as primitives


RESPONSES = dict(zip(gp.RESPONSES, ("C1", "C2", "C3"), strict=True))
RESPONSE_LABELS = ("坝顶最大沉降", "坝体最大沉降", "坝体最大水平位移")
DESIGN_LABELS = (
    "上游坡比", "下游坡比", "坝顶宽度", "增模区高度",
    "次堆石区顶宽", "次堆石区高度", "次堆石区底宽", "次堆石区右腰下游法向净距",
)
WINDOW_MM = 5.0
BATCH_SIZE = 10
NLPD_GATE_KEYS = frozenset({"prequential_nlpd_increase", "cluster_nlpd_increase"})
SAFE_DENOMINATORS = (
    "A_tot", "A_main", "B_bot", "B_mod_bot", "H_dam", "Y_c_sec", "upstream_slope", "downstream_slope",
)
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


def _response_priority_and_advice(
    info: Mapping,
    margin_mm: float | None,
    recent_exceed: int,
    valid_signals: Sequence[Mapping],
) -> tuple[str, str]:
    """Classify response bottleneck priority and give non-conservative proposal count advice."""
    has_active = bool(info.get("current_formulas"))
    nrmse = float(info.get("cluster_nrmse") or 0.0)
    share = float(info.get("physical_signal_share_mean") or 0.0)
    tight_margin = margin_mm is not None and margin_mm <= 3.0
    ample_margin = margin_mm is not None and margin_mm >= 8.0
    strong_uncollinear = any(
        abs(float(sig.get("rho_residual", 0.0))) >= 0.30
        and "共线" not in str(sig.get("collinearity_note", ""))
        for sig in valid_signals
    )

    if not has_active and (tight_margin or recent_exceed >= 3 or nrmse >= 0.25):
        return (
            "核心瓶颈·零特征",
            "当前无在役物理特征且为关键瓶颈/高误差响应，建议**用满 2 个名额**；遵循奥卡姆原则，**至少第 1 条必须是简洁的一阶无量纲基本比值**（直接对齐下方残差 Top 线索，如 `A_i / A_tot`、`u / (u + v)`、`W_sec_mean / B_bot`、`X_c_sec / B_bot`），切忌跳过一阶比值直接构造复杂乘积。",
        )
    if tight_margin or recent_exceed >= 3:
        return (
            "核心瓶颈",
            "当前紧贴约束红线或近期频发超限，建议提出 **1–2 条**与在役特征低共线的补充/替换候选；优先选用单调平滑的一阶无量纲比值，仅当一阶线索已在役或前轮验证无效时再尝试至多两项相乘的简单交互。",
        )
    if has_active and share >= 0.40 and ample_margin and not strong_uncollinear:
        return (
            "健康·余量充裕",
            "当前已有高占比物理特征且安全余量充裕，若无明显新机制可返回 `[]`，或仅提 1 条低共线一阶比值候选。",
        )
    return (
        "常规关注",
        "建议结合下方残差相关性与尾部偏移，优先提出 **1–2 条**物理清晰、低共线的**一阶无量纲比值**（如无合适一阶线索，再考虑至多两项乘积的平滑交互）。",
    )


def _filter_valid_signals(
    raw_signals: Sequence[Mapping],
    namespace: Mapping[str, np.ndarray],
    basis: np.ndarray,
    reference: Mapping[str, np.ndarray],
) -> list[dict]:
    valid_list: list[dict] = []
    for signal in raw_signals:
        expr = signal["expression"]
        proposed = {"name": "diagnostic_probe", "expression": expr, "physical_rationale": "残差诊断"}
        try:
            candidates.validate_candidate(proposed, namespace, basis, ref_namespace=reference)
        except ValueError:
            continue
        valid_list.append(dict(signal))
    return valid_list


def _interface_brief(points: list[OnlinePoint], key: str) -> str | None:
    """Return a 1-line extremum material summary only when locations switch across interfaces."""
    available = [p.extraction for p in points if p.extraction is not None]
    if not available:
        return None
    locations = [e["locations"].get(key.removesuffix("_m")) for e in available]
    names = Counter(
        "、".join(m["material_name"] for m in loc["incident_materials"])
        for loc in locations if loc is not None
    )
    if not names:
        return None
    # Skip C1 crest-cap boilerplate when all extrema are trivially at the crest.
    if key == "crest_max_settlement_m" and all("坝顶" in k for k in names):
        return None
    if len(names) <= 1:
        return None
    brief = "，".join(f"{name}（{count}）" for name, count in names.most_common(4))
    return f"极值节点界面切换分布（近 {len(available)} 个新增断面）：{brief}。"


def _format_shift_line(shifts: Sequence[Mapping]) -> str:
    if not shifts:
        return "无显著高低估尾部原语偏移（|z| < 0.5）。"
    parts = []
    for item in shifts[:5]:
        z = float(item["standardized_shift"])
        direction = "低估组更大" if z > 0 else "低估组更小"
        parts.append(f"`{item['primitive']}` ({z:+.2f}σ，{direction})")
    return "，".join(parts)


def _format_response_diagnostics(
    key: str,
    label: str,
    title: str,
    info: Mapping,
    margin_mm: float | None,
    recent_exceed: int,
    pair: list[tuple[OnlinePoint, float]],
    points: list[OnlinePoint],
    namespace: Mapping[str, np.ndarray],
    reference: Mapping[str, np.ndarray],
    basis: np.ndarray,
) -> list[str]:
    valid_signals = _filter_valid_signals(
        info.get("top_residual_signals", ()), namespace, basis, reference
    )
    status_tag, advice = _response_priority_and_advice(info, margin_mm, recent_exceed, valid_signals)

    lines = [f"### {label} `{key}`（{title}）— [{status_tag}]", ""]
    lines.append(f"- **提案建议**：{advice}")

    groups = info.get("residual_group_counts") or {}
    under_n = groups.get("underestimated", 0)
    over_n = groups.get("overestimated", 0)
    sse_pct = info.get("top3_sse_share_pct")
    sparse_n = info.get("top3_sparse_count")
    ard = info.get("residual_ard_summary") or {}
    focused = "、".join(f"`{v}`" for v in ard.get("focused", ())) or "无"
    relaxed = "、".join(f"`{v}`" for v in ard.get("relaxed", ())) or "无"
    sse_text = f"Top-3 误差占比 {sse_pct}%（含 {sparse_n}/3 稀疏点）" if sse_pct is not None else "误差集中度无记录"
    lines.append(
        f"- **残差分布与 ARD**：低估 {under_n} / 高估 {over_n} 例 | {sse_text} | "
        f"8D 较短：{focused}；较长：{relaxed}"
    )

    if valid_signals:
        lines.extend([
            "",
            "| 物理含义 | 空间留簇残差相关式 | ρ_res | 方向提示 | 与在役特征共线检查 |",
            "|---|---|---:|---|---|",
        ])
        for sig in valid_signals[:5]:
            lines.append(
                f"| {sig.get('label', '-')} | `{sig['expression']}` | {float(sig['rho_residual']):+.2f} | "
                f"{sig.get('direction', '-')} | {sig.get('collinearity_note', '无在役冲突')} |"
            )
    else:
        lines.append("- **空间留簇残差线索**：暂无通过公式校验的显著相关式（|ρ| ≥ 0.20）。")

    shifts = info.get("top_group_primitive_shifts") or ()
    lines.append(f"- **高低估尾部原语偏移**：{_format_shift_line(shifts)}")

    top_cases = info.get("top_residual_cases") or ()
    if top_cases:
        lines.extend([
            "",
            "**空间留簇外推 Top-2 高残差断面画像**：",
            "| 样本 | 实测/预测(偏差) mm | 稀疏点 | 软区% | 主堆石% | 帽盖% | 排水% | 软区高程 | 偏心率 |",
            "|---:|---|:---:|---:|---:|---:|---:|---:|---:|",
        ])
        for case in top_cases[:2]:
            ratios = case.get("ratios") or {}
            soft_p = float(ratios.get("soft_pct", 0.0))
            mod_p = float(ratios.get("mod_pct", 0.0))
            drain_p = float(ratios.get("drain_pct", 0.0))
            main_p = max(0.0, 100.0 - soft_p - mod_p - drain_p)
            sparse_s = "是" if case.get("is_sparse_in_prefix") else "否"
            lines.append(
                f"| #{case['sample_index']} | {case['observed_mm']:.1f}/{case['cluster_pred_mm']:.1f} "
                f"({case['residual_mm']:+.1f}) | {sparse_s} | {soft_p:.0f}% | {main_p:.0f}% | "
                f"{mod_p:.0f}% | {drain_p:.0f}% | {float(ratios.get('rel_elev', 0.0)):.2f}H | "
                f"{float(ratios.get('ecc_ratio', 0.0)):+.2f}B |"
            )

    if pair:
        lines.extend([
            "",
            "**近期近上限误判对照（优先取最近 10 步，正残差 = 低估）**：",
            "| 响应 | 评估 | 距离 | 均值±标准差 mm | P | FEM(残差) mm | x2 | x4 m | A_sec/A_tot | A_main/A_tot | W_sec/B_bot | X_c/B_bot | Y_c/H_dam | A_mod/A_tot |",
            "|---|---|---:|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ])
        for point, dist in pair:
            i = point.index
            f = point.forecasts[key]
            a_tot = namespace["A_tot"][i]
            b_bot = namespace["B_bot"][i]
            h_dam = namespace["H_dam"][i]
            lines.append(
                f"| {label} | {point.label} | {dist:.3f} | {f.mean_mm:.1f}±{f.std_mm:.1f} | "
                f"{f.probability:.0%} | {f.observed_mm:.1f}({f.error_mm:+.1f}) | "
                f"{namespace['x2'][i]:.2f} | {namespace['x4'][i]:.1f} | "
                f"{namespace['A_sec'][i] / a_tot:.3f} | {namespace['A_main'][i] / a_tot:.3f} | "
                f"{namespace['W_sec_mean'][i] / b_bot:.3f} | {namespace['X_c_sec'][i] / b_bot:+.3f} | "
                f"{namespace['Y_c_sec'][i] / h_dam:.3f} | {namespace['A_mod'][i] / a_tot:.3f} |"
            )

    iface = _interface_brief(points, key)
    if iface:
        lines.append(f"- **极值位置线索**：{iface}")

    lines.append("")
    return lines


def history_section(requests: list[tuple[Path, dict]]) -> list[str]:
    """Summarize deduplicated prior feature trials, highlighting near-miss high-potential formulas."""
    lines = [
        "## 4. 前轮高价值试验反馈",
        "",
        "本地程序自动比较新增与替换，通过空间留簇、逐步回算、MAP 证据与 NLPD 校准门控决定是否采用。",
        "下表已过滤内部清零试验并按表达式去重；标 `★高潜力近门控` 的方向说明物理机制有效、仅尾部校准（NLPD）受阻，建议保留机理并改写为更平滑有界形式（如 `u / (u + v)` 或 `log1p(...)`）。",
        "",
    ]

    # Deduplicate (sample_count, label, expression) keeping the most informative / best trial.
    best_by_key: dict[tuple[int, str, str], tuple[int, float, str]] = {}
    rejected_rows: list[str] = []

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
                    rejected_rows.append(
                        f"| {sample_count} | {label} | `{proposal['expression']}` | 语法/域校验 | 拒绝：{proposal['reason']} |"
                    )

            verdict = policy.get(key, {})
            expressions = {f["name"]: f["expression"] for f in verdict.get("shadow_features", [])}
            proposal_expressions = {p.get("name"): p.get("expression") for p in proposals if p.get("name")}
            best = verdict.get("best_trial") or {}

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
                        status = f"★高潜力近门控（仅卡 {failed_cn}，宜平滑改写）"
                    else:
                        rank = 1
                        failed_cn = "、".join(GATE_LABELS.get(k, k) for k in failed_keys[:3])
                        status = f"未通过（{failed_cn}）"
                    result = f"{status}，综合改善 {gain_text}，ΔMAP {delta_map:+.2f}"

                row_str = f"| {sample_count} | {label} | `{expression}` | {operation} | {result} |"
                dedup_key = (sample_count, label, expression)
                prev = best_by_key.get(dedup_key)
                if prev is None or (rank, score_val) > (prev[0], prev[1]):
                    best_by_key[dedup_key] = (rank, score_val, row_str)

    rows = [entry[2] for entry in best_by_key.values()] + rejected_rows
    if not rows:
        return lines + ["暂无前轮试验记录。", ""]
    return lines + [
        "| 样本数 | 响应 | 公式 | 操作 | 反馈与改进方向 |",
        "|---:|---|---|---|---|",
        *rows,
        "",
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
    return render_prompt(
        context, step_dir=request.parent, records=records, initial_count=initial_count,
        constraints=constraints, x=x, namespace=namespace,
        reference=acq.load_or_build_feasible_reference(geometry),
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
    """Render a high-SNR diagnostic feature proposal prompt from prefix observations."""
    root = step_dir.parent.parent
    sample_count = context["sample_count"]
    cutoff_step = int(step_dir.name.removeprefix("step_"))
    points = read_online_points(root, records, cutoff_step, initial_count)
    recent_points = points[-BATCH_SIZE:]
    past_requests = []
    for path in sorted(root.glob("steps/step_*/feature_evolution/context.json")):
        if int(path.parent.parent.name.removeprefix("step_")) < cutoff_step:
            saved_context = gp.read_json(path)
            if saved_context["sample_count"] < sample_count:
                past_requests.append((path.parent, saved_context))

    best_cost, margins_mm = _incumbent_summary(records, constraints)
    feas_total = sum(bool(r.get("feasible")) for r in records)
    cost_text = f"，当前最优可行造价 `{best_cost:,.1f}`" if best_cost is not None else "，尚无可行最优解"

    lines = [
        f"# {root.name} 累计 {sample_count} 个观测的物理特征进化提案",
        "",
        "## 1. 任务与大坝分区刚度机理",
        "",
        "你是水工岩土数值建模专家，为土石坝约束加性 GP（物理核 + 原始 8D Matérn-5/2 ARD 残差核）提出平滑、无量纲的物理衍生特征，优先攻克**当前紧约束瓶颈与近上限预测偏差**。本地程序自动完成拟合与验证。",
        f"本轮为 `{step_dir.name}` 选点前进化：已揭晓 {initial_count} 个初始样本和 {len(points)} 个新增样本（累计可行 {feas_total}/{sample_count}{cost_text}，最新 `{records[-1]['design_id']}`）。",
        "",
        "**大坝分区刚度层级与几何耦合**（总高 `H_dam = 74 m`）：",
        "- `A_mod`（坝顶增模帽盖，Material 12）刚度最高，直接约束坝顶沉降；`A_drain`（底排水，Material 6）与 `A_main`（主堆石，Material 4）构成高刚度承重与抗水平推力骨架；`A_sec`（次堆石，Material 5）为内部低模量软弱压缩区。",
        "- 增大 `x8`（`d_ds_perp`）会把次堆石区整体向上游推移，导致 `X_c_sec` 和 `d_us_min` 同步减小；软区增大可降造价但放大沉降与水平位移。",
        "",
        "## 2. 在役模型健康度与近上限误判总览",
        "",
        f"边界诊断窗口：预测均值距约束上限 ≤ {WINDOW_MM:g} mm。`P` 为该单项预测可行概率，窗口内实测超限且 `P > 50%` 视为高危误判。",
        "",
        "| 响应 | 约束与当前最优余量 | 在役公式 | 留簇 / 逐步 NRMSE | 物理核占比 | 近10步(总)超限 | 窗口高危误判(P>50%) |",
        "|---|---|---|---|---:|---:|---:|",
    ]

    pairs: dict[str, list[tuple[OnlinePoint, float]]] = {}
    recent_exceed_map: dict[str, int] = {}
    for (key, label), title in zip(RESPONSES.items(), RESPONSE_LABELS, strict=True):
        limit = constraints[key]
        info = context["responses"][key]
        formulas = "、".join(f"`{item['expression']}`" for item in info["current_formulas"]) or "无（纯 8D）"
        preq = info.get("prequential_nrmse")
        nrmse_text = f"{info['cluster_nrmse']:.3f} / {preq:.3f}" if preq is not None else f"{info['cluster_nrmse']:.3f} / -"
        share = info.get("physical_signal_share_mean")
        share_text = f"{share:.0%}" if share is not None else "-"

        tot_exceed, _, _, tot_misses = window_stats(points, key, limit) if points else (0, 0, 0, 0)
        rec_exceed, _, _, rec_misses = window_stats(recent_points, key, limit) if recent_points else (0, 0, 0, 0)
        recent_exceed_map[key] = rec_exceed
        pairs[key] = contrast_pair(points, key, limit, x)

        margin = margins_mm.get(key)
        margin_s = f"（余量 {margin:+.1f} mm）" if margin is not None else ""
        lines.append(
            f"| {label} `{title}` | {limit.direction} {1000 * limit.limit:g} mm{margin_s} | "
            f"{formulas} | {nrmse_text} | {share_text} | {rec_exceed} ({tot_exceed}) | {rec_misses} ({tot_misses}) |"
        )

    lines.extend(["", "## 3. 分响应诊断线索", ""])
    basis = np.column_stack((np.ones(len(x)), x - x.mean(axis=0)))
    for (key, label), title in zip(RESPONSES.items(), RESPONSE_LABELS, strict=True):
        lines += _format_response_diagnostics(
            key=key,
            label=label,
            title=title,
            info=context["responses"][key],
            margin_mm=margins_mm.get(key),
            recent_exceed=recent_exceed_map[key],
            pair=pairs[key],
            points=points,
            namespace=namespace,
            reference=reference,
            basis=basis,
        )

    lines += history_section(past_requests)

    var_pairs = ", ".join(
        f"`{name}`=`x{i}`({label} {gp.BOUNDS[name][0]:g}–{gp.BOUNDS[name][1]:g})"
        for i, (name, label) in enumerate(zip(gp.VARIABLES, DESIGN_LABELS, strict=True), 1)
    )
    safe_denom_str = "、".join(f"`{sym}`" for sym in SAFE_DENOMINATORS)
    lines.extend([
        "## 5. 可用几何词汇与表达式规则",
        "",
        f"- **原始 8 维设计变量**：{var_pairs}。",
        "",
        "| 几何原语 | 物理含义（单位） | 参考域范围 |",
        "|---|---|---:|",
    ])
    for name, info in context["primitive_catalog"].items():
        if name == "H_dam":
            lines.append(f"| `H_dam` | {info['desc']}（常量） | {reference[name][0]:.0f} m |")
        else:
            vals = reference[name]
            lines.append(f"| `{name}` | {info['desc']}（{info['unit']}） | {vals.min():.2f}–{vals.max():.2f} |")

    lines.extend([
        "",
        "- **小样本奥卡姆原则（高通过率核心）**：当前仅 30–50 个有限元样本，GP 的 `NLPD` 与 `ΔMAP` 门控极度偏爱**单调、平滑、无长尾的一阶无量纲比值**（如 `A_main / A_tot`、`A_sec / (A_sec + A_drain)`、`W_sec_mean / B_bot`、`X_c_sec / B_bot`）；复杂高阶乘积或嵌套分式极易在稀疏区拉大预测方差导致 `NLPD` 失控被拒。对零特征响应，**第 1 个候选名额必须优先从一阶基本比值中挑选最强残差线索**；仅当一阶方向已在役或前轮已证实无效时，才允许使用至多两项相乘的简单交互，禁止三项连乘或嵌套双小量分式（如 `d_ds_perp / (d_us_min + d_ds_perp)`）。",
        "- **合法构造**：使用平滑、无量纲的几何比值（优先单比值或两项有界比例）；允许 `+ - * / **`（`|幂| <= 3`）及 `sqrt abs log log1p min max`，保证量纲一致（`log`/`log1p` 输入须无量纲）。避免与原始 8D 线性等价（如 `h_drain / H_dam`）或重复 `d_ds_perp = x8`。",
        f"- **安全分母白名单**：优先使用严格远离零的正量作分母——{safe_denom_str}，或两正量之和（如 `A_sec + A_drain`、`A_mod + A_main`、`A_sec + A_main`）。其余局部小量/有符号量（如 `A_sec`、`A_mod`、`A_drain`、`A_ds_shell`、`W_sec_mean`、`X_c_sec`、`d_us_min`、`d_ds_perp`、`h_drain`、`x3`–`x8`）禁止单独置于分母或取负幂；为通过 NLPD 校准，长尾比值优先改写为有界比例 `u / (u + v)` 或 `log1p(...)`。",
        "",
        "## 6. 输出格式",
        "",
        "仅返回合法 JSON，完整包含下方 3 个响应键。每个响应给出 **0–2 个**候选（核心瓶颈/零特征响应鼓励给满 2 个，且优先简洁一阶无量纲比值）；每个对象仅含 `name`（唯一英文 `snake_case`）、`expression`、`physical_rationale`（说明支撑线索、物理机制及拟新增或替换的目标）。以下为格式示例：",
        "",
        "```json",
        "{",
        '  "crest_max_settlement_m": [',
        "    {",
        '      "name": "main_rockfill_area_fraction",',
        '      "expression": "A_main / A_tot",',
        '      "physical_rationale": "留簇残差与 A_main/A_tot 显著负相关且低估尾部 A_main 明显偏小；主堆石骨架占比降低整体压缩性，一阶有界比值平滑稳健，拟作为新增特征改善近上限低估。"',
        "    }",
        "  ],",
        '  "dam_max_settlement_m": [],',
        '  "dam_max_horizontal_displacement_m": [',
        "    {",
        '      "name": "soft_to_main_rockfill_share",',
        '      "expression": "A_sec / (A_sec + A_main)",',
        '      "physical_rationale": "留簇残差与软区相对主堆石占比显著正相关；软弱区相对抗剪骨架比例增大直接放大水平位移，有界一阶比值无长尾畸变，拟新增以改善 C3 近上限低估与 NLPD。"',
        "    }",
        "  ]",
        "}",
        "```",
    ])
    return "\n".join(lines) + "\n"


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
