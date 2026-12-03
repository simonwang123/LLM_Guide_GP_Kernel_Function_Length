"""Render the GeoStudio BO feature proposal prompt for a live or saved prefix."""

from __future__ import annotations

import argparse
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
import statistics

import numpy as np

from geostudio_automation.optimization_config import Constraint, ExperimentConfig
from geostudio_automation.optimization_evaluation import GeometryDomain

if __package__:
    from . import sequential_gp_acquisition as acq
    from . import sequential_gp_feature_candidates as candidates
    from . import sequential_gp_feature_evolution_policy as feature_policy
    from . import sequential_gp_model as gp
    from . import sequential_gp_primitives as primitives
else:
    import sequential_gp_acquisition as acq
    import sequential_gp_feature_candidates as candidates
    import sequential_gp_feature_evolution_policy as feature_policy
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
    if not points:
        return []

    near = [p for p in points if abs(p.forecasts[key].mean_mm - 1000 * limit.limit) <= WINDOW_MM]
    misses = [
        p for p in near
        if not limit.satisfied(p.forecasts[key].observed_m) and p.forecasts[key].probability > 0.5
    ]
    if misses:
        anchor = max(misses, key=lambda p: p.forecasts[key].probability)
    else:
        anchor = max(near or points, key=lambda p: abs(p.forecasts[key].error_mm))
    batch = (anchor.step - 1) // BATCH_SIZE
    peers = [p for p in points if (p.step - 1) // BATCH_SIZE == batch and p != anchor]
    feasible_anchor = limit.satisfied(anchor.forecasts[key].observed_m)
    opposite = [p for p in peers if limit.satisfied(p.forecasts[key].observed_m) != feasible_anchor]

    def distance(p: OnlinePoint) -> float:
        return float(np.linalg.norm(x[p.index] - x[anchor.index]))

    pair = [(anchor, 0.0)]
    if peers:
        other = min(opposite or peers, key=distance)
        pair.append((other, distance(other)))
    return pair


def findings(
    points: list[OnlinePoint], constraints: Mapping[str, Constraint], x: np.ndarray,
) -> tuple[list[str], dict[str, list[tuple[OnlinePoint, float]]]]:
    lines = [
        "## 3. 求解前预测与 FEM 实测",
        "",
        f"预测均值距上限不超过 {WINDOW_MM:g} mm 的点进入边界诊断窗口。"
        "P 是同一响应的单项可行概率。窗口内实测超限且 P > 50% 的断面用于排查误判。",
        "",
        "| 响应 | BO 新增点实际超限 | 窗口内点数 | 窗口内实际超限 | 其中 P > 50% |",
        "|---|---:|---:|---:|---:|",
    ]
    pairs = {}
    for key, label in RESPONSES.items():
        limit = constraints[key]
        stats = window_stats(points, key, limit)
        lines.append(f"| {label} | {' | '.join(map(str, stats))} |")
        pairs[key] = contrast_pair(points, key, limit, x)

    if points:
        lines.extend([
            "",
            "| 响应 | BO 评估段 | 点数 | 实际超限 | 均值窗口内点数 | 窗口内超限且 P > 50% | P 中位数 |",
            "|---|---|---:|---:|---:|---:|---:|",
        ])
        for lo in range(1, points[-1].step + 1, BATCH_SIZE):
            batch = [p for p in points if lo <= p.step < lo + BATCH_SIZE]
            if not batch:
                continue
            for key, label in RESPONSES.items():
                exceed, near, _, misses = window_stats(batch, key, constraints[key])
                probability = statistics.median(p.forecasts[key].probability for p in batch)
                lines.append(
                    f"| {label} | {batch[0].label}–{batch[-1].label} | {len(batch)} "
                    f"| {exceed} | {near} | {misses} | {probability:.1%} |"
                )
    else:
        lines.extend(["", "本轮只有初始样本。暂无 BO 求解前预测可供对照。"])

    lines.extend([
        "",
        "低可行概率候选被选中并在 FEM 中超限时，同时考虑采集选择。"
        "优先寻找反复出现的预测偏差及其几何条件。",
        "",
    ])
    return lines, pairs


def contrast_section(
    pairs: dict[str, list[tuple[OnlinePoint, float]]], context: dict,
    namespace: Mapping[str, np.ndarray], reference: Mapping[str, np.ndarray], x: np.ndarray,
) -> list[str]:
    lines = [
        "## 4. 相近断面对照与空间残差",
        "",
        "每个响应先选边界窗口内可行概率最高的误判点。没有这类点时，选窗口内绝对残差最大的点。"
        "窗口为空时使用所有新增点。对照来自同一十步区间，优先找可行性相反的最近断面。",
        "距离使用归一化的原始 8 维坐标。正残差表示低估。对照只提供观测线索。",
        "",
        "| 响应 | 评估 | 距离 | 均值 mm | 校准后标准差 mm | P | FEM mm | 残差 mm | x2 | x6 m | x8 m | 上游净宽比 | 软区偏心比 | 下游壳面积比 |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for key, pair in pairs.items():
        for point, distance in pair:
            i = point.index
            f = point.forecasts[key]
            width = namespace["B_bot"][i]
            lines.append(
                f"| {RESPONSES[key]} | {point.label} | {distance:.3f} | {f.mean_mm:.2f} | "
                f"{f.std_mm:.2f} | {f.probability:.1%} | {f.observed_mm:.2f} | {f.error_mm:+.2f} | "
                f"{namespace['x2'][i]:.3f} | {namespace['x6'][i]:.2f} | {namespace['x8'][i]:.2f} | "
                f"{namespace['d_us_min'][i] / width:.4f} | {namespace['X_c_sec'][i] / width:.4f} | "
                f"{namespace['A_ds_shell'][i] / namespace['A_tot'][i]:.4f} |"
            )

    lines.extend([
        "",
        "以下相关性来自空间留簇残差，方向表示预测误差与几何量的关系。"
        "请比较这个方向在上表的局部对照中是否仍成立。",
        "",
    ])
    basis = np.column_stack((np.ones(len(x)), x - x.mean(axis=0)))
    for key, label in RESPONSES.items():
        signals = []
        for signal in context["responses"][key]["top_residual_signals"]:
            expr = signal["expression"]
            proposed = {"name": "diagnostic_probe", "expression": expr, "physical_rationale": "残差诊断"}
            try:
                candidates.validate_candidate(proposed, namespace, basis, ref_namespace=reference)
            except ValueError:
                continue
            signals.append(f"`{expr}` {signal['rho_residual']:+.2f}")
        lines.append(f"- **{label}** {'，'.join(signals) or '暂无通过公式校验的相关性线索。'}")
    return lines + [""]


def location_section(
    points: list[OnlinePoint], pairs: dict[str, list[tuple[OnlinePoint, float]]],
) -> list[str]:
    available = [p.extraction for p in points if p.extraction is not None]
    conditions = Counter((e["analysis_name"], e["step"]) for e in available)
    lines = [
        "## 5. FEM 工况和极值节点",
        "",
        f"{len(available)}/{len(points)} 个新增断面有可用的提取记录。极值节点的相邻材料可帮助定位界面。"
        "这些记录用于诊断。公式只能使用求解前可计算的几何输入。",
        "",
    ]
    for (analysis, step), count in conditions.most_common():
        lines.append(f"- 分析“{analysis}”结果步 {step}，共 {count} 个断面。")
    for key, label in RESPONSES.items():
        locations = [e["locations"].get(key.removesuffix("_m")) for e in available]
        names = Counter(
            "、".join(m["material_name"] for m in loc["incident_materials"])
            for loc in locations if loc is not None
        )
        brief = "，".join(f"{name}（{count}）" for name, count in names.most_common())
        lines.append(f"- **{label}** 极值节点的相邻材料组合及计数为 {brief or '暂无记录'}。")
    case_locations = []
    for key, pair in pairs.items():
        for point, _ in pair:
            locations = point.extraction["locations"] if point.extraction else {}
            location = locations.get(key.removesuffix("_m"))
            if location is not None:
                materials = "、".join(m["material_name"] for m in location["incident_materials"])
                case_locations.append(
                    f"| {RESPONSES[key]} | {point.label} | {location['y_m']:.2f} | {materials} |"
                )
    if case_locations:
        lines += ["", "| 响应 | 对照断面 | 极值高程 m | 相邻材料 |", "|---|---|---:|---|"]
        lines += case_locations
    return lines + [""]


def history_section(requests: list[tuple[Path, dict]]) -> list[str]:
    settings = feature_policy.gate_settings(min_gain=0.0)
    gains = settings["min_composite_gain"]
    map_gains = settings["min_delta_map"]
    high_share = settings["high_physical_share_guard"]
    lines = [
        "## 7. 特征操作规则与前轮试验反馈",
        "",
        "下列最低门槛以在役组合为对照。综合改善结合空间留簇和逐步回算的 NRMSE 相对改善。",
        "",
        "| 操作 | 何时比较 | 综合误差改善 | ΔMAP（nats） |",
        "|---|---|---:|---:|",
        f"| 新增 | 在役特征少于 {settings['feature_cap']} 条时，可保留原组合并加入一条 | "
        f"≥ {gains['add']:.0%} | ≥ {map_gains['add']:+.2f} |",
        f"| 替换 | 有在役特征时，可用候选换掉其中一条 | "
        f"≥ {gains['replace']:.0%} | ≥ {map_gains['replace']:+.2f} |",
        f"| 清零至 8D | 有在役特征且物理核平均信号占比低于 {high_share:.0%} | "
        f"≥ {gains['clear']:.0%} | ≥ {-settings['max_prune_map_drop']:+.2f} |",
        f"| 清零至 8D | 有在役特征且物理核平均信号占比达到或超过 {high_share:.0%} | "
        f"≥ {gains['clear_high_share']:.0%} | ≥ 0 |",
        "",
        "新增和替换还须通过纯 8D 对照、保留特征共线性、物理核信号和预测验证等检查。"
        "在 `physical_rationale` 中说明候选适合补充哪种机制，或适合替换哪条在役公式及其理由。"
        "实际操作由本地程序比较并决定。",
        "`[]` 表示本轮无新候选。有在役特征时，本地程序仍会评估清零至 8D。",
        "",
        "下面是最近两次历史请求的试验结果。清零行中的公式是在该次试验中移除的在役特征。"
        "重试同一机制时，请说明新增证据或公式变化。",
        "",
    ]
    rows = []
    for path, context in requests[-2:]:
        validation_path = path / "validation.json"
        validation = gp.read_json(validation_path) if validation_path.is_file() else {}
        policy_path = path / "policy_decisions.json"
        policy = gp.read_json(policy_path) if policy_path.is_file() else {}
        for key, label in RESPONSES.items():
            prefix = f"| {context['sample_count']} | {label} |"
            proposals = validation.get("audit", {}).get(key, [])
            for proposal in proposals:
                if proposal["status"] == "rejected" and proposal.get("expression"):
                    rows.append(f"{prefix} `{proposal['expression']}` | 公式校验 | {proposal['reason']} |")

            verdict = policy.get(key, {})
            expressions = {f["name"]: f["expression"] for f in verdict.get("shadow_features", [])}
            proposal_expressions = {p.get("name"): p.get("expression") for p in proposals if p.get("name")}
            for trial in verdict.get("trials", []):
                action = trial["action"]
                if action == "prune_to_standard_8d":
                    formula = "、".join(f"`{expressions.get(name, name)}`" for name in trial["removed"])
                    operation = "清零至 8D"
                elif action in {"add", "replace"}:
                    name = trial["added"]
                    expression = proposal_expressions.get(name) or next(
                        (f["expression"] for f in trial.get("feature_set", []) if f["name"] == name), name
                    )
                    formula = f"`{expression}`"
                    operation = "新增"
                    if action == "replace":
                        removed = trial["removed"]
                        operation = f"替换 `{expressions.get(removed, removed)}`"
                else:
                    continue

                gate = trial.get("gate")
                if gate is None:
                    result = trial.get("reason") or trial["status"]
                else:
                    best = verdict.get("best_trial") or {}
                    adopted = verdict.get("decision") == "adopted" and all(
                        best.get(field) == trial.get(field) for field in ("action", "added", "removed")
                    )
                    if adopted:
                        status = "采用"
                    elif gate["gate_passed"]:
                        status = "通过门控"
                    else:
                        failed = [GATE_LABELS.get(k, k) for k, metric in gate["checks"].items() if not metric["passed"]]
                        status = f"未通过（{'、'.join(failed[:3])}）"
                    gain = gate["composite_gain"]
                    gain_text = f"{gain:+.2%}" if gain is not None else "缺失"
                    result = f"{status}，综合误差改善 {gain_text}，ΔMAP {gate['delta_map']:+.3f}"
                rows.append(f"{prefix} {formula} | {operation} | {result} |")
    if not rows:
        return lines + ["暂无可显示的前轮试验记录。", ""]
    return lines + [
        "| 累计样本数 | 响应 | 公式 | 操作 | 结果与主要失败项 |",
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
    """Render from the current prefix and prior step artifacts before saving this request."""
    root = step_dir.parent.parent
    sample_count = context["sample_count"]
    cutoff_step = int(step_dir.name.removeprefix("step_"))
    points = read_online_points(root, records, cutoff_step, initial_count)
    past_requests = []
    for path in sorted(root.glob("steps/step_*/feature_evolution/context.json")):
        if int(path.parent.parent.name.removeprefix("step_")) < cutoff_step:
            saved_context = gp.read_json(path)
            if saved_context["sample_count"] < sample_count:
                past_requests.append((path.parent, saved_context))

    lines = [
        f"# {root.name} 累计 {sample_count} 个观测的代理模型特征提案",
        "",
        "## 1. 本轮任务",
        "",
        "你是水工岩土数值建模专家。请为坝体约束 GP 提出可检验的几何衍生特征。"
        "优先解释接近工程上限时反复出现的预测偏差。程序负责拟合、验证和决定是否采用。",
        f"本轮为 `{step_dir.name}` 选点前的特征进化。已揭晓 {initial_count} 个初始样本和 "
        f"{len(points)} 个新增样本。最新观测为 `{records[-1]['design_id']}`。B 开头的编号表示 BO 评估步。",
        "",
        "| 响应 | 说明 | 约束 mm |",
        "|---|---|---:|",
    ]
    for (key, label), title in zip(RESPONSES.items(), RESPONSE_LABELS, strict=True):
        limit = constraints[key]
        lines.append(f"| {label} `{key}` | {title} | {limit.direction} {1000 * limit.limit:g} |")

    lines.extend([
        "",
        "## 2. 观测覆盖和在役模型",
        "",
        f"整个前缀中，{sum(r['feasible'] for r in records)} 个断面同时满足三项约束。"
        "GP 使用原始 8 维坐标上的 Matérn-5/2 ARD 核。有在役物理特征时加入物理特征核。",
        "",
        "| 响应 | 在役公式 | 空间留簇 NRMSE | 逐步回算 NRMSE | 物理核平均信号占比 |",
        "|---|---|---:|---:|---:|",
    ])
    for key, label in RESPONSES.items():
        info = context["responses"][key]
        formulas = "、".join(f"`{item['expression']}`" for item in info["current_formulas"]) or "无"
        preq = info["prequential_nrmse"]
        preq_text = f"{preq:.3f}" if preq is not None else "无"
        share = info.get("physical_signal_share_mean")
        share_text = f"{share:.0%}" if share is not None else "无记录"
        lines.append(f"| {label} | {formulas} | {info['cluster_nrmse']:.3f} | {preq_text} | {share_text} |")

    lines.extend([
        "",
        "原始 8 维核的 ARD 长度尺度在归一化设计坐标上拟合，并按长短分档。"
        "尺度较短表示沿该维度变化时核相关性衰减较快。"
        "分档受样本覆盖、拟合先验和核分工影响，请结合残差和极值位置排查，避免单凭分档推断物理因果或响应增减。",
        "",
        "| 响应 | 较短 | 中等 | 较长 |",
        "|---|---|---|---|",
    ])
    for key, label in RESPONSES.items():
        ard = context["responses"][key].get("residual_ard_summary")
        if not ard:
            lines.append(f"| {label} | 无记录 | 无记录 | 无记录 |")
            continue
        groups = [
            "、".join(f"`{name}`" for name in ard.get(group, [])) or "—"
            for group in ("focused", "moderate", "relaxed")
        ]
        lines.append(f"| {label} | {' | '.join(groups)} |")

    if points and initial_count:
        lines.extend([
            "",
            f"| 设计量 | {initial_count} 个初始断面 | 最近 {min(len(points), BATCH_SIZE)} 个新增断面 |",
            "|---|---:|---:|",
        ])
        recent = [p.index for p in points[-BATCH_SIZE:]]
        for name in ("x2", "x3", "x6", "x8"):
            a, b = namespace[name][:initial_count], namespace[name][recent]
            lines.append(f"| `{name}` | {a.min():.3f}–{a.max():.3f} | {b.min():.3f}–{b.max():.3f} |")

    diagnostics, pairs = findings(points, constraints, x)
    lines += [""] + diagnostics
    lines += contrast_section(pairs, context, namespace, reference, x)
    lines += location_section(points, pairs)
    lines.extend([
        "## 6. 几何字典和可计算性",
        "",
        "允许使用以下原始变量、别名和几何原语。参考范围来自几何有效的参考断面。工程可行性以 FEM 为准。",
        "",
        "| 输入 | 定义或单位 | 范围 |",
        "|---|---|---:|",
    ])
    for index, (name, label) in enumerate(zip(gp.VARIABLES, DESIGN_LABELS, strict=True), 1):
        low, high = gp.BOUNDS[name]
        unit = context["original_variable_units"][name]
        lines.append(f"| `{name}`（`x{index}`） | {label}，{unit} | {low:g}–{high:g} |")
    for name, info in context["primitive_catalog"].items():
        values = reference[name]
        lines.append(f"| `{name}` | {info['desc']}，{info['unit']} | {values.min():.2f}–{values.max():.2f} |")
    unsafe = "、".join(f"`{symbol}`" for symbol in context["unsafe_standalone_denominators"])
    lines.extend([
        "",
        "- 使用平滑、无量纲的几何比值，或组合至少两项变化量的非线性式。"
        "可使用 `+ - * / **` 和 `sqrt abs log log1p min max`，幂指数绝对值不得超过 3。",
        "- `d_ds_perp` 与 `x8` 是同一设计量。`H_dam` 固定。`h_drain / H_dam` 在当前模板下"
        "等价于原始坐标的仿射组合。勿将等价改写或重复机制当成候选。",
        f"- 以下量不能单独放在分母、作为分母乘积因子或取负幂。{unsafe}。"
        "每个除数都须在参考域内远离零、保持符号，最小与最大绝对值之比不低于 0.05。"
        "对数输入须无量纲，加减和 min/max 的量纲须一致。",
        "",
    ])
    lines += history_section(past_requests)
    lines.extend([
        "## 8. 回复格式",
        "",
        "仅返回合法 JSON。三个键必须完整且仅包含下方的响应名。每个响应给出 0–2 个候选。",
        "每个候选对象完整且仅含三个字符串字段。`name` 为唯一的英文 snake_case，"
        "`expression` 为公式，`physical_rationale` 说明支持证据、物理假设、预计改善的误差以及能否证伪的观测。",
        "归因证据不足时可返回空数组 `[]`，表示本轮无新候选。",
        "",
        "```json",
        "{",
        '  "crest_max_settlement_m": [],',
        '  "dam_max_settlement_m": [],',
        '  "dam_max_horizontal_displacement_m": []',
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
