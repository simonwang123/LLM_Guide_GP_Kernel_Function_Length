"""Build residual-based physical feature requests and validate their replies."""

from __future__ import annotations

import json
import math
import os
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from scipy.stats import rankdata

if __package__:
    from . import sequential_gp_additive as additive
    from . import sequential_gp_feature_archive as archive
    from . import sequential_gp_feature_candidates as candidates
    from . import sequential_gp_feature_selection as features
    from . import sequential_gp_llm as llm
    from . import sequential_gp_model as gp
    from . import sequential_gp_primitives as primitives
    from . import sequential_gp_prompt as prompt_io
else:
    import sequential_gp_additive as additive
    import sequential_gp_feature_archive as archive
    import sequential_gp_feature_candidates as candidates
    import sequential_gp_feature_selection as features
    import sequential_gp_llm as llm
    import sequential_gp_model as gp
    import sequential_gp_primitives as primitives
    import sequential_gp_prompt as prompt_io


PROMPT_TEMPLATE = Path(__file__).resolve().parent / "prompts" / "gp_feature_evolution.md"
CONTEXT_TOKEN = "{{CONTEXT_JSON}}"
BRIEF_TOKEN = "{{DIAGNOSTIC_BRIEF}}"
DENOMINATOR_TOKEN = "{{UNSAFE_DENOMINATORS}}"
REQUEST_SCHEMA_VERSION = 7
DIAGNOSTIC_WINDOW = 10
TOP_COUNT = 3
PROPOSAL_COUNT = 2
FEATURE_CAP = features.FEATURE_CAP
TRIGGER_MILESTONES = (30, 40, 50)
TRIGGER_MIN_SAMPLE_COUNT = 28
TRIGGER_COOLDOWN = 8
ONLINE_TRIGGER_WINDOW = 4
ONLINE_Z_THRESHOLD = 2.0
ONLINE_RMSE_RATIO = 1.05
LOW_SHARE_PRUNE_THRESHOLD = 0.05
TRIGGER_MODES = ("milestones", "anomaly", "anomaly_or_milestones")
MIN_RESIDUAL_SIGNAL_ABS_RHO = 0.20
SIGNAL_STRONG_ABS_RHO = 0.35
ACTIVE_COLLINEARITY_WARN_RHO = 0.90
ACTIVE_COLLINEARITY_DROP_RHO = 0.98
SHIFT_MIN_EFFECT_Z = 0.50
SHIFT_STRONG_EFFECT_Z = 0.75


def should_trigger_evolution(
    sample_count: int,
    *,
    last_trigger_count: int | Mapping[str, int | None] | None,
    recent_online_zscores: dict[str, list[float]] | None = None,
    recent_online_rmse_vs_standard: dict[str, tuple[float, float]] | None = None,
    recent_online_physical_shares: dict[str, list[float]] | None = None,
    has_active_features: Mapping[str, bool] | None = None,
    mode: str = "anomaly_or_milestones",
    milestones: tuple[int, ...] = TRIGGER_MILESTONES,
    min_sample_count: int = TRIGGER_MIN_SAMPLE_COUNT,
    cooldown: int = TRIGGER_COOLDOWN,
    z_threshold: float = ONLINE_Z_THRESHOLD,
    low_share_threshold: float = LOW_SHARE_PRUNE_THRESHOLD,
) -> tuple[bool, list[str]]:
    """
    低频/异常触发控制器（逐响应独立冷却）：
    - 禁止在 N < 28 的极小样本期（如 t=24）以及冷却期内盲目高频改特征；
    - 冷却期按响应独立判定，避免单个响应异常触发锁死其余响应或吞掉里程碑；
    - mode="milestones": 仅在指定节点（默认 t=32, 44）触发未处于冷却期的响应；
    - mode="anomaly": 只在已揭晓的在线预测窗口失配或物理核持续退化时触发；
    - mode="anomaly_or_milestones": 某响应脱离冷却期后，到达里程碑或近窗出现 |z| > 2.0 /
      在线 RMSE 落后同构 8D 基线 GP / 在役物理核方差占比持续低于阈值时触发，并返回需要进化的响应列表。
    """
    if mode not in TRIGGER_MODES:
        raise ValueError(f"unknown evolution trigger mode: {mode}")
    if sample_count < min_sample_count:
        return False, []

    is_milestone = mode != "anomaly" and sample_count in milestones
    flagged = []
    for response in gp.RESPONSES:
        last_t = (
            last_trigger_count.get(response)
            if isinstance(last_trigger_count, Mapping)
            else last_trigger_count
        )
        if last_t is not None and (sample_count - last_t) < cooldown:
            continue
        if is_milestone:
            flagged.append(response)
            continue
        if mode == "milestones":
            continue
        z_vals = (recent_online_zscores or {}).get(response, [])
        z_bad = any(abs(z) > z_threshold for z in z_vals)
        rmse_pair = (recent_online_rmse_vs_standard or {}).get(response)
        # rmse_pair = (current_dynamic_window_rmse, matched_8d_window_rmse)
        rmse_bad = rmse_pair is not None and rmse_pair[0] > rmse_pair[1] * ONLINE_RMSE_RATIO
        share_vals = (recent_online_physical_shares or {}).get(response, [])
        low_share_bad = (
            bool((has_active_features or {}).get(response))
            and len(share_vals) >= ONLINE_TRIGGER_WINDOW
            and all(share < low_share_threshold for share in share_vals)
        )
        if z_bad or rmse_bad or low_share_bad:
            flagged.append(response)
    return bool(flagged), flagged

def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(data)
        except BaseException:
            stream.close()
            temporary.unlink(missing_ok=True)
            raise
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def write_json(path: Path, data: dict) -> None:
    content = json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    write_bytes(path, content.encode("utf-8"))


def _spearman_corr(a: np.ndarray, b: np.ndarray) -> float | None:
    """Compute Spearman rank correlation safely, returning None when undefined."""
    a_arr = np.asarray(a, dtype=float)
    b_arr = np.asarray(b, dtype=float)
    if len(a_arr) < 3 or not (np.isfinite(a_arr).all() and np.isfinite(b_arr).all()):
        return None
    ranks = rankdata(np.column_stack((a_arr, b_arr)), axis=0)
    centered = ranks - ranks.mean(axis=0)
    norms = np.linalg.norm(centered, axis=0)
    if norms.min() <= 1e-12:
        return None
    return float(np.clip((centered[:, 0] @ centered[:, 1]) / np.prod(norms), -1.0, 1.0))


def _safe_ratio(numerator: np.ndarray, denominator: np.ndarray) -> np.ndarray | None:
    """Divide arrays only when denominator is finite and strictly nonzero."""
    num = np.asarray(numerator, dtype=float)
    den = np.asarray(denominator, dtype=float)
    if not (np.isfinite(num).all() and np.isfinite(den).all()) or np.any(np.abs(den) <= 1e-12):
        return None
    return num / den


def _residual_signal_catalog(namespace: dict, x: np.ndarray | None = None) -> list[tuple[str, str, np.ndarray]]:
    """Pre-compute interpretable dimensionless quantities for residual correlation diagnosis."""
    del x
    specs: list[tuple[str, str, np.ndarray | None]] = [
        ("软区面积占比", "A_sec / A_tot", _safe_ratio(namespace["A_sec"], namespace["A_tot"])),
        ("帽盖面积占比", "A_mod / A_tot", _safe_ratio(namespace["A_mod"], namespace["A_tot"])),
        ("排水区面积占比", "A_drain / A_tot", _safe_ratio(namespace["A_drain"], namespace["A_tot"])),
        ("主堆石面积占比", "A_main / A_tot", _safe_ratio(namespace["A_main"], namespace["A_tot"])),
        ("下游保护壳占比", "A_ds_shell / A_tot", _safe_ratio(namespace["A_ds_shell"], namespace["A_tot"])),
        ("软区/主堆石面积比", "A_sec / A_main", _safe_ratio(namespace["A_sec"], namespace["A_main"])),
        ("帽盖/(帽盖+主堆石)", "A_mod / (A_mod + A_main)", _safe_ratio(namespace["A_mod"], namespace["A_mod"] + namespace["A_main"])),
        ("软区/(软区+排水)", "A_sec / (A_sec + A_drain)", _safe_ratio(namespace["A_sec"], namespace["A_sec"] + namespace["A_drain"])),
        ("软区相对高程", "Y_c_sec / H_dam", _safe_ratio(namespace["Y_c_sec"], namespace["H_dam"])),
        ("软区相对偏心", "X_c_sec / B_bot", _safe_ratio(namespace["X_c_sec"], namespace["B_bot"])),
        ("排水区相对高度", "h_drain / H_dam", _safe_ratio(namespace["h_drain"], namespace["H_dam"])),
        ("上游相对净宽", "d_us_min / B_bot", _safe_ratio(namespace["d_us_min"], namespace["B_bot"])),
        ("下游相对净距", "d_ds_perp / B_bot", _safe_ratio(namespace["d_ds_perp"], namespace["B_bot"])),
        ("软区相对平均宽", "W_sec_mean / B_bot", _safe_ratio(namespace["W_sec_mean"], namespace["B_bot"])),
        ("上下游坡比不对称度", "(x2 - x1) / (x1 + x2)", _safe_ratio(namespace["x2"] - namespace["x1"], namespace["x1"] + namespace["x2"])),
    ]
    return [(label, expr, vals) for label, expr, vals in specs if vals is not None]


def _residual_signal_correlations(
    namespace: dict,
    x: np.ndarray,
    residual: np.ndarray,
    *,
    active_columns: Sequence[tuple[str, np.ndarray]] = (),
    limit: int = 5,
) -> list[dict]:
    """Filter and rank dimensionless signals by Spearman correlation with residual."""
    items = []
    for label, expr, values in _residual_signal_catalog(namespace, x):
        rho = _spearman_corr(values, residual)
        if rho is None or abs(rho) < MIN_RESIDUAL_SIGNAL_ABS_RHO:
            continue
        max_active_name, max_active_rho = None, None
        for act_name, act_vals in active_columns:
            act_rho = _spearman_corr(values, act_vals)
            if act_rho is not None and (max_active_rho is None or abs(act_rho) > abs(max_active_rho)):
                max_active_name, max_active_rho = act_name, act_rho
        if max_active_rho is not None and abs(max_active_rho) > ACTIVE_COLLINEARITY_DROP_RHO:
            continue
        if max_active_rho is not None and abs(max_active_rho) > ACTIVE_COLLINEARITY_WARN_RHO:
            collinearity_note = f"与在役 {max_active_name} 共线 ({max_active_rho:+.2f})，仅可作替换评估"
        elif active_columns:
            collinearity_note = "与在役特征低共线"
        else:
            collinearity_note = "无在役冲突"
        strength = "中强相关" if abs(rho) >= SIGNAL_STRONG_ABS_RHO else "弱相关"
        direction = "正相关(越大越易低估)" if rho > 0 else "负相关(越大越易高估)"
        items.append({
            "label": label,
            "expression": expr,
            "rho_residual": round(rho, 2),
            "strength": strength,
            "direction": direction,
            "max_active_rho": round(max_active_rho, 2) if max_active_rho is not None else None,
            "collinearity_note": collinearity_note,
        })
    items.sort(key=lambda item: -abs(item["rho_residual"]))
    return items[:limit]


def _case_dimensionless_ratios(namespace: dict, idx: int, *, residual_val: float | None = None, observed_val: float | None = None) -> dict[str, float]:
    """Compute compact dimensionless percentages/ratios for a single cross-section."""
    a_tot = float(namespace["A_tot"][idx]) or 1.0
    b_bot = float(namespace["B_bot"][idx]) or 1.0
    h_dam = float(namespace["H_dam"][idx]) or 1.0
    ratios = {
        "soft_pct": round(100.0 * float(namespace["A_sec"][idx]) / a_tot, 1),
        "mod_pct": round(100.0 * float(namespace["A_mod"][idx]) / a_tot, 1),
        "drain_pct": round(100.0 * float(namespace["A_drain"][idx]) / a_tot, 1),
        "ds_shell_pct": round(100.0 * float(namespace["A_ds_shell"][idx]) / a_tot, 1),
        "rel_elev": round(float(namespace["Y_c_sec"][idx]) / h_dam, 2),
        "ecc_ratio": round(float(namespace["X_c_sec"][idx]) / b_bot, 2),
        "us_clear_ratio": round(float(namespace["d_us_min"][idx]) / b_bot, 2),
        "ds_clear_ratio": round(float(namespace["d_ds_perp"][idx]) / b_bot, 2),
    }
    if residual_val is not None and observed_val is not None and abs(observed_val) > 1e-12:
        ratios["rel_err_pct"] = round(100.0 * residual_val / observed_val, 1)
    return ratios


def _shift_strength_label(z: float) -> str:
    az = abs(z)
    if az >= SHIFT_STRONG_EFFECT_Z:
        return "强偏移"
    if az >= SHIFT_MIN_EFFECT_Z:
        return "显著偏移"
    return "弱偏移"


def _residual_ard_summary(length_scales: dict | None) -> dict[str, list[str]] | None:
    """Bucket 8D residual kernel ARD length scales into qualitative sensitivity labels."""
    residual_ls = (length_scales or {}).get("residual")
    if not isinstance(residual_ls, dict) or not residual_ls:
        return None
    center = gp.DEFAULT_PRIOR_CONFIG.base_factor * math.sqrt(len(gp.VARIABLES))
    alias_for = {canonical: alias for alias, canonical in candidates.ALIAS_TO_CANONICAL.items() if alias.startswith("x")}
    focused, relaxed, moderate = [], [], []
    for var_name in gp.VARIABLES:
        ell = residual_ls.get(var_name)
        if not isinstance(ell, (int, float)) or not math.isfinite(ell):
            continue
        tag = alias_for.get(var_name, var_name)
        if ell <= 1.0 * center:
            focused.append(tag)
        elif ell >= 1.80 * center:
            relaxed.append(tag)
        else:
            moderate.append(tag)
    return {"focused": focused, "relaxed": relaxed, "moderate": moderate}


def _tail_primitive_shifts(namespace: dict, residual: np.ndarray) -> tuple[list[dict], dict[str, int]]:
    """Compare only the high-error tails (top 1/3 on each sign) to avoid near-zero jitter noise."""
    pos_idx = np.where(residual > 0)[0]
    neg_idx = np.where(residual < 0)[0]
    if len(pos_idx) < 3 or len(neg_idx) < 3:
        return [], {"underestimated_tail": 0, "overestimated_tail": 0}
    k_pos = max(2, len(pos_idx) // 3)
    k_neg = max(2, len(neg_idx) // 3)
    pos_tail = pos_idx[np.argsort(-residual[pos_idx], kind="stable")[:k_pos]]
    neg_tail = neg_idx[np.argsort(residual[neg_idx], kind="stable")[:k_neg]]

    shifts = []
    for pname in primitives.PRIMITIVE_METADATA:
        vals = np.asarray(namespace[pname], dtype=float)
        std = float(np.std(vals))
        if std <= 1e-12:
            continue
        pos_mean = float(np.mean(vals[pos_tail]))
        neg_mean = float(np.mean(vals[neg_tail]))
        effect_z = (pos_mean - neg_mean) / std
        if abs(effect_z) < SHIFT_MIN_EFFECT_Z:
            continue
        shifts.append({
            "primitive": pname,
            "underestimated_tail_mean": round(pos_mean, 4),
            "overestimated_tail_mean": round(neg_mean, 4),
            "standardized_shift": round(effect_z, 2),
            "strength": _shift_strength_label(effect_z),
        })
    shifts.sort(key=lambda d: -abs(d["standardized_shift"]))
    return shifts[:4], {"underestimated_tail": int(k_pos), "overestimated_tail": int(k_neg)}


def filter_valid_signals(raw_signals, namespace, basis, reference, *, limit=2):
    """Keep a small set of legal, distinct probes for the prompt only."""
    selected, columns = [], []
    for signal in raw_signals:
        probe = {"name": "diagnostic_probe", "expression": signal["expression"], "physical_rationale": "残差诊断"}
        try:
            _, column = candidates.validate_candidate(probe, namespace, basis, ref_namespace=reference)
        except features.FORMULA_ERRORS:
            continue
        if any(abs(_spearman_corr(column, other) or 0) > ACTIVE_COLLINEARITY_WARN_RHO for other in columns):
            continue
        selected.append(dict(signal))
        columns.append(column)
        if len(selected) == limit:
            break
    return selected


def primitive_ranges(reference: Mapping[str, np.ndarray] | None) -> dict[str, list[float]] | None:
    """Summarize min/max bounds of non-constant derived primitives on the feasible reference."""
    if not reference:
        return None
    ranges: dict[str, list[float]] = {}
    for name in primitives.PRIMITIVE_METADATA:
        if name in {"H_dam", "d_ds_perp"} or name not in reference:
            continue
        values = np.asarray(reference[name], dtype=float)
        if values.size and np.isfinite(values).all():
            ranges[name] = [round(float(values.min()), 2), round(float(values.max()), 2)]
    return ranges or None


def _prefix_diagnostics(y, residual, namespace, baseline, initial_count, hard, probes):
    """Summarize already revealed outcomes and existing out-of-sample errors without fitting a GP."""
    n = len(y)
    initial_count = min(initial_count, n)
    keep = np.ones(n, dtype=bool)
    keep[hard] = False
    preq = baseline.get("prequential") or {}
    # Prequential validation may cover only a suffix. Its saved sample indices are one-based.
    indices = np.asarray(preq.get("sample_indices", []), dtype=int) - 1
    errors = np.asarray(preq.get("residual_m", []), dtype=float)
    if len(indices) != len(errors) or np.any((indices < 0) | (indices >= n)):
        raise ValueError("prequential residuals must align with the revealed sample indices")
    recent = np.flatnonzero(indices >= initial_count)[-DIAGNOSTIC_WINDOW:]
    forward = indices[recent]
    tail = slice(max(initial_count, n - DIAGNOSTIC_WINDOW), n)

    def stats(values):
        return {
            "rho_initial": _spearman_corr(values[:initial_count], y[:initial_count]),
            "rho_response": _spearman_corr(values, y),
            "rho_cluster": _spearman_corr(values, residual),
            "rho_cluster_trimmed": _spearman_corr(values[keep], residual[keep]),
            "rho_forward": _spearman_corr(values[forward], errors[recent]),
        }

    lengths = (baseline.get("length_scales") or {}).get("residual") or {}
    variables = {}
    for j, name in enumerate(gp.VARIABLES, 1):
        values = np.asarray(namespace[name], dtype=float)
        window = values[tail]
        length = lengths.get(name)
        variables[f"x{j}"] = {
            **stats(values),
            "length_scale": float(length) if length is not None and np.isfinite(length) else None,
            "recent_range": [float(window.min()), float(window.max())] if window.size else None,
        }
    ranked = sorted((v["length_scale"], k) for k, v in variables.items() if v["length_scale"] is not None)
    selected = [k for _, k in ranked[:2]]
    strongest = max(variables, key=lambda k: abs(variables[k]["rho_cluster"] or 0.0))
    if strongest not in selected and variables[strongest]["rho_cluster"] is not None:
        selected.append(strongest)

    catalog = {expr: values for _, expr, values in _residual_signal_catalog(namespace)}
    for probe in probes:
        probe.update(stats(catalog[probe["expression"]]))
    result = {
        "probes": probes,
        "probe_catalog_count": len(catalog),
        "variables": variables, "selected": selected, "forward_count": len(forward),
        "prequential_count": len(errors),
        "recent_count": n - tail.start, "trimmed_count": len(hard),
    }
    if initial_count >= 6:
        ranked_init = sorted(
            ((abs(variables[k]["rho_initial"]), k) for k in variables if variables[k]["rho_initial"] is not None),
            reverse=True,
        )
        pair = [k for _, k in ranked_init[:2]]
        grouped_trends = []
        if len(pair) == 2:
            raw_arrays = {
                f"x{j}": np.asarray(namespace[name], dtype=float)[:initial_count]
                for j, name in enumerate(gp.VARIABLES, 1)
            }
            y_init = np.asarray(y, dtype=float)[:initial_count]
            for target, split in (pair, pair[::-1]):
                values = raw_arrays[split]
                low, high = np.array_split(np.argsort(values, kind="stable"), 2)
                if values[low[-1]] == values[high[0]]:
                    continue
                grouped_trends.append({
                    "target": target,
                    "split": split,
                    "low_n": int(len(low)),
                    "high_n": int(len(high)),
                    "low_rho": _spearman_corr(raw_arrays[target][low], y_init[low]),
                    "high_rho": _spearman_corr(raw_arrays[target][high], y_init[high]),
                })
        if grouped_trends:
            result["grouped_trends"] = grouped_trends
    return result


def case_geometry(namespace, idx, fields):
    """Physical units only."""
    values = {}
    for field in fields:
        if field in namespace:
            value = namespace[field][idx]
        elif field in candidates.ALIAS_TO_CANONICAL:
            value = namespace[candidates.ALIAS_TO_CANONICAL[field]][idx]
        elif "-" in field:
            left, right = field.split("-", 1)
            value = namespace[left][idx] - namespace[right][idx]
        else:
            raise KeyError(field)
        values[field] = round(float(value), 3)
    return values


def _case_fields(selected, primitive_shifts, namespace, residual, *, limit=6):
    """Select contrast-table columns strictly from ARD, residual shifts, and residual correlation."""
    skip = {"H_dam", "d_ds_perp"}
    derived = [item["primitive"] for item in primitive_shifts if item["primitive"] not in skip]
    if len(derived) < 3:
        scored = []
        for name in primitives.PRIMITIVE_METADATA:
            if name in skip or name in derived or name not in namespace:
                continue
            rho = _spearman_corr(namespace[name], residual)
            if rho is not None:
                scored.append((abs(rho), name))
        scored.sort(reverse=True)
        derived.extend(name for _, name in scored)
    return list(dict.fromkeys([*selected, *derived[:3]]))[:limit]


def response_context(rows, x, y, namespace, formulas, baseline, *, history_feedback=None,
                     response=None, initial_count=gp.INITIAL_COUNT, reference=None):
    residual = np.asarray(baseline["residual_m"], dtype=float)
    order = np.argsort(-np.abs(residual), kind="stable")
    hard = order[:TOP_COUNT]

    # 用已揭晓前缀内的归一化 8D 最近邻距离标记采样稀疏程度。
    dists = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=-1)
    np.fill_diagonal(dists, np.inf)
    nn_dist = np.min(dists, axis=1)
    sparse_cutoff = float(np.quantile(nn_dist, 0.85))

    pos_mask = residual > 0
    neg_mask = residual < 0
    directions = np.select([pos_mask, neg_mask], ["underestimated", "overestimated"], default="zero")
    group_counts = {
        "underestimated": int(np.count_nonzero(pos_mask)),
        "overestimated": int(np.count_nonzero(neg_mask)),
        "zero": int(np.count_nonzero(residual == 0)),
    }
    primitive_shifts, tail_counts = _tail_primitive_shifts(namespace, residual)

    active_columns: list[tuple[str, np.ndarray]] = []
    for f in formulas:
        try:
            active_columns.append((f["name"], features.feature_values(f, namespace, len(x))))
        except features.FORMULA_ERRORS:
            continue

    sse = float(np.sum(residual ** 2))
    top3_sse_share_pct = round(100.0 * float(np.sum(residual[hard] ** 2)) / sse) if sse > 0 else 0
    top3_sparse_count = sum(1 for idx in hard if nn_dist[idx] >= sparse_cutoff)

    signals = _residual_signal_correlations(namespace, x, residual, active_columns=active_columns)
    basis = np.column_stack([np.ones(len(x)), x - x.mean(axis=0)])
    probes = filter_valid_signals(signals, namespace, basis, reference)
    diagnostics = _prefix_diagnostics(y, residual, namespace, baseline, initial_count, hard, probes)
    fields = _case_fields(diagnostics["selected"], primitive_shifts, namespace, residual)
    top_cases = []
    for idx in hard:
        top_cases.append({
            "sample_index": int(rows[idx]["sample_index"]),
            "prefix_index": int(idx),
            "geometry": case_geometry(namespace, idx, fields),
            "observed_mm": round(float(y[idx]) * 1000.0, 2),
            "cluster_pred_mm": round(float(baseline["predicted_m"][idx]) * 1000.0, 2),
            "residual_mm": round(float(residual[idx]) * 1000.0, 2),
            "residual_direction": str(directions[idx]),
            "nearest_neighbor_dist_8d": round(float(nn_dist[idx]), 2),
            "is_sparse_in_prefix": bool(nn_dist[idx] >= sparse_cutoff),
            "ratios": _case_dimensionless_ratios(
                namespace, idx, residual_val=float(residual[idx]), observed_val=float(y[idx]),
            ),
            "key_primitives": {
                k: round(float(namespace[k][idx]), 3)
                for k in ("A_sec", "A_mod", "A_ds_shell", "A_drain", "A_tot", "B_bot", "d_us_min", "d_ds_perp", "Y_c_sec", "X_c_sec")
                if k in namespace
            },
        })

    return {
        "current_formulas": [{"name": f["name"], "expression": f["expression"]} for f in formulas],
        "history_feedback": list(history_feedback or ()),
        "cluster_rmse_mm": round(float(baseline["rmse_m"]) * 1000.0, 2),
        "cluster_mae_mm": round(float(baseline["mae_m"]) * 1000.0, 2),
        "cluster_nrmse": round(float(baseline["nrmse"]), 3),
        "cluster_nlpd": round(float(baseline["nlpd"]), 3),
        "prequential_rmse_mm": round(float(baseline["prequential"]["rmse_m"]) * 1000, 2) if baseline.get("prequential") else None,
        "prequential_nrmse": round(float(baseline["prequential"]["nrmse"]), 3) if baseline.get("prequential") else None,
        "map_score": round(float(baseline["map_score"]), 2) if "map_score" in baseline else None,
        "physical_signal_share_mean": round(float(baseline.get("physical_signal_share_mean", 0.0)), 2),
        "residual_ard_summary": _residual_ard_summary(baseline.get("length_scales")),
        "residual_group_counts": group_counts,
        "tail_group_counts": tail_counts,
        "top3_sse_share_pct": int(top3_sse_share_pct),
        "top3_sparse_count": int(top3_sparse_count),
        "top_residual_signals": signals,
        "diagnostics": diagnostics,
        "top_group_primitive_shifts": primitive_shifts,
        "top_residual_cases": top_cases,
    }


def _bottom_offset(namespace):
    offsets = (namespace["H_dam"] - namespace["h_drain"]
               - namespace["modulus_zone_height"] - namespace["secondary_height"])
    if np.allclose(offsets, offsets[0], rtol=0, atol=1e-6):
        return round(float(offsets[0]), 6)
    return None


def make_context(rows, x, y, namespace, active, baselines, *, target_responses=None, history_feedback=None,
                 initial_count=gp.INITIAL_COUNT, reference=None):
    targets = list(gp.RESPONSES if target_responses is None else target_responses)
    history = history_feedback or {}
    initial_count = min(initial_count, len(rows))
    return {
        "initial_count": initial_count,
        "dam_height_m": float(namespace["H_dam"][0]),
        "bottom_offset_m": _bottom_offset(namespace),
        "sample_count": len(rows), "response_unit": "mm",
        "residual_definition": "observed minus out-of-cluster Ward spatial CV prediction",
        "top_residual_case_limit": TOP_COUNT,
        "target_responses": targets,
        "unsafe_standalone_denominators": sorted(candidates.UNSAFE_STANDALONE_DENOMINATORS),
        "original_variable_units": {name: "m" if candidates.SYMBOL_UNITS[name] == 1 else "1"
                                    for name in gp.VARIABLES},
        "aliases": candidates.ALIAS_TO_CANONICAL,
        "primitive_catalog": primitives.PRIMITIVE_METADATA,
        "primitive_ranges": primitive_ranges(reference),
        "responses": {
            response: response_context(
                rows, x, y[:, j], namespace, active[response], baselines[response],
                history_feedback=history.get(response), response=response,
                initial_count=initial_count, reference=reference,
            )
            for j, response in enumerate(gp.RESPONSES)
        },
    }


def _online_anomaly_reasons(context: dict, resp: str) -> list[str]:
    """Return any online blind-window anomaly reasons for a response."""
    recent = (context.get("trigger") or {}).get("recent_online") or {}
    z_vals = (recent.get("z_scores") or {}).get(resp, [])
    rmse_pair = (recent.get("rmse_dynamic_vs_standard_m") or {}).get(resp)
    share_vals = (recent.get("physical_signal_shares") or {}).get(resp, [])
    has_active = bool((context.get("responses") or {}).get(resp, {}).get("current_formulas"))
    reasons = []
    if z_vals:
        max_abs_z = max(abs(z) for z in z_vals)
        if max_abs_z > ONLINE_Z_THRESHOLD:
            reasons.append(f"近 {len(z_vals)} 步盲测出现校准异常 (max |z| = {max_abs_z:.2f} > {ONLINE_Z_THRESHOLD:.1f})")
    if rmse_pair and rmse_pair[1] > 0 and rmse_pair[0] > rmse_pair[1] * ONLINE_RMSE_RATIO:
        ratio = rmse_pair[0] / rmse_pair[1]
        reasons.append(f"近窗盲测 RMSE 落后同构 8D 基线 ({ratio:.2f}x > {ONLINE_RMSE_RATIO:.2f}x)")
    if has_active and len(share_vals) >= ONLINE_TRIGGER_WINDOW and all(s < LOW_SHARE_PRUNE_THRESHOLD for s in share_vals):
        reasons.append(f"在役物理核近 {len(share_vals)} 步方差占比持续低于 {LOW_SHARE_PRUNE_THRESHOLD:.2f}，触发剪枝或替换评估")
    return reasons


def _format_trigger_note(context: dict, resp: str) -> str:
    """Format trigger provenance (milestone vs recent blind anomaly) for one target response."""
    trigger = context.get("trigger") or {}
    mode = trigger.get("mode", "milestones")
    recent = trigger.get("recent_online") or {}
    resp_indices = (recent.get("sample_indices_by_response") or {}).get(resp) or recent.get("sample_indices") or []
    reasons = []
    if mode != "anomaly" and context.get("sample_count") in TRIGGER_MILESTONES:
        reasons.append(f"到达里程碑节点 t={context['sample_count']}")
    reasons.extend(_online_anomaly_reasons(context, resp))
    win_str = f"（窗口样本 #{resp_indices[0]}–#{resp_indices[-1]}）" if resp_indices else ""
    if not reasons:
        return f"本轮为 `{mode}` 例行检查{win_str}。"
    return f"本轮由 `{mode}` 触发{win_str}。{'。'.join(reasons)}。"


def format_history_feedback(history: list[dict]) -> list[str]:
    if not history:
        return []
    lines = ["**历史公式反馈（前缀评分和已揭晓盲测分别记录）**"]
    labels = {"adopted": "曾采纳", "near_miss": "有误差改善的未采纳候选", "contrast": "对照试验"}
    check_labels = {
        "composite_gain": "综合 NRMSE 改善", "cluster_gain": "空间 NRMSE 改善",
        "prequential_gain": "前向 NRMSE 改善", "ana_loo_gain": "解析留一 NRMSE 改善",
        "explore_gain": "探索点 NRMSE 改善", "composite_gain_vs_8d": "相对 8D 的综合 NRMSE 改善",
        "delta_map": "MAP 增益", "delta_map_vs_8d": "相对 8D 的 MAP 增益",
        "cluster_nlpd_increase": "空间 NLPD 增幅", "prequential_nlpd_increase": "前向 NLPD 增幅",
        "ana_nlpd_gain": "解析留一 NLPD 改善", "physical_signal_share": "物理核占比",
        "physical_length_scales": "物理长度尺度", "prior_penalty_increase": "先验惩罚增幅",
        "optimizer_failures": "优化器失败次数",
    }

    def priority(trial):
        gain = trial["composite_gain"]
        return trial["adopted"], bool(trial["gate_passed"]), gain if gain is not None else -math.inf

    for example in history:
        state = "（现役）" if example["active"] else "（曾移出模型）" if example["previously_removed"] else ""
        lines.append(f"- `{example['formula_id'][:10]}` `{example['expression']}` · {labels[example['kind']]}{state}")
        for trial in sorted(example["trials"], key=priority, reverse=True)[:1]:
            before = ", ".join(f"`{expr}`" for expr in trial["before"]) or "8D 空特征组"
            action = {"add": "新增", "replace": "替换"}[trial["action"]]
            status = "采纳" if trial["adopted"] else "通过但未采纳" if trial["gate_passed"] else "未采纳"
            gains = []
            for key, label, spec in (("composite_gain", "综合 NRMSE 改善", "+.1%"),
                                     ("ana_loo_gain", "解析留一 NRMSE 改善", "+.1%"),
                                     ("delta_map", "ΔMAP", "+.3f")):
                if trial[key] is not None:
                    gains.append(f"{label} {trial[key]:{spec}}")
            summary = f"，{'、'.join(gains)}" if gains else ""
            lines.append(f"  - t={trial['t']}，以 {before} 为对照，{action}{status}{summary}。")
            failed = []
            for name, check in list(trial["failed_checks"].items())[:2]:
                percent = name.endswith("_gain") and name != "ana_nlpd_gain" or name in {"physical_signal_share", "composite_gain_vs_8d"}
                spec = ".2%" if percent else ".4g"
                value = check["value"]
                observed = ("缺失" if value is None else ", ".join(f"{v:.4g}" for v in value)
                            if isinstance(value, list) else f"{value:{spec}}")
                expected = f"{check['operator']} {check['threshold']:{spec}}"
                if check.get("expected_count") is not None:
                    expected += f"、共 {check['expected_count']} 维"
                failed.append(f"{check_labels.get(name, name)} {observed}，要求 {expected}")
            if failed:
                lines.append(f"    以下指标未过门槛。{'。'.join(failed)}。")
        online = example["online"]
        if online is not None:
            gain = online["rmse_gain_vs_8d"]
            rmse = "不可比较" if gain is None else f"{gain:+.1%}"
            lines.append(f"  - 对应特征组合的盲测 {online['count']} 点（#{online['first_sample']}–#{online['last_sample']}），"
                         f"相对同点 8D 的 RMSE 改善 {rmse}，NLPD 变化 {online['nlpd_increase_vs_8d']:+.3f}。")
        else:
            lines.append("  - 暂无该试验组合的配对盲测反馈。")
    return lines


def _rho(value):
    return "—" if value is None else f"{value:+.2f}"


def _signal_table(info, label):
    diag = info["diagnostics"]
    variables = diag["variables"]
    selected = diag["selected"]
    ranked = sorted((v["length_scale"], k) for k, v in variables.items() if v["length_scale"] is not None)
    lengths = "、".join(f"{k}={length:.2f}" for length, k in ranked[:2])
    top_n = len(info.get("top_residual_cases") or ())
    sparse_n = info.get("top3_sparse_count")
    sparse_text = f"（含 {sparse_n}/{top_n} 个前缀稀疏点）" if sparse_n is not None and top_n else ""
    lines = [
        f"最短两项 ARD 长度尺度为 {lengths or '未提供'}。留簇误差最大的三点占平方误差 "
        f"{info['top3_sse_share_pct']}%{sparse_text}。",
        "",
        "| 诊断量 | 初始响应 | 全体响应 | 留簇残差 | 去三点后留簇 | 前向残差 |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for name, item in ([(k, variables[k]) for k in selected] + [(p["expression"], p) for p in diag["probes"]]):
        cells = [_rho(item[k]) for k in ("rho_initial", "rho_response", "rho_cluster", "rho_cluster_trimmed", "rho_forward")]
        lines.append(f"| `{name}` | " + " | ".join(cells) + " |")
    lines.append("")
    if not diag["probes"]:
        total_probes = diag.get("probe_catalog_count")
        count_text = f"已检查全部 {total_probes} 个" if total_probes else "预设"
        lines.append(
            f"{count_text}无量纲比值均未达展示阈值（|ρ_留簇| < {MIN_RESIDUAL_SIGNAL_ABS_RHO:.2f}）"
            "或未通过合法性/在役去重检查。"
        )
    ranges = []
    for k in selected:
        bounds = variables[k]["recent_range"]
        if bounds:
            ranges.append(f"{k} {bounds[0]:.2f}–{bounds[1]:.2f}")
    if ranges:
        lines.append(f"近 {diag['recent_count']} 个新增点的范围为 " + "、".join(ranges)
                     + f"。前向相关使用 {diag['forward_count']} 个已验证点。")
    if groups := diag.get("grouped_trends"):
        items = [
            f"{g['target']} 在 {g['split']} 低/高组（{g['low_n']}/{g['high_n']} 点）内与 {label} 相关 "
            f"{_rho(g['low_rho'])} / {_rho(g['high_rho'])}"
            for g in groups
        ]
        lines.append(
            "初始点按 |ρ_初始| 最大的两项原始变量轮流中位平分（未控制其余变量，不能据此确定交互或幂次）："
            + "；".join(items) + "。"
        )
    for probe in diag["probes"]:
        if (rho := probe.get("max_active_rho")) is not None and abs(rho) >= ACTIVE_COLLINEARITY_WARN_RHO:
            lines.append(f"`{probe['expression']}` 与在役特征高度相关（{rho:+.2f}），注意信息重复。")
    return lines


def _case_table(label, info):
    online = info.get("online", {})
    cases = info.get("top_residual_cases") or ()
    examples = online.get("examples") or ()
    if cases:
        fields = list(cases[0]["geometry"])
    elif examples:
        fields = list(examples[0]["geometry"])
    else:
        return []
    rows = [
        (
            "留簇 #" + str(c["sample_index"]),
            "—",
            c["observed_mm"],
            f"{c['cluster_pred_mm']:.1f}",
            "—",
            c["residual_mm"],
            c["geometry"],
            online.get("cluster_material", "未记录"),
        )
        for c in cases[:1]
    ]
    for c in examples:
        dist = c.get("distance_8d")
        std = c.get("std_mm")
        prob = c.get("probability")
        rows.append((
            c["label"],
            f"{dist:.3f}" if dist is not None else "—",
            c["observed_mm"],
            f"{c['mean_mm']:.1f}±{std:.1f}" if std is not None else f"{c['mean_mm']:.1f}",
            f"{prob:.0%}" if prob is not None else "—",
            c["error_mm"],
            c["geometry"],
            c["material"],
        ))
    lines = [
        "",
        "| 响应 | 来源 | 距锚点 | FEM mm | 预测(±std) mm | P(可行) | 偏差 mm | "
        + " | ".join(fields) + " | 极值材料 |",
        "|---|---|---:|---:|---:|---:|---:|" + "---:|" * len(fields) + "---|",
    ]
    for source, dist_s, observed, pred_s, prob_s, residual, geo, material in rows:
        values = " | ".join(f"{geo[name]:.3f}" for name in fields)
        lines.append(
            f"| {label} | {source} | {dist_s} | {observed:.1f} | {pred_s} | {prob_s} | "
            f"{residual:+.1f} | {values} | {material} |"
        )
    return lines


def format_diagnostic_brief(context: dict) -> str:
    """Render the same prefix diagnostics for standalone, replay and GeoStudio requests."""
    n, start = context["sample_count"], context["initial_count"]
    lines = [
        f"本轮已揭晓 {start} 个初始样本和 {n - start} 个新增样本。坝高 {context['dam_height_m']:g} m。",
        "设计边界为 " + "，".join(f"x{i} [{lo:g},{hi:g}]" for i, (lo, hi) in enumerate(gp.BOUNDS.values(), 1)) + "。",
    ]
    if (offset := context["bottom_offset_m"]) is not None:
        lines.append(f"当前断面满足 H_dam − h_drain = {offset:g} m + x4 + x6。")
    if ranges := context.get("primitive_ranges"):
        catalog = context.get("primitive_catalog") or primitives.PRIMITIVE_METADATA
        lines.extend(["", "| 几何原语 | 单位 | 参考域范围 |", "|---|---|---:|"])
        for name, bounds in ranges.items():
            unit = (catalog.get(name) or {}).get("unit", "")
            lines.append(f"| `{name}` | {unit} | [{bounds[0]:.2f}, {bounds[1]:.2f}] |")
    lines.extend(["", "## 3. 分响应诊断线索"])
    names = ("坝顶最大沉降", "坝体最大沉降", "坝体最大水平位移")
    for response in context["target_responses"]:
        j = gp.RESPONSES.index(response)
        label = f"C{j + 1}"
        info = context["responses"][response]
        online = info.get("online", {})
        active = "、".join(f"`{f['expression']}`" for f in info["current_formulas"]) or "无"
        share = info.get("physical_signal_share_mean")
        share_text = f"（物理核方差占比 {share:.0%}）" if info["current_formulas"] and share is not None else ""
        preq = info["prequential_rmse_mm"]
        preq_count = info["diagnostics"]["prequential_count"]
        preq_text = f"{preq:.2f} mm（{preq_count} 点）" if preq is not None else "暂缺"
        lines.extend([
            "", f"### {label} {names[j]} `{response}` {online.get('constraint', '')}".rstrip(),
            f"在役公式 {active}{share_text}。留簇 RMSE {info['cluster_rmse_mm']:.2f} mm，前向 RMSE {preq_text}。",
        ])
        if context.get("trigger"):
            lines.append(_format_trigger_note(context, response))
        lines.extend(_signal_table(info, label))
        if online.get("summary"):
            lines.append(online["summary"])
        lines.extend(_case_table(label, info))
        if info.get("history_feedback"):
            lines.extend(format_history_feedback(info["history_feedback"][:3]))
    if context.get("history_lines"):
        lines.extend(["", *context["history_lines"]])
    return "\n".join(lines)


def render_prompt_text(context: dict) -> str:
    template = PROMPT_TEMPLATE.read_text(encoding="utf-8")
    if BRIEF_TOKEN in template:
        unsafe = context.get("unsafe_standalone_denominators") or sorted(candidates.UNSAFE_STANDALONE_DENOMINATORS)
        schema = json.dumps({key: [] for key in context["target_responses"]}, ensure_ascii=False)
        return (template.replace(DENOMINATOR_TOKEN, ", ".join(unsafe))
                .replace("{{RESPONSE_SCHEMA}}", schema)
                .replace(BRIEF_TOKEN, format_diagnostic_brief(context)))
    if CONTEXT_TOKEN in template:
        return template.replace(CONTEXT_TOKEN, json.dumps(context, ensure_ascii=False, indent=2, allow_nan=False))
    raise ValueError("evolution prompt must contain a diagnostic brief or context placeholder")


def render_request(path: Path, context: dict, *, signature: str, prompt_text: str | None = None) -> None:
    if prompt_text is None:
        prompt_text = render_prompt_text(context)
    write_json(path / "context.json", context)
    write_bytes(path / "prompt.md", prompt_text.encode("utf-8"))
    write_json(path / "request_manifest.json", {
        "schema_version": REQUEST_SCHEMA_VERSION, "stage": "feature_evolution", "sample_count": context["sample_count"],
        "signature": signature,
        "context_sha256": gp.canonical_sha256(context), "prompt_sha256": gp.file_sha256(path / "prompt.md"),
    })


def validate_reply(raw: bytes, x, namespace, active, *, scaling, target_responses: Sequence[str] | None = None,
                   allow_empty: bool = True):
    targets = tuple(gp.RESPONSES) if target_responses is None else tuple(target_responses)
    options = {response: [] for response in gp.RESPONSES}
    audit = {response: [] for response in gp.RESPONSES}
    try:
        reply = prompt_io.parse_llm_json(raw)
        if not isinstance(reply, dict) or set(reply) != set(targets):
            raise ValueError(f"reply must contain exactly the target response keys: {list(targets)}")
    except (UnicodeError, ValueError) as exc:
        return options, audit, str(exc)

    basis = np.column_stack([np.ones(len(x)), x - x.mean(axis=0)])
    for response in targets:
        rows = reply[response]
        if not isinstance(rows, list) or len(rows) > PROPOSAL_COUNT or (not allow_empty and len(rows) != PROPOSAL_COUNT):
            msg = f"expected 0 to {PROPOSAL_COUNT} candidate formulas" if allow_empty else f"expected exactly {PROPOSAL_COUNT} candidate formulas"
            audit[response].append({"status": "rejected", "reason": msg})
            continue
        if not rows:
            audit[response].append({"status": "abstained", "reason": "llm_returned_empty_list"})
            continue
        ref_namespace = scaling.namespace
        names = {item["name"] for item in active[response]}
        formula_ids = {archive.formula_id(item["expression"]) for item in active[response]}
        for position, proposed in enumerate(rows, 1):
            check = {
                "position": position,
                "name": proposed.get("name") if isinstance(proposed, dict) else None,
                "expression": proposed.get("expression") if isinstance(proposed, dict) and isinstance(proposed.get("expression"), str) else None,
            }
            try:
                feature, _ = candidates.validate_candidate(proposed, namespace, basis, ref_namespace=ref_namespace)
                column = np.asarray(feature["values"])
                if not np.isfinite(column.std()) or column.std() <= features.std_floor(column):
                    raise ValueError("candidate is near constant on the revealed prefix")
                if feature["name"] in names:
                    raise ValueError("candidate name duplicates an existing or proposed feature")
                key = archive.formula_id(feature["expression"])
                if key in formula_ids:
                    raise ValueError("candidate expression duplicates an active or proposed formula after alias normalization")
                formula = {field: feature[field] for field in features.FORMULA_FIELDS}
                column = scaling.transform(formula, column)
                if column.std() <= features.std_floor(column):
                    raise ValueError("scaled candidate is near constant on the revealed prefix")
                names.add(feature["name"])
                formula_ids.add(key)
                options[response].append((formula, column))
                check.update(status="valid", formula=formula, unit=feature["unit"],
                             reference_bounds=scaling.bounds(formula))
            except features.FORMULA_ERRORS as exc:
                check.update(status="rejected", reason=str(exc))
            audit[response].append(check)
    return options, audit, None


@dataclass(frozen=True)
class ApiSettings:
    provider: str
    url: str
    model: str
    style: str
    key_env: str
    timeout: float


def request_reply(path: Path, offline_file: Path | None, api: ApiSettings | None):
    """Use a saved reply, wait for an offline reply, or send one explicitly configured API request."""
    raw_path = path / "reply.json"
    call_path = path / "api_call.json"
    provider_path = path / "provider_response.json"
    if raw_path.is_file():
        return raw_path.read_bytes(), {"status": "reply_received", "source": "saved"}
    if offline_file is not None and offline_file.is_file():
        raw = offline_file.read_bytes()
        write_bytes(raw_path, raw)
        return raw, {"status": "reply_received", "source": "offline"}
    if call_path.is_file():
        call = gp.read_json(call_path)
        if call["status"] == "error":
            return None, {"status": "provider_error", "error": call["error"]}
        if not provider_path.is_file():
            return None, {"status": "awaiting_reply", "reason": "an earlier API call has no saved response"}
    elif api is None:
        return None, {"status": "awaiting_reply"}
    else:
        key = os.environ.get(api.key_env)
        if not key:
            raise ValueError(f"set {api.key_env} to use live feature proposals")
        prompt = (path / "prompt.md").read_text(encoding="utf-8")
        body = llm.request_body(api.model, prompt, api.style, {})
        call = {"status": "pending", "provider": api.provider, "model": api.model, "style": api.style,
                "endpoint": api.url, "request_sha256": gp.canonical_sha256(body)}
        # The marker prevents duplicate API requests during a resume.
        with call_path.open("x", encoding="utf-8") as stream:
            json.dump(call, stream, allow_nan=False)
        try:
            reply, http_status = llm.post_json(api.url, body, key, api.timeout)
            write_json(provider_path, reply)
            call["http_status"] = http_status
        except llm.APIError as exc:
            write_json(call_path, {**call, "status": "error", "error": str(exc)})
            return None, {"status": "provider_error", "error": str(exc)}
    try:
        answer, provider_id, usage, model = llm.extract_answer(gp.read_json(provider_path), call["style"])
    except llm.APIError as exc:
        write_json(call_path, {**call, "status": "error", "error": str(exc)})
        return None, {"status": "provider_error", "error": str(exc)}
    raw = answer.encode("utf-8")
    write_bytes(raw_path, raw)
    write_json(call_path, {**call, "status": "complete", "provider_id": provider_id,
                           "provider_model": model, "usage": usage})
    return raw, {"status": "reply_received", "source": "live"}
