"""Module 2 of DA-LCAF: Diagnostic LLM acquisition guidance, validation, and No-Harm audit.

Responsibilities:
- Low-frequency / anomaly trigger combining milestone cadence, consecutive infeasible streaks,
  best-feasible stagnation windows, surrogate uncertainty calibration (kappa_k / coverage),
  and upstream structural ``near_miss`` feature alerts, bounded by cooldown.
- Causal diagnostic brief and prompt rendering (``prompts/bo_acquisition_guidance.md``) with
  precomputed trajectory statistics, feasible-vs.-infeasible physical primitive contrasts,
  directional Spearman correlations, and surrogate health metrics.
- Dual-mode offline/online LLM reply handling reusing ``sequential_gp_feature_evolution.request_reply``
  and strict JSON + DC-GPL corridor AST + GeoStudio geometry seed validation.
- Stateful piBO exponent decay, candidate-level feasibility guardrail audit against unguided M1+M3,
  and automatic ``beta -> 0`` / neutral-weight fallback upon consecutive post-guidance failures.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field, replace
import math
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

from . import sequential_gp_acquisition as acq
from . import sequential_gp_feature_candidates as candidates
from . import sequential_gp_feature_evolution as evolution
from . import sequential_gp_model as gp
from . import sequential_gp_primitives as primitives
from . import sequential_gp_prompt as prompt_io


HERE = Path(__file__).resolve().parent
PROMPT_PATH = HERE / "prompts" / "bo_acquisition_guidance.md"

BO_GUIDANCE_SCHEMA_VERSION = 1
BO_REPLY_KEYS = frozenset({
    "schema_version",
    "corridor_rules",
    "mode_weights",
    "constraint_focus",
    "beta",
    "semantic_seeds",
    "overall_rationale",
})
CORRIDOR_RULE_KEYS = frozenset({
    "name",
    "expression",
    "direction",
    "quantile_cutoff",
    "physical_rationale",
})
SEED_KEYS = frozenset({"design", "rationale"})
MODE_NAMES = ("exploit", "boundary", "model")

MAX_CORRIDOR_RULES = 2
MAX_SEMANTIC_SEEDS = 3
MAX_BETA = 2.5
MIN_EXPLOIT_WEIGHT = 0.25
HARD_MIN_EXPLOIT_INPUT = 0.20

DEFAULT_MODE_WEIGHTS: dict[str, float] = {
    "exploit": 0.65,
    "boundary": 0.25,
    "model": 0.10,
}
DEFAULT_CONSTRAINT_FOCUS: dict[str, float] = {
    resp: 1.0 / len(gp.RESPONSES) for resp in gp.RESPONSES
}

_CONTRAST_EXPRESSIONS: tuple[tuple[str, str], ...] = (
    ("A_ds_shell / A_tot", "A_ds_shell / A_tot"),
    ("A_sec / A_tot", "A_sec / A_tot"),
    ("W_sec_mean / B_bot", "W_sec_mean / B_bot"),
    ("Y_c_sec / H_dam", "Y_c_sec / H_dam"),
    ("d_ds_perp / B_bot", "d_ds_perp / B_bot"),
)


@dataclass(frozen=True)
class BoTriggerConfig:
    """Configuration controlling low-frequency and anomaly-driven BO guidance calls."""

    mode: str = "anomaly_or_milestones"  # "milestones", "anomaly", "anomaly_or_milestones", "off"
    milestones: tuple[int, ...] = (20, 32, 44, 56)
    cooldown: int = 4
    infeasible_streak_trigger: int = 3
    stagnation_window: int = 5
    kappa_alert_threshold: float = 1.25
    coverage_alert_threshold: float = 0.85


@dataclass(frozen=True)
class NoHarmConfig:
    """Safety guardrail and automatic fallback thresholds for Module 2."""

    min_safe_pof: float = 0.35
    hard_min_pof: float = 0.20
    exploit_guard_threshold: float = 0.45
    max_guided_failures: int = 3
    lock_after_fallback: bool = False


@dataclass(frozen=True)
class GuidanceState:
    """Mutable-via-replace state tracking active Module 2 guidance, seeds, and audit history."""

    guidance: acq.AcquisitionGuidance = field(
        default_factory=lambda: acq.AcquisitionGuidance(
            corridor_rules=(),
            mode_weights=dict(DEFAULT_MODE_WEIGHTS),
            constraint_focus=dict(DEFAULT_CONSTRAINT_FOCUS),
            beta=0.0,
            step_age=0,
        )
    )
    semantic_seeds_unit: tuple[tuple[float, ...], ...] = ()
    last_triggered_count: int | None = None
    consecutive_guided_violations: int = 0
    fallback_count: int = 0
    fallback_locked: bool = False
    last_fallback_reason: str | None = None
    last_overall_rationale: str = ""
    audit_log: tuple[dict[str, Any], ...] = ()

    @property
    def semantic_seeds_array(self) -> np.ndarray | None:
        if not self.semantic_seeds_unit:
            return None
        return np.asarray(self.semantic_seeds_unit, dtype=float)


def neutral_guidance(*, step_age: int = 0) -> acq.AcquisitionGuidance:
    """Return neutral M1+M3 baseline guidance with corridor strength beta=0."""
    return acq.AcquisitionGuidance(
        corridor_rules=(),
        mode_weights=dict(DEFAULT_MODE_WEIGHTS),
        constraint_focus=dict(DEFAULT_CONSTRAINT_FOCUS),
        beta=0.0,
        step_age=step_age,
    )


def _trailing_infeasible_streak(feasible_flags: Sequence[bool] | np.ndarray) -> int:
    streak = 0
    for flag in reversed(list(feasible_flags)):
        if bool(flag):
            break
        streak += 1
    return streak


def _stagnation_steps(feasible_flags: Sequence[bool] | np.ndarray, costs: Sequence[float] | np.ndarray) -> int:
    feas_list = [bool(f) for f in feasible_flags]
    cost_list = [float(c) for c in costs]
    if len(feas_list) != len(cost_list):
        raise ValueError("feasible_flags and costs must have identical length")
    if len(cost_list) == 0:
        return 0
    best_cost = math.inf
    last_improve_idx: int | None = None
    for idx, (flag, val) in enumerate(zip(feas_list, cost_list)):
        if flag and math.isfinite(val) and val < best_cost - 1e-9:
            best_cost = val
            last_improve_idx = idx
    if last_improve_idx is None:
        return len(cost_list)
    return (len(cost_list) - 1) - last_improve_idx


def should_trigger_bo_guidance(
    *,
    sample_count: int,
    feasible_flags: Sequence[bool] | np.ndarray,
    costs: Sequence[float] | np.ndarray,
    surrogate_health: Mapping[str, Mapping[str, Any]] | None = None,
    new_near_miss: bool = False,
    tr_restarted: bool = False,
    last_triggered_count: int | None = None,
    fallback_locked: bool = False,
    config: BoTriggerConfig = BoTriggerConfig(),
) -> tuple[bool, list[str]]:
    """Decide whether Module 2 should query the LLM at the current causal step.

    Only evaluates data strictly up to ``sample_count`` and enforces cooldown so LLM
    guidance acts strategically rather than every iteration. An SCBO trust-region
    restart bypasses cooldown so the LLM can immediately propose cross-basin escapes.
    """
    if fallback_locked or config.mode == "off":
        return False, []
    valid_modes = {"milestones", "anomaly", "anomaly_or_milestones", "off"}
    if config.mode not in valid_modes:
        raise ValueError(f"unsupported trigger mode: {config.mode}")

    in_cooldown = (
        last_triggered_count is not None
        and (sample_count - int(last_triggered_count)) < config.cooldown
    )
    escape_trigger = bool(tr_restarted) and config.mode in {"anomaly", "anomaly_or_milestones"}
    if in_cooldown and not escape_trigger:
        return False, []

    reasons: list[str] = []
    if escape_trigger:
        reasons.append("tr_restart_basin_escape")
    if config.mode in {"milestones", "anomaly_or_milestones"} and sample_count in set(config.milestones):
        reasons.append(f"milestone:{sample_count}")

    if config.mode in {"anomaly", "anomaly_or_milestones"}:
        streak = _trailing_infeasible_streak(feasible_flags)
        if streak >= config.infeasible_streak_trigger:
            reasons.append(f"infeasible_streak:{streak}")

        stagnation = _stagnation_steps(feasible_flags, costs)
        if stagnation >= config.stagnation_window:
            prefix = "no_feasible" if not any(bool(f) for f in feasible_flags) else "stagnation"
            reasons.append(f"{prefix}:{stagnation}")

        if surrogate_health:
            for resp in gp.RESPONSES:
                metrics = surrogate_health.get(resp, {})
                kappa = metrics.get("kappa")
                if kappa is not None and math.isfinite(float(kappa)) and float(kappa) >= config.kappa_alert_threshold:
                    reasons.append(f"kappa_alert:{resp}={float(kappa):.3f}")
                cov = metrics.get("empirical_coverage_95", metrics.get("coverage"))
                if cov is not None and math.isfinite(float(cov)) and float(cov) <= config.coverage_alert_threshold:
                    reasons.append(f"coverage_alert:{resp}={float(cov):.3f}")

        if new_near_miss:
            reasons.append("new_near_miss")

    return bool(reasons), reasons


def _eval_derived_primitives(train_namespace: Mapping[str, np.ndarray], n_rows: int) -> dict[str, np.ndarray]:
    """Compute base primitives plus select normalized cross-section ratios for contrast."""
    combined = {k: np.asarray(v, dtype=float) for k, v in train_namespace.items()}
    if not combined or n_rows == 0:
        return combined
    evaluator = primitives.SafeFormulaEvaluator(tuple(combined), min_std=0.0, min_abs_denom=1e-12)
    for label, expr in _CONTRAST_EXPRESSIONS:
        res = evaluator.evaluate(label.replace(" ", "_"), expr, combined, n_rows)
        if res.is_valid and res.values is not None:
            combined[label] = res.values
    return combined


_SKIP_CONTRAST_SYMBOLS = frozenset({"H_dam", "d_ds_perp", *(f"x{i}" for i in range(1, 9))})


def _compute_primitive_contrast(
    ns: Mapping[str, np.ndarray],
    feasible_mask: np.ndarray,
    *,
    top_k: int = 10,
) -> list[dict[str, Any]]:
    """Rank physical primitives and safe ratios differentiating feasible vs. infeasible designs."""
    if not np.any(feasible_mask) or not np.any(~feasible_mask):
        return []
    rows: list[dict[str, Any]] = []
    for name, values in ns.items():
        if name in _SKIP_CONTRAST_SYMBOLS or not name:
            continue
        arr = np.asarray(values, dtype=float)
        if arr.ndim != 1 or not np.all(np.isfinite(arr)):
            continue
        feas_vals = arr[feasible_mask]
        inf_vals = arr[~feasible_mask]
        f_med = float(np.median(feas_vals))
        i_med = float(np.median(inf_vals))
        f_q25, f_q75 = [float(v) for v in np.quantile(feas_vals, [0.25, 0.75])]
        pooled_iqr = float(np.quantile(arr, 0.75) - np.quantile(arr, 0.25))
        scale = max(pooled_iqr, abs(float(np.median(arr))) * 1e-3, 1e-9)
        shift = (f_med - i_med) / scale
        rows.append({
            "primitive": name,
            "feasible_q25": round(f_q25, 4),
            "feasible_median": round(f_med, 4),
            "feasible_q75": round(f_q75, 4),
            "infeasible_median": round(i_med, 4),
            "standardized_shift": round(shift, 3),
            "direction_hint": "higher_in_feasible" if shift >= 0.0 else "lower_in_feasible",
        })
    rows.sort(key=lambda item: abs(float(item["standardized_shift"])), reverse=True)
    return rows[:top_k]


def _compute_constraint_correlations(
    ns: Mapping[str, np.ndarray],
    responses: Mapping[str, np.ndarray],
    *,
    top_k: int = 4,
) -> dict[str, list[dict[str, Any]]]:
    """Compute top Spearman correlations between each DC-GPL primitive and each response."""
    out: dict[str, list[dict[str, Any]]] = {}
    candidate_names = [
        name for name in sorted(ns)
        if name not in _SKIP_CONTRAST_SYMBOLS and "/" not in name
    ]
    for resp in gp.RESPONSES:
        y = np.asarray(responses[resp], dtype=float)
        cues: list[dict[str, Any]] = []
        for name in candidate_names:
            x = np.asarray(ns[name], dtype=float)
            if len(x) != len(y) or np.std(x) <= 1e-12:
                continue
            rho = evolution._spearman_corr(x, y)
            if rho is None or not math.isfinite(rho):
                continue
            cues.append({
                "primitive": name,
                "spearman_rho_with_response": round(float(rho), 3),
                "safer_direction": "higher_safer" if rho < 0.0 else "lower_safer",
            })
        cues.sort(key=lambda item: abs(float(item["spearman_rho_with_response"])), reverse=True)
        out[resp] = cues[:top_k]
    return out


def _compute_frontier_diagnostics(
    x_arr: np.ndarray,
    resp_arrays: Mapping[str, np.ndarray],
    cost_arr: np.ndarray,
    feas_arr: np.ndarray,
    ns_extended: Mapping[str, np.ndarray],
    train_namespace: Mapping[str, np.ndarray],
    *,
    best_cost: float | None,
    best_pos: int | None = None,
    cost_band_ratio: float = acq.DEFAULT_COST_BAND_RATIO,
    min_contrast_samples: int = 6,
) -> tuple[dict[str, Any] | None, list[dict[str, Any]], dict[str, list[dict[str, Any]]]]:
    """Compute feasible-vs-infeasible contrasts and correlations on the active low-cost frontier."""
    if best_cost is None or not math.isfinite(best_cost) or float(best_cost) <= 0.0:
        return None, [], {}

    ratio = float(cost_band_ratio)
    frontier_ceiling = float(best_cost) * ratio
    strict_band = cost_arr <= frontier_ceiling
    in_band_feas = strict_band & feas_arr

    feas_ranges: dict[str, dict[str, float]] = {}
    if np.any(in_band_feas):
        x_band_feas = x_arr[in_band_feas]
        for j, var in enumerate(gp.VARIABLES):
            col = x_band_feas[:, j]
            feas_ranges[var] = {
                "min": round(float(np.min(col)), 4),
                "median": round(float(np.median(col)), 4),
                "max": round(float(np.max(col)), 4),
            }

    contrast_mask: np.ndarray | None = None
    contrast_basis = "insufficient_in_band_pairs"
    for cand_ratio in dict.fromkeys((ratio, max(ratio, 1.10), max(ratio, 1.15))):
        mask = cost_arr <= float(best_cost) * cand_ratio
        if int(np.sum(mask & feas_arr)) >= 2 and int(np.sum(mask & ~feas_arr)) >= 2:
            contrast_mask = mask
            contrast_basis = f"cost<={cand_ratio:.2f}x_best"
            break

    frontier_contrast: list[dict[str, Any]] = []
    frontier_cues: dict[str, list[dict[str, Any]]] = {}
    if contrast_mask is not None:
        ns_sub = {k: v[contrast_mask] for k, v in ns_extended.items()}
        frontier_contrast = _compute_primitive_contrast(ns_sub, feas_arr[contrast_mask], top_k=10)
        if best_pos is not None:
            for row in frontier_contrast:
                prim = row["primitive"]
                if prim in ns_extended:
                    row["incumbent_val"] = round(float(ns_extended[prim][best_pos]), 4)
        if int(np.sum(contrast_mask)) >= min_contrast_samples:
            ns_train_sub = {k: v[contrast_mask] for k, v in train_namespace.items()}
            resp_sub = {r: resp_arrays[r][contrast_mask] for r in gp.RESPONSES}
            frontier_cues = _compute_constraint_correlations(ns_train_sub, resp_sub, top_k=4)

    frontier_summary = {
        "cost_band_ratio": round(ratio, 4),
        "frontier_cost_ceiling": round(frontier_ceiling, 2),
        "seed_cost_ceiling": round(frontier_ceiling, 2),
        "in_band_total": int(np.sum(strict_band)),
        "in_band_feasible": int(np.sum(in_band_feas)),
        "in_band_infeasible": int(np.sum(strict_band & ~feas_arr)),
        "contrast_basis": contrast_basis,
        "frontier_feasible_design_ranges": feas_ranges,
    }
    return frontier_summary, frontier_contrast, frontier_cues


def make_bo_context(
    *,
    sample_count: int,
    x_phys: np.ndarray,
    responses: Mapping[str, np.ndarray],
    costs: np.ndarray,
    feasible_flags: np.ndarray,
    train_namespace: Mapping[str, np.ndarray],
    trigger_reasons: Sequence[str] = (),
    constraint_limits: Mapping[str, float] = acq.DEFAULT_CONSTRAINT_LIMITS,
    strict_constraints: frozenset[str] = frozenset(),
    cost_weights: Mapping[str, float] = acq.DEFAULT_COST_WEIGHTS,
    surrogate_health: Mapping[str, Mapping[str, Any]] | None = None,
    recent_window: int = 8,
    near_miss_notes: Sequence[str] = (),
    current_guidance: acq.AcquisitionGuidance | None = None,
    guidance_history_notes: Sequence[str] = (),
    tr_restarted: bool = False,
) -> dict[str, Any]:
    """Build causal JSON-serializable diagnostic context strictly from prefix observations."""
    x_arr = np.atleast_2d(np.asarray(x_phys, dtype=float))
    cost_arr = np.asarray(costs, dtype=float)
    feas_arr = np.asarray(feasible_flags, dtype=bool)
    n = int(sample_count)
    if len(x_arr) != n or len(cost_arr) != n or len(feas_arr) != n:
        raise ValueError("sample_count must match leading length of x_phys, costs, and feasible_flags")

    resp_arrays = {r: np.asarray(responses[r], dtype=float) for r in gp.RESPONSES}
    for r, arr in resp_arrays.items():
        if len(arr) != n:
            raise ValueError(f"response {r} length {len(arr)} != sample_count {n}")

    feas_indices = np.where(feas_arr)[0]
    if len(feas_indices) > 0:
        best_pos = int(feas_indices[int(np.argmin(cost_arr[feas_indices]))])
        best_cost: float | None = float(cost_arr[best_pos])
        best_design: dict[str, float] | None = {
            var: round(float(x_arr[best_pos, j]), 4)
            for j, var in enumerate(gp.VARIABLES)
        }
        best_margins_mm = {
            r: round((float(constraint_limits[r]) - float(resp_arrays[r][best_pos])) * 1000.0, 2)
            for r in gp.RESPONSES
        }
    else:
        best_pos = None
        best_cost = None
        best_design = None
        best_margins_mm = {}

    win = min(max(1, int(recent_window)), n)
    recent_slice = slice(n - win, n)
    overall_viol: dict[str, int] = {}
    recent_viol: dict[str, int] = {}
    recent_excess_mm: dict[str, float] = {}
    for r in gp.RESPONSES:
        limit = float(constraint_limits[r])
        y_all = resp_arrays[r]
        y_rec = y_all[recent_slice]
        violation_mask = y_all >= limit if r in strict_constraints else y_all > limit
        overall_viol[r] = int(np.sum(violation_mask))
        rec_mask = violation_mask[recent_slice]
        recent_viol[r] = int(np.sum(rec_mask))
        recent_excess_mm[r] = (
            round(float(np.mean((y_rec[rec_mask] - limit) * 1000.0)), 2)
            if np.any(rec_mask) else 0.0
        )

    guide = current_guidance or neutral_guidance()
    ns_extended = _eval_derived_primitives(train_namespace, n)
    contrast_rows = _compute_primitive_contrast(ns_extended, feas_arr, top_k=10)
    spearman_cues = _compute_constraint_correlations(train_namespace, resp_arrays, top_k=4)
    frontier_summary, frontier_contrast, frontier_cues = _compute_frontier_diagnostics(
        x_arr,
        resp_arrays,
        cost_arr,
        feas_arr,
        ns_extended,
        train_namespace,
        best_cost=best_cost,
        best_pos=best_pos,
        cost_band_ratio=float(guide.cost_band_ratio),
    )

    health_clean: dict[str, dict[str, Any]] = {}
    raw_health = surrogate_health or {}
    for r in gp.RESPONSES:
        item = dict(raw_health.get(r, {}))
        health_clean[r] = {
            "kappa": round(float(item["kappa"]), 3) if item.get("kappa") is not None else 1.0,
            "empirical_coverage_95": (
                round(float(item.get("empirical_coverage_95", item.get("coverage"))), 3)
                if item.get("empirical_coverage_95", item.get("coverage")) is not None
                else None
            ),
            "clust8_nrmse": (
                round(float(item["clust8_nrmse"]), 4) if item.get("clust8_nrmse") is not None else None
            ),
            "physical_signal_share": (
                round(float(item["physical_signal_share"]), 3)
                if item.get("physical_signal_share") is not None
                else None
            ),
            "active_features": list(item.get("active_features", ())),
            "ard_focused_vars": list(item.get("ard_focused_vars", ())),
            "ard_relaxed_vars": list(item.get("ard_relaxed_vars", ())),
            "near_miss_notes": list(item.get("near_miss_notes", ())),
        }

    active_guide_summary = {
        "beta": round(float(guide.beta), 3),
        "step_age": int(guide.step_age),
        "effective_beta": round(float(guide.effective_beta), 3),
        "mode_weights": {k: round(float(v), 3) for k, v in guide.mode_weights.items()},
        "constraint_focus": {k: round(float(v), 3) for k, v in guide.constraint_focus.items()},
        "corridor_rules": [
            {
                "name": rule.name,
                "expression": rule.expression,
                "direction": rule.direction,
                "threshold": round(float(rule.threshold), 4),
            }
            for rule in guide.corridor_rules
        ],
    }

    context: dict[str, Any] = {
        "schema_version": BO_GUIDANCE_SCHEMA_VERSION,
        "sample_count": n,
        "trigger_reasons": list(trigger_reasons),
        "basin_escape_mode": bool(tr_restarted),
        "constraint_limits": {
            r: {"limit": float(constraint_limits[r]), "direction": "<" if r in strict_constraints else "<="}
            for r in gp.RESPONSES
        },
        "cost_weights": dict(cost_weights),
        "trajectory_summary": {
            "sample_count": n,
            "feasible_count": int(len(feas_indices)),
            "feasible_rate": round(float(len(feas_indices)) / max(1, n), 3),
            "best_feasible_index": best_pos,
            "best_feasible_cost": round(best_cost, 2) if best_cost is not None else None,
            "best_feasible_design": best_design,
            "best_feasible_margins_mm": best_margins_mm,
            "recent_window": win,
            "recent_feasible_count": int(np.sum(feas_arr[recent_slice])),
            "infeasible_streak": _trailing_infeasible_streak(feas_arr.tolist()),
            "stagnation_steps": _stagnation_steps(feas_arr.tolist(), cost_arr.tolist()),
            "overall_violation_counts": overall_viol,
            "recent_violation_counts": recent_viol,
            "recent_mean_excess_mm": recent_excess_mm,
        },
        "surrogate_health": health_clean,
        "frontier_summary": frontier_summary,
        "frontier_contrast_table": frontier_contrast,
        "frontier_constraint_cues": frontier_cues,
        "primitive_contrast_table": contrast_rows,
        "constraint_signal_cues": spearman_cues,
        "near_miss_notes": list(near_miss_notes),
        "current_guidance": active_guide_summary,
        "guidance_history_notes": list(guidance_history_notes),
    }
    context["context_sha256"] = prompt_io.digest(prompt_io.canonical_json(context))
    return context


def format_bo_diagnostic_brief(context: Mapping[str, Any]) -> str:
    """Format causal diagnostic context as compact structured Markdown for LLM consumption."""
    traj = context["trajectory_summary"]
    lines: list[str] = []

    lines.append("### Trigger & Trajectory Summary")
    reasons = ", ".join(context.get("trigger_reasons", ())) or "manual_or_unspecified"
    best_cost = traj["best_feasible_cost"]
    best_cost_str = f"{best_cost:,.2f}" if best_cost is not None else "None"
    lines.append(
        f"- **Observations**: {traj['sample_count']} total | {traj['feasible_count']} feasible "
        f"({traj['feasible_rate']:.1%}) | Trigger reasons: `{reasons}`"
    )
    lines.append(
        f"- **Recent window (last {traj['recent_window']})**: "
        f"{traj['recent_feasible_count']}/{traj['recent_window']} feasible | "
        f"Trailing infeasible streak: `{traj['infeasible_streak']}` | "
        f"Stagnation since best feasible: `{traj['stagnation_steps']}`"
    )
    lines.append(f"- **Incumbent best feasible cost**: `{best_cost_str}`")
    if traj["best_feasible_margins_mm"]:
        margin_parts = [f"{r}: {v:+.1f} mm" for r, v in traj["best_feasible_margins_mm"].items()]
        lines.append(f"- **Incumbent safety margins (limit - y)**: " + "; ".join(margin_parts))
    if traj["best_feasible_design"]:
        design_parts = [f"{k}={v}" for k, v in traj["best_feasible_design"].items()]
        lines.append("- **Incumbent design**: " + ", ".join(design_parts))

    basin_escape = bool(context.get("basin_escape_mode"))
    if basin_escape:
        lines.append("")
        lines.append("### BASIN ESCAPE MODE ACTIVE (SCBO Trust-Region Restarted)")
        lines.append(
            "- **Diagnosis**: Local SCBO trust-region refinement reached its minimum radius without "
            "improving the incumbent and just restarted. The current structural layout around the "
            "incumbent is locally exhausted."
        )
        lines.append(
            "- **Action required**: Do **NOT** make small local tweaks around the incumbent or lock "
            "search into the incumbent's basin. Prefer `corridor_rules: []` with `beta: 0.0` (or at "
            "most one broad global safety rule), and propose `2–3` **structurally distinct cross-basin "
            "semantic_seeds** that substantially change layout combinations (e.g., `secondary_top_width`, "
            "`modulus_zone_height`, `secondary_right_slope_distance`, `downstream_slope`) away from the "
            "incumbent while remaining below the seed cost ceiling."
        )

    lines.append("")
    lines.append("| Constraint | Overall Violations | Recent Violations | Recent Mean Excess (mm) |")
    lines.append("|---|---:|---:|---:|")
    for r in gp.RESPONSES:
        lines.append(
            f"| `{r}` | {traj['overall_violation_counts'][r]} | "
            f"{traj['recent_violation_counts'][r]} | {traj['recent_mean_excess_mm'][r]:.2f} |"
        )

    lines.append("")
    lines.append("### Surrogate Health & Structural Near-Miss Signals")
    lines.append("| Response | kappa_k | 95% Cov | Clust-8 NRMSE | Phys Share | Active Features | ARD Focused / Relaxed |")
    lines.append("|---|---:|---:|---:|---:|---|---|")
    health = context["surrogate_health"]
    for r in gp.RESPONSES:
        h = health[r]
        cov_s = f"{h['empirical_coverage_95']:.2f}" if h["empirical_coverage_95"] is not None else "N/A"
        nrmse_s = f"{h['clust8_nrmse']:.3f}" if h["clust8_nrmse"] is not None else "N/A"
        share_s = f"{h['physical_signal_share']:.2f}" if h["physical_signal_share"] is not None else "N/A"
        feats = ", ".join(h["active_features"]) or "none (pure Matérn-5/2)"
        foc = ", ".join(h["ard_focused_vars"]) or "-"
        rel = ", ".join(h["ard_relaxed_vars"]) or "-"
        lines.append(f"| `{r}` | {h['kappa']:.2f} | {cov_s} | {nrmse_s} | {share_s} | {feats} | {foc} / {rel} |")

    near_misses = list(context.get("near_miss_notes", ()))
    for r in gp.RESPONSES:
        for note in health[r].get("near_miss_notes", ()):
            near_misses.append(f"{r}: {note}")
    if near_misses:
        lines.append("- **Near-miss warnings**: " + " | ".join(near_misses))

    frontier = context.get("frontier_summary")
    if frontier:
        lines.append("")
        lines.append("### Low-Cost Frontier Summary & Local Contrast (Primary Guidance Basis)")
        seed_ceil = frontier.get("seed_cost_ceiling", frontier["frontier_cost_ceiling"])
        lines.append(
            f"- **Active frontier calibration band (`{frontier['cost_band_ratio']:.2f}x` incumbent)**: "
            f"`{frontier['frontier_cost_ceiling']:,.2f}` | In-band observations: "
            f"{frontier['in_band_feasible']}/{frontier['in_band_total']} feasible "
            f"({frontier['in_band_infeasible']} infeasible) | Contrast subset: `{frontier['contrast_basis']}`"
        )
        if basin_escape:
            lines.append(
                "- **Calibration & seed guidance (Basin Escape Override)**: `corridor_rules` are "
                "calibrated on the global feasible reference domain; avoid rules that pin search to "
                "the exhausted incumbent basin above. Propose 2–3 cross-basin `semantic_seeds` with "
                f"distinct cross-section layouts below `{seed_ceil:,.2f}`."
            )
        else:
            lines.append(
                "- **Calibration & seed guidance**: `corridor_rules` cutoffs are calibrated on the global "
                "feasible reference domain (avoiding local-basin lock-in); use the frontier table above as "
                "diagnostic context. For `semantic_seeds`, propose 1–2 physically coherent designs below "
                f"`{seed_ceil:,.2f}` whenever stagnation or an infeasible streak occurs."
            )
        feas_ranges = frontier.get("frontier_feasible_design_ranges") or {}
        if feas_ranges:
            range_str = ", ".join(
                f"{var}={vals['median']} [{vals['min']}..{vals['max']}]"
                for var, vals in feas_ranges.items()
            )
            lines.append(f"- **Frontier feasible parameter medians [min..max]**: {range_str}")

    frontier_contrast = context.get("frontier_contrast_table") or ()
    if frontier_contrast:
        lines.append("")
        lines.append("| Frontier Primitive / Ratio | Incumbent | Feasible Q25 | Feasible Med | Feasible Q75 | Infeasible Med | Std Shift | Hint |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---|")
        for row in frontier_contrast:
            inc_val = row.get("incumbent_val", "-")
            lines.append(
                f"| `{row['primitive']}` | {inc_val} | {row['feasible_q25']} | {row['feasible_median']} | "
                f"{row['feasible_q75']} | {row['infeasible_median']} | "
                f"{row['standardized_shift']:+.2f} | `{row['direction_hint']}` |"
            )

    frontier_cues = context.get("frontier_constraint_cues") or {}
    if frontier_cues:
        lines.append("")
        lines.append("#### Frontier-Band Physical Correlations (Spearman rho)")
        for r in gp.RESPONSES:
            items = frontier_cues.get(r, ())
            cue_str = ", ".join(
                f"`{it['primitive']}` (rho={it['spearman_rho_with_response']:+.2f}, {it['safer_direction']})"
                for it in items
            ) or "none"
            lines.append(f"- `{r}`: {cue_str}")

    contrast = context.get("primitive_contrast_table", ())
    if contrast:
        lines.append("")
        lines.append("### Global Feasible vs. Infeasible Physical Contrast (Full-History Reference)")
        lines.append("| Primitive / Ratio | Feasible Q25 | Feasible Med | Feasible Q75 | Infeasible Med | Std Shift | Hint |")
        lines.append("|---|---:|---:|---:|---:|---:|---|")
        for row in contrast:
            lines.append(
                f"| `{row['primitive']}` | {row['feasible_q25']} | {row['feasible_median']} | "
                f"{row['feasible_q75']} | {row['infeasible_median']} | "
                f"{row['standardized_shift']:+.2f} | `{row['direction_hint']}` |"
            )

    lines.append("")
    lines.append("### Top Physical Correlations With Responses (Spearman rho)")
    cues = context.get("constraint_signal_cues", {})
    for r in gp.RESPONSES:
        items = cues.get(r, ())
        cue_str = ", ".join(
            f"`{it['primitive']}` (rho={it['spearman_rho_with_response']:+.2f}, {it['safer_direction']})"
            for it in items
        ) or "none"
        lines.append(f"- `{r}`: {cue_str}")

    lines.append("")
    lines.append("### Active Acquisition Guidance & Audit History")
    cur = context["current_guidance"]
    lines.append(
        f"- Current `beta={cur['beta']}`, `step_age={cur['step_age']}`, "
        f"`effective_beta={cur['effective_beta']}` | "
        f"`mode_weights={cur['mode_weights']}` | `constraint_focus={cur['constraint_focus']}`"
    )
    if cur["corridor_rules"]:
        rule_desc = "; ".join(
            f"{it['name']}: `{it['expression']}` ({it['direction']}, thr={it['threshold']})"
            for it in cur["corridor_rules"]
        )
        lines.append(f"- Active corridors: {rule_desc}")
    else:
        lines.append("- Active corridors: none")
    for note in context.get("guidance_history_notes", ()):
        lines.append(f"- Audit note: {note}")

    return "\n".join(lines)


def render_bo_request(
    request_dir: Path,
    context: Mapping[str, Any],
    *,
    prompt_template_path: Path = PROMPT_PATH,
    signature: Mapping[str, Any] | None = None,
) -> dict[str, Path]:
    """Render context, prompt, and SHA-256 request manifest atomically inside ``request_dir``."""
    request_dir = Path(request_dir)
    template_bytes = prompt_template_path.read_bytes()
    template = template_bytes.decode("utf-8-sig")
    brief = format_bo_diagnostic_brief(context)
    unsafe_list = ", ".join(sorted(candidates.UNSAFE_STANDALONE_DENOMINATORS))
    limits = context.get("constraint_limits") or {
        r: {"limit": limit, "direction": "<="} for r, limit in acq.DEFAULT_CONSTRAINT_LIMITS.items()
    }
    constraint_text = "\n".join(
        f"{i}. C{i} {r} {limits[r]['direction']} {limits[r]['limit']:g} m"
        for i, r in enumerate(gp.RESPONSES, 1)
    )
    cost_expression = " + ".join(
        f"{price:g}*{area}" for area, price in context.get("cost_weights", acq.DEFAULT_COST_WEIGHTS).items()
    )
    prompt_text = (
        template
        .replace("{{BO_DIAGNOSTIC_BRIEF}}", brief)
        .replace("{{BO_COST_EXPRESSION}}", cost_expression)
        .replace("{{BO_CONSTRAINTS}}", constraint_text)
        .replace("{{UNSAFE_DENOMINATORS}}", unsafe_list)
    )
    prompt_bytes = prompt_text.encode("utf-8")

    context_path = request_dir / "context.json"
    prompt_path = request_dir / "prompt.md"
    manifest_path = request_dir / "request_manifest.json"

    evolution.write_json(context_path, dict(context))
    evolution.write_bytes(prompt_path, prompt_bytes)

    manifest = {
        "schema_version": BO_GUIDANCE_SCHEMA_VERSION,
        "sample_count": int(context["sample_count"]),
        "context_sha256": context["context_sha256"],
        "prompt_template_sha256": prompt_io.digest(template_bytes),
        "prompt_sha256": prompt_io.digest(prompt_bytes),
        "signature": dict(signature or {}),
    }
    evolution.write_json(manifest_path, manifest)
    return {
        "context": context_path,
        "prompt": prompt_path,
        "manifest": manifest_path,
    }


def request_bo_reply(
    request_dir: Path,
    *,
    offline_file: Path | None = None,
    api: evolution.ApiSettings | None = None,
) -> tuple[bytes | None, dict[str, Any]]:
    """Obtain an LLM reply via offline replay file or live API endpoint."""
    return evolution.request_reply(Path(request_dir), offline_file, api)


def _normalize_mode_weights(raw_weights: object, audit_notes: list[str]) -> dict[str, float]:
    values = prompt_io.named_numbers(raw_weights, MODE_NAMES, "mode_weights", unit=True)
    cleaned = {k: max(0.0, float(values[k])) for k in MODE_NAMES}
    total = sum(cleaned.values())
    if total <= 0.0:
        raise ValueError("mode_weights sum must be positive")
    normed = {k: v / total for k, v in cleaned.items()}
    if normed["exploit"] < HARD_MIN_EXPLOIT_INPUT:
        raise ValueError(
            f"mode_weights/exploit ({normed['exploit']:.3f}) below hard floor {HARD_MIN_EXPLOIT_INPUT}"
        )
    if normed["exploit"] < MIN_EXPLOIT_WEIGHT:
        rem = 1.0 - MIN_EXPLOIT_WEIGHT
        other = normed["boundary"] + normed["model"]
        normed["exploit"] = MIN_EXPLOIT_WEIGHT
        if other > 0.0:
            normed["boundary"] = rem * normed["boundary"] / other
            normed["model"] = rem * normed["model"] / other
        else:
            normed["boundary"] = rem
            normed["model"] = 0.0
        audit_notes.append("lifted_exploit_weight_to_0.25_floor")
    return normed


def _normalize_constraint_focus(raw_focus: object) -> dict[str, float]:
    values = prompt_io.named_numbers(raw_focus, tuple(gp.RESPONSES), "constraint_focus", positive=True)
    total = sum(float(values[r]) for r in gp.RESPONSES)
    return {r: float(values[r]) / total for r in gp.RESPONSES}


def _validate_semantic_seeds(
    raw_seeds: object,
    geometry_eval: acq.GeometryEvaluator,
    *,
    best_feasible_cost: float | None = None,
    cost_band_ratio: float = acq.DEFAULT_COST_BAND_RATIO,
    cost_weights: Mapping[str, float] = acq.DEFAULT_COST_WEIGHTS,
) -> tuple[np.ndarray, list[dict[str, Any]], list[dict[str, Any]]]:
    if not isinstance(raw_seeds, list):
        raise ValueError("semantic_seeds must be a list")

    candidate_phys: list[list[float]] = []
    candidate_meta: list[dict[str, Any]] = []
    rejected: list[dict[str, Any]] = []

    for idx, entry in enumerate(raw_seeds[:MAX_SEMANTIC_SEEDS]):
        try:
            item = prompt_io.exact_keys(entry, set(SEED_KEYS), f"semantic_seeds[{idx}]")
            rationale = prompt_io.nonempty_string(item["rationale"], f"semantic_seeds[{idx}]/rationale")
            design = prompt_io.named_numbers(item["design"], tuple(gp.VARIABLES), f"semantic_seeds[{idx}]/design")
            row: list[float] = []
            for var in gp.VARIABLES:
                lo, hi = gp.BOUNDS[var]
                val = float(design[var])
                if not lo - 1e-9 <= val <= hi + 1e-9:
                    raise ValueError(f"{var}={val} outside bounds [{lo}, {hi}]")
                row.append(min(max(val, lo), hi))
            candidate_phys.append(row)
            candidate_meta.append({"index": idx, "rationale": rationale.strip(), "design": dict(design)})
        except ValueError as err:
            rejected.append({"index": idx, "error": str(err)})

    if len(raw_seeds) > MAX_SEMANTIC_SEEDS:
        rejected.append({
            "index": MAX_SEMANTIC_SEEDS,
            "error": f"truncated {len(raw_seeds) - MAX_SEMANTIC_SEEDS} extra seeds above limit {MAX_SEMANTIC_SEEDS}",
        })

    if not candidate_phys:
        return np.empty((0, len(gp.VARIABLES)), dtype=float), [], rejected

    u_batch = acq.physical_to_unit(np.asarray(candidate_phys, dtype=float))
    valid_mask, seed_ns, errors = geometry_eval.evaluate_batch(u_batch)
    seed_costs = (
        acq.analytic_cost_per_m(seed_ns, weights=cost_weights)
        if np.any(valid_mask) else np.empty(0, dtype=float)
    )
    has_frontier_ceiling = (
        best_feasible_cost is not None
        and math.isfinite(best_feasible_cost)
        and float(best_feasible_cost) > 0.0
    )
    cost_ceiling = float(best_feasible_cost) * float(cost_band_ratio) if has_frontier_ceiling else math.inf

    accepted_rows: list[np.ndarray] = []
    accepted_meta: list[dict[str, Any]] = []
    valid_pos = 0
    for pos, (ok, meta, err) in enumerate(zip(valid_mask, candidate_meta, errors)):
        if not ok:
            rejected.append({"index": meta["index"], "error": f"geometry_invalid: {err}"})
            continue
        cand_cost = float(seed_costs[valid_pos])
        valid_pos += 1
        if has_frontier_ceiling and cand_cost > cost_ceiling:
            rejected.append({
                "index": meta["index"],
                "cost_per_m": round(cand_cost, 2),
                "cost_ceiling": round(cost_ceiling, 2),
                "error": f"cost_above_frontier: {cand_cost:.2f} > {cost_ceiling:.2f}",
            })
            continue
        accepted_rows.append(u_batch[pos])
        accepted_meta.append({**meta, "cost_per_m": round(cand_cost, 2)})

    seeds_arr = np.vstack(accepted_rows) if accepted_rows else np.empty((0, len(gp.VARIABLES)), dtype=float)
    return seeds_arr, accepted_meta, rejected


def validate_bo_reply(
    raw: bytes | str,
    *,
    train_namespace: Mapping[str, np.ndarray],
    ref_namespace: Mapping[str, np.ndarray],
    geometry_eval: acq.GeometryEvaluator,
    best_feasible_cost: float | None = None,
    cost_band_ratio: float = acq.DEFAULT_COST_BAND_RATIO,
    cost_weights: Mapping[str, float] = acq.DEFAULT_COST_WEIGHTS,
) -> tuple[acq.AcquisitionGuidance, np.ndarray, dict[str, Any]]:
    """Strictly parse and validate an LLM BO-guidance reply with per-rule/seed filtering.

    Raises ``ValueError`` when the top-level JSON schema, mode weights, constraint focus,
    beta range, or overall rationale is malformed. Individual corridor rules or semantic seeds
    that fail AST/domain/GeoStudio/frontier-cost checks are cleanly quarantined in the audit
    payload so one imperfect proposal does not discard valid weights or crash optimization.
    """
    parsed = prompt_io.parse_llm_json(raw)
    obj = prompt_io.exact_keys(parsed, set(BO_REPLY_KEYS), "bo_guidance")
    if type(obj["schema_version"]) is not int or obj["schema_version"] != BO_GUIDANCE_SCHEMA_VERSION:
        raise ValueError(f"schema_version must equal {BO_GUIDANCE_SCHEMA_VERSION}")

    overall_rationale = prompt_io.nonempty_string(obj["overall_rationale"], "overall_rationale").strip()
    beta = prompt_io.finite_number(obj["beta"], "beta")
    if not -1e-9 <= beta <= MAX_BETA + 1e-9:
        raise ValueError(f"beta ({beta}) must lie within [0.0, {MAX_BETA}]")
    beta_clean = min(max(beta, 0.0), MAX_BETA)

    weight_notes: list[str] = []
    mode_weights = _normalize_mode_weights(obj["mode_weights"], weight_notes)
    constraint_focus = _normalize_constraint_focus(obj["constraint_focus"])

    raw_rules = obj["corridor_rules"]
    if not isinstance(raw_rules, list):
        raise ValueError("corridor_rules must be a list")

    accepted_rules: list[acq.CorridorRule] = []
    rejected_rules: list[dict[str, Any]] = []
    seen_names: set[str] = set()

    for idx, rule_obj in enumerate(raw_rules[:MAX_CORRIDOR_RULES]):
        try:
            checked = prompt_io.exact_keys(rule_obj, set(CORRIDOR_RULE_KEYS), f"corridor_rules[{idx}]")
            q = prompt_io.finite_number(checked["quantile_cutoff"], f"corridor_rules[{idx}]/quantile_cutoff")
            if not 0.05 - 1e-9 <= q <= 0.95 + 1e-9:
                weight_notes.append(f"rule_{idx}_quantile_outside_recommended_0.05_0.95")
            rule = acq.validate_corridor_rule(
                checked,
                train_namespace,
                ref_namespace,
            )
            if rule.name in seen_names:
                raise ValueError(f"duplicate corridor rule name: {rule.name}")
            seen_names.add(rule.name)
            accepted_rules.append(rule)
        except ValueError as err:
            rule_name = rule_obj.get("name") if isinstance(rule_obj, dict) else None
            rejected_rules.append({"index": idx, "name": rule_name, "error": str(err)})

    if len(raw_rules) > MAX_CORRIDOR_RULES:
        rejected_rules.append({
            "index": MAX_CORRIDOR_RULES,
            "name": None,
            "error": f"truncated {len(raw_rules) - MAX_CORRIDOR_RULES} rules above limit {MAX_CORRIDOR_RULES}",
        })

    effective_rules = tuple(accepted_rules)
    effective_beta_req = beta_clean if effective_rules else 0.0
    if beta_clean > 0.0 and not effective_rules:
        weight_notes.append("all_corridor_rules_rejected_beta_zeroed")

    seeds_unit, accepted_seeds_meta, rejected_seeds = _validate_semantic_seeds(
        obj["semantic_seeds"],
        geometry_eval,
        best_feasible_cost=best_feasible_cost,
        cost_band_ratio=cost_band_ratio,
        cost_weights=cost_weights,
    )

    guidance = acq.AcquisitionGuidance(
        corridor_rules=effective_rules,
        mode_weights=mode_weights,
        constraint_focus=constraint_focus,
        beta=effective_beta_req,
        step_age=0,
        cost_band_ratio=float(cost_band_ratio),
    )
    has_frontier = (
        best_feasible_cost is not None
        and math.isfinite(best_feasible_cost)
        and float(best_feasible_cost) > 0.0
    )
    audit = {
        "schema_valid": True,
        "requested_beta": round(beta_clean, 4),
        "applied_beta": round(effective_beta_req, 4),
        "corridor_calibration_basis": "global_reference",
        "seed_cost_ceiling": round(float(best_feasible_cost) * float(cost_band_ratio), 2) if has_frontier else None,
        "accepted_corridor_rules": [asdict(r) for r in effective_rules],
        "rejected_corridor_rules": rejected_rules,
        "accepted_semantic_seeds": accepted_seeds_meta,
        "rejected_semantic_seeds": rejected_seeds,
        "notes": weight_notes,
        "overall_rationale": overall_rationale,
    }
    return guidance, seeds_unit, audit


def apply_bo_reply_safely(
    raw: bytes | str,
    *,
    state: GuidanceState,
    sample_count: int,
    train_namespace: Mapping[str, np.ndarray],
    ref_namespace: Mapping[str, np.ndarray],
    geometry_eval: acq.GeometryEvaluator,
    best_feasible_cost: float | None = None,
    cost_band_ratio: float = acq.DEFAULT_COST_BAND_RATIO,
    cost_weights: Mapping[str, float] = acq.DEFAULT_COST_WEIGHTS,
) -> tuple[GuidanceState, dict[str, Any], str | None]:
    """Validate an LLM reply and update ``GuidanceState``, keeping incumbent state on error."""
    try:
        guidance, seeds_unit, audit = validate_bo_reply(
            raw,
            train_namespace=train_namespace,
            ref_namespace=ref_namespace,
            geometry_eval=geometry_eval,
            best_feasible_cost=best_feasible_cost,
            cost_band_ratio=cost_band_ratio,
            cost_weights=cost_weights,
        )
    except (TypeError, ValueError) as err:
        err_msg = str(err)
        fail_audit = {
            "event": "llm_reply_rejected",
            "sample_count": int(sample_count),
            "error": err_msg,
        }
        updated_state = replace(
            state,
            last_triggered_count=int(sample_count),
            audit_log=state.audit_log + (fail_audit,),
        )
        return updated_state, fail_audit, err_msg

    seed_tuples = tuple(tuple(float(v) for v in row) for row in seeds_unit)
    audit_entry = {"event": "llm_reply_applied", "sample_count": int(sample_count), **audit}
    updated_state = replace(
        state,
        guidance=guidance,
        semantic_seeds_unit=seed_tuples,
        last_triggered_count=int(sample_count),
        consecutive_guided_violations=0,
        last_overall_rationale=audit["overall_rationale"],
        audit_log=state.audit_log + (audit_entry,),
    )
    return updated_state, audit_entry, None


def _summarize_single_candidate(
    u_row: np.ndarray,
    surrogates: Mapping[str, acq.SurrogateSpec],
    *,
    geometry_eval: acq.GeometryEvaluator,
    scaling: candidates.ReferenceFeatureScaling,
    best_feasible_cost: float | None,
    guidance: acq.AcquisitionGuidance,
    constraint_limits: Mapping[str, float] = acq.DEFAULT_CONSTRAINT_LIMITS,
    cost_weights: Mapping[str, float] = acq.DEFAULT_COST_WEIGHTS,
) -> dict[str, Any]:
    scored = acq.score_candidates(
        np.atleast_2d(u_row),
        surrogates,
        geometry_eval=geometry_eval,
        scaling=scaling,
        best_feasible_cost=best_feasible_cost,
        guidance=guidance,
        constraint_limits=constraint_limits,
        cost_weights=cost_weights,
    )
    if len(scored.valid_indices) == 0:
        return {
            "valid_geometry": False,
            "joint_pof": 0.0,
            "cost_per_m": math.inf,
            "corridor_prior": 0.0,
            "pof_by_constraint": {r: 0.0 for r in gp.RESPONSES},
        }
    return {
        "valid_geometry": True,
        "joint_pof": float(scored.joint_pof[0]),
        "cost_per_m": float(scored.cost_per_m[0]),
        "corridor_prior": float(scored.corridor_prior[0]),
        "pof_by_constraint": {r: float(scored.pof_by_constraint[r][0]) for r in gp.RESPONSES},
    }


def audit_candidate_selection(
    *,
    u_guided: np.ndarray,
    u_baseline: np.ndarray,
    surrogates: Mapping[str, acq.SurrogateSpec],
    geometry_eval: acq.GeometryEvaluator,
    scaling: candidates.ReferenceFeatureScaling,
    best_feasible_cost: float | None,
    state: GuidanceState,
    no_harm_config: NoHarmConfig = NoHarmConfig(),
    constraint_limits: Mapping[str, float] = acq.DEFAULT_CONSTRAINT_LIMITS,
    cost_weights: Mapping[str, float] = acq.DEFAULT_COST_WEIGHTS,
) -> tuple[np.ndarray, str, dict[str, Any]]:
    """Run pre-FEM No-Harm guardrail comparing guided pick vs. unguided M1+M3 baseline."""
    active_guide = state.guidance
    if state.fallback_locked or (active_guide.effective_beta <= 1e-9 and active_guide.mode_weights == DEFAULT_MODE_WEIGHTS and active_guide.constraint_focus == DEFAULT_CONSTRAINT_FOCUS and state.semantic_seeds_array is None):
        base_summary = _summarize_single_candidate(
            u_baseline, surrogates, geometry_eval=geometry_eval, scaling=scaling,
            best_feasible_cost=best_feasible_cost, guidance=neutral_guidance(),
            constraint_limits=constraint_limits,
            cost_weights=cost_weights,
        )
        return np.asarray(u_baseline, dtype=float), "baseline_neutral", {
            "event": "candidate_audit",
            "selected_source": "baseline_neutral",
            "reason": "no_active_llm_guidance",
            "baseline": base_summary,
        }

    g_summary = _summarize_single_candidate(
        u_guided, surrogates, geometry_eval=geometry_eval, scaling=scaling,
        best_feasible_cost=best_feasible_cost, guidance=active_guide,
        constraint_limits=constraint_limits,
        cost_weights=cost_weights,
    )
    b_summary = _summarize_single_candidate(
        u_baseline, surrogates, geometry_eval=geometry_eval, scaling=scaling,
        best_feasible_cost=best_feasible_cost, guidance=neutral_guidance(),
        constraint_limits=constraint_limits,
        cost_weights=cost_weights,
    )

    if not g_summary["valid_geometry"]:
        return np.asarray(u_baseline, dtype=float), "baseline_fallback", {
            "event": "candidate_audit",
            "selected_source": "baseline_fallback",
            "reason": "guided_invalid_geometry",
            "guided": g_summary,
            "baseline": b_summary,
        }

    w_exploit = active_guide.normalized_modes(has_challenger=True)["exploit"]
    g_pof = float(g_summary["joint_pof"])
    b_pof = float(b_summary["joint_pof"]) if b_summary["valid_geometry"] else 0.0

    guard_triggered = False
    reason = "guided_passed_guardrail"
    if (
        w_exploit >= no_harm_config.exploit_guard_threshold
        and g_pof < no_harm_config.min_safe_pof
        and b_pof >= no_harm_config.min_safe_pof
    ):
        guard_triggered = True
        reason = (
            f"safety_guardrail_fallback:guided_pof={g_pof:.3f}<{no_harm_config.min_safe_pof:.2f}"
            f"_vs_baseline={b_pof:.3f}"
        )
    elif g_pof < no_harm_config.hard_min_pof and b_pof > g_pof + 0.10:
        guard_triggered = True
        reason = f"hard_pof_fallback:guided_pof={g_pof:.3f}<{no_harm_config.hard_min_pof:.2f}_vs_baseline={b_pof:.3f}"

    if guard_triggered:
        return np.asarray(u_baseline, dtype=float), "baseline_fallback", {
            "event": "candidate_audit",
            "selected_source": "baseline_fallback",
            "reason": reason,
            "guided": g_summary,
            "baseline": b_summary,
        }

    return np.asarray(u_guided, dtype=float), "guided", {
        "event": "candidate_audit",
        "selected_source": "guided",
        "reason": reason,
        "effective_beta": round(float(active_guide.effective_beta), 4),
        "guided": g_summary,
        "baseline": b_summary,
    }


def select_with_no_harm_audit(
    *,
    surrogates: Mapping[str, acq.SurrogateSpec],
    geometry_eval: acq.GeometryEvaluator,
    scaling: candidates.ReferenceFeatureScaling,
    best_feasible_cost: float | None,
    state: GuidanceState,
    no_harm_config: NoHarmConfig = NoHarmConfig(),
    tr_centers: np.ndarray | None = None,
    tr_half_width: float = 0.20,
    n_global: int = 1024,
    n_trust_region: int = 512,
    top_k_polish: int = 4,
    polish_maxfev: int = 64,
    seed: int = 2026,
    cached_global_unit: np.ndarray | None = None,
    cached_global_namespace: Mapping[str, np.ndarray] | None = None,
    cached_global_cost: np.ndarray | None = None,
    constraint_limits: Mapping[str, float] = acq.DEFAULT_CONSTRAINT_LIMITS,
    cost_weights: Mapping[str, float] = acq.DEFAULT_COST_WEIGHTS,
    excluded_points: frozenset[tuple[float, ...]] = frozenset(),
) -> tuple[np.ndarray, str, dict[str, Any]]:
    """Optimize baseline and guided acquisition functions and select safely under No-Harm audit."""
    optimization_options = {
        "geometry_eval": geometry_eval,
        "scaling": scaling,
        "best_feasible_cost": best_feasible_cost,
        "tr_centers": tr_centers,
        "tr_half_width": tr_half_width,
        "n_global": n_global,
        "n_trust_region": n_trust_region,
        "top_k_polish": top_k_polish,
        "polish_maxfev": polish_maxfev,
        "seed": seed,
        "cached_global_unit": cached_global_unit,
        "cached_global_namespace": cached_global_namespace,
        "cached_global_cost": cached_global_cost,
        "constraint_limits": constraint_limits,
        "cost_weights": cost_weights,
        "excluded_points": excluded_points,
    }
    u_base, score_base, meta_base = acq.optimize_acquisition(
        surrogates,
        guidance=neutral_guidance(),
        semantic_seeds=None,
        **optimization_options,
    )

    active = state.guidance
    is_neutral = (
        state.fallback_locked
        or (
            active.effective_beta <= 1e-9
            and active.mode_weights == DEFAULT_MODE_WEIGHTS
            and active.constraint_focus == DEFAULT_CONSTRAINT_FOCUS
            and state.semantic_seeds_array is None
        )
    )
    if is_neutral:
        u_selected, source, audit = audit_candidate_selection(
            u_guided=u_base,
            u_baseline=u_base,
            surrogates=surrogates,
            geometry_eval=geometry_eval,
            scaling=scaling,
            best_feasible_cost=best_feasible_cost,
            state=state,
            no_harm_config=no_harm_config,
            constraint_limits=constraint_limits,
            cost_weights=cost_weights,
        )
        audit["baseline_opt_score"] = round(float(score_base), 4)
        audit["baseline_meta"] = meta_base
        return u_selected, source, audit

    u_guided, score_guided, meta_guided = acq.optimize_acquisition(
        surrogates,
        guidance=active,
        semantic_seeds=state.semantic_seeds_array,
        **optimization_options,
    )
    u_selected, source, audit = audit_candidate_selection(
        u_guided=u_guided,
        u_baseline=u_base,
        surrogates=surrogates,
        geometry_eval=geometry_eval,
        scaling=scaling,
        best_feasible_cost=best_feasible_cost,
        state=state,
        no_harm_config=no_harm_config,
        constraint_limits=constraint_limits,
        cost_weights=cost_weights,
    )
    audit["guided_opt_score"] = round(float(score_guided), 4)
    audit["baseline_opt_score"] = round(float(score_base), 4)
    audit["guided_meta"] = meta_guided
    audit["baseline_meta"] = meta_base
    return u_selected, source, audit


def record_evaluation_outcome(
    state: GuidanceState,
    *,
    feasible: bool,
    selected_source: str,
    no_harm_config: NoHarmConfig = NoHarmConfig(),
) -> tuple[GuidanceState, dict[str, Any]]:
    """Advance piBO step age and trigger automatic beta->0 fallback on repeated guided failures."""
    prev_beta_eff = float(state.guidance.effective_beta)
    if selected_source == "guided":
        streak = 0 if feasible else state.consecutive_guided_violations + 1
    else:
        streak = 0 if feasible else state.consecutive_guided_violations

    if streak >= no_harm_config.max_guided_failures and not state.fallback_locked:
        reason = f"consecutive_guided_violations:{streak}"
        new_guide = neutral_guidance(step_age=0)
        new_state = replace(
            state,
            guidance=new_guide,
            semantic_seeds_unit=(),
            consecutive_guided_violations=0,
            fallback_count=state.fallback_count + 1,
            fallback_locked=no_harm_config.lock_after_fallback,
            last_fallback_reason=reason,
            audit_log=state.audit_log + ({
                "event": "no_harm_fallback",
                "reason": reason,
                "previous_effective_beta": round(prev_beta_eff, 4),
            },),
        )
        return new_state, {"fallback_triggered": True, "reason": reason, "effective_beta": 0.0}

    aged_guide = replace(state.guidance, step_age=int(state.guidance.step_age) + 1)
    new_state = replace(
        state,
        guidance=aged_guide,
        # Semantic seeds serve one step right after LLM generation before joining evaluated history.
        semantic_seeds_unit=(),
        consecutive_guided_violations=streak,
    )
    return new_state, {
        "fallback_triggered": False,
        "consecutive_guided_violations": streak,
        "step_age": int(aged_guide.step_age),
        "effective_beta": round(float(aged_guide.effective_beta), 4),
    }


__all__ = [
    "BO_GUIDANCE_SCHEMA_VERSION",
    "BoTriggerConfig",
    "DEFAULT_CONSTRAINT_FOCUS",
    "DEFAULT_MODE_WEIGHTS",
    "GuidanceState",
    "MAX_BETA",
    "MAX_CORRIDOR_RULES",
    "MAX_SEMANTIC_SEEDS",
    "MIN_EXPLOIT_WEIGHT",
    "NoHarmConfig",
    "PROMPT_PATH",
    "apply_bo_reply_safely",
    "audit_candidate_selection",
    "format_bo_diagnostic_brief",
    "make_bo_context",
    "neutral_guidance",
    "record_evaluation_outcome",
    "render_bo_request",
    "request_bo_reply",
    "select_with_no_harm_audit",
    "should_trigger_bo_guidance",
    "validate_bo_reply",
]
