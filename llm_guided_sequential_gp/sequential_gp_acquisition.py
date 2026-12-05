"""Physics-aware constrained acquisition (Modules 1 & 3 of DA-LCAF).

Extends the upstream DC-GPL geometric primitive library and additive GP
surrogates to the Bayesian optimization acquisition stage:
- Module 1: zero-FEM geometry validity screening, exact analytic area cost
  (or surrogate EI fallback), exact Cholesky decomposition of additive GP
  predictive uncertainty into physical vs. 8D-residual components, and causal
  empirical z-score variance calibration (kappa_k).
- Module 2 interface: AST-validated soft physical corridor prior pi_LLM(x)
  with piBO-style inverse-step decay and dynamic mode weights.
- Module 3: cost-band-gated limit-state boundary search coupled with residual
  epistemic exploration and near-miss challenger model disagreement.
"""

from __future__ import annotations

import ast
import math
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np
from geostudio_automation.geometry import build_geometry
from geostudio_automation.model import DesignVariables, GeometryError
from geostudio_automation.sampling import point_key
from geostudio_automation.template import TemplateArchive
from geostudio_automation.xml_model import GeoStudioXmlModel
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
from scipy.stats import norm, qmc

if __package__:
    from . import sequential_gp_additive as additive
    from . import sequential_gp_feature_candidates as candidates
    from . import sequential_gp_feature_selection as features
    from . import sequential_gp_model as gp
    from . import sequential_gp_primitives as primitives
else:
    import sequential_gp_additive as additive
    import sequential_gp_feature_candidates as candidates
    import sequential_gp_feature_selection as features
    import sequential_gp_model as gp
    import sequential_gp_primitives as primitives


DEFAULT_CONSTRAINT_LIMITS: dict[str, float] = {
    "crest_max_settlement_m": 0.080,
    "dam_max_settlement_m": 0.160,
    "dam_max_horizontal_displacement_m": 0.075,
}
DEFAULT_COST_WEIGHTS: dict[str, float] = {
    "A_main": 100.0,
    "A_sec": 50.0,
    "A_drain": 110.0,
    "A_mod": 150.0,
}
STD_EPS = 1e-12
DEFAULT_CORRIDOR_FLOOR = 0.10
DEFAULT_KAPPA_MAX = 2.5
DEFAULT_BOUNDARY_WIDTH_FRAC = 0.15
DEFAULT_COST_BAND_RATIO = 1.018
DEFAULT_COST_TAIL_SIGMA_RATIO = 0.015
DEFAULT_CORRIDOR_FRONTIER_RATIO = 1.05
DEFAULT_SEED_COST_RATIO = 1.05
DEFAULT_POF_EXPONENT = 2.0
DEFAULT_EXPLOIT_REL_SCALE_FLOOR = 1e-8
DEFAULT_MIN_NORM_SCALE = 1e-3
DEFAULT_BOUNDARY_MIN_POF = 0.015
DEFAULT_BOUNDARY_POF_SIGMA = 0.01
DEFAULT_BOUNDARY_POF_FLOOR = 0.20
DEFAULT_EXPLOIT_NORM_CAP = 2.0
DEFAULT_EXPLORE_NORM_CAP = 1.15
DEFAULT_FRONTIER_MIN_REF_SAMPLES = 48


@dataclass(frozen=True)
class CorridorRule:
    """Smooth physical safety-corridor rule evaluated over DC-GPL primitives."""

    name: str
    expression: str
    direction: str  # "higher_safer" or "lower_safer"
    threshold: float
    scale: float
    physical_rationale: str = ""

    def __post_init__(self) -> None:
        if self.direction not in ("higher_safer", "lower_safer"):
            raise ValueError(f"direction must be 'higher_safer' or 'lower_safer', got {self.direction!r}")
        if not math.isfinite(self.threshold) or not math.isfinite(self.scale) or self.scale <= 0.0:
            raise ValueError("corridor rule threshold and positive scale must be finite")


@dataclass(frozen=True)
class AcquisitionGuidance:
    """Structured guidance consumed by Modules 2 & 3 (defaults to neutral M1+M3)."""

    corridor_rules: tuple[CorridorRule, ...] = ()
    mode_weights: dict[str, float] = field(
        default_factory=lambda: {"exploit": 0.65, "boundary": 0.25, "model": 0.10}
    )
    constraint_focus: dict[str, float] = field(
        default_factory=lambda: {resp: 1.0 / len(gp.RESPONSES) for resp in gp.RESPONSES}
    )
    beta: float = 1.0
    step_age: int = 0
    corridor_floor: float = DEFAULT_CORRIDOR_FLOOR
    cost_band_ratio: float = DEFAULT_COST_BAND_RATIO
    cost_tail_sigma_ratio: float = DEFAULT_COST_TAIL_SIGMA_RATIO
    pof_exponent: float = DEFAULT_POF_EXPONENT
    boundary_min_pof: float = DEFAULT_BOUNDARY_MIN_POF
    boundary_pof_sigma: float = DEFAULT_BOUNDARY_POF_SIGMA
    boundary_pof_floor: float = DEFAULT_BOUNDARY_POF_FLOOR

    def normalized_modes(self, *, has_challenger: bool) -> dict[str, float]:
        raw = {
            "exploit": max(0.0, float(self.mode_weights.get("exploit", 0.0))),
            "boundary": max(0.0, float(self.mode_weights.get("boundary", 0.0))),
            "model": max(0.0, float(self.mode_weights.get("model", 0.0))),
        }
        if not has_challenger:
            # Without a challenger GP, redirect disagreement budget to boundary residual search.
            raw["boundary"] += raw["model"]
            raw["model"] = 0.0
        total = sum(raw.values())
        if total <= 0.0:
            return {"exploit": 1.0, "boundary": 0.0, "model": 0.0}
        return {key: val / total for key, val in raw.items()}

    def normalized_focus(self) -> dict[str, float]:
        raw = {resp: max(0.0, float(self.constraint_focus.get(resp, 0.0))) for resp in gp.RESPONSES}
        total = sum(raw.values())
        if total <= 0.0:
            return {resp: 1.0 / len(gp.RESPONSES) for resp in gp.RESPONSES}
        return {resp: val / total for resp, val in raw.items()}

    @property
    def effective_beta(self) -> float:
        return max(0.0, float(self.beta)) / (1.0 + max(0, int(self.step_age)))


@dataclass
class SurrogateSpec:
    """Fitted GP and optional challenger for one constraint response."""

    response: str
    fitted: tuple
    formulas: list[dict] = field(default_factory=list)
    challenger_fitted: tuple | None = None
    challenger_formulas: list[dict] = field(default_factory=list)
    kappa: float = 1.0
    boundary_width: float = 0.01


@dataclass
class AcquisitionScores:
    """Detailed per-candidate breakdown returned by score_candidates."""

    x_unit: np.ndarray
    valid_mask: np.ndarray
    valid_indices: np.ndarray
    namespace: dict[str, np.ndarray]
    cost_per_m: np.ndarray
    means: dict[str, np.ndarray]
    observed_stds: dict[str, np.ndarray]
    latent_stds: dict[str, np.ndarray]
    phys_stds: dict[str, np.ndarray]
    res_stds: dict[str, np.ndarray]
    calibrated_stds: dict[str, np.ndarray]
    challenger_means: dict[str, np.ndarray | None]
    pof_by_constraint: dict[str, np.ndarray]
    joint_pof: np.ndarray
    corridor_prior: np.ndarray
    cost_improvement: np.ndarray
    cost_band_weight: np.ndarray
    boundary_focus: dict[str, np.ndarray]
    exploit_raw: np.ndarray
    boundary_raw: np.ndarray
    model_raw: np.ndarray
    combined_score: np.ndarray
    normalization_scales: dict[str, float]


def unit_to_physical(x_unit: np.ndarray) -> np.ndarray:
    """Map normalized coordinates in [0, 1]^8 to physical dam design parameters."""
    arr = np.atleast_2d(np.asarray(x_unit, dtype=float))
    if arr.shape[1] != len(gp.VARIABLES):
        raise ValueError(f"expected 8D coordinates, got shape {arr.shape}")
    bounds = np.asarray([gp.BOUNDS[name] for name in gp.VARIABLES], dtype=float)
    return bounds[:, 0] + arr * (bounds[:, 1] - bounds[:, 0])


def physical_to_unit(x_phys: np.ndarray) -> np.ndarray:
    """Map physical dam design parameters to normalized coordinates in [0, 1]^8."""
    arr = np.atleast_2d(np.asarray(x_phys, dtype=float))
    if arr.shape[1] != len(gp.VARIABLES):
        raise ValueError(f"expected 8D coordinates, got shape {arr.shape}")
    bounds = np.asarray([gp.BOUNDS[name] for name in gp.VARIABLES], dtype=float)
    return (arr - bounds[:, 0]) / (bounds[:, 1] - bounds[:, 0])


class GeometryEvaluator:
    """Cached DC-GPL evaluator that screens geometry validity without FEM runs."""

    def __init__(self, config: primitives.DamGeometryConfig | None = None):
        self.config = config or primitives.DamGeometryConfig()
        template = TemplateArchive.load(Path(self.config.template_path))
        self._xml_model = GeoStudioXmlModel(
            template.root(), reference_design=template.reference_design
        )

    def evaluate_batch(
        self,
        x_unit: np.ndarray,
        *,
        design_ids: Sequence[str] | None = None,
    ) -> tuple[np.ndarray, dict[str, np.ndarray], list[str | None]]:
        """Rebuild GeoStudio cross-sections for candidates and return valid primitives."""
        unit_arr = np.atleast_2d(np.asarray(x_unit, dtype=float))
        phys_arr = unit_to_physical(unit_arr)
        n = len(phys_arr)
        if design_ids is not None and len(design_ids) != n:
            raise ValueError("design_ids length must match candidate batch size")

        valid_mask = np.zeros(n, dtype=bool)
        errors: list[str | None] = [None] * n
        valid_phys_rows: list[np.ndarray] = []
        valid_prim_rows: list[dict[str, float]] = []

        for idx in range(n):
            did = design_ids[idx] if design_ids is not None else f"cand_{idx + 1}"
            row = phys_arr[idx]
            if not np.isfinite(row).all():
                errors[idx] = "non-finite coordinates"
                continue
            design = DesignVariables(did, *map(float, row))
            try:
                geometry = build_geometry(
                    self._xml_model.original_regions,
                    design,
                    reference_design=self._xml_model.reference_design,
                )
                measurements = primitives._measure_primitives(geometry)
            except GeometryError as exc:
                errors[idx] = str(exc)
                continue
            valid_mask[idx] = True
            valid_phys_rows.append(row)
            valid_prim_rows.append(measurements)

        if not valid_phys_rows:
            return valid_mask, {}, errors

        phys_mat = np.asarray(valid_phys_rows, dtype=float)
        design_cols = {
            name: phys_mat[:, col_i] for col_i, name in enumerate(primitives.CANONICAL_DESIGN_VARS)
        }
        prim_cols = {
            pname: np.asarray([row[pname] for row in valid_prim_rows], dtype=float)
            for pname in primitives.PRIMITIVE_METADATA
        }
        namespace = primitives._formula_namespace(design_cols, prim_cols, self.config)
        return valid_mask, namespace, errors


DEFAULT_CACHE_DIR = Path(__file__).resolve().parent / "outputs" / "cache"


def load_or_build_feasible_reference(
    geometry_eval: GeometryEvaluator,
    *,
    cache_dir: Path | None = DEFAULT_CACHE_DIR,
    n_target: int = candidates.FEASIBLE_REFERENCE_COUNT,
    seed: int = candidates.FEASIBLE_REFERENCE_SEED,
    max_draws: int = candidates.FEASIBLE_REFERENCE_MAX_DRAWS,
) -> dict[str, np.ndarray]:
    """Load or build the exact feasible reference namespace and seed in-memory caches."""
    config = geometry_eval.config
    template = Path(config.template_path).resolve()
    template_hash = candidates.geometry_template_sha256(template)
    cache_key = (
        template,
        template_hash,
        config.include_x_aliases,
        n_target,
        seed,
        max_draws,
    )
    if cache_key in candidates.FEASIBLE_GRID_CACHE:
        return candidates.FEASIBLE_GRID_CACHE[cache_key]

    cache_path = (
        cache_dir / f"feasible_ref_{template_hash[:12]}_n{n_target}_s{seed}_d{max_draws}.npz"
        if cache_dir is not None else None
    )
    if cache_path is not None and cache_path.is_file():
        with np.load(cache_path, allow_pickle=False) as archive:
            ref_ns = {key: np.asarray(archive[key], dtype=float) for key in archive.files}
        if ref_ns and len(next(iter(ref_ns.values()))) == n_target:
            candidates.FEASIBLE_GRID_CACHE[cache_key] = ref_ns
            return ref_ns

    rng = np.random.default_rng(seed)
    lows = np.array([gp.BOUNDS[name][0] for name in gp.VARIABLES], dtype=float)
    highs = np.array([gp.BOUNDS[name][1] for name in gp.VARIABLES], dtype=float)
    draws_phys = rng.uniform(lows, highs, size=(max_draws, len(gp.VARIABLES)))
    draws_unit = physical_to_unit(draws_phys)

    collected_ns: dict[str, list[np.ndarray]] = {}
    collected_count = 0
    chunk = 256
    for start in range(0, max_draws, chunk):
        batch_unit = draws_unit[start:start + chunk]
        mask, ns, _ = geometry_eval.evaluate_batch(batch_unit)
        if not np.any(mask):
            continue
        take = min(int(mask.sum()), n_target - collected_count)
        for key, arr in ns.items():
            collected_ns.setdefault(key, []).append(arr[:take])
        collected_count += take
        if collected_count >= n_target:
            break

    if collected_count < n_target:
        raise ValueError(
            f"feasible reference shortfall: required {n_target}, obtained {collected_count}"
        )
    ref_ns = {key: np.concatenate(parts) for key, parts in collected_ns.items()}
    candidates.FEASIBLE_GRID_CACHE[cache_key] = ref_ns
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        tmp_path = cache_path.with_suffix(".tmp.npz")
        np.savez_compressed(tmp_path, **ref_ns)
        tmp_path.replace(cache_path)
    return ref_ns


def make_cached_scaling(
    geometry_eval: GeometryEvaluator,
    *,
    cache_dir: Path | None = DEFAULT_CACHE_DIR,
    n_target: int = candidates.FEASIBLE_REFERENCE_COUNT,
    seed: int = candidates.FEASIBLE_REFERENCE_SEED,
    max_draws: int = candidates.FEASIBLE_REFERENCE_MAX_DRAWS,
) -> candidates.ReferenceFeatureScaling:
    """Create a ReferenceFeatureScaling backed by the persistent feasible reference cache."""
    ref_ns = load_or_build_feasible_reference(
        geometry_eval, cache_dir=cache_dir, n_target=n_target, seed=seed, max_draws=max_draws
    )
    scaling = candidates.ReferenceFeatureScaling(geometry_eval.config)
    scaling._namespace = ref_ns
    return scaling


def analytic_cost_per_m(
    namespace: Mapping[str, np.ndarray],
    weights: Mapping[str, float] = DEFAULT_COST_WEIGHTS,
) -> np.ndarray:
    """Compute exact per-meter embankment cost from DC-GPL material polygon areas."""
    if not namespace:
        return np.empty(0, dtype=float)
    n = len(next(iter(namespace.values())))
    cost = np.zeros(n, dtype=float)
    for material_area, unit_price in weights.items():
        if material_area not in namespace:
            raise KeyError(f"missing DC-GPL area primitive '{material_area}' for cost evaluation")
        cost += float(unit_price) * np.asarray(namespace[material_area], dtype=float)
    return cost


def _extract_additive_signals(kernel) -> tuple[object | None, object | None]:
    """Return (physical_signal_kernel, residual_signal_kernel) from a fitted kernel."""
    signal = kernel.k1
    # additive_kernel wraps (Constant * BlockMatern_phys + Constant * BlockMatern_res) + WhiteKernel
    if hasattr(signal, "k1") and hasattr(signal, "k2") and hasattr(signal.k1, "k2") and hasattr(signal.k2, "k2"):
        if isinstance(signal.k1.k2, additive.BlockMatern) and isinstance(signal.k2.k2, additive.BlockMatern):
            return signal.k1, signal.k2
    return None, None


def predict_decomposed(fitted: tuple, x_inputs: np.ndarray) -> dict[str, np.ndarray]:
    """Predict mean and Cholesky-decomposed physical vs. residual uncertainties.

    For an additive GP f(x) = f_phys(x) + f_res(x) with observation y = f(x) + eps,
    posterior latent variance decomposes as:
        Var(f | y) = Var(f_phys | y) + Var(f_res | y) + 2 * Cov(f_phys, f_res | y).
    """
    model, y_mean, y_scale, _ = fitted
    x_arr = np.atleast_2d(np.asarray(x_inputs, dtype=float))
    if len(x_arr) == 0:
        empty = np.empty(0, dtype=float)
        return {
            "mean": empty, "observed_std": empty, "latent_std": empty,
            "phys_std": empty, "res_std": empty, "cross_cov": empty,
        }

    k_phys, k_res = _extract_additive_signals(model.kernel_)
    if k_phys is None or k_res is None:
        mean_m, obs_std_m, lat_std_m = gp.predict_one(fitted, x_arr)
        return {
            "mean": mean_m,
            "observed_std": obs_std_m,
            "latent_std": lat_std_m,
            "phys_std": np.zeros_like(lat_std_m),
            "res_std": lat_std_m.copy(),
            "cross_cov": np.zeros_like(lat_std_m),
        }

    x_train = np.asarray(model.X_train_, dtype=float)
    L = np.asarray(model.L_, dtype=float)
    alpha = np.asarray(model.alpha_, dtype=float)
    noise_var_norm = float(model.kernel_.k2.noise_level)

    k_phys_tr = k_phys(x_arr, x_train)
    k_res_tr = k_res(x_arr, x_train)
    mean_norm = (k_phys_tr + k_res_tr) @ alpha

    v_phys = solve_triangular(L, k_phys_tr.T, lower=True)
    v_res = solve_triangular(L, k_res_tr.T, lower=True)

    phys_var_norm = np.maximum(k_phys.diag(x_arr) - np.sum(v_phys**2, axis=0), 0.0)
    res_var_norm = np.maximum(k_res.diag(x_arr) - np.sum(v_res**2, axis=0), 0.0)
    # Posterior cross-covariance is negative of inner product in L^-1 space because prior cross-cov = 0.
    cross_cov_norm = -np.sum(v_phys * v_res, axis=0)
    latent_var_norm = np.maximum(phys_var_norm + res_var_norm + 2.0 * cross_cov_norm, 0.0)
    obs_var_norm = np.maximum(latent_var_norm + noise_var_norm, 0.0)

    return {
        "mean": y_mean + y_scale * mean_norm,
        "observed_std": y_scale * np.sqrt(obs_var_norm),
        "latent_std": y_scale * np.sqrt(latent_var_norm),
        "phys_std": y_scale * np.sqrt(phys_var_norm),
        "res_std": y_scale * np.sqrt(res_var_norm),
        "cross_cov": (y_scale**2) * cross_cov_norm,
    }


def calibrate_constraint_kappas(
    z_history_by_response: Mapping[str, Sequence[float]],
    *,
    window: int = 16,
    min_samples: int = 4,
    max_kappa: float = DEFAULT_KAPPA_MAX,
) -> dict[str, float]:
    """Compute causal empirical z-score inflation factors kappa_k >= 1.0."""
    if window < 1 or max_kappa < 1.0:
        raise ValueError("window must be positive and max_kappa >= 1.0")
    kappas: dict[str, float] = {}
    for response in gp.RESPONSES:
        raw = [float(v) for v in z_history_by_response.get(response, ()) if math.isfinite(float(v))]
        recent = np.asarray(raw[-window:], dtype=float)
        if len(recent) < min_samples:
            kappas[response] = 1.0
            continue
        rms = float(np.sqrt(np.mean(recent**2)))
        q95_scale = float(np.quantile(np.abs(recent), 0.95) / 1.96)
        kappas[response] = float(np.clip(max(1.0, rms, q95_scale), 1.0, max_kappa))
    return kappas


def select_frontier_reference_mask(
    ref_namespace: Mapping[str, np.ndarray],
    *,
    best_feasible_cost: float | None,
    cost_band_ratio: float = DEFAULT_CORRIDOR_FRONTIER_RATIO,
    cost_weights: Mapping[str, float] = DEFAULT_COST_WEIGHTS,
    min_samples: int = DEFAULT_FRONTIER_MIN_REF_SAMPLES,
) -> np.ndarray | None:
    """Select the active low-cost frontier subset inside ``ref_namespace`` for corridor calibration."""
    if (
        best_feasible_cost is None
        or not math.isfinite(best_feasible_cost)
        or best_feasible_cost <= 0.0
        or not ref_namespace
    ):
        return None
    if not all(area in ref_namespace for area in cost_weights):
        return None
    ref_costs = analytic_cost_per_m(ref_namespace, weights=cost_weights)
    n = len(ref_costs)
    if n == 0:
        return None
    band_mask = ref_costs <= float(cost_band_ratio) * float(best_feasible_cost)
    if int(np.sum(band_mask)) >= min(min_samples, n):
        return band_mask
    take = min(max(1, int(min_samples)), n)
    cheapest_idx = np.argpartition(ref_costs, take - 1)[:take]
    mask = np.zeros(n, dtype=bool)
    mask[cheapest_idx] = True
    return mask


def validate_corridor_rule(
    rule_spec: Mapping[str, object],
    train_namespace: Mapping[str, np.ndarray],
    ref_namespace: Mapping[str, np.ndarray],
    *,
    best_feasible_cost: float | None = None,
    cost_band_ratio: float = DEFAULT_CORRIDOR_FRONTIER_RATIO,
    cost_weights: Mapping[str, float] = DEFAULT_COST_WEIGHTS,
    min_frontier_samples: int = DEFAULT_FRONTIER_MIN_REF_SAMPLES,
) -> CorridorRule:
    """Validate an LLM-proposed physical safety-corridor rule using DC-GPL AST checks."""
    name = str(rule_spec["name"]).strip()
    expression = str(rule_spec["expression"]).strip()
    direction = str(rule_spec["direction"]).strip()
    rationale = str(rule_spec.get("physical_rationale", "")).strip()
    if not rationale or not any(ch.isalpha() for ch in rationale):
        raise ValueError("corridor rule requires a non-empty physical_rationale")
    if direction not in ("higher_safer", "lower_safer"):
        raise ValueError(f"unsupported corridor direction: {direction}")

    tree = ast.parse(expression, mode="eval")
    shape = candidates.inspect_formula(tree.body)
    if not shape.sources:
        raise ValueError("corridor rule must depend on at least one varying design variable or geometric primitive")
    n_train = len(next(iter(train_namespace.values())))
    candidates._check_denominators(tree, train_namespace, n_train)

    evaluator = primitives.SafeFormulaEvaluator(tuple(train_namespace), min_std=1e-8)
    train_res = evaluator.evaluate(name, expression, train_namespace, n_train)
    if not train_res.is_valid or train_res.values is None:
        raise ValueError(f"corridor rule invalid on training prefix: {train_res.error_message}")

    n_ref = len(next(iter(ref_namespace.values())))
    candidates._check_denominators(tree, ref_namespace, n_ref)
    ref_res = evaluator.evaluate(name, expression, ref_namespace, n_ref)
    if not ref_res.is_valid or ref_res.values is None:
        raise ValueError(f"corridor rule invalid on feasible reference: {ref_res.error_message}")

    ref_vals = ref_res.values
    ref_std = float(np.std(ref_vals))
    if ref_std > 0.0:
        skew = float(np.mean(((ref_vals - float(np.mean(ref_vals))) / ref_std) ** 3))
        if abs(skew) > candidates.FEASIBLE_MAX_ABS_SKEW:
            raise ValueError(
                f"corridor rule skewness too high on feasible reference (skew={skew:.2f})"
            )

    frontier_mask = select_frontier_reference_mask(
        ref_namespace,
        best_feasible_cost=best_feasible_cost,
        cost_band_ratio=cost_band_ratio,
        cost_weights=cost_weights,
        min_samples=min_frontier_samples,
    )
    calib_vals = ref_vals[frontier_mask] if frontier_mask is not None else ref_vals
    global_q25, global_q75 = (float(v) for v in np.quantile(ref_vals, [0.25, 0.75]))
    global_iqr = global_q75 - global_q25
    q25, q75 = (float(v) for v in np.quantile(calib_vals, [0.25, 0.75]))
    iqr = q75 - q25
    fallback_span = (
        float(np.std(calib_vals))
        or float(np.ptp(calib_vals))
        or float(np.std(ref_vals))
        or float(np.ptp(ref_vals))
    )
    # Threshold tracks the active low-cost frontier while scale keeps a global IQR floor to prevent cliffs.
    scale = max(iqr * 0.5, global_iqr * 0.35, fallback_span * 0.25, 1e-6)

    if "quantile_cutoff" in rule_spec and rule_spec["quantile_cutoff"] is not None:
        q = float(rule_spec["quantile_cutoff"])
        if not 0.01 <= q <= 0.99:
            raise ValueError("quantile_cutoff must lie in [0.01, 0.99]")
        threshold = float(np.quantile(calib_vals, q))
    elif "threshold" in rule_spec and rule_spec["threshold"] is not None:
        threshold = float(rule_spec["threshold"])
        if not math.isfinite(threshold):
            raise ValueError("corridor threshold must be finite")
    else:
        raise ValueError("corridor rule needs either 'quantile_cutoff' or 'threshold'")

    return CorridorRule(
        name=name,
        expression=expression,
        direction=direction,
        threshold=threshold,
        scale=scale,
        physical_rationale=rationale,
    )


def evaluate_corridor_prior(
    rules: Sequence[CorridorRule],
    namespace: Mapping[str, np.ndarray],
    *,
    floor: float = DEFAULT_CORRIDOR_FLOOR,
) -> np.ndarray:
    """Compute smooth physical safety-corridor prior pi_LLM(x) in [floor, 1.0]."""
    if not namespace:
        return np.empty(0, dtype=float)
    n = len(next(iter(namespace.values())))
    if not rules:
        return np.ones(n, dtype=float)
    if not 0.0 < floor <= 1.0:
        raise ValueError("corridor floor must lie in (0, 1]")

    evaluator = primitives.SafeFormulaEvaluator(tuple(namespace), min_std=0.0, min_abs_denom=1e-12)
    product = np.ones(n, dtype=float)
    for rule in rules:
        res = evaluator.evaluate(rule.name, rule.expression, namespace, n)
        if not res.is_valid or res.values is None:
            # Conservative neutral fallback on isolated numeric edge cases rather than crashing search.
            continue
        sign = 1.0 if rule.direction == "higher_safer" else -1.0
        z = np.clip(sign * (res.values - rule.threshold) / rule.scale, -30.0, 30.0)
        product *= 1.0 / (1.0 + np.exp(-z))
    return floor + (1.0 - floor) * product


def _build_surrogate_inputs(
    x_unit: np.ndarray,
    namespace: Mapping[str, np.ndarray],
    formulas: Sequence[dict],
    *,
    scaling: candidates.ReferenceFeatureScaling,
    train_active_names: Sequence[str] | None = None,
) -> np.ndarray:
    """Assemble [x_unit_8D, scaled_physical_features] matching additive GP input columns."""
    if not formulas:
        return x_unit
    selected = list(formulas)
    if train_active_names is not None:
        by_name = {f["name"]: f for f in formulas}
        selected = [by_name[name] for name in train_active_names if name in by_name]
    if not selected:
        return x_unit
    z_phys = additive.scaled_physical_values(selected, namespace, len(x_unit), scaling=scaling)
    return np.column_stack((x_unit, z_phys))


def _active_feature_names_for_fitted(fitted: tuple, formulas: Sequence[dict]) -> list[str]:
    """Read exact active physical feature count from fitted BlockMatern dimensions."""
    if not formulas:
        return []
    k_phys, _ = _extract_additive_signals(fitted[0].kernel_)
    if k_phys is None:
        return []
    count = len(k_phys.k2.columns)
    if count != len(formulas):
        raise ValueError(
            f"fitted additive GP expects {count} physical columns, got {len(formulas)} formulas"
        )
    return [f["name"] for f in formulas]


def _component_min_scales(best_feasible_cost: float | None) -> dict[str, float]:
    """Return strictly positive scale floors preventing vanishing batch peaks from blowing up polish."""
    if best_feasible_cost is not None and math.isfinite(best_feasible_cost) and best_feasible_cost > 0.0:
        exp_floor = max(DEFAULT_EXPLOIT_REL_SCALE_FLOOR * float(best_feasible_cost), DEFAULT_MIN_NORM_SCALE)
    else:
        exp_floor = DEFAULT_MIN_NORM_SCALE
    return {
        "exploit": exp_floor,
        "boundary": DEFAULT_MIN_NORM_SCALE,
        "model": DEFAULT_MIN_NORM_SCALE,
    }


def _robust_normalize(
    values: np.ndarray,
    fixed_scale: float | None = None,
    *,
    min_scale: float = STD_EPS,
) -> tuple[np.ndarray, float]:
    """Scale nonnegative scores into a comparable ~[0, 1] range with a safe denominator floor."""
    arr = np.asarray(values, dtype=float)
    floor = max(float(min_scale), STD_EPS)
    if len(arr) == 0:
        return arr, max(floor, 1.0) if fixed_scale is None else max(float(fixed_scale), floor)
    if fixed_scale is not None:
        denom = max(float(fixed_scale), floor) if float(fixed_scale) > 0.0 else max(floor, 1.0)
        return arr / denom, denom
    peak = float(np.max(arr))
    if not math.isfinite(peak) or peak <= STD_EPS:
        return np.zeros_like(arr), max(floor, 1.0)
    denom = max(peak, floor)
    return arr / denom, denom


def _soft_cap_normalized(values: np.ndarray, *, cap: float) -> np.ndarray:
    """Keep u <= 1 linear on the batch pool while smoothly bounding u > 1 during polish."""
    arr = np.asarray(values, dtype=float)
    if cap <= 1.0:
        return np.minimum(arr, 1.0)
    span = float(cap) - 1.0
    excess = np.maximum(arr - 1.0, 0.0)
    return np.where(arr <= 1.0, arr, 1.0 + span * np.tanh(excess / span))


def _smooth_cost_band(
    costs: np.ndarray,
    best_feasible_cost: float | None,
    *,
    band_ratio: float,
    tail_sigma_ratio: float,
) -> np.ndarray:
    """Keep full weight below band_ratio * best_feasible_cost and decay smoothly above."""
    if best_feasible_cost is None or not math.isfinite(best_feasible_cost) or best_feasible_cost <= 0.0:
        return np.ones(len(costs), dtype=float)
    limit = band_ratio * best_feasible_cost
    sigma = max(tail_sigma_ratio * best_feasible_cost, 1.0)
    excess = np.maximum(costs - limit, 0.0)
    return np.exp(-0.5 * (excess / sigma) ** 2)


def _smooth_pof_gate(
    joint_pof: np.ndarray,
    best_feasible_cost: float | None,
    *,
    min_pof: float = DEFAULT_BOUNDARY_MIN_POF,
    pof_sigma: float = DEFAULT_BOUNDARY_POF_SIGMA,
    floor: float = DEFAULT_BOUNDARY_POF_FLOOR,
) -> np.ndarray:
    """Softly suppress boundary/model exploration on deep-infeasible points below ``min_pof``."""
    if best_feasible_cost is None or not math.isfinite(best_feasible_cost) or min_pof <= 0.0:
        return np.ones(len(joint_pof), dtype=float)
    sigma = max(float(pof_sigma), 1e-4)
    clamped_floor = min(max(float(floor), 0.0), 1.0)
    shortfall = np.maximum(float(min_pof) - np.asarray(joint_pof, dtype=float), 0.0)
    decay = np.exp(-0.5 * (shortfall / sigma) ** 2)
    return clamped_floor + (1.0 - clamped_floor) * decay


def score_candidates(
    x_unit: np.ndarray,
    surrogates: Mapping[str, SurrogateSpec],
    *,
    geometry_eval: GeometryEvaluator,
    scaling: candidates.ReferenceFeatureScaling,
    best_feasible_cost: float | None,
    guidance: AcquisitionGuidance | None = None,
    constraint_limits: Mapping[str, float] = DEFAULT_CONSTRAINT_LIMITS,
    cost_weights: Mapping[str, float] = DEFAULT_COST_WEIGHTS,
    precomputed_valid_mask: np.ndarray | None = None,
    precomputed_namespace: Mapping[str, np.ndarray] | None = None,
    precomputed_cost: np.ndarray | None = None,
    fixed_scales: Mapping[str, float] | None = None,
) -> AcquisitionScores:
    """Evaluate Module 1 + Module 2 interface + Module 3 scores on a candidate batch."""
    x_arr = np.atleast_2d(np.asarray(x_unit, dtype=float))
    guide = guidance or AcquisitionGuidance()
    n_total = len(x_arr)

    if precomputed_valid_mask is not None and precomputed_namespace is not None:
        valid_mask = np.asarray(precomputed_valid_mask, dtype=bool)
        namespace = dict(precomputed_namespace)
    else:
        valid_mask, namespace, _ = geometry_eval.evaluate_batch(x_arr)

    valid_indices = np.where(valid_mask)[0]
    n_valid = len(valid_indices)
    combined_full = np.full(n_total, -np.inf, dtype=float)

    if n_valid == 0:
        empty = np.empty(0, dtype=float)
        return AcquisitionScores(
            x_unit=x_arr,
            valid_mask=valid_mask,
            valid_indices=valid_indices,
            namespace={},
            cost_per_m=empty,
            means={r: empty for r in gp.RESPONSES},
            observed_stds={r: empty for r in gp.RESPONSES},
            latent_stds={r: empty for r in gp.RESPONSES},
            phys_stds={r: empty for r in gp.RESPONSES},
            res_stds={r: empty for r in gp.RESPONSES},
            calibrated_stds={r: empty for r in gp.RESPONSES},
            challenger_means={r: None for r in gp.RESPONSES},
            pof_by_constraint={r: empty for r in gp.RESPONSES},
            joint_pof=empty,
            corridor_prior=empty,
            cost_improvement=empty,
            cost_band_weight=empty,
            boundary_focus={r: empty for r in gp.RESPONSES},
            exploit_raw=empty,
            boundary_raw=empty,
            model_raw=empty,
            combined_score=combined_full,
            normalization_scales={"exploit": 1.0, "boundary": 1.0, "model": 1.0},
        )

    x_valid = x_arr[valid_indices]
    costs = (
        np.asarray(precomputed_cost, dtype=float)
        if precomputed_cost is not None
        else analytic_cost_per_m(namespace, weights=cost_weights)
    )
    corridor_prior = evaluate_corridor_prior(
        guide.corridor_rules, namespace, floor=guide.corridor_floor
    )

    means: dict[str, np.ndarray] = {}
    obs_stds: dict[str, np.ndarray] = {}
    lat_stds: dict[str, np.ndarray] = {}
    phys_stds: dict[str, np.ndarray] = {}
    res_stds: dict[str, np.ndarray] = {}
    cal_stds: dict[str, np.ndarray] = {}
    challenger_means: dict[str, np.ndarray | None] = {}
    pofs: dict[str, np.ndarray] = {}
    boundary_focus: dict[str, np.ndarray] = {}

    joint_pof = np.ones(n_valid, dtype=float)
    focus_weights = guide.normalized_focus()
    has_any_challenger = False
    boundary_raw = np.zeros(n_valid, dtype=float)
    model_raw = np.zeros(n_valid, dtype=float)

    for response in gp.RESPONSES:
        spec = surrogates[response]
        active_names = _active_feature_names_for_fitted(spec.fitted, spec.formulas)
        x_inc = _build_surrogate_inputs(
            x_valid, namespace, spec.formulas, scaling=scaling, train_active_names=active_names
        )
        pred = predict_decomposed(spec.fitted, x_inc)
        mu = pred["mean"]
        obs_sd = pred["observed_std"]
        lat_sd = pred["latent_std"]
        phys_sd = pred["phys_std"]
        res_sd = pred["res_std"]

        cal_sd = np.maximum(spec.kappa * obs_sd, STD_EPS)
        limit = float(constraint_limits[response])
        pof = norm.cdf((limit - mu) / cal_sd)

        means[response] = mu
        obs_stds[response] = obs_sd
        lat_stds[response] = lat_sd
        phys_stds[response] = phys_sd
        res_stds[response] = res_sd
        cal_stds[response] = cal_sd
        pofs[response] = pof
        joint_pof *= pof

        # Module 3: Limit-state boundary Gaussian kernel concentrated near mu_k ~= limit_k.
        delta_b = max(float(spec.boundary_width), STD_EPS)
        b_focus = np.exp(-0.5 * ((mu - limit) ** 2) / (cal_sd**2 + delta_b**2))
        boundary_focus[response] = b_focus

        gamma_k = focus_weights[response]
        res_scale = max(float(spec.boundary_width), STD_EPS)
        boundary_raw += gamma_k * b_focus * (res_sd / res_scale)

        if spec.challenger_fitted is not None:
            has_any_challenger = True
            cand_names = _active_feature_names_for_fitted(spec.challenger_fitted, spec.challenger_formulas)
            x_cand = _build_surrogate_inputs(
                x_valid, namespace, spec.challenger_formulas, scaling=scaling, train_active_names=cand_names
            )
            cand_pred = predict_decomposed(spec.challenger_fitted, x_cand)
            mu_cand = cand_pred["mean"]
            challenger_means[response] = mu_cand
            model_raw += gamma_k * b_focus * (np.abs(mu_cand - mu) / res_scale)
        else:
            challenger_means[response] = None

    if best_feasible_cost is not None and math.isfinite(best_feasible_cost):
        cost_imp = np.maximum(best_feasible_cost - costs, 0.0)
        pof_exp = max(0.0, float(guide.pof_exponent))
        exploit_base = cost_imp * (joint_pof**pof_exp)
    else:
        # Before any feasible design is discovered, maximize joint feasibility probability
        # with a weak normalized cost tie-breaker.
        cost_span = max(float(np.ptp(costs)), 1.0)
        cost_imp = 1.0 - 0.1 * (costs - float(np.min(costs))) / cost_span
        exploit_base = joint_pof * cost_imp

    beta_eff = guide.effective_beta
    exploit_raw = exploit_base * (corridor_prior**beta_eff)

    cost_band = _smooth_cost_band(
        costs,
        best_feasible_cost,
        band_ratio=guide.cost_band_ratio,
        tail_sigma_ratio=guide.cost_tail_sigma_ratio,
    )
    pof_gate = _smooth_pof_gate(
        joint_pof,
        best_feasible_cost,
        min_pof=guide.boundary_min_pof,
        pof_sigma=guide.boundary_pof_sigma,
        floor=guide.boundary_pof_floor,
    )
    boundary_raw *= cost_band * pof_gate
    model_raw *= cost_band * pof_gate

    scales_in = fixed_scales or {}
    min_scales = _component_min_scales(best_feasible_cost)
    exploit_norm, s_exp = _robust_normalize(
        exploit_raw, scales_in.get("exploit"), min_scale=min_scales["exploit"]
    )
    boundary_norm, s_bnd = _robust_normalize(
        boundary_raw, scales_in.get("boundary"), min_scale=min_scales["boundary"]
    )
    model_norm, s_mod = _robust_normalize(
        model_raw, scales_in.get("model"), min_scale=min_scales["model"]
    )
    exploit_norm = _soft_cap_normalized(exploit_norm, cap=DEFAULT_EXPLOIT_NORM_CAP)
    boundary_norm = _soft_cap_normalized(boundary_norm, cap=DEFAULT_EXPLORE_NORM_CAP)
    model_norm = _soft_cap_normalized(model_norm, cap=DEFAULT_EXPLORE_NORM_CAP)

    modes = guide.normalized_modes(has_challenger=has_any_challenger)
    combined_valid = (
        modes["exploit"] * exploit_norm
        + modes["boundary"] * boundary_norm
        + modes["model"] * model_norm
    )
    combined_full[valid_indices] = combined_valid

    return AcquisitionScores(
        x_unit=x_arr,
        valid_mask=valid_mask,
        valid_indices=valid_indices,
        namespace=namespace,
        cost_per_m=costs,
        means=means,
        observed_stds=obs_stds,
        latent_stds=lat_stds,
        phys_stds=phys_stds,
        res_stds=res_stds,
        calibrated_stds=cal_stds,
        challenger_means=challenger_means,
        pof_by_constraint=pofs,
        joint_pof=joint_pof,
        corridor_prior=corridor_prior,
        cost_improvement=cost_imp,
        cost_band_weight=cost_band,
        boundary_focus=boundary_focus,
        exploit_raw=exploit_raw,
        boundary_raw=boundary_raw,
        model_raw=model_raw,
        combined_score=combined_full,
        normalization_scales={"exploit": s_exp, "boundary": s_bnd, "model": s_mod},
    )


@dataclass(frozen=True)
class TrustRegionConfig:
    """Configuration for SCBO-style dynamic trust-region sizing and multi-center selection."""

    init_half_width: float = 0.20
    min_half_width: float = 0.025
    max_half_width: float = 0.40
    success_tolerance: int = 3
    failure_tolerance: int = 4
    expand_factor: float = 2.0
    shrink_factor: float = 0.5
    max_feasible_centers: int = 1
    max_near_feasible_centers: int = 1
    improve_tol: float = 1e-4


@dataclass(frozen=True)
class TrustRegionState:
    """Immutable-update state tracking SCBO dynamic trust-region sizing and restarts."""

    half_width: float = 0.20
    success_count: int = 0
    failure_count: int = 0
    restart_count: int = 0
    best_feasible_cost: float | None = None
    last_event: str = "init"


def init_trust_region(
    costs: np.ndarray | Sequence[float],
    feasible_flags: np.ndarray | Sequence[bool],
    config: TrustRegionConfig = TrustRegionConfig(),
) -> TrustRegionState:
    """Initialize SCBO trust-region state strictly from prefix costs and feasibility flags."""
    c_arr = np.asarray(costs, dtype=float)
    f_arr = np.asarray(feasible_flags, dtype=bool)
    if len(c_arr) != len(f_arr):
        raise ValueError("costs and feasible_flags must have equal length")
    best_cost = float(np.min(c_arr[f_arr])) if np.any(f_arr) else None
    return TrustRegionState(
        half_width=float(config.init_half_width),
        success_count=0,
        failure_count=0,
        restart_count=0,
        best_feasible_cost=best_cost,
        last_event="init",
    )


def select_tr_centers(
    x_unit: np.ndarray,
    responses: Mapping[str, np.ndarray] | np.ndarray,
    costs: np.ndarray | Sequence[float],
    feasible_flags: np.ndarray | Sequence[bool],
    *,
    constraint_limits: Mapping[str, float] = DEFAULT_CONSTRAINT_LIMITS,
    config: TrustRegionConfig = TrustRegionConfig(),
    min_center_sep: float = 1e-3,
) -> np.ndarray | None:
    """Select SCBO trust-region anchors: lowest-cost feasible points plus nearest-feasible edges."""
    x_arr = np.atleast_2d(np.asarray(x_unit, dtype=float))
    if len(x_arr) == 0:
        return None
    c_arr = np.asarray(costs, dtype=float)
    f_arr = np.asarray(feasible_flags, dtype=bool)

    if isinstance(responses, Mapping):
        y_mat = np.column_stack([np.asarray(responses[r], dtype=float) for r in gp.RESPONSES])
    else:
        y_mat = np.atleast_2d(np.asarray(responses, dtype=float))
    limits = np.asarray([float(constraint_limits[r]) for r in gp.RESPONSES], dtype=float)

    selected: list[np.ndarray] = []

    def _add_unique(idx: int) -> None:
        vec = x_arr[idx]
        if all(float(np.linalg.norm(vec - prev)) >= min_center_sep for prev in selected):
            selected.append(vec.copy())

    feas_idx = np.where(f_arr)[0]
    if len(feas_idx) > 0:
        order_feas = feas_idx[np.argsort(c_arr[feas_idx], kind="stable")]
        for idx in order_feas:
            _add_unique(int(idx))
            if len(selected) >= config.max_feasible_centers:
                break

    # Normalize excess violations across constraints so near-feasible points compete cleanly.
    infeas_idx = np.where(~f_arr)[0]
    if len(infeas_idx) > 0:
        excess = np.maximum((y_mat[infeas_idx] - limits) / np.maximum(limits, STD_EPS), 0.0)
        max_viol = np.max(excess, axis=1)
        sum_viol = np.sum(excess, axis=1)
        order_infeas = np.lexsort((c_arr[infeas_idx], sum_viol, max_viol))
        target_total = (
            len(selected) + config.max_near_feasible_centers
            if len(feas_idx) > 0
            else max(1, config.max_feasible_centers + config.max_near_feasible_centers)
        )
        for pos in order_infeas:
            _add_unique(int(infeas_idx[pos]))
            if len(selected) >= target_total:
                break

    if not selected:
        order_cost = np.argsort(c_arr, kind="stable")
        _add_unique(int(order_cost[0]))

    return np.vstack(selected)


def update_trust_region(
    state: TrustRegionState,
    *,
    cost: float,
    feasible: bool,
    config: TrustRegionConfig = TrustRegionConfig(),
) -> tuple[TrustRegionState, dict]:
    """Advance SCBO trust-region counters, expanding on streak successes or shrinking/restarting."""
    val = float(cost)
    is_feas = bool(feasible) and math.isfinite(val)

    if state.best_feasible_cost is None:
        improved = is_feas
        next_best = val if is_feas else None
    else:
        improved = is_feas and (val < float(state.best_feasible_cost) - config.improve_tol)
        next_best = val if improved else float(state.best_feasible_cost)

    if improved:
        succ = state.success_count + 1
        fail = 0
    else:
        succ = 0
        fail = state.failure_count + 1

    half_width = float(state.half_width)
    restarts = int(state.restart_count)
    if succ >= config.success_tolerance:
        half_width = min(config.max_half_width, half_width * config.expand_factor)
        succ = 0
        event = "expand"
    elif fail >= config.failure_tolerance:
        shrunk = half_width * config.shrink_factor
        if shrunk < config.min_half_width - 1e-12:
            half_width = float(config.init_half_width)
            fail = 0
            succ = 0
            restarts += 1
            event = "restart"
        else:
            half_width = shrunk
            fail = 0
            event = "shrink"
    else:
        event = "improved" if improved else "hold"

    new_state = replace(
        state,
        half_width=half_width,
        success_count=succ,
        failure_count=fail,
        restart_count=restarts,
        best_feasible_cost=next_best,
        last_event=event,
    )
    return new_state, {
        "improved": improved,
        "event": event,
        "half_width": round(half_width, 5),
        "success_count": succ,
        "failure_count": fail,
        "restart_count": restarts,
        "best_feasible_cost": next_best,
    }


def generate_hybrid_candidates(
    *,
    n_global: int = 1024,
    n_trust_region: int = 512,
    tr_centers: np.ndarray | None = None,
    tr_half_width: float = 0.20,
    semantic_seeds: np.ndarray | None = None,
    seed: int = 2026,
    cached_global_unit: np.ndarray | None = None,
) -> np.ndarray:
    """Build hybrid [global Sobol/cached + local TR + LLM semantic seed] candidates in [0, 1]^8."""
    blocks: list[np.ndarray] = []
    if cached_global_unit is not None and len(cached_global_unit) > 0:
        blocks.append(np.atleast_2d(np.asarray(cached_global_unit, dtype=float)))
    elif n_global > 0:
        sobol = qmc.Sobol(d=len(gp.VARIABLES), scramble=True, seed=seed)
        m = max(1, int(math.ceil(math.log2(n_global))))
        blocks.append(sobol.random_base2(m=m)[:n_global])

    rng = np.random.default_rng(seed + 17)
    if tr_centers is not None and len(tr_centers) > 0 and n_trust_region > 0:
        centers = np.atleast_2d(np.asarray(tr_centers, dtype=float))
        per_center = max(1, n_trust_region // len(centers))
        for center in centers:
            lo = np.clip(center - tr_half_width, 0.0, 1.0)
            hi = np.clip(center + tr_half_width, 0.0, 1.0)
            blocks.append(rng.uniform(lo, hi, size=(per_center, len(gp.VARIABLES))))

    if semantic_seeds is not None and len(semantic_seeds) > 0:
        blocks.append(np.clip(np.atleast_2d(np.asarray(semantic_seeds, dtype=float)), 0.0, 1.0))

    if not blocks:
        return np.empty((0, len(gp.VARIABLES)), dtype=float)
    return np.vstack(blocks)


def optimize_acquisition(
    surrogates: Mapping[str, SurrogateSpec],
    *,
    geometry_eval: GeometryEvaluator,
    scaling: candidates.ReferenceFeatureScaling,
    best_feasible_cost: float | None,
    guidance: AcquisitionGuidance | None = None,
    tr_centers: np.ndarray | None = None,
    tr_half_width: float = 0.20,
    semantic_seeds: np.ndarray | None = None,
    n_global: int = 1024,
    n_trust_region: int = 512,
    top_k_polish: int = 4,
    polish_maxfev: int = 64,
    seed: int = 2026,
    cached_global_unit: np.ndarray | None = None,
    cached_global_namespace: Mapping[str, np.ndarray] | None = None,
    cached_global_cost: np.ndarray | None = None,
    constraint_limits: Mapping[str, float] = DEFAULT_CONSTRAINT_LIMITS,
    cost_weights: Mapping[str, float] = DEFAULT_COST_WEIGHTS,
    excluded_points: frozenset[tuple[float, ...]] = frozenset(),
) -> tuple[np.ndarray, float, dict]:
    """Optimize DA-LCAF via hybrid batch screening followed by derivative-free Powell polish."""
    guide = guidance or AcquisitionGuidance()
    scoring_options = {
        "geometry_eval": geometry_eval,
        "scaling": scaling,
        "best_feasible_cost": best_feasible_cost,
        "guidance": guide,
        "constraint_limits": constraint_limits,
        "cost_weights": cost_weights,
    }
    has_cached_global = (
        cached_global_unit is not None
        and cached_global_namespace is not None
        and len(cached_global_unit) > 0
    )

    if has_cached_global:
        global_unit = np.atleast_2d(np.asarray(cached_global_unit, dtype=float))
        global_scores = score_candidates(
            global_unit,
            surrogates,
            **scoring_options,
            precomputed_valid_mask=np.ones(len(global_unit), dtype=bool),
            precomputed_namespace=cached_global_namespace,
            precomputed_cost=cached_global_cost,
        )
        local_cands = generate_hybrid_candidates(
            n_global=0,
            n_trust_region=n_trust_region,
            tr_centers=tr_centers,
            tr_half_width=tr_half_width,
            semantic_seeds=semantic_seeds,
            seed=seed,
        )
        if len(local_cands) > 0:
            local_scores = score_candidates(
                local_cands,
                surrogates,
                **scoring_options,
            )

            def _peak_or_zero(values: np.ndarray) -> float:
                if len(values) == 0:
                    return 0.0
                peak = float(np.max(values))
                return peak if math.isfinite(peak) and peak > STD_EPS else 0.0

            # Normalize over the combined global+local pool with scale floors so vanishing batch peaks cannot blow up polish.
            min_scales = _component_min_scales(best_feasible_cost)
            fixed_scales = {
                name: max(_peak_or_zero(g_raw), _peak_or_zero(l_raw), min_scales[name])
                for name, g_raw, l_raw in (
                    ("exploit", global_scores.exploit_raw, local_scores.exploit_raw),
                    ("boundary", global_scores.boundary_raw, local_scores.boundary_raw),
                    ("model", global_scores.model_raw, local_scores.model_raw),
                )
            }
            has_any_challenger = any(sp.challenger_fitted is not None for sp in surrogates.values())
            modes = guide.normalized_modes(has_challenger=has_any_challenger)

            def _recombine(sc: AcquisitionScores) -> np.ndarray:
                if len(sc.valid_indices) == 0:
                    return np.empty(0, dtype=float)
                exp_n = _soft_cap_normalized(sc.exploit_raw / fixed_scales["exploit"], cap=DEFAULT_EXPLOIT_NORM_CAP)
                bnd_n = _soft_cap_normalized(sc.boundary_raw / fixed_scales["boundary"], cap=DEFAULT_EXPLORE_NORM_CAP)
                mod_n = _soft_cap_normalized(sc.model_raw / fixed_scales["model"], cap=DEFAULT_EXPLORE_NORM_CAP)
                return (
                    modes["exploit"] * exp_n
                    + modes["boundary"] * bnd_n
                    + modes["model"] * mod_n
                )

            pool_x = np.vstack([global_unit[global_scores.valid_indices], local_cands[local_scores.valid_indices]])
            pool_s = np.concatenate([_recombine(global_scores), _recombine(local_scores)])
        else:
            pool_x = global_unit[global_scores.valid_indices]
            pool_s = global_scores.combined_score[global_scores.valid_indices]
            fixed_scales = global_scores.normalization_scales
    else:
        cands = generate_hybrid_candidates(
            n_global=n_global,
            n_trust_region=n_trust_region,
            tr_centers=tr_centers,
            tr_half_width=tr_half_width,
            semantic_seeds=semantic_seeds,
            seed=seed,
        )
        batch_scores = score_candidates(
            cands,
            surrogates,
            **scoring_options,
        )
        pool_x = cands[batch_scores.valid_indices]
        pool_s = batch_scores.combined_score[batch_scores.valid_indices]
        fixed_scales = batch_scores.normalization_scales

    if excluded_points:
        unused = [point_key(row) not in excluded_points for row in pool_x]
        pool_x, pool_s = pool_x[unused], pool_s[unused]
    if len(pool_x) == 0:
        raise ValueError("no unused geometrically valid candidate found in acquisition batch")

    order = np.argsort(-pool_s, kind="stable")
    best_x = pool_x[order[0]].copy()
    best_score = float(pool_s[order[0]])

    # Select well-separated top seeds for derivative-free Powell polish (handles Shapely kinks safely).
    seeds: list[np.ndarray] = []
    for idx in order:
        cand = pool_x[idx]
        if all(float(np.linalg.norm(cand - prev)) >= 0.05 for prev in seeds):
            seeds.append(cand)
            if len(seeds) >= top_k_polish:
                break
    if polish_maxfev > 0 and top_k_polish > 0 and semantic_seeds is not None and len(semantic_seeds) > 0:
        for sem_row in np.clip(np.atleast_2d(np.asarray(semantic_seeds, dtype=float)), 0.0, 1.0):
            if excluded_points and point_key(sem_row) in excluded_points:
                continue
            if all(float(np.linalg.norm(sem_row - prev)) >= 0.05 for prev in seeds):
                seeds.append(sem_row)

    def _neg_acq(vec: np.ndarray) -> float:
        clipped = np.clip(vec, 0.0, 1.0)
        # Penalize out-of-box steps softly so Powell stays inside [0, 1]^8.
        box_penalty = float(np.sum((vec - clipped) ** 2))
        if excluded_points and point_key(clipped) in excluded_points:
            return 1e6 + box_penalty * 1e4
        res = score_candidates(
            clipped.reshape(1, -1),
            surrogates,
            **scoring_options,
            fixed_scales=fixed_scales,
        )
        if not res.valid_mask[0]:
            return 1e6 + box_penalty * 1e4
        return float(-res.combined_score[0]) + box_penalty * 1e4

    if polish_maxfev > 0:
        for seed_vec in seeds:
            opt = minimize(
                _neg_acq,
                seed_vec,
                method="Powell",
                bounds=[(0.0, 1.0)] * len(gp.VARIABLES),
                options={"maxfev": polish_maxfev, "xtol": 1e-3, "ftol": 1e-4},
            )
            cand_x = np.clip(np.asarray(opt.x, dtype=float), 0.0, 1.0)
            if excluded_points and point_key(cand_x) in excluded_points:
                continue
            scored = score_candidates(
                cand_x.reshape(1, -1),
                surrogates,
                **scoring_options,
                fixed_scales=fixed_scales,
            )
            if scored.valid_mask[0] and float(scored.combined_score[0]) > best_score:
                best_x = cand_x
                best_score = float(scored.combined_score[0])

    final = score_candidates(
        best_x.reshape(1, -1),
        surrogates,
        **scoring_options,
        fixed_scales=fixed_scales,
    )
    if not final.valid_mask[0]:
        raise ValueError("final selected candidate failed geometry check")

    summary = {
        "valid_batch_count": int(len(pool_x)),
        "best_score": best_score,
        "cost_per_m": float(final.cost_per_m[0]),
        "joint_pof": float(final.joint_pof[0]),
        "corridor_prior": float(final.corridor_prior[0]),
        "pof_by_constraint": {r: float(final.pof_by_constraint[r][0]) for r in gp.RESPONSES},
        "predicted_means": {r: float(final.means[r][0]) for r in gp.RESPONSES},
        "calibrated_stds": {r: float(final.calibrated_stds[r][0]) for r in gp.RESPONSES},
        "phys_stds": {r: float(final.phys_stds[r][0]) for r in gp.RESPONSES},
        "res_stds": {r: float(final.res_stds[r][0]) for r in gp.RESPONSES},
        "normalization_scales": fixed_scales,
    }
    return best_x, best_score, summary
