"""Shared stage-aware four-dimensional GP validation helpers.

Replaces raw Leave-One-Out (LOO) gating with four complementary dimensions:
1. Full-fit Bayesian model evidence (raw LML, MAP objective, signal share).
2. Closed-form analytical GP LOO (Rasmussen & Williams eq. 5.12) at the MAP mode.
3. Refitted out-of-sample probabilistic density calibration (NLPD).
4. Stage-specific out-of-sample generalization:
   - Stage A (cold start, t == 20): Repeated Stratified K-Fold (5x3) NLPD guard.
   - Stage B (sequential, t > 20): Ward Spatial-Cluster CV (Clust-K) plus strictly
     causal expanding-window Prequential validation (including sparse exploration).
"""

from __future__ import annotations

import math
from typing import Callable

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from sklearn.model_selection import RepeatedStratifiedKFold

STD_EPS = 1e-12
DEFAULT_CLUSTER_COUNT = 8
DEFAULT_REP_SPLITS = 5
DEFAULT_REP_REPEATS = 3
DEFAULT_PREQ_MAX_STEPS = 24
DEFAULT_EXPLORE_NN_CUTOFF = 0.75
DEFAULT_MIN_EXPLORE_STEPS = 4


def compute_nlpd(y: np.ndarray, mean: np.ndarray, std: np.ndarray) -> float:
    """Compute mean Gaussian Negative Log Predictive Density (lower is better)."""
    y_arr = np.asarray(y, dtype=float)
    mu_arr = np.asarray(mean, dtype=float)
    sd_arr = np.maximum(np.asarray(std, dtype=float), STD_EPS)
    residual = y_arr - mu_arr
    return float(np.mean(0.5 * np.log(2.0 * math.pi * (sd_arr ** 2)) + (residual ** 2) / (2.0 * (sd_arr ** 2))))


def score_predictions(
    y: np.ndarray,
    prediction: np.ndarray,
    std: np.ndarray,
    reference_scale: float,
) -> dict:
    """Compute point-error and probabilistic density metrics on one prediction vector."""
    y_arr = np.asarray(y, dtype=float)
    pred_arr = np.asarray(prediction, dtype=float)
    sd_arr = np.maximum(np.asarray(std, dtype=float), STD_EPS)
    residual = y_arr - pred_arr
    rmse = float(np.sqrt(np.mean(residual ** 2)))
    mae = float(np.mean(np.abs(residual)))
    return {
        "rmse_m": rmse,
        "nrmse": rmse / float(reference_scale),
        "mae_m": mae,
        "nlpd": compute_nlpd(y_arr, pred_arr, sd_arr),
        "predicted_m": pred_arr.tolist(),
        "predicted_std_m": sd_arr.tolist(),
        "residual_m": residual.tolist(),
    }


def analytical_gp_loo(fitted: tuple, y: np.ndarray, reference_scale: float) -> dict:
    """Compute closed-form fixed-hyperparameter GP LOO (R&W eq. 5.12) in O(1) solves."""
    model, y_mean, y_scale, _ = fitted
    y_arr = np.asarray(y, dtype=float)
    y_norm = (y_arr - y_mean) / y_scale
    L = np.asarray(model.L_, dtype=float)
    L_inv = np.linalg.solve(L, np.eye(len(y_norm), dtype=float))
    diag_kinv = np.maximum(np.sum(L_inv ** 2, axis=0), STD_EPS)
    mu_norm_loo = y_norm - np.asarray(model.alpha_, dtype=float) / diag_kinv
    var_norm_loo = 1.0 / diag_kinv
    mu_loo = y_mean + y_scale * mu_norm_loo
    std_loo = np.maximum(y_scale * np.sqrt(var_norm_loo), STD_EPS)
    return {
        **score_predictions(y_arr, mu_loo, std_loo, reference_scale),
        "folds": len(y_arr),
    }


def full_fit_evidence(
    fitted: tuple,
    y: np.ndarray,
    reference_scale: float,
    *,
    physical_share: float = 0.0,
) -> dict:
    """Extract exact raw LML, MAP objective, and analytical GP LOO from a single full fit."""
    model = fitted[0]
    raw_lml = float(model.log_marginal_likelihood(model.kernel_.theta))
    map_score = float(model.log_marginal_likelihood_value_)
    return {
        "raw_lml": raw_lml,
        "map_score": map_score,
        "physical_signal_share": float(physical_share),
        "ana_loo": analytical_gp_loo(fitted, y, reference_scale),
        "fit_warnings": list(fitted[3]),
    }


def spatial_cluster_folds(
    x: np.ndarray,
    *,
    n_clusters: int = DEFAULT_CLUSTER_COUNT,
    min_train: int = 10,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Partition 8D normalized inputs into spatially contiguous Ward clusters."""
    n = len(x)
    if n < 4:
        raise ValueError("need at least 4 samples for spatial cluster CV")
    target_k = min(n_clusters, max(2, n // 3))
    min_train_eff = min(min_train, max(2, n // 2))
    Z = linkage(np.asarray(x, dtype=float), method="ward")
    for k in range(target_k, 1, -1):
        labels = fcluster(Z, t=k, criterion="maxclust")
        folds = []
        valid = True
        for cid in sorted(set(labels.tolist())):
            te = np.where(labels == cid)[0]
            tr = np.where(labels != cid)[0]
            if len(te) == 0 or len(tr) < min_train_eff:
                valid = False
                break
            folds.append((tr, te))
        if valid and len(folds) >= 2:
            return folds
    # Fallback balanced deterministic chunks when coordinates degenerate
    idx = np.arange(n)
    chunks = [chunk for chunk in np.array_split(idx, min(n_clusters, n)) if len(chunk) > 0]
    return [(np.setdiff1d(idx, te), te) for te in chunks]


def cluster_cv_evaluate(
    fit_predict_fn: Callable[[np.ndarray, np.ndarray, int], tuple[np.ndarray, np.ndarray, list[str]]],
    x: np.ndarray,
    y: np.ndarray,
    reference_scale: float,
    *,
    n_clusters: int = DEFAULT_CLUSTER_COUNT,
) -> dict:
    """Evaluate out-of-cluster spatial generalization across Ward cluster folds."""
    y_arr = np.asarray(y, dtype=float)
    folds = spatial_cluster_folds(x, n_clusters=n_clusters)
    preds = np.empty(len(y_arr), dtype=float)
    stds = np.empty(len(y_arr), dtype=float)
    warnings_all: list[str] = []
    for fold_idx, (tr, te) in enumerate(folds):
        mu, sd, warns = fit_predict_fn(tr, te, fold_idx)
        preds[te] = mu
        stds[te] = np.maximum(sd, STD_EPS)
        warnings_all.extend(warns)
    return {
        **score_predictions(y_arr, preds, stds, reference_scale),
        "folds": len(folds),
        "fit_warnings": warnings_all,
    }


def repeated_stratified_cv_evaluate(
    fit_predict_fn: Callable[[np.ndarray, np.ndarray, int], tuple[np.ndarray, np.ndarray, list[str]]],
    x: np.ndarray,
    y: np.ndarray,
    reference_scale: float,
    *,
    n_splits: int = DEFAULT_REP_SPLITS,
    n_repeats: int = DEFAULT_REP_REPEATS,
    seed: int = 2026,
) -> dict:
    """Evaluate Repeated Stratified K-Fold CV (used at cold-start as refitted NLPD guard)."""
    y_arr = np.asarray(y, dtype=float)
    n = len(y_arr)
    splits = min(n_splits, max(2, n // 4))
    strata_count = min(4, max(2, n // splits))
    yq = np.argsort(np.argsort(y_arr)) * strata_count // n
    rskf = RepeatedStratifiedKFold(n_splits=splits, n_repeats=n_repeats, random_state=seed)
    all_folds = list(rskf.split(x, yq))

    repeat_nlpds: list[float] = []
    repeat_nrmses: list[float] = []
    repeat_maes: list[float] = []
    warnings_all: list[str] = []
    last_preds = np.empty(n, dtype=float)
    last_stds = np.empty(n, dtype=float)

    for rep in range(n_repeats):
        preds = np.empty(n, dtype=float)
        stds = np.empty(n, dtype=float)
        for fold_i in range(splits):
            tr, te = all_folds[rep * splits + fold_i]
            mu, sd, warns = fit_predict_fn(tr, te, rep * splits + fold_i)
            preds[te] = mu
            stds[te] = np.maximum(sd, STD_EPS)
            warnings_all.extend(warns)
        scored = score_predictions(y_arr, preds, stds, reference_scale)
        repeat_nlpds.append(scored["nlpd"])
        repeat_nrmses.append(scored["nrmse"])
        repeat_maes.append(scored["mae_m"])
        last_preds, last_stds = preds, stds

    mean_nrmse = float(np.mean(repeat_nrmses))
    return {
        "rmse_m": mean_nrmse * float(reference_scale),
        "nrmse": mean_nrmse,
        "mae_m": float(np.mean(repeat_maes)),
        "nlpd": float(np.mean(repeat_nlpds)),
        "repeat_nlpds": repeat_nlpds,
        "repeat_nrmses": repeat_nrmses,
        "folds_per_repeat": splits,
        "repeats": n_repeats,
        "predicted_m": last_preds.tolist(),
        "predicted_std_m": last_stds.tolist(),
        "residual_m": (y_arr - last_preds).tolist(),
        "fit_warnings": warnings_all,
    }


def prior_prefix_nn_distances(x: np.ndarray, *, start_index: int = 20) -> np.ndarray:
    """Compute each sequential sample's 8D Euclidean distance to its strictly earlier prefix."""
    x_arr = np.asarray(x, dtype=float)
    if len(x_arr) <= start_index:
        return np.empty(0, dtype=float)
    dists = []
    for k in range(start_index, len(x_arr)):
        diffs = x_arr[:k] - x_arr[k]
        dists.append(float(np.min(np.linalg.norm(diffs, axis=1))))
    return np.asarray(dists, dtype=float)


def prequential_evaluate(
    fit_predict_fn: Callable[[np.ndarray, np.ndarray, int], tuple[np.ndarray, np.ndarray, list[str]]],
    x: np.ndarray,
    y: np.ndarray,
    reference_scale: float,
    *,
    start_index: int = 20,
    max_steps: int = DEFAULT_PREQ_MAX_STEPS,
    explore_nn_cutoff: float = DEFAULT_EXPLORE_NN_CUTOFF,
    min_explore_steps: int = DEFAULT_MIN_EXPLORE_STEPS,
) -> dict | None:
    """Evaluate strictly causal 1-step-ahead forecasts over sequential steps in [start_index, len(y))."""
    n = len(y)
    if n <= start_index:
        return None
    y_arr = np.asarray(y, dtype=float)
    eval_start = max(start_index, n - max_steps)
    eval_indices = list(range(eval_start, n))
    preds = np.empty(len(eval_indices), dtype=float)
    stds = np.empty(len(eval_indices), dtype=float)
    warnings_all: list[str] = []

    for pos, k in enumerate(eval_indices):
        tr = np.arange(k, dtype=int)
        te = np.array([k], dtype=int)
        mu, sd, warns = fit_predict_fn(tr, te, 0)
        preds[pos] = float(mu[0])
        stds[pos] = max(float(sd[0]), STD_EPS)
        warnings_all.extend(warns)

    y_eval = y_arr[eval_start:n]
    scored = score_predictions(y_eval, preds, stds, reference_scale)
    prev_nn = prior_prefix_nn_distances(x, start_index=eval_start)
    explore_mask = prev_nn >= explore_nn_cutoff
    explore_steps = int(np.count_nonzero(explore_mask))
    explore_nrmse = None
    explore_nlpd = None
    if explore_steps >= min_explore_steps:
        exp_res = y_eval[explore_mask] - preds[explore_mask]
        explore_nrmse = float(np.sqrt(np.mean(exp_res ** 2))) / float(reference_scale)
        explore_nlpd = compute_nlpd(y_eval[explore_mask], preds[explore_mask], stds[explore_mask])

    return {
        **scored,
        "steps": len(eval_indices),
        "sample_indices": [k + 1 for k in eval_indices],
        "explore_steps": explore_steps,
        "explore_nrmse": explore_nrmse,
        "explore_nlpd": explore_nlpd,
        "fit_warnings": warnings_all,
    }


def relative_gain(before: float | None, after: float | None) -> float | None:
    """Return relative reduction (before - after) / before, treating 0==0 as 0.0."""
    if before is None or after is None:
        return None
    if before == after:
        return 0.0
    if before <= 0:
        return None
    return float(1.0 - after / before)
