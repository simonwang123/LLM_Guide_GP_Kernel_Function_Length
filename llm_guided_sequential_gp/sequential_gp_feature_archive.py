"""Rebuild formula history from scored prefixes and sealed predictions."""

from __future__ import annotations

import ast
import math

if __package__:
    from . import sequential_gp_feature_candidates as candidates
    from . import sequential_gp_model as gp
    from . import sequential_gp_validation as validation
else:
    import sequential_gp_feature_candidates as candidates
    import sequential_gp_model as gp
    import sequential_gp_validation as validation


SCHEMA_VERSION = 1


def canonical_expression(expression: str) -> str:
    """Normalize formatting and aliases without algebraically rewriting the formula."""
    expression = expression.strip()
    try:
        tree = ast.parse(expression, mode="eval")
        for node in ast.walk(tree):
            if isinstance(node, ast.Name):
                node.id = candidates.ALIAS_TO_CANONICAL.get(node.id, node.id)
        return ast.unparse(tree)
    except (SyntaxError, ValueError, RecursionError):
        return expression


def formula_id(expression: str) -> str:
    return gp.canonical_sha256({"expression": canonical_expression(expression)})


def score_summary(score: dict | None) -> dict | None:
    if score is None:
        return None
    fields = ("rmse_m", "nrmse", "mae_m", "nlpd", "folds", "steps", "explore_steps", "explore_nrmse", "explore_nlpd")
    return {
        **{key: score[key] for key in ("raw_lml", "map_score", "physical_signal_share_mean", "length_scales",
                                      "optimizer_failure_count") if key in score},
        **{name: {key: score[name][key] for key in fields if key in score[name]}
           for name in ("ana_loo", "cluster", "prequential") if score.get(name) is not None},
    }


def cold_start_checks(settings: dict, previous: dict, trial: dict, round_number: int) -> dict:
    """Rebuild only checks supported by the saved cold-start report and settings."""
    map_limits = settings.get("minimum_delta_map", ())
    min_map = map_limits[round_number - 1] if 0 < round_number <= len(map_limits) else None
    specs = {
        "delta_map": (trial.get("delta_map"), min_map, ">="),
        "physical_signal_share": (trial.get("physical_signal_share_mean"),
                                  settings.get("minimum_physical_signal_share"), ">="),
        "prior_penalty_increase": (trial.get("prior_penalty_increase"),
                                   settings.get("max_prior_penalty_increase"), "<="),
        "ana_loo_gain": (trial.get("ana_loo_gain"), settings.get("minimum_analytical_loo_gain"), ">="),
        "ana_nlpd_gain": (trial.get("ana_nlpd_gain"), settings.get("minimum_analytical_nlpd_gain"), ">="),
        "optimizer_failures": (trial.get("optimizer_failure_count"), previous.get("optimizer_failure_count"), "<="),
    }
    checks = {
        name: {"value": value, "threshold": limit, "operator": op,
               "passed": value >= limit if op == ">=" else value <= limit}
        for name, (value, limit, op) in specs.items() if value is not None and limit is not None
    }
    lengths = trial.get("physical_length_scales")
    upper = settings.get("max_active_physical_length_scale")
    if lengths is not None and upper is not None and "ard_active" in trial:
        checks["physical_length_scales"] = {"value": lengths, "threshold": upper, "operator": "all <=",
                                            "expected_count": round_number, "passed": trial["ard_active"]}
    return checks


class FeatureArchive:
    """A run-local archive rebuilt in reveal order, never loaded from a later export."""

    def __init__(self, selection: dict, *, selection_sha256: str, run_sha256: str):
        self.selection_sha256 = selection_sha256
        self.run_sha256 = run_sha256
        self.initial_settings = selection.get("settings", {})
        self.last_revealed_t = selection["train_count"]
        self.formulas: dict[str, dict] = {}
        self.screening: list[dict] = []
        self.trials: list[dict] = []
        self.decisions: list[dict] = []
        self.online: list[dict] = []
        self._record_initial(selection)

    def _register(self, item: dict, origin: dict) -> str | None:
        expression = item.get("expression")
        if not isinstance(expression, str) or not expression.strip():
            return None
        key = formula_id(expression)
        self.formulas.setdefault(key, {
            "formula_id": key, "expression": expression, "canonical_expression": canonical_expression(expression),
            "name": item.get("name"), "physical_rationale": item.get("physical_rationale"),
            "first_seen": origin,
        })
        return key

    def _record_initial(self, selection: dict) -> None:
        t = selection["train_count"]
        for response, result in selection["responses"].items():
            origin = {"stage": "initial", "t": t, "response": response}
            names = {item["name"]: self._register(item, origin) for item in result["screening"]}
            for item in result["screening"]:
                self.screening.append({**origin, **item, "formula_id": names[item["name"]],
                                       "related_formula_id": names.get(item.get("retained_instead"))})
            active = []
            baseline = result.get("baseline_validation", {})
            for rnd in result.get("rounds", []):
                number = rnd["step"]
                winner = rnd["best_candidate"] if rnd.get("accepted") else None
                for name, trial in rnd["trials"].items():
                    key = names[name]
                    self.trials.append({
                        **origin, "round": number, "action": "add", "formula_id": key,
                        "before": active, "after": [*active, key], "status": "scored",
                        "adopted": name == winner, "baseline": baseline, "score": trial,
                        "gate_passed": trial.get("passes_gate"),
                        "checks": cold_start_checks(self.initial_settings, baseline, trial, number),
                    })
                if winner is not None:
                    active = [*active, names[winner]]
                    baseline = rnd["trials"][winner]
            self.decisions.append({**origin, "action": "initial_selection", "before": [],
                                   "after": [names[name] for name in result["selected"]]})

    def record_decision(self, decision: dict) -> None:
        t = decision["sample_count"]
        if t != self.last_revealed_t:
            raise ValueError(f"cannot archive the decision at t={t} with {self.last_revealed_t} revealed samples")
        for response, result in decision["responses"].items():
            if result["decision"] == "not_triggered":
                continue
            origin = {"stage": "sequential", "t": t, "response": response,
                      "decision_signature": decision["signature"]}
            proposals = {}
            for item in decision["proposal_validation"].get(response, []):
                key = self._register(item.get("formula", item), origin)
                if item["status"] == "valid":
                    proposals[item["name"]] = key
                self.screening.append({**origin, **item, "formula_id": key})
            for item in result["redundant_proposals"]:
                self.screening.append({**origin, **item, "formula_id": proposals.get(item["name"]),
                                       "related_formula_id": proposals.get(item.get("retained_instead"))})

            before = [self._register(item, origin) for item in result["shadow_features"]]
            after = [self._register(item, origin) for item in result["active_features"]]
            adopted_trial = result["best_trial"] if result["decision"] == "adopted" else None
            baseline = score_summary(result["shadow_validation"])
            standard = score_summary(result["standard_8d_validation"])
            for trial in result["trials"]:
                gate = trial.get("gate", {})
                self.trials.append({
                    **origin, "round": 1, "action": trial["action"], "formula_id": proposals.get(trial["added"]),
                    "before": before, "after": [self._register(item, origin) for item in trial["feature_set"]],
                    "status": trial["status"], "reason": trial.get("reason", trial.get("reasons")),
                    "retained_correlations": trial.get("rho_retained_features", {}),
                    "adopted": trial == adopted_trial, "baseline": baseline, "standard_8d": standard,
                    "score": score_summary(trial.get("validation")), "composite_gain": gate.get("composite_gain"),
                    "delta_map": gate.get("delta_map"), "gate_passed": gate.get("gate_passed"),
                    "checks": gate.get("checks", {}),
                })
            self.decisions.append({**origin, "action": adopted_trial["action"] if adopted_trial else "retain",
                                   "before": before, "after": after, "status": result["decision"],
                                   "reply_status": decision["reply"]["status"],
                                   "reply_error": decision["reply"].get("parse_error", decision["reply"].get("error"))})

    def record_online(self, sample_index: int, design_id: str, actual, forecasts: dict) -> None:
        if sample_index != self.last_revealed_t + 1:
            raise ValueError(f"expected online evidence for sample {self.last_revealed_t + 1}, got {sample_index}")
        for response, observed in zip(gp.RESPONSES, actual, strict=True):
            self.online.append({
                "sample_index": sample_index, "design_id": design_id, "response": response, "observed_m": float(observed),
                "arms": {arm: {field: prediction[field] for field in
                               ("mean_m", "observed_std_m", "formula_ids", "formula_fallback")}
                         for arm, prediction in forecasts[response].items()},
            })
        self.last_revealed_t = sample_index

    def _online_summary(self, trial: dict, t: int) -> dict | None:
        squared, standard_squared, density, standard_density, samples = [], [], [], [], []
        for row in self.online:
            sample = row["sample_index"]
            if row["response"] != trial["response"] or not trial["t"] < sample <= t:
                continue
            pred = next((p for p in row["arms"].values()
                         if p["formula_ids"] == trial["after"] and p["formula_fallback"] is None), None)
            if pred is None:
                continue
            samples.append(sample)
            base = row["arms"]["standard"]
            y = row["observed_m"]
            squared.append((y - pred["mean_m"]) ** 2)
            standard_squared.append((y - base["mean_m"]) ** 2)
            density.append(validation.compute_nlpd([y], [pred["mean_m"]], [pred["observed_std_m"]]))
            standard_density.append(validation.compute_nlpd([y], [base["mean_m"]], [base["observed_std_m"]]))
        if not samples:
            return None
        rmse = math.sqrt(sum(squared) / len(samples))
        baseline_rmse = math.sqrt(sum(standard_squared) / len(samples))
        return {"count": len(samples), "first_sample": samples[0], "last_sample": samples[-1],
                "rmse_gain_vs_8d": validation.relative_gain(baseline_rmse, rmse),
                "nlpd_increase_vs_8d": (sum(density) - sum(standard_density)) / len(samples)}

    def feedback(self, response: str, active: list[dict], t: int) -> list[dict]:
        """Choose up to three relevant examples, retaining same-step add/replace contrasts."""
        active_ids = [formula_id(item["expression"]) for item in active]
        seen = [row for row in self.trials if row["response"] == response and row["formula_id"] is not None
                and row["status"] == "scored" and (row["t"] < t or row["stage"] == "initial" and row["t"] == t)]

        def relevance(row):
            # A trial using the sequential protocol is a better guide than a cold-start score.
            return row["stage"] == "sequential", row["before"] == active_ids, row["t"], row["round"]

        adopted, near_misses, contrasts = [], [], []
        for row in seen:
            if row["adopted"]:
                adopted.append((row, self._online_summary(row, t)))
            else:
                contrasts.append(row)
                gain = row.get("composite_gain") if row["stage"] == "sequential" else row["score"].get("ana_loo_gain")
                if gain is not None and gain > 0:
                    near_misses.append(row)
        adopted.sort(key=lambda pair: (pair[1] is not None, *relevance(pair[0])), reverse=True)
        near_misses.sort(key=lambda row: (*relevance(row), row["gate_passed"] is True,
                                         -sum(not check["passed"] for check in row["checks"].values())), reverse=True)
        contrasts.sort(key=relevance, reverse=True)

        selected = []
        used = set()
        for label, examples in (("adopted", adopted), ("near_miss", [(row, None) for row in near_misses]),
                                ("contrast", [(row, None) for row in contrasts])):
            for trial, online in examples:
                key = trial["formula_id"]
                if key in used:
                    continue
                related = [row for row in seen if row["formula_id"] == key and row["t"] == trial["t"]]
                removed = any(key in decision["before"] and key not in decision["after"]
                              and decision["response"] == response and decision["t"] < t for decision in self.decisions)
                selected.append({
                    "formula_id": key, "expression": self.formulas[key]["expression"], "kind": label,
                    "active": key in active_ids, "previously_removed": removed, "online": online,
                    "trials": [{
                        "t": row["t"], "round": row["round"], "stage": row["stage"], "action": row["action"],
                        "before": [self.formulas[k]["expression"] for k in row["before"]],
                        "composite_gain": row.get("composite_gain"),
                        "delta_map": row.get("delta_map", (row["score"] or {}).get("delta_map")),
                        "ana_loo_gain": (row["score"] or {}).get("ana_loo_gain"),
                        "gate_passed": row["gate_passed"], "adopted": row["adopted"],
                        "failed_checks": {name: check for name, check in row["checks"].items() if not check["passed"]},
                    } for row in related],
                })
                used.add(key)
                break
        return selected

    def export(self) -> dict:
        return {"schema_version": SCHEMA_VERSION, "run_sha256": self.run_sha256,
                "initial_selection_sha256": self.selection_sha256, "initial_settings": self.initial_settings,
                "last_revealed_t": self.last_revealed_t, "formulas": self.formulas, "screening": self.screening,
                "trials": self.trials, "decisions": self.decisions, "online": self.online}
