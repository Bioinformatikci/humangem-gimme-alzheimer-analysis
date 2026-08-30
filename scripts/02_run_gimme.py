import ast
import json
import time

import cobra
import gurobipy as gp
from gurobipy import GRB
import numpy as np
import pandas as pd
from scipy import sparse

from common import ROOT, CONFIG, path_from_config, ensure_dirs


def gpr_score(reaction, gene_scores):
    """Map gene expression onto one reaction by evaluating its Human-GEM GPR rule."""
    if not reaction.gene_reaction_rule:
        return np.nan

    def eval_node(node):
        if isinstance(node, ast.Expression):
            return eval_node(node.body)
        if isinstance(node, ast.Name):
            return gene_scores.get(node.id, np.nan)
        if isinstance(node, ast.BoolOp):
            vals = [eval_node(v) for v in node.values]
            if isinstance(node.op, ast.And):
                return np.nan if any(pd.isna(v) for v in vals) else min(vals)
            if isinstance(node.op, ast.Or):
                vals = [v for v in vals if pd.notna(v)]
                return max(vals) if vals else np.nan
        return np.nan

    return eval_node(reaction.gpr.body)


def gimme_scores(raw_scores):
    """Shift reaction scores and define the GIMME activity threshold."""
    finite = np.isfinite(raw_scores)
    shifted = np.full(raw_scores.shape, -1.0, dtype=float)
    values = raw_scores[finite]
    offset = abs(float(np.nanmin(values))) + 1e-6 if values.size and np.nanmin(values) <= 0 else 0.0
    shifted[finite] = values + offset
    threshold = float(np.nanpercentile(shifted[finite], 25))
    return shifted, threshold, offset


def solve_gimme(s_matrix, lb, ub, objective_index, scores, threshold, group):
    """Solve the GIMME linear program for one sample group with licensed Gurobi."""
    penalties = np.zeros(scores.shape, dtype=float)
    low = (scores >= 0) & (scores < threshold)
    penalties[low] = threshold - scores[low]

    model = gp.Model(f"gimme_{group}")
    model.Params.OutputFlag = 0
    model.Params.Threads = 0
    model.Params.TimeLimit = CONFIG["gurobi_time_limit_seconds"]
    v = model.addMVar(len(lb), lb=lb, ub=ub, name="v")
    model.addMConstr(s_matrix, v, "=", np.zeros(s_matrix.shape[0]), name="mass_balance")

    model.setObjective(v[objective_index], GRB.MAXIMIZE)
    print(f"{group}: maximizing required objective", flush=True)
    model.optimize()
    if model.Status != GRB.OPTIMAL:
        raise RuntimeError(f"{group}: objective max failed, Gurobi status {model.Status}")

    objective_max = float(v.X[objective_index])
    model.addConstr(v[objective_index] >= CONFIG["objective_fraction"] * objective_max)

    penalized = np.where(penalties > 0)[0]
    y = model.addMVar(len(penalized), lb=0.0, name="abs_low_flux")
    model.addConstr(y >= v[penalized])
    model.addConstr(y >= -v[penalized])
    model.setObjective(penalties[penalized] @ y, GRB.MINIMIZE)
    print(f"{group}: minimizing GIMME penalty", flush=True)
    model.optimize()
    if model.Status != GRB.OPTIMAL:
        raise RuntimeError(f"{group}: GIMME failed, Gurobi status {model.Status}")

    fluxes = np.array(v.X, dtype=float)
    active = (scores > threshold) | (np.abs(fluxes) >= CONFIG["activity_flux_cutoff"])
    return fluxes, np.where(active)[0], objective_max, float(model.ObjVal), int(len(penalized))


def save_context_model(base_model, active_reactions, group):
    """Save the extracted context-specific metabolic model as SBML."""
    context = base_model.copy()
    keep = set(active_reactions)
    context.remove_reactions([r for r in context.reactions if r.id not in keep], remove_orphans=True)
    context.id = f"OLD3_{group}_GIMME_GEM"
    cobra.io.write_sbml_model(context, str(ROOT / "results" / "models" / f"{group}_GIMME_GEM.xml"))
    return context


def main():
    ensure_dirs()
    model = cobra.io.read_sbml_model(str(path_from_config("human_gem")))
    profiles = pd.read_csv(ROOT / "data" / "processed" / "ad_control_expression_profiles_median.tsv", sep="\t", index_col=0)
    profiles.index = profiles.index.astype(str)

    reaction_ids = [r.id for r in model.reactions]
    objective_index = reaction_ids.index(CONFIG["objective_reaction"])
    s_matrix = sparse.csr_matrix(cobra.util.array.create_stoichiometric_matrix(model, array_type="lil"))
    lb = np.array([r.lower_bound for r in model.reactions], dtype=float)
    ub = np.array([r.upper_bound for r in model.reactions], dtype=float)

    activity = pd.DataFrame(0, index=reaction_ids, columns=["AD", "Control"], dtype=int)
    score_table = pd.DataFrame(index=reaction_ids)
    flux_table = pd.DataFrame(index=reaction_ids)
    summary = []

    for group, column in {"AD": "AD_median_expression", "Control": "Control_median_expression"}.items():
        # GPR score calculation: evaluate each Human-GEM reaction rule against the group expression profile.
        print(f"{group}: computing GPR reaction scores", flush=True)
        raw = np.array([gpr_score(r, profiles[column].to_dict()) for r in model.reactions], dtype=float)

        # GIMME threshold: use the lower quartile of shifted finite reaction scores as the activity cutoff.
        shifted, threshold, offset = gimme_scores(raw)
        print(f"{group}: finite reaction scores = {int(np.isfinite(raw).sum())}", flush=True)

        # LP solution step: maximize the required objective, then minimize flux through low-score reactions.
        fluxes, active_idx, objective_max, penalty_value, n_penalized = solve_gimme(
            s_matrix, lb, ub, objective_index, shifted, threshold, group
        )

        # Context-specific model output: keep active reactions and save the extracted SBML model.
        active_rxns = [reaction_ids[i] for i in active_idx]
        context = save_context_model(model, active_rxns, group)
        activity.loc[active_rxns, group] = 1
        score_table[f"{group}_reaction_score_raw"] = raw
        score_table[f"{group}_reaction_score_gimme_shifted"] = shifted
        flux_table[f"{group}_gimme_flux"] = fluxes
        summary.append(
            {
                "group": group,
                "objective_reaction": CONFIG["objective_reaction"],
                "objective_name": CONFIG["objective_name"],
                "objective_fraction": CONFIG["objective_fraction"],
                "objective_max": objective_max,
                "gimme_penalty_objective": penalty_value,
                "expression_threshold_p25_shifted": threshold,
                "score_shift_offset": offset,
                "finite_raw_reaction_scores": int(np.isfinite(raw).sum()),
                "penalized_low_reactions": n_penalized,
                "active_reactions": len(active_rxns),
                "inactive_reactions": len(reaction_ids) - len(active_rxns),
                "model_metabolites": len(context.metabolites),
                "model_genes": len(context.genes),
            }
        )

    for df in [activity, score_table, flux_table]:
        df.index.name = "reaction_id"
    activity.to_csv(ROOT / "results" / "tables" / "ad_control_gimme_activity_matrix.tsv", sep="\t")
    score_table.to_csv(ROOT / "results" / "tables" / "ad_control_reaction_scores_for_gimme.tsv", sep="\t")
    flux_table.to_csv(ROOT / "results" / "tables" / "ad_control_gimme_fluxes.tsv", sep="\t")
    pd.DataFrame(summary).to_csv(ROOT / "results" / "reports" / "gimme_summary.tsv", sep="\t", index=False)

    ad = set(activity.index[activity["AD"] == 1])
    control = set(activity.index[activity["Control"] == 1])
    comparison = {
        "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "shared_active_reactions": len(ad & control),
        "ad_only_active_reactions": len(ad - control),
        "control_only_active_reactions": len(control - ad),
        "both_inactive_reactions": len(set(activity.index) - (ad | control)),
    }
    (ROOT / "results" / "reports" / "ad_control_gimme_comparison.json").write_text(
        json.dumps(comparison, indent=2), encoding="utf-8"
    )
    print(json.dumps(comparison, indent=2))


if __name__ == "__main__":
    main()
