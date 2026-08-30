import json

import cobra
import numpy as np
import pandas as pd

from common import ROOT, path_from_config, ensure_dirs


def main():
    ensure_dirs()
    reports = ROOT / "results" / "reports"
    issues = []

    samples = pd.read_csv(ROOT / "data" / "processed" / "sample_groups.tsv", sep="\t")
    gene_tpm = pd.read_csv(ROOT / "data" / "processed" / "gene_tpm_matrix.tsv", sep="\t", index_col=0)
    log_tpm = pd.read_csv(ROOT / "data" / "processed" / "gene_log2_tpm_plus1_matrix.tsv", sep="\t", index_col=0)
    profiles = pd.read_csv(ROOT / "data" / "processed" / "ad_control_expression_profiles_median.tsv", sep="\t", index_col=0)
    scores = pd.read_csv(ROOT / "results" / "tables" / "ad_control_reaction_scores_for_gimme.tsv", sep="\t", index_col=0)
    activity = pd.read_csv(ROOT / "results" / "tables" / "ad_control_gimme_activity_matrix.tsv", sep="\t", index_col=0)
    model = cobra.io.read_sbml_model(str(path_from_config("human_gem")))

    ad_samples = samples.loc[samples["group"] == "AD", "sample"].tolist()
    control_samples = samples.loc[samples["group"] == "Control", "sample"].tolist()
    full_rxns = [r.id for r in model.reactions]

    qc = {
        "ad_samples": ad_samples,
        "control_samples": control_samples,
        "gene_tpm_shape": list(gene_tpm.shape),
        "profile_shape": list(profiles.shape),
        "duplicate_gene_ids": int(gene_tpm.index.duplicated().sum()),
        "expression_nan_cells": int(gene_tpm.isna().sum().sum() + log_tpm.isna().sum().sum() + profiles.isna().sum().sum()),
        "log2_tpm_plus1_max_diff": float((log_tpm - np.log2(gene_tpm + 1)).abs().to_numpy().max()),
        "profiles_max_diff": float(
            (
                profiles
                - pd.DataFrame(
                    {
                        "AD_median_expression": log_tpm[ad_samples].median(axis=1),
                        "Control_median_expression": log_tpm[control_samples].median(axis=1),
                    }
                )
            ).abs().to_numpy().max()
        ),
        "activity_shape": list(activity.shape),
        "activity_values": sorted(pd.unique(activity.to_numpy().ravel()).tolist()),
        "activity_index_matches_humangem": activity.index.astype(str).tolist() == full_rxns,
        "scores_index_matches_humangem": scores.index.astype(str).tolist() == full_rxns,
        "AD_finite_reaction_scores": int(np.isfinite(scores["AD_reaction_score_raw"].to_numpy(dtype=float)).sum()),
        "Control_finite_reaction_scores": int(np.isfinite(scores["Control_reaction_score_raw"].to_numpy(dtype=float)).sum()),
    }

    if qc["duplicate_gene_ids"]:
        issues.append("Duplicate gene IDs found.")
    if qc["expression_nan_cells"]:
        issues.append("NaN found in expression files.")
    if qc["log2_tpm_plus1_max_diff"] > 1e-10 or qc["profiles_max_diff"] > 1e-10:
        issues.append("Processed expression does not recompute exactly.")
    if qc["activity_values"] != [0, 1]:
        issues.append("Activity matrix is not binary.")
    if not qc["activity_index_matches_humangem"] or not qc["scores_index_matches_humangem"]:
        issues.append("Reaction order does not match Human-GEM.")

    xml_qc = []
    for group in ["AD", "Control"]:
        context = cobra.io.read_sbml_model(str(ROOT / "results" / "models" / f"{group}_GIMME_GEM.xml"))
        xml_rxns = set(r.id for r in context.reactions)
        active_rxns = set(activity.index[activity[group] == 1].astype(str))
        xml_qc.append(
            {
                "group": group,
                "xml_reactions": len(xml_rxns),
                "activity_active": len(active_rxns),
                "extra_reactions_in_xml": len(xml_rxns - active_rxns),
                "missing_reactions_in_xml": len(active_rxns - xml_rxns),
                "metabolites": len(context.metabolites),
                "genes": len(context.genes),
            }
        )
        if xml_rxns != active_rxns:
            issues.append(f"{group} XML reactions do not match activity matrix.")

    qc["xml_model_qc"] = xml_qc
    qc["status"] = "FAIL" if issues else "PASS"
    qc["issues"] = issues
    (reports / "qc_report.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")
    print(json.dumps(qc, indent=2))
    if issues:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
