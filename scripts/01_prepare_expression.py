import json
import time

import numpy as np
import pandas as pd

from common import ROOT, path_from_config, ensure_dirs


def sample_id(path):
    return path.parent.name.replace("_quant", "")


def main():
    ensure_dirs()
    tx2gene = pd.read_csv(
        path_from_config("tx2gene"),
        sep="\t",
        usecols=["transcript_id_version", "gene_id"],
    )
    tx2gene["transcript_id_version"] = tx2gene["transcript_id_version"].astype(str).str.strip()
    tx2gene["gene_id"] = tx2gene["gene_id"].astype(str).str.strip()

    groups = {
        "AD": sorted(path_from_config("ad_quant_dir").glob("*/quant.sf")),
        "Control": sorted(path_from_config("control_quant_dir").glob("*/quant.sf")),
    }

    gene_tpm_cols = {}
    sample_rows = []
    qc_rows = []

    for group, files in groups.items():
        for quant_file in files:
            sample = sample_id(quant_file)
            quant = pd.read_csv(quant_file, sep="\t", usecols=["Name", "TPM"])
            quant["Name"] = quant["Name"].astype(str).str.strip()
            quant["TPM"] = pd.to_numeric(quant["TPM"], errors="coerce")
            mapped = quant.merge(tx2gene, left_on="Name", right_on="transcript_id_version", how="left")
            missing = int(mapped["gene_id"].isna().sum())
            gene_tpm = mapped.dropna(subset=["gene_id"]).groupby("gene_id")["TPM"].sum()

            gene_tpm_cols[sample] = gene_tpm
            sample_rows.append({"sample": sample, "group": group})
            qc_rows.append(
                {
                    "sample": sample,
                    "group": group,
                    "transcripts": len(quant),
                    "matched_transcripts": len(quant) - missing,
                    "missing_transcripts": missing,
                    "gene_count": len(gene_tpm),
                }
            )

    gene_tpm = pd.DataFrame(gene_tpm_cols).fillna(0.0)
    gene_tpm.index.name = "gene_id"
    log_expr = np.log2(gene_tpm + 1.0)
    samples = pd.DataFrame(sample_rows)

    ad = samples.loc[samples["group"] == "AD", "sample"].tolist()
    control = samples.loc[samples["group"] == "Control", "sample"].tolist()
    profiles = pd.DataFrame(
        {
            "AD_median_expression": log_expr[ad].median(axis=1),
            "Control_median_expression": log_expr[control].median(axis=1),
        }
    )
    profiles.index.name = "gene_id"

    out = ROOT / "data" / "processed"
    reports = ROOT / "results" / "reports"
    gene_tpm.to_csv(out / "gene_tpm_matrix.tsv", sep="\t")
    log_expr.to_csv(out / "gene_log2_tpm_plus1_matrix.tsv", sep="\t")
    samples.to_csv(out / "sample_groups.tsv", sep="\t", index=False)
    profiles.to_csv(out / "ad_control_expression_profiles_median.tsv", sep="\t")
    pd.DataFrame(qc_rows).to_csv(reports / "quant_to_gene_tpm_qc.tsv", sep="\t", index=False)

    summary = {
        "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "input": "Salmon quant.sf",
        "transform": "transcript TPM -> gene TPM sum -> log2(TPM + 1)",
        "profile_rule": "median within AD and Control groups",
        "ad_samples": ad,
        "control_samples": control,
        "gene_tpm_shape": list(gene_tpm.shape),
        "profile_shape": list(profiles.shape),
        "min_transcript_match_ratio": min(r["matched_transcripts"] / r["transcripts"] for r in qc_rows),
    }
    (reports / "expression_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
