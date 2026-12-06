# Human-GEM GIMME Alzheimer Analysis

This repository contains a compact Human-GEM workflow for building Alzheimer disease (AD) and control context-specific metabolic models from Salmon transcript quantification outputs. It includes the scripts, curated inputs, precomputed GIMME results, QC summaries, and publication-ready figures needed to inspect the analysis without re-running the full optimization.

**Important:** This repository includes precomputed results. Re-running the full optimization requires licensed Gurobi.

## What This Repository Shows

- Converts transcript-level Salmon TPM values into gene-level expression profiles.
- Maps AD and control median expression profiles onto Human-GEM reactions through GPR rules.
- Applies GIMME-style context-specific model extraction with a linear programming step.
- Saves AD-specific and control-specific SBML models.
- Compares active reactions and subsystem-level differences between the two groups.

## Selected Figures

![Active reaction counts in AD and control GIMME models](results/figures/01_model_active_reactions.png)

![Reaction activity partition between AD and control models](results/figures/02_activity_partition_donut.png)

![AD versus control reaction score scatter plot](results/figures/05_reaction_score_scatter.png)

## Data

Raw workflow inputs included in this repository:

- `data/raw/quants_AD/*/quant.sf`: Salmon transcript quantification for three AD samples.
- `data/raw/quants_control/*/quant.sf`: Salmon transcript quantification for three control samples.
- `data/raw/tx2gene.tsv`: GENCODE v44 transcript-to-gene mapping.
- `models/input/Human-GEM.xml`: Human-GEM template model.

FASTQ files are not included because this workflow starts from existing Salmon `quant.sf` outputs.

## License and Third-Party Data

The code in this repository is released under the MIT License (`LICENSE`). The bundled `models/input/Human-GEM.xml` is the Human-GEM model by SysBioChalmers, distributed under the [Creative Commons Attribution 4.0 International License](https://creativecommons.org/licenses/by/4.0/). The context-specific models in `results/models/` are derived from it. Please cite Robinson et al. (2020), "An atlas of human metabolism", *Science Signaling* 13(624): eaaz1482, when you use them. Source: <https://github.com/SysBioChalmers/Human-GEM>.

## Method

1. Read Salmon transcript-level TPM values from `quant.sf`.
2. Map transcripts to Ensembl genes using `tx2gene.tsv`.
3. Sum transcript TPM values into gene-level TPM.
4. Transform gene expression as `log2(TPM + 1)`.
5. Create one AD and one control expression profile using group medians.
6. Map gene expression to reaction scores with Human-GEM GPR rules:
   - AND = minimum gene expression
   - OR = maximum gene expression
7. Build AD and control context-specific GEMs with GIMME logic solved by Gurobi.
8. Validate expression, reaction scores, binary activity matrix, and XML model consistency.
9. Summarize AD-only, control-only, and shared active reactions by subsystem.

## Environment

Create the conda environment:

```bash
conda env create -f environment.yml
conda activate humangem-gimme-alzheimer
```

Alternatively, install the Python packages from `requirements.txt`:

```bash
pip install -r requirements.txt
```

Gurobi must be installed and licensed for optimization. The original run used `gurobipy 10.0.3`.

## Run

From this repository folder:

```bash
python run_pipeline.py
```

Or step by step:

```bash
python scripts/01_prepare_expression.py
python scripts/02_run_gimme.py
python scripts/03_qc_compare.py
python scripts/04_subsystem_summary.py
python scripts/05_make_figures.py
```

If Gurobi is not available, inspect the precomputed outputs under `results/`.

## Main Results

Final context-specific models:

- `results/models/AD_GIMME_GEM.xml`
- `results/models/Control_GIMME_GEM.xml`

Main tables:

- `results/tables/ad_control_gimme_activity_matrix.tsv`
- `results/tables/ad_control_reaction_scores_for_gimme.tsv`
- `results/tables/ad_control_gimme_fluxes.tsv`

Main reports:

- `results/reports/gimme_summary.tsv`
- `results/reports/qc_report.json`
- `results/reports/ad_control_gimme_comparison.json`
- `results/reports/subsystem_summary.tsv`
- `results/reports/reaction_level_comparison_table.tsv`
- `results/reports/subsystem_comparison_table.tsv`
- `results/reports/visual_summary.html`
- `results/reports/ad_only_active_reactions.tsv`
- `results/reports/control_only_active_reactions.tsv`
- `results/reports/shared_active_reactions.tsv`

Current model summary:

| Model | Active reactions |
| --- | ---: |
| AD GIMME GEM | 6,651 |
| Control GIMME GEM | 6,683 |

Comparison:

| Reaction set | Count |
| --- | ---: |
| Shared active | 6,341 |
| AD-only active | 310 |
| Control-only active | 342 |
| Both inactive | 5,938 |

## QC Summary

The QC checks confirmed:

- Six Salmon `quant.sf` files were detected.
- Transcript-to-gene mapping matched all quantification transcripts.
- No duplicate gene IDs remained in the gene TPM matrix.
- No NaN values were present in processed expression profiles.
- The binary reaction activity matrix contains only `0` and `1`.
- Reaction order matches the full Human-GEM reaction order.
- The reactions in each XML context model match the active reactions in the activity matrix.

## Interpretation Notes

This is a small 3 AD / 3 control demonstration workflow based on public RNA-seq runs from [PRJNA670209](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA670209). It is useful for showing that the end-to-end pipeline works, but biological interpretation should be cautious because the sample size is small. The repository is for research support and does not provide clinical diagnosis, treatment decisions, or patient-specific interpretation.

Initial subsystem-level differences include lipid and inflammation-related areas such as carnitine shuttle, fatty acid oxidation, bile acid biosynthesis, sphingolipid metabolism, eicosanoid metabolism, and prostaglandin-related reactions.

