import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import ROOT, ensure_dirs


FIGURES = ROOT / "results" / "figures"
REPORTS = ROOT / "results" / "reports"
TABLES = ROOT / "results" / "tables"

COLORS = {
    "AD": "#0F766E",
    "Control": "#DB2777",
    "Shared": "#64748B",
    "Inactive": "#CBD5E1",
    "Accent": "#F59E0B",
}


def savefig(name):
    plt.tight_layout()
    plt.savefig(FIGURES / name, dpi=220, bbox_inches="tight")
    plt.close()


def shorten(text, limit=42):
    text = "NO_SUBSYSTEM" if pd.isna(text) or str(text).strip() == "" else str(text)
    return text if len(text) <= limit else text[: limit - 3] + "..."


def load_results():
    activity = pd.read_csv(TABLES / "ad_control_gimme_activity_matrix.tsv", sep="\t", index_col=0)
    scores = pd.read_csv(TABLES / "ad_control_reaction_scores_for_gimme.tsv", sep="\t", index_col=0)
    summary = pd.read_csv(REPORTS / "gimme_summary.tsv", sep="\t")
    subsystems = pd.read_csv(REPORTS / "subsystem_summary.tsv", sep="\t")
    comparison = json.loads((REPORTS / "ad_control_gimme_comparison.json").read_text(encoding="utf-8"))
    return activity, scores, summary, subsystems, comparison


def write_basic_tables(activity, scores, subsystems):
    diff = pd.DataFrame(index=activity.index)
    diff["AD_active"] = activity["AD"]
    diff["Control_active"] = activity["Control"]
    diff["activity_class"] = np.select(
        [
            (activity["AD"] == 1) & (activity["Control"] == 1),
            (activity["AD"] == 1) & (activity["Control"] == 0),
            (activity["AD"] == 0) & (activity["Control"] == 1),
        ],
        ["shared_active", "ad_only_active", "control_only_active"],
        default="both_inactive",
    )
    diff["AD_reaction_score_raw"] = scores["AD_reaction_score_raw"]
    diff["Control_reaction_score_raw"] = scores["Control_reaction_score_raw"]
    diff["AD_minus_Control_score"] = diff["AD_reaction_score_raw"] - diff["Control_reaction_score_raw"]
    diff.to_csv(REPORTS / "reaction_level_comparison_table.tsv", sep="\t")

    pivot = subsystems.pivot_table(
        index="subsystem",
        columns="set",
        values="reaction_count",
        fill_value=0,
        aggfunc="sum",
    )
    pivot["absolute_difference"] = (
        pivot.get("ad_only_active_reactions", 0) - pivot.get("control_only_active_reactions", 0)
    ).abs()
    pivot.sort_values("absolute_difference", ascending=False).to_csv(
        REPORTS / "subsystem_comparison_table.tsv", sep="\t"
    )


def plot_model_sizes(summary):
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    bars = ax.bar(summary["group"], summary["active_reactions"], color=[COLORS["AD"], COLORS["Control"]])
    ax.set_title("GIMME Context-Specific Model Size", fontsize=14, weight="bold")
    ax.set_ylabel("Active reactions")
    ax.spines[["top", "right"]].set_visible(False)
    for bar in bars:
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 35, f"{int(bar.get_height())}", ha="center")
    savefig("01_model_active_reactions.png")


def plot_activity_partition(comparison):
    labels = ["Shared active", "AD-only", "Control-only", "Both inactive"]
    values = [
        comparison["shared_active_reactions"],
        comparison["ad_only_active_reactions"],
        comparison["control_only_active_reactions"],
        comparison["both_inactive_reactions"],
    ]
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    wedges, _ = ax.pie(
        values,
        startangle=90,
        colors=[COLORS["Shared"], COLORS["AD"], COLORS["Control"], COLORS["Inactive"]],
        wedgeprops={"width": 0.42, "edgecolor": "white"},
    )
    ax.text(0, 0.08, "12,931", ha="center", va="center", fontsize=19, weight="bold")
    ax.text(0, -0.12, "Human-GEM reactions", ha="center", va="center", fontsize=9, color="#475569")
    ax.legend(wedges, [f"{l}: {v}" for l, v in zip(labels, values)], loc="center left", bbox_to_anchor=(1, 0.5))
    ax.set_title("AD vs Control Reaction Activity Partition", fontsize=14, weight="bold")
    savefig("02_activity_partition_donut.png")


def plot_subsystem_bars(subsystems):
    top = subsystems[subsystems["set"].isin(["ad_only_active_reactions", "control_only_active_reactions"])].copy()
    top["label"] = top["subsystem"].map(shorten)
    for set_name, color, title, fname in [
        ("ad_only_active_reactions", COLORS["AD"], "Top AD-Only Active Subsystems", "03_ad_only_subsystems.png"),
        ("control_only_active_reactions", COLORS["Control"], "Top Control-Only Active Subsystems", "04_control_only_subsystems.png"),
    ]:
        df = top[top["set"] == set_name].nlargest(12, "reaction_count").sort_values("reaction_count")
        fig, ax = plt.subplots(figsize=(8.8, 5.8))
        ax.barh(df["label"], df["reaction_count"], color=color)
        ax.set_title(title, fontsize=14, weight="bold")
        ax.set_xlabel("Reaction count")
        ax.spines[["top", "right"]].set_visible(False)
        for y, value in enumerate(df["reaction_count"]):
            ax.text(value + 1, y, str(int(value)), va="center", fontsize=9)
        savefig(fname)


def plot_score_scatter(scores):
    df = scores[["AD_reaction_score_raw", "Control_reaction_score_raw"]].replace([np.inf, -np.inf], np.nan).dropna()
    fig, ax = plt.subplots(figsize=(6.2, 6.2))
    ax.scatter(
        df["Control_reaction_score_raw"],
        df["AD_reaction_score_raw"],
        s=8,
        alpha=0.35,
        color="#2563EB",
        edgecolors="none",
    )
    lo = float(min(df.min()))
    hi = float(max(df.max()))
    ax.plot([lo, hi], [lo, hi], color=COLORS["Accent"], linewidth=1.4)
    ax.set_xlabel("Control reaction expression score")
    ax.set_ylabel("AD reaction expression score")
    ax.set_title("Reaction Expression Scores Before GIMME", fontsize=14, weight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    savefig("05_reaction_score_scatter.png")


def write_html_report(comparison):
    html = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>3AD-3Control GIMME Summary</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 36px; color: #111827; }}
    h1 {{ margin-bottom: 6px; }}
    .note {{ color: #475569; max-width: 900px; }}
    .grid {{ display: grid; grid-template-columns: repeat(2, minmax(320px, 1fr)); gap: 22px; margin-top: 24px; }}
    .card {{ border: 1px solid #E5E7EB; border-radius: 8px; padding: 16px; }}
    img {{ max-width: 100%; }}
    table {{ border-collapse: collapse; margin-top: 18px; }}
    td, th {{ border-bottom: 1px solid #E5E7EB; padding: 8px 14px; text-align: left; }}
  </style>
</head>
<body>
  <h1>Human-GEM GIMME Alzheimer Analysis Summary</h1>
  <p class="note">Salmon transcript TPM values were mapped to gene TPM, transformed as log2(TPM+1), aggregated into AD and Control median profiles, and used to reconstruct context-specific GIMME models.</p>
  <table>
    <tr><th>Set</th><th>Count</th></tr>
    <tr><td>Shared active</td><td>{comparison["shared_active_reactions"]}</td></tr>
    <tr><td>AD-only active</td><td>{comparison["ad_only_active_reactions"]}</td></tr>
    <tr><td>Control-only active</td><td>{comparison["control_only_active_reactions"]}</td></tr>
    <tr><td>Both inactive</td><td>{comparison["both_inactive_reactions"]}</td></tr>
  </table>
  <div class="grid">
    <div class="card"><img src="../figures/01_model_active_reactions.png"></div>
    <div class="card"><img src="../figures/02_activity_partition_donut.png"></div>
    <div class="card"><img src="../figures/03_ad_only_subsystems.png"></div>
    <div class="card"><img src="../figures/04_control_only_subsystems.png"></div>
    <div class="card"><img src="../figures/05_reaction_score_scatter.png"></div>
  </div>
</body>
</html>
"""
    (REPORTS / "visual_summary.html").write_text(html, encoding="utf-8")


def main():
    ensure_dirs()
    FIGURES.mkdir(parents=True, exist_ok=True)
    activity, scores, summary, subsystems, comparison = load_results()
    write_basic_tables(activity, scores, subsystems)
    plot_model_sizes(summary)
    plot_activity_partition(comparison)
    plot_subsystem_bars(subsystems)
    plot_score_scatter(scores)
    write_html_report(comparison)
    print("saved figures to", FIGURES)
    print("saved visual report to", REPORTS / "visual_summary.html")


if __name__ == "__main__":
    main()
