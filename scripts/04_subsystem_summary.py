import cobra
import pandas as pd

from common import ROOT, path_from_config, ensure_dirs


def reaction_info(model):
    rows = []
    for r in model.reactions:
        subsystem = r.subsystem
        if isinstance(subsystem, (list, tuple, set)):
            subsystem = ";".join(map(str, subsystem))
        rows.append({"reaction_id": r.id, "reaction_name": r.name, "subsystem": subsystem})
    return pd.DataFrame(rows).set_index("reaction_id")


def main():
    ensure_dirs()
    reports = ROOT / "results" / "reports"
    activity = pd.read_csv(ROOT / "results" / "tables" / "ad_control_gimme_activity_matrix.tsv", sep="\t", index_col=0)
    model = cobra.io.read_sbml_model(str(path_from_config("human_gem")))
    info = reaction_info(model)

    sets = {
        "ad_only_active_reactions": set(activity.index[activity["AD"] == 1]) - set(activity.index[activity["Control"] == 1]),
        "control_only_active_reactions": set(activity.index[activity["Control"] == 1]) - set(activity.index[activity["AD"] == 1]),
        "shared_active_reactions": set(activity.index[(activity["AD"] == 1) & (activity["Control"] == 1)]),
    }

    summary_rows = []
    for label, reactions in sets.items():
        table = info.reindex(sorted(reactions)).reset_index()
        table.to_csv(reports / f"{label}.tsv", sep="\t", index=False)
        counts = table["subsystem"].fillna("").replace("", "NO_SUBSYSTEM").value_counts()
        for subsystem, count in counts.items():
            summary_rows.append({"set": label, "subsystem": subsystem, "reaction_count": int(count)})

    summary = pd.DataFrame(summary_rows)
    summary.to_csv(reports / "subsystem_summary.tsv", sep="\t", index=False)
    print(summary.groupby("set").head(10).to_string(index=False))


if __name__ == "__main__":
    main()
