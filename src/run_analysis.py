import json

import pandas as pd

from src.config import PROCESSED_DIR
from src.figures import write_static_figures
from src.statistics import leave_one_tissue_out, pair_summary


def main() -> None:
    tyms_5fu = pd.read_csv(PROCESSED_DIR / "tyms_5fu.csv")
    activity = pd.read_csv(PROCESSED_DIR / "drug_activity.csv")
    summary = pair_summary(tyms_5fu)
    robustness = leave_one_tissue_out(tyms_5fu)
    tissue_summary = (
        tyms_5fu.groupby("tissue", observed=True)["activity_z"]
        .agg(["count", "mean", "median", "std"])
        .reset_index()
        .sort_values("median", ascending=False)
    )

    (PROCESSED_DIR / "analysis_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )
    robustness.to_csv(PROCESSED_DIR / "leave_one_tissue_out.csv", index=False)
    tissue_summary.to_csv(PROCESSED_DIR / "tissue_summary.csv", index=False)
    write_static_figures(tyms_5fu, activity)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
