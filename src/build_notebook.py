from __future__ import annotations

from pathlib import Path

import nbformat as nbf
import pandas as pd
from nbclient import NotebookClient

from src.config import PROCESSED_DIR, ROOT
from src.statistics import pair_summary


NOTEBOOK_PATH = ROOT / "notebooks" / "01_tyms_5fu_story.ipynb"


def build_notebook(path: Path = NOTEBOOK_PATH) -> None:
    tyms_5fu = pd.read_csv(PROCESSED_DIR / "tyms_5fu.csv")
    summary = pair_summary(tyms_5fu)
    notebook = nbf.v4.new_notebook()
    notebook["metadata"] = {
        "kernelspec": {
            "display_name": "Python 3",
            "language": "python",
            "name": "python3",
        },
        "language_info": {"name": "python", "version": "3.12"},
    }
    notebook["cells"] = [
        nbf.v4.new_markdown_cell(
            "# TYMS expression and fluorouracil response in NCI-60\n\n"
            "This notebook asks whether baseline **TYMS transcript expression** is associated "
            "with **fluorouracil activity** across 60 NCI-60 cancer cell lines. The analysis "
            "integrates CellMiner's five-platform transcript z-scores, DTP drug activity "
            "z-scores, and tissue metadata."
        ),
        nbf.v4.new_markdown_cell(
            "## Answer first\n\n"
            f"The full-panel association is close to zero: Pearson r = **{summary['pearson_r']:.2f}** "
            f"(p = **{summary['pearson_p']:.3f}**) and Spearman rho = "
            f"**{summary['spearman_rho']:.2f}** (p = **{summary['spearman_p']:.3f}**). "
            "This release does not support TYMS transcript abundance alone as a pan-cancer "
            "fluorouracil response marker in NCI-60."
        ),
        nbf.v4.new_code_cell(
            "from pathlib import Path\n"
            "import sys\n"
            "import pandas as pd\n"
            "from IPython.display import Image, display\n\n"
            "ROOT = Path.cwd()\n"
            "if ROOT.name == 'notebooks':\n"
            "    ROOT = ROOT.parent\n"
            "sys.path.insert(0, str(ROOT))\n\n"
            "from src.statistics import leave_one_tissue_out, pair_summary\n\n"
            "data = pd.read_csv(ROOT / 'data/processed/tyms_5fu.csv')\n"
            "activity = pd.read_csv(ROOT / 'data/processed/drug_activity.csv')\n"
            "data.shape"
        ),
        nbf.v4.new_markdown_cell(
            "## Data contract\n\n"
            "The drug outcome is the average z-score of **negative log10 GI50** values from "
            "experiments passing CellMiner quality control. Higher activity z-scores therefore "
            "indicate greater sensitivity. Expression is the average five-platform transcript "
            "z-score. Both variables are relative measures within the NCI-60 panel."
        ),
        nbf.v4.new_code_cell(
            "summary = pair_summary(data)\n"
            "pd.Series(summary).to_frame('value')"
        ),
        nbf.v4.new_markdown_cell("## Primary association"),
        nbf.v4.new_code_cell(
            "display(Image(filename=ROOT / 'outputs/figures/tyms_5fu_scatter.png'))"
        ),
        nbf.v4.new_markdown_cell(
            "The confidence intervals span effects in both directions. The result should be read "
            "as an absence of a detectable cross-panel association, not proof that TYMS is "
            "irrelevant to fluoropyrimidine biology."
        ),
        nbf.v4.new_markdown_cell("## Tissue context"),
        nbf.v4.new_code_cell(
            "tissue_summary = (\n"
            "    data.groupby('tissue')['activity_z']\n"
            "    .agg(['count', 'mean', 'median', 'std'])\n"
            "    .sort_values('median', ascending=False)\n"
            ")\n"
            "tissue_summary.round(2)"
        ),
        nbf.v4.new_code_cell(
            "display(Image(filename=ROOT / 'outputs/figures/fluorouracil_by_tissue.png'))"
        ),
        nbf.v4.new_markdown_cell("## Sensitivity to tissue composition"),
        nbf.v4.new_code_cell(
            "leave_one_tissue_out(data).round(3)"
        ),
        nbf.v4.new_markdown_cell("## Antimetabolite activity patterns"),
        nbf.v4.new_code_cell(
            "display(Image(filename=ROOT / 'outputs/figures/antimetabolite_heatmap.png'))"
        ),
        nbf.v4.new_markdown_cell(
            "## Interpretation and limitations\n\n"
            "TYMS is mechanistically connected to 5-FU because the active metabolite FdUMP "
            "inhibits thymidylate synthase. That mechanism does not imply that baseline TYMS "
            "mRNA alone will explain response across heterogeneous tissues. Drug transport, "
            "activation, catabolism, RNA effects, cell state, and assay context also matter.\n\n"
            "NCI-60 is a small and unbalanced cell-line panel. This cross-sectional analysis is "
            "exploratory, does not establish causality, and must not be used for treatment decisions."
        ),
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    client = NotebookClient(
        notebook,
        timeout=180,
        kernel_name="python3",
        resources={"metadata": {"path": str(ROOT)}},
    )
    executed = client.execute()
    nbf.write(executed, path)


if __name__ == "__main__":
    build_notebook()
