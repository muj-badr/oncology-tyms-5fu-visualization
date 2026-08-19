# TYMS and 5-FU: visual storytelling with NCI-60

[![CI](https://github.com/muj-badr/oncology-tyms-5fu-visualization/actions/workflows/ci.yml/badge.svg)](https://github.com/muj-badr/oncology-tyms-5fu-visualization/actions/workflows/ci.yml)
[![Open the dashboard](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://oncology-tyms-5fu-visualization.streamlit.app/)

**Live dashboard:** [oncology-tyms-5fu-visualization.streamlit.app](https://oncology-tyms-5fu-visualization.streamlit.app/)

Does baseline **TYMS expression** explain **fluorouracil (5-FU) sensitivity** across the
NCI-60 cancer cell-line panel? This project combines CellMiner transcript expression, drug
activity, and tissue metadata in a reproducible analysis and interactive Streamlit dashboard.

## Answer first

In the 60 matched cell lines, the association is close to zero:

- Pearson r = **-0.064** (95% CI -0.313 to 0.193; p = 0.626)
- Spearman rho = **-0.013** (bootstrap 95% CI -0.271 to 0.259; p = 0.924)

This CellMiner release does **not** support baseline TYMS transcript abundance alone as a
pan-cancer fluorouracil response marker in NCI-60. That null result is biologically useful:
the active 5-FU metabolite FdUMP inhibits thymidylate synthase, but response also reflects drug
transport, activation, catabolism, RNA effects, cell state, and tissue context.

![TYMS expression versus fluorouracil activity](outputs/figures/tyms_5fu_scatter.png)

## What the dashboard explores

- Nine fluoropyrimidine or antimetabolite-pathway genes, defaulting to `TYMS`
- Seven antimetabolite drugs, defaulting to fluorouracil (`NSC 19893`)
- Gene-drug scatterplots with Pearson and Spearman statistics
- Tissue-filtered response distributions
- A drug-by-cell-line sensitivity heatmap
- Per-cell-line expression and drug activity profiles
- Downloadable filtered analysis tables

## Tissue context

Colon and leukemia panels have the highest median 5-FU activity in this snapshot, while breast
has the lowest. The overall tissue comparison is suggestive but not conventionally significant
(Kruskal-Wallis p = 0.071), and groups contain only two to ten cell lines. These are descriptive
cell-line patterns, not estimates of patient or tumor-type response.

![Fluorouracil activity by tissue](outputs/figures/fluorouracil_by_tissue.png)

![Antimetabolite sensitivity heatmap](outputs/figures/antimetabolite_heatmap.png)

## Data and measurement direction

The project uses official [NCI CellMiner processed downloads](https://discover.nci.nih.gov/cellminer/loadDownload.do):

- RNA 5 Platform Gene Transcript, average z-scores
- DTP NCI-60 compound activity, average z-scores
- NCI-60 cell-line metadata

The source snapshot is CellMiner database `2.15`: expression release `2025-09-11` and drug
release `2025-09-17`. The exact URLs, SHA-256 checksums, file sizes, release metadata, and
matching results are recorded in
[`data/processed/source_manifest.json`](data/processed/source_manifest.json).

Drug activity is based on **negative log10 GI50**. A higher raw value means a lower concentration
was required for 50% growth inhibition; accordingly, a higher activity z-score indicates greater
sensitivity. The NCI describes the 48-hour assay and GI50 calculation in its
[screening methodology](https://dtp.cancer.gov/discovery_development/nci-60/methodology.htm).

## Reproduce the project

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
make all
```

Run the dashboard:

```bash
streamlit run app.py
```

The raw CellMiner workbooks are downloaded by `make data` and excluded from Git. Compact
processed extracts are committed so the dashboard and tests do not depend on the NCI website
being available at runtime.

Pearson confidence intervals use the Fisher transformation returned by SciPy. Spearman
confidence intervals use 1,000 deterministic paired bootstrap resamples (`seed=2026`).

## Repository structure

```text
app.py                     Streamlit dashboard
data/processed/            Validated, deployment-ready extracts
notebooks/                 Executed reader-facing analysis
outputs/figures/           Portfolio-ready static figures
src/                       Download, wrangling, statistics, and chart code
tests/                     Data-contract, statistical, and figure tests
```

The executed analysis is in
[`notebooks/01_tyms_5fu_story.ipynb`](notebooks/01_tyms_5fu_story.ipynb).

## Scientific interpretation

5-FU has multiple active metabolites and mechanisms. The mechanistic link to TYMS is well
established, while the value of TYMS expression as a response biomarker varies by biological and
clinical context. The near-zero cross-panel association here does not refute the mechanism; it
shows that a single baseline transcript does not summarize heterogeneous NCI-60 response.

Useful background:

- [Longley et al., 5-fluorouracil: mechanisms of action and clinical strategies](https://pubmed.ncbi.nlm.nih.gov/12724731/)
- [Reinhold et al., CellMiner and the NCI-60](https://pubmed.ncbi.nlm.nih.gov/22802077/)
- [Induction of thymidylate synthase as a 5-FU resistance mechanism](https://pubmed.ncbi.nlm.nih.gov/12084461/)
- [Review of the TYMS and 5-FU response relationship](https://pubmed.ncbi.nlm.nih.gov/18443433/)

## Limitations

- NCI-60 is small, heterogeneous, and unevenly distributed across tissue panels.
- Cell lines do not reproduce patient tumors, immune context, dosing, or pharmacokinetics.
- The analysis is cross-sectional and cannot establish causality.
- Arbitrary dashboard selections are exploratory and are not adjusted for multiple comparisons.
- Transcript expression does not directly measure TYMS protein abundance or enzyme activity.
- This project is educational and must not be used for treatment decisions.

## License

Code is released under the MIT License. NCI source data remain subject to their source terms and
attribution requirements.
