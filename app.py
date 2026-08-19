from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from src.config import GENE_PANEL, PROCESSED_DIR, TISSUE_COLORS, TISSUE_ORDER
from src.figures import heatmap_figure, scatter_figure, tissue_figure
from src.statistics import format_p_value, pair_summary


ROOT = Path(__file__).resolve().parent

st.set_page_config(
    page_title="NCI-60 | TYMS and 5-FU",
    page_icon=":material/biotech:",
    layout="wide",
    initial_sidebar_state="auto",
)

st.markdown(
    """
    <style>
      .stApp { color: #18212b; }
      [data-testid="stSidebar"] { border-right: 1px solid #dfe3e8; }
      [data-testid="stMetric"] { border-top: 3px solid #c33c54; padding-top: 0.7rem; }
      [data-testid="stMetricLabel"] { color: #53606d; }
      h1, h2, h3 { letter-spacing: 0; }
      h1 { font-size: 2rem; }
      .kicker { color: #c33c54; font-size: 0.78rem; font-weight: 700; text-transform: uppercase; }
      .finding { border-left: 4px solid #2a9d8f; padding: 0.75rem 1rem; background: #f3f8f7; }
      .source-note { color: #5f6b76; font-size: 0.86rem; }
    </style>
    """,
    unsafe_allow_html=True,
)


@st.cache_data
def load_data() -> tuple[pd.DataFrame, pd.DataFrame, dict[str, object]]:
    analysis = pd.read_csv(PROCESSED_DIR / "analysis_long.csv")
    activity = pd.read_csv(PROCESSED_DIR / "drug_activity.csv")
    manifest = json.loads((PROCESSED_DIR / "source_manifest.json").read_text())
    return analysis, activity, manifest


analysis, activity, manifest = load_data()
gene_options = sorted(analysis["gene"].unique(), key=lambda name: (name != "TYMS", name))
drug_options = sorted(
    analysis["drug"].unique(),
    key=lambda name: (name != "Fluorouracil", name),
)

with st.sidebar:
    st.markdown("### Explore the panel")
    selected_gene = st.selectbox("Gene", gene_options, index=0)
    selected_drug = st.selectbox("Drug", drug_options, index=0)
    selected_tissues = st.multiselect(
        "Tissue panels",
        TISSUE_ORDER,
        default=TISSUE_ORDER,
    )

    eligible_cells = sorted(
        analysis.loc[analysis["tissue"].isin(selected_tissues), "cell_line"].unique()
    )
    highlighted_cell = st.selectbox(
        "Highlight a cell line",
        ["None"] + eligible_cells,
        index=0,
    )
    st.divider()
    st.caption("Activity z-score")
    st.markdown("**Higher = more sensitive**")
    st.caption("Expression and activity are standardized across the NCI-60 panel.")

if not selected_tissues:
    st.warning("Select at least one tissue panel to continue.")
    st.stop()

pair = analysis[
    (analysis["gene"] == selected_gene)
    & (analysis["drug"] == selected_drug)
    & (analysis["tissue"].isin(selected_tissues))
].copy()
summary = pair_summary(pair)

st.markdown('<div class="kicker">NCI-60 pharmacogenomics explorer</div>', unsafe_allow_html=True)
st.title("TYMS and fluorouracil response")
st.caption(
    "A reproducible visual analysis of gene expression and antimetabolite activity across cancer cell lines."
)

metric_columns = st.columns(4)
metric_columns[0].metric("Cell lines", summary["n"])
metric_columns[1].metric("Pearson r", f"{summary['pearson_r']:.2f}")
metric_columns[1].caption(f"p = {format_p_value(summary['pearson_p'])}")
metric_columns[2].metric("Spearman rho", f"{summary['spearman_rho']:.2f}")
metric_columns[2].caption(f"p = {format_p_value(summary['spearman_p'])}")
qc_runs = int(pair["qc_experiments"].iloc[0])
metric_columns[3].metric("Drug screens after QC", qc_runs)

if summary["pearson_p"] < 0.05:
    direction = "positive" if summary["pearson_r"] > 0 else "negative"
    finding = (
        f"For the selected panels, {selected_gene} expression has a statistically detectable "
        f"{direction} linear association with {selected_drug} activity. This is an exploratory "
        "cell-line association, not evidence of causality or clinical prediction."
    )
else:
    finding = (
        f"For the selected panels, there is no statistically detectable linear association between "
        f"{selected_gene} expression and {selected_drug} activity. A mechanistic connection alone "
        "does not guarantee a useful pan-cancer response biomarker."
    )
st.markdown(f'<div class="finding">{finding}</div>', unsafe_allow_html=True)

association_tab, tissue_tab, heatmap_tab, cell_tab, methods_tab = st.tabs(
    ["Association", "Tissue profiles", "Drug heatmap", "Cell line profile", "Data and methods"]
)

with association_tab:
    st.plotly_chart(
        scatter_figure(
            pair,
            None if highlighted_cell == "None" else highlighted_cell,
            summary=summary,
        ),
        width="stretch",
        config={"displaylogo": False},
    )
    ci_columns = st.columns(2)
    ci_columns[0].caption(
        f"Pearson 95% CI: {summary['pearson_ci_low']:.2f} to {summary['pearson_ci_high']:.2f}"
    )
    ci_columns[1].caption(
        f"Spearman bootstrap 95% CI: {summary['spearman_ci_low']:.2f} to "
        f"{summary['spearman_ci_high']:.2f}"
    )

with tissue_tab:
    st.plotly_chart(tissue_figure(pair), width="stretch", config={"displaylogo": False})
    st.caption(
        "Tissue groups contain between two and ten cell lines. Distributions are descriptive and "
        "should not be treated as population-level tumor response estimates."
    )

with heatmap_tab:
    heatmap_drugs = st.multiselect(
        "Drugs shown",
        drug_options,
        default=drug_options,
        key="heatmap_drugs",
    )
    heatmap_data = activity[activity["tissue"].isin(selected_tissues)]
    if heatmap_drugs:
        st.plotly_chart(
            heatmap_figure(heatmap_data, heatmap_drugs),
            width="stretch",
            config={"displaylogo": False},
        )
    else:
        st.info("Choose at least one drug for the heatmap.")

with cell_tab:
    profile_cell = highlighted_cell if highlighted_cell != "None" else eligible_cells[0]
    st.markdown(f"### {profile_cell}")
    profile = analysis[analysis["cell_line"] == profile_cell]
    tissue = profile["tissue"].iloc[0]
    st.caption(f"NCI-60 tissue panel: {tissue}")

    gene_profile = (
        profile[["gene", "expression_z", "gene_role"]]
        .drop_duplicates()
        .sort_values("expression_z")
    )
    drug_profile = (
        profile[["drug", "activity_z"]]
        .drop_duplicates()
        .sort_values("activity_z")
    )
    profile_columns = st.columns(2)
    with profile_columns[0]:
        gene_chart = go.Figure(
            go.Bar(
                x=gene_profile["expression_z"],
                y=gene_profile["gene"],
                orientation="h",
                marker_color="#457B9D",
                customdata=gene_profile[["gene_role"]].to_numpy(),
                hovertemplate="%{y}: %{x:.2f}<br>%{customdata[0]}<extra></extra>",
            )
        )
        gene_chart.update_layout(
            title="Pathway gene expression",
            xaxis_title="Expression z-score",
            yaxis_title="",
            height=430,
            template="plotly_white",
            margin={"l": 40, "r": 15, "t": 60, "b": 40},
        )
        st.plotly_chart(gene_chart, width="stretch", config={"displaylogo": False})
    with profile_columns[1]:
        drug_chart = go.Figure(
            go.Bar(
                x=drug_profile["activity_z"],
                y=drug_profile["drug"],
                orientation="h",
                marker_color=[
                    "#C33C54" if value >= 0 else "#2B3A67" for value in drug_profile["activity_z"]
                ],
                hovertemplate="%{y}: %{x:.2f}<extra></extra>",
            )
        )
        drug_chart.update_layout(
            title="Antimetabolite activity",
            xaxis_title="Activity z-score (higher = more sensitive)",
            yaxis_title="",
            height=430,
            template="plotly_white",
            margin={"l": 40, "r": 15, "t": 60, "b": 40},
        )
        st.plotly_chart(drug_chart, width="stretch", config={"displaylogo": False})

with methods_tab:
    st.markdown("### Analysis table")
    display_columns = [
        "cell_line",
        "tissue",
        "gene",
        "expression_z",
        "drug",
        "nsc",
        "activity_z",
        "qc_experiments",
    ]
    st.dataframe(pair[display_columns], hide_index=True, width="stretch")
    st.download_button(
        "Download filtered CSV",
        data=pair[display_columns].to_csv(index=False),
        file_name=f"nci60_{selected_gene}_{selected_drug}.csv".lower().replace(" ", "_"),
        mime="text/csv",
    )

    st.markdown("### Measurement definitions")
    st.markdown(
        "- **Expression:** average z-score from CellMiner's five-platform gene transcript dataset.\n"
        "- **Drug activity:** average z-score of negative log10 GI50 values from experiments passing "
        "CellMiner quality control. Higher activity scores indicate greater sensitivity.\n"
        "- **Statistics:** two-sided Pearson and Spearman tests. Spearman intervals use 1,000 "
        "paired bootstrap resamples. Confidence intervals are exploratory and are not adjusted "
        "for multiple comparisons in arbitrary dashboard selections."
    )
    st.markdown("### Limitations")
    st.markdown(
        "NCI-60 is a small, heterogeneous cell-line panel. Tissue groups are unbalanced; cell lines "
        "do not reproduce patient tumors or pharmacokinetics; associations are cross-sectional; and "
        "the dashboard is unsuitable for treatment decisions."
    )
    release = manifest["drug_release"]
    st.markdown(
        '<p class="source-note">Source: NCI CellMiner database '
        f"{release['database_version']}, drug release {release['release_date']}. "
        '<a href="https://discover.nci.nih.gov/cellminer/loadDownload.do">Official downloads</a>.</p>',
        unsafe_allow_html=True,
    )
