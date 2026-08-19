from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import plotly.graph_objects as go

from src.config import FIGURES_DIR, TISSUE_COLORS, TISSUE_ORDER
from src.statistics import format_p_value, pair_summary


def _pair_label(data: pd.DataFrame) -> tuple[str, str]:
    return str(data["gene"].iloc[0]), str(data["drug"].iloc[0])


def scatter_figure(
    data: pd.DataFrame,
    highlight_cell: str | None = None,
    summary: dict[str, object] | None = None,
) -> go.Figure:
    gene, drug = _pair_label(data)
    summary = summary or pair_summary(data)
    figure = go.Figure()
    for tissue in TISSUE_ORDER:
        group = data[data["tissue"] == tissue]
        if group.empty:
            continue
        figure.add_trace(
            go.Scatter(
                x=group["expression_z"],
                y=group["activity_z"],
                mode="markers",
                name=tissue,
                marker={
                    "size": 10,
                    "color": TISSUE_COLORS[tissue],
                    "line": {"color": "white", "width": 0.8},
                },
                customdata=group[["cell_line", "histology"]].to_numpy(),
                hovertemplate=(
                    "<b>%{customdata[0]}</b><br>"
                    + gene
                    + " expression: %{x:.2f}<br>"
                    + drug
                    + " activity: %{y:.2f}<br>%{customdata[1]}<extra></extra>"
                ),
            )
        )

    clean = data[["expression_z", "activity_z"]].dropna().sort_values("expression_z")
    x_line = np.linspace(clean["expression_z"].min(), clean["expression_z"].max(), 100)
    y_line = summary["intercept"] + summary["slope"] * x_line
    figure.add_trace(
        go.Scatter(
            x=x_line,
            y=y_line,
            mode="lines",
            name="Linear fit",
            line={"color": "#1D2733", "width": 2},
            hoverinfo="skip",
        )
    )

    if highlight_cell and highlight_cell in set(data["cell_line"]):
        point = data[data["cell_line"] == highlight_cell].iloc[0]
        figure.add_trace(
            go.Scatter(
                x=[point["expression_z"]],
                y=[point["activity_z"]],
                mode="markers+text",
                name="Selected cell line",
                text=[highlight_cell],
                textposition="top center",
                marker={
                    "size": 18,
                    "color": "white",
                    "line": {"color": "#111827", "width": 3},
                    "symbol": "diamond",
                },
                hoverinfo="skip",
            )
        )

    figure.update_layout(
        title=f"{gene} expression vs {drug} activity",
        xaxis_title=f"{gene} expression z-score",
        yaxis_title=f"{drug} activity z-score (higher = more sensitive)",
        template="plotly_white",
        height=590,
        margin={"l": 35, "r": 25, "t": 70, "b": 40},
        legend={"orientation": "h", "y": -0.2, "x": 0},
        hoverlabel={"bgcolor": "white"},
    )
    figure.add_annotation(
        x=0.02,
        y=0.98,
        xref="paper",
        yref="paper",
        xanchor="left",
        yanchor="top",
        showarrow=False,
        bgcolor="rgba(255,255,255,0.88)",
        bordercolor="#D1D5DB",
        borderpad=7,
        text=(
            f"Pearson r = {summary['pearson_r']:.2f} "
            f"(p {format_p_value(summary['pearson_p'])})<br>"
            f"Spearman rho = {summary['spearman_rho']:.2f} "
            f"(p {format_p_value(summary['spearman_p'])})"
        ),
    )
    return figure


def tissue_figure(data: pd.DataFrame) -> go.Figure:
    _, drug = _pair_label(data)
    figure = go.Figure()
    for tissue in TISSUE_ORDER:
        group = data[data["tissue"] == tissue]
        if group.empty:
            continue
        figure.add_trace(
            go.Violin(
                x=[tissue] * len(group),
                y=group["activity_z"],
                name=tissue,
                line_color=TISSUE_COLORS[tissue],
                fillcolor=TISSUE_COLORS[tissue],
                opacity=0.72,
                box_visible=True,
                meanline_visible=True,
                points="all",
                customdata=group[["cell_line"]].to_numpy(),
                hovertemplate="<b>%{customdata[0]}</b><br>Activity: %{y:.2f}<extra></extra>",
                showlegend=False,
            )
        )
    figure.update_layout(
        title=f"{drug} activity by tissue panel",
        yaxis_title=f"{drug} activity z-score (higher = more sensitive)",
        xaxis_title="",
        template="plotly_white",
        height=560,
        margin={"l": 35, "r": 25, "t": 70, "b": 120},
    )
    figure.update_xaxes(tickangle=-35)
    return figure


def heatmap_figure(activity: pd.DataFrame, selected_drugs: list[str] | None = None) -> go.Figure:
    frame = activity.copy()
    if selected_drugs:
        frame = frame[frame["drug"].isin(selected_drugs)]
    tissue_rank = {name: index for index, name in enumerate(TISSUE_ORDER)}
    cell_order = (
        frame[["cell_line", "tissue"]]
        .drop_duplicates()
        .assign(rank=lambda item: item["tissue"].map(tissue_rank))
        .sort_values(["rank", "cell_line"])["cell_line"]
        .tolist()
    )
    pivot = frame.pivot_table(index="cell_line", columns="drug", values="activity_z")
    pivot = pivot.reindex(cell_order)
    figure = go.Figure(
        go.Heatmap(
            z=pivot.to_numpy(),
            x=pivot.columns.tolist(),
            y=pivot.index.tolist(),
            colorscale=[
                [0.0, "#2B3A67"],
                [0.5, "#F7F7F2"],
                [1.0, "#C33C54"],
            ],
            zmid=0,
            colorbar={"title": "Activity<br>z-score"},
            hovertemplate="%{y}<br>%{x}<br>Activity: %{z:.2f}<extra></extra>",
        )
    )
    figure.update_layout(
        title="Antimetabolite sensitivity across NCI-60 cell lines",
        xaxis_title="",
        yaxis_title="",
        template="plotly_white",
        height=1150,
        margin={"l": 120, "r": 40, "t": 70, "b": 110},
    )
    figure.update_xaxes(tickangle=-35)
    return figure


def write_static_figures(
    tyms_5fu: pd.DataFrame,
    activity: pd.DataFrame,
    output_dir: Path = FIGURES_DIR,
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    _write_scatter(tyms_5fu, output_dir / "tyms_5fu_scatter.png")
    _write_tissue(tyms_5fu, output_dir / "fluorouracil_by_tissue.png")
    _write_heatmap(activity, output_dir / "antimetabolite_heatmap.png")


def _write_scatter(data: pd.DataFrame, path: Path) -> None:
    summary = pair_summary(data)
    fig, ax = plt.subplots(figsize=(9.5, 7.2))
    for tissue in TISSUE_ORDER:
        group = data[data["tissue"] == tissue]
        if group.empty:
            continue
        ax.scatter(
            group["expression_z"],
            group["activity_z"],
            label=tissue,
            s=58,
            color=TISSUE_COLORS[tissue],
            edgecolor="white",
            linewidth=0.7,
            alpha=0.9,
        )
    x_line = np.linspace(data["expression_z"].min(), data["expression_z"].max(), 100)
    ax.plot(x_line, summary["intercept"] + summary["slope"] * x_line, color="#111827")
    ax.axhline(0, color="#D1D5DB", linewidth=0.8)
    ax.axvline(0, color="#D1D5DB", linewidth=0.8)
    ax.set(
        title="TYMS expression and fluorouracil activity in NCI-60",
        xlabel="TYMS expression z-score",
        ylabel="Fluorouracil activity z-score (higher = more sensitive)",
    )
    ax.text(
        0.02,
        0.98,
        f"Pearson r = {summary['pearson_r']:.2f}, p = {summary['pearson_p']:.3f}\n"
        f"Spearman rho = {summary['spearman_rho']:.2f}, p = {summary['spearman_p']:.3f}",
        transform=ax.transAxes,
        va="top",
        bbox={"facecolor": "white", "edgecolor": "#D1D5DB", "pad": 7},
    )
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def _write_tissue(data: pd.DataFrame, path: Path) -> None:
    labels = [name for name in TISSUE_ORDER if name in set(data["tissue"])]
    values = [data.loc[data["tissue"] == name, "activity_z"].to_numpy() for name in labels]
    fig, ax = plt.subplots(figsize=(11, 6.7))
    boxes = ax.boxplot(values, patch_artist=True, tick_labels=labels, showfliers=False)
    rng = np.random.default_rng(2026)
    for index, (label, points, box) in enumerate(zip(labels, values, boxes["boxes"]), start=1):
        box.set_facecolor(TISSUE_COLORS[label])
        box.set_alpha(0.55)
        jitter = rng.normal(index, 0.055, size=len(points))
        ax.scatter(jitter, points, color=TISSUE_COLORS[label], s=28, edgecolor="white", linewidth=0.5)
    ax.axhline(0, color="#9CA3AF", linewidth=0.8)
    ax.set(
        title="Fluorouracil activity varies within every NCI-60 tissue panel",
        ylabel="Fluorouracil activity z-score (higher = more sensitive)",
        xlabel="",
    )
    ax.tick_params(axis="x", rotation=35)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def _write_heatmap(activity: pd.DataFrame, path: Path) -> None:
    tissue_rank = {name: index for index, name in enumerate(TISSUE_ORDER)}
    cells = (
        activity[["cell_line", "tissue"]]
        .drop_duplicates()
        .assign(rank=lambda item: item["tissue"].map(tissue_rank))
        .sort_values(["rank", "cell_line"])
    )
    pivot = activity.pivot_table(index="cell_line", columns="drug", values="activity_z")
    pivot = pivot.reindex(cells["cell_line"])
    fig, ax = plt.subplots(figsize=(10.5, 14))
    image = ax.imshow(pivot.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5)
    ax.set_xticks(range(len(pivot.columns)), pivot.columns, rotation=35, ha="right")
    ax.set_yticks(range(len(pivot.index)), pivot.index, fontsize=7)
    ax.set_title("Antimetabolite sensitivity patterns across NCI-60")
    colorbar = fig.colorbar(image, ax=ax, shrink=0.55, pad=0.02)
    colorbar.set_label("Activity z-score (higher = more sensitive)")
    boundaries = cells["tissue"].ne(cells["tissue"].shift()).to_numpy().nonzero()[0][1:]
    for boundary in boundaries:
        ax.axhline(boundary - 0.5, color="white", linewidth=1.5)
    fig.tight_layout()
    fig.savefig(path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
