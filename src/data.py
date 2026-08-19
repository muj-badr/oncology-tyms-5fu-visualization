from __future__ import annotations

import hashlib
import io
import json
import re
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

from src.config import (
    DRUG_PANEL,
    GENE_PANEL,
    PROCESSED_DIR,
    RAW_DIR,
    RAW_FILES,
    SOURCE_URLS,
)


EXPRESSION_MEMBER = "output/RNA__5_Platform_Gene_Transcript_Average_z_scores.xls"
DRUG_MEMBER = "output/DTP_NCI60_ZSCORE.xlsx"


def normalize_cell_line(value: object) -> str:
    """Return a join key robust to CellMiner punctuation and footnote differences."""
    text = str(value).strip().upper()
    text = re.sub(r"\s+\([H-K]\)$", "", text)
    text = text.replace("A549/ATCC", "A549")
    text = text.replace("HL-60(TB)", "HL-60")
    return re.sub(r"[^A-Z0-9]", "", text)


def clean_cell_line(value: object) -> str:
    text = re.sub(r"\s+\([H-K]\)$", "", str(value).strip(), flags=re.IGNORECASE)
    return text.replace("_", "-")


def normalize_tissue(value: object) -> str:
    text = str(value).strip()
    if text.casefold() == "non-small cell lung":
        return "Non-small cell lung"
    if text.casefold() == "central nervous system":
        return "Central nervous system"
    return text.title()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def download_file(url: str, destination: Path, force: bool = False) -> None:
    if destination.exists() and not force:
        return
    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_suffix(destination.suffix + ".part")
    with requests.get(url, stream=True, timeout=120) as response:
        response.raise_for_status()
        with partial.open("wb") as handle:
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    handle.write(chunk)
    partial.replace(destination)


def download_sources(raw_dir: Path = RAW_DIR, force: bool = False) -> None:
    raw_dir.mkdir(parents=True, exist_ok=True)
    for name, url in SOURCE_URLS.items():
        download_file(url, raw_dir / RAW_FILES[name].name, force=force)


def _read_zip_excel(path: Path, member: str, **kwargs: object) -> pd.DataFrame:
    with zipfile.ZipFile(path) as archive:
        payload = io.BytesIO(archive.read(member))
    return pd.read_excel(payload, **kwargs)


def _workbook_release(path: Path, member: str, sheet_name: str) -> dict[str, str]:
    header = _read_zip_excel(
        path,
        member,
        sheet_name=sheet_name,
        header=None,
        nrows=6,
    )
    return {
        "database_version": str(header.iloc[2, 1]).strip(),
        "genome_version": str(header.iloc[3, 1]).strip(),
        "release_date": str(header.iloc[4, 1]).strip(),
    }


def read_metadata(path: Path = RAW_FILES["cell_metadata"]) -> pd.DataFrame:
    metadata = pd.read_csv(
        path,
        sep="\t",
        skiprows=7,
        nrows=60,
        dtype=str,
        keep_default_na=False,
    )
    metadata = metadata.rename(
        columns={
            "Cell Line Name": "source_cell_line",
            "tissue of origin (a)": "tissue",
            "histology (a,c)": "histology",
            "doubling time (g)": "doubling_time_hours",
        }
    )
    metadata["cell_key"] = metadata["source_cell_line"].map(normalize_cell_line)
    metadata["cell_line_metadata"] = metadata["source_cell_line"].map(clean_cell_line)
    metadata["tissue"] = metadata["tissue"].map(normalize_tissue)
    keep = [
        "cell_key",
        "cell_line_metadata",
        "tissue",
        "histology",
        "doubling_time_hours",
    ]
    return metadata[keep]


def read_expression(path: Path = RAW_FILES["expression"]) -> pd.DataFrame:
    source = _read_zip_excel(
        path,
        EXPRESSION_MEMBER,
        sheet_name="Results",
        header=10,
    )
    gene_column = "Gene name d"
    id_columns = [
        gene_column,
        "Entrez gene id e",
        "Chromosome f",
        "Cytoband f",
    ]
    cell_columns = [column for column in source.columns if ":" in str(column)]
    selected = source[source[gene_column].isin(GENE_PANEL)].copy()
    counts = selected[gene_column].value_counts()
    if set(counts.index) != set(GENE_PANEL) or not counts.eq(1).all():
        raise ValueError(f"Gene panel is incomplete or duplicated: {counts.to_dict()}")

    expression = selected[id_columns + cell_columns].melt(
        id_vars=id_columns,
        value_vars=cell_columns,
        var_name="cell_line",
        value_name="expression_z",
    )
    expression = expression.rename(
        columns={
            gene_column: "gene",
            "Entrez gene id e": "entrez_id",
            "Chromosome f": "chromosome",
            "Cytoband f": "cytoband",
        }
    )
    expression["cell_key"] = expression["cell_line"].map(normalize_cell_line)
    expression["expression_z"] = pd.to_numeric(expression["expression_z"], errors="coerce")
    expression["gene_role"] = expression["gene"].map(GENE_PANEL)
    return expression


def read_drug_activity(path: Path = RAW_FILES["drug_activity"]) -> pd.DataFrame:
    source = _read_zip_excel(
        path,
        DRUG_MEMBER,
        sheet_name="all",
        header=8,
    )
    nsc_column = "NSC # b"
    source[nsc_column] = pd.to_numeric(source[nsc_column], errors="coerce")
    selected = source[source[nsc_column].isin(DRUG_PANEL)].copy()
    selected = selected.sort_values("Total after quality control f").drop_duplicates(
        subset=nsc_column,
        keep="last",
    )
    if set(selected[nsc_column].astype(int)) != set(DRUG_PANEL):
        found = selected[nsc_column].dropna().astype(int).tolist()
        raise ValueError(f"Drug panel is incomplete. Found NSCs: {found}")

    id_columns = [
        nsc_column,
        "Drug name",
        "FDA status",
        "Mechanism of action c",
        "Total experiments e",
        "Total after quality control f",
    ]
    cell_columns = [column for column in source.columns if ":" in str(column)]
    activity = selected[id_columns + cell_columns].melt(
        id_vars=id_columns,
        value_vars=cell_columns,
        var_name="cell_line",
        value_name="activity_z",
    )
    activity = activity.rename(
        columns={
            nsc_column: "nsc",
            "Drug name": "drug",
            "FDA status": "fda_status",
            "Mechanism of action c": "mechanism",
            "Total experiments e": "total_experiments",
            "Total after quality control f": "qc_experiments",
        }
    )
    activity["nsc"] = activity["nsc"].astype(int)
    activity["cell_key"] = activity["cell_line"].map(normalize_cell_line)
    activity["activity_z"] = pd.to_numeric(activity["activity_z"], errors="coerce")
    return activity


def build_processed_data(
    raw_files: dict[str, Path] = RAW_FILES,
    output_dir: Path = PROCESSED_DIR,
) -> dict[str, object]:
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata = read_metadata(raw_files["cell_metadata"])
    expression = read_expression(raw_files["expression"])
    activity = read_drug_activity(raw_files["drug_activity"])

    metadata_keys = set(metadata["cell_key"])
    expression_keys = set(expression["cell_key"])
    activity_keys = set(activity["cell_key"])
    unmatched_expression = sorted(expression_keys - metadata_keys)
    unmatched_activity = sorted(activity_keys - metadata_keys)
    if unmatched_expression or unmatched_activity:
        raise ValueError(
            "Unmatched cell lines after normalization: "
            f"expression={unmatched_expression}, activity={unmatched_activity}"
        )

    expression = expression.merge(metadata, on="cell_key", how="left", validate="many_to_one")
    activity = activity.merge(metadata, on="cell_key", how="left", validate="many_to_one")
    expression = expression.drop(columns="cell_line_metadata")
    activity = activity.drop(columns=["cell_line_metadata", "histology", "doubling_time_hours"])

    analysis = expression.merge(
        activity.drop(columns=["cell_line", "tissue"]),
        on="cell_key",
        how="inner",
        validate="many_to_many",
    )
    analysis = analysis.sort_values(["gene", "drug", "tissue", "cell_line"]).reset_index(drop=True)

    tyms_5fu = analysis[(analysis["gene"] == "TYMS") & (analysis["nsc"] == 19893)].copy()
    if len(tyms_5fu) != 60:
        raise ValueError(f"Expected 60 TYMS/5-FU rows, found {len(tyms_5fu)}")

    metadata.to_csv(output_dir / "cell_lines.csv", index=False)
    expression.to_csv(output_dir / "gene_expression.csv", index=False)
    activity.to_csv(output_dir / "drug_activity.csv", index=False)
    analysis.to_csv(output_dir / "analysis_long.csv", index=False)
    tyms_5fu.to_csv(output_dir / "tyms_5fu.csv", index=False)

    manifest: dict[str, object] = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "source": "NCI CellMiner",
        "activity_definition": (
            "Average z-score of negative log10 GI50 across experiments passing CellMiner QC; "
            "higher values indicate greater sensitivity."
        ),
        "expression_release": _workbook_release(
            raw_files["expression"], EXPRESSION_MEMBER, "Results"
        ),
        "drug_release": _workbook_release(raw_files["drug_activity"], DRUG_MEMBER, "all"),
        "source_files": {
            name: {
                "url": SOURCE_URLS[name],
                "sha256": sha256(path),
                "bytes": path.stat().st_size,
            }
            for name, path in raw_files.items()
        },
        "validation": {
            "metadata_cell_lines": int(metadata["cell_key"].nunique()),
            "expression_cell_lines": int(expression["cell_key"].nunique()),
            "activity_cell_lines": int(activity["cell_key"].nunique()),
            "genes": int(expression["gene"].nunique()),
            "drugs": int(activity["drug"].nunique()),
            "analysis_rows": int(len(analysis)),
            "tyms_5fu_complete_rows": int(
                tyms_5fu[["expression_z", "activity_z"]].dropna().shape[0]
            ),
            "unmatched_expression": unmatched_expression,
            "unmatched_activity": unmatched_activity,
        },
    }
    (output_dir / "source_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n",
        encoding="utf-8",
    )
    return manifest
