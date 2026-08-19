from pathlib import Path

import pandas as pd

from src.config import PROCESSED_DIR
from src.data import normalize_cell_line


def test_cell_line_normalization_reconciles_known_variants() -> None:
    assert normalize_cell_line("LC:A549/ATCC") == normalize_cell_line("LC:A549")
    assert normalize_cell_line("LE:HL-60(TB)") == normalize_cell_line("LE:HL_60")
    assert normalize_cell_line("OV:NCI/ADR-RES") == normalize_cell_line("OV:NCI_ADR_RES (k)")
    assert normalize_cell_line("ME:LOX IMVI") == normalize_cell_line("ME:LOXIMVI (h)")


def test_processed_data_contract() -> None:
    analysis_path = Path(PROCESSED_DIR) / "analysis_long.csv"
    assert analysis_path.exists()
    analysis = pd.read_csv(analysis_path)
    assert analysis["cell_key"].nunique() == 60
    assert analysis["gene"].nunique() == 9
    assert analysis["drug"].nunique() == 7
    assert len(analysis) == 3780
    assert analysis["tissue"].notna().all()


def test_tyms_fluorouracil_extract_is_complete() -> None:
    data = pd.read_csv(PROCESSED_DIR / "tyms_5fu.csv")
    assert len(data) == 60
    assert data[["expression_z", "activity_z"]].notna().all().all()
    assert set(data["gene"]) == {"TYMS"}
    assert set(data["nsc"]) == {19893}
