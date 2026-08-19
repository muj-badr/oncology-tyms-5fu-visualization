import pandas as pd
import pytest

from src.config import PROCESSED_DIR
from src.statistics import pair_summary


def test_main_result_matches_release_snapshot() -> None:
    data = pd.read_csv(PROCESSED_DIR / "tyms_5fu.csv")
    result = pair_summary(data)
    assert result["n"] == 60
    assert result["pearson_r"] == pytest.approx(-0.0641183, abs=1e-6)
    assert result["spearman_rho"] == pytest.approx(-0.0125327, abs=1e-6)
    assert result["pearson_p"] > 0.05
    assert result["spearman_p"] > 0.05


def test_pair_summary_detects_perfect_positive_relationship() -> None:
    data = pd.DataFrame(
        {
            "expression_z": [0.0, 1.0, 2.0, 3.0],
            "activity_z": [0.0, 2.0, 4.0, 6.0],
            "tissue": ["A", "A", "B", "B"],
        }
    )
    result = pair_summary(data)
    assert result["pearson_r"] == pytest.approx(1.0)
    assert result["spearman_rho"] == pytest.approx(1.0)
