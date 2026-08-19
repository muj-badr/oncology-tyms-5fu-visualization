import pandas as pd

from src.config import PROCESSED_DIR
from src.figures import heatmap_figure, scatter_figure, tissue_figure


def test_interactive_figures_have_data() -> None:
    pair = pd.read_csv(PROCESSED_DIR / "tyms_5fu.csv")
    activity = pd.read_csv(PROCESSED_DIR / "drug_activity.csv")
    assert len(scatter_figure(pair).data) >= 10
    assert len(tissue_figure(pair).data) == 9
    heatmap = heatmap_figure(activity)
    assert heatmap.data[0].z.shape == (60, 7)
