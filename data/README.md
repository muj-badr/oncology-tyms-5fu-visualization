# Data provenance

`raw/` is populated by `python -m src.fetch_data` and is intentionally excluded from Git.
The source workbooks are downloaded from the NCI CellMiner website.

`processed/` contains compact, analysis-ready extracts committed for reproducibility and app
deployment. `source_manifest.json` records source URLs, release metadata, file sizes, SHA-256
checksums, row counts, and cell-line matching validation.

## Measurements

- Expression: CellMiner RNA 5 Platform Gene Transcript average z-score.
- Drug activity: average z-score of negative log10 GI50 values from experiments passing CellMiner
  quality control. A higher score indicates greater sensitivity.
- Tissue: NCI-60 cell-line metadata supplied by CellMiner.

The processed files are derived from public NCI data. Source data remain subject to the NCI's
terms and attribution requirements.
