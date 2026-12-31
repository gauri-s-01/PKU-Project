# Scripts used by the current dashboard

The Streamlit app loads prepared outputs from `processed/`. The modules below
are imported directly by `app.py` for interactive calculations:

| Module | Current use |
|---|---|
| `graph_activity.py` | Propagates the selected liver PAH residual-activity seed through the displayed graph layers. |
| `empirical_graph_view.py` | Prepares donor-level residual expression for the selected GTEx organ pair. |
| `variant_analysis.py` | Formats PPML allele pairs and calculates allele-level severity summaries and bootstrap intervals. |
| `pah_structure_features.py` | Builds the pathogenic-variant position bins used by the linked PAH structure view. |

The app also reads its prepared tables from `processed/attached_tracks/`,
`processed/external/`, `processed/gnn/`, `processed/gnn_empirical/`,
`processed/cleaned/`, `processed/severity/`, `processed/model_ready/`, and
`processed/variant_evidence/`. It does not rerun source-data processing when
Streamlit starts.

To launch locally from the project root:

```powershell
python -m pip install -r requirements.txt
streamlit run app.py
```

See the top-level [README](../README.md) for the current app overview and
[project report](../COMPLETE_PROJECT_REPORT.md) for datasets, methods, results,
and interpretation limits.
