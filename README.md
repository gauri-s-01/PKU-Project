# PKU Multi-Omics Evidence Explorer

Interactive Streamlit dashboard for PKU evidence, gut microbiome results,
hierarchical organ-gene graphs, GSE294755 expression, interventions and
metavirome uploads.

## Run locally

```powershell
python -m pip install -r requirements.txt
streamlit run app.py
```

## Streamlit Community Cloud

1. Push this folder to a public or private GitHub repository.
2. Open https://share.streamlit.io/
3. Select the repository and set the main file to `app.py`.
4. Use Python 3.11 or 3.12.
5. Add no secrets for the current dashboard.

## Important evidence limits

- This is a research prototype, not a clinical diagnostic or prescribing tool.
- GSE294755 is iPSC/cell-model data, not a multi-organ clinical PKU cohort.
- The pediatric gut cohort has only 9 stool samples.
- No matched PKU metavirome cohort is included.
- Intervention rankings are synthetic rules, not patient-outcome ML.
- The hierarchy is a research graph and is not a trained PyTorch GNN.
