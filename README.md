# PKU Multi-Organ Systems Modelling

Streamlit research dashboard for PAH variants and structure, PKU genotype–
severity patterns, healthy-reference cross-organ gene coupling, and
organ-level gene networks.

## Current views

- **Overview:** dataset snapshot and external resources.
- **Gut microbiome:** pediatric stool 16S PCoA and genus-level comparisons.
- **GSE294755 iPSC validation:** sample-level PCA by Phe condition and cell line.
- **Hierarchical graph:** interactive fixed-baseline propagation from the liver
  PAH residual-activity slider.
- **GTEx empirical graph:** donor-level liver–brain–gut gene-expression
  associations with adjusted q-values and a donor scatter for the selected pair.
- **PKU severity classifier:** exploratory classification, genotype lookup,
  class recall, and PPML allele-severity comparisons.
- **PAH variants:** ClinVar residue track linked to PDB 1J8U, BLOSUM62
  summaries, and healthy GTEx PAH expression.

## Run locally

From the repository root in PowerShell:

```powershell
python -m pip install -r requirements.txt
streamlit run app.py
```

## Deploy with Streamlit Community Cloud

Connect the GitHub repository, select branch `main`, and set the app file to
`app.py`. The dashboard uses prepared artifacts in `processed/` and does not
download source datasets when it starts.

## Interpretation limits

- This is a research dashboard, not a diagnostic or treatment tool.
- The gut cohort contains 9 samples; its comparisons are exploratory.
- GSE294755 contains 19 cultured iPSC arrays, not organ tissue from 19 patients.
- GTEx is healthy-reference tissue; its expression and correlations are not
  PKU-patient measurements or causal evidence.
- PPML feature names and patient identifiers are not supplied, so classifier
  counts are not verified counts of distinct patients.
- The hierarchical graph slider illustrates fixed-rule propagation, not a
  patient-specific clinical estimate.
- PDB 1J8U resolves PAH residues 118–424; structural features are unavailable
  outside that range.

For the detailed data inventory, methods, results, and reproducibility notes,
see [COMPLETE_PROJECT_REPORT.md](COMPLETE_PROJECT_REPORT.md).
