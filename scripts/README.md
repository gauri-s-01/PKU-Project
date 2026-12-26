# PKU multi-organ preprocessing

The scripts create derived files under `processed/cleaned/`; they do not edit
the uploaded source files.

## Local source audit and harmonization

From the project directory in Windows PowerShell:

```powershell
python .\scripts\preprocess_pku_data.py
```

This writes Parquet copies of the input datasets, a normalized PKU gene-set
table and Ensembl crosswalk, and CSV audit summaries. It preserves the original
gene-set field as `gene_raw` while splitting its embedded CDS type, genomic
location, and symbol into separate columns. It makes a bounded 16 MiB HTTP
range request for the compressed GCT header, verifies exact `SAMPID` overlap,
and creates header-verified metadata cohorts. It does not download the full
GCT or write GTEx expression values; those are extracted by the Colab script.
If the Colab extraction outputs have been placed in the project root, this
step validates sample and gene IDs, cohort dimensions, and TPM values, then
copies the expression Parquet tables and extraction audits into
`processed/cleaned/`. Curated genes absent from the GCT remain documented in
the gene mapping and are not represented as zero-valued features.

## Stream the GTEx v11 sample-level TPM matrix in Colab

The script needs these uploaded project inputs in one folder: the two GTEx
annotation `.txt` files, `rna_tissue_gtex.tsv.zip`, and
`kegg/pku_gene_sets_long.csv`. Keep the `scripts` directory beside those files.
In Colab, mount Drive and run the script with the mounted project folder, for
example:

```python
from google.colab import drive
drive.mount("/content/drive")
```

```python
!python /content/drive/MyDrive/PKU_project/scripts/extract_gtex_v11_colab.py \
  --input-dir /content/drive/MyDrive/PKU_project \
  --output-dir /content/drive/MyDrive/PKU_project/processed/cleaned
```

Replace `PKU_project` with the actual Drive folder name. The script streams the
2.59 GB compressed GTEx GCT from its public URL; it does not save the raw GCT.
It selects the 206 curated gene symbols, maps them to Ensembl stable IDs, and
selects liver, brain regions (excluding spinal cord), and broad GI samples. It
retains all available samples, writes the 117-donor complete three-organ
cohort separately, and exports kidney samples in a separate reference table.
Expression remains in TPM; blank values remain missing and are not changed to
zero.

The extraction writes Parquet expression/metadata tables, gene and organ
coverage reports, a merge audit, and a JSON source summary. Review those audit
files before using the model-ready table. To rerun, execute the same command;
the script re-streams the source, without requiring a manually prepared
intermediate GCT.

## Prepare the curated model-input package

After GTEx extraction and local validation, run:

```powershell
python .\scripts\prepare_model_inputs.py
```

This creates `processed/model_ready/` without deleting or changing source or
cleaned files. It keeps GTEx samples at tissue level (no donor-organ
aggregation), builds organ-specific gene nodes, pathway-membership edges and
same-gene inter-organ edges, and writes long/wide expression tables. ClinVar
variants and tissue-summary references are exported separately; neither is
joined to GTEx donors. The package report documents data sources that are
excluded from model features and why.

## Reproduce the attached gut, urine and graph pipeline

The attached teammate data are retained under `data/attached/`. Run:

```powershell
python .\scripts\run_attached_pipeline.py
streamlit run .\app.py
```

This pipeline:

- preserves urine `.1` columns as replicate IDs and never merges them with the
  base V1/V4/V6 sample IDs;
- treats ST002297 as an alkaptonuria positive-control trial, not a PKU cohort;
- reports the pediatric 16S study as a 9-sample exploratory comparison;
- excludes the PRJEB43936 marine metadata and PRJNA816829 rat metadata;
- builds a hierarchical, NumPy-based graph propagation/spectral-embedding
  package. It is explanatory ranking, not supervised PKU prediction.

## Reproduce external PKU data acquisition

```powershell
python .\scripts\download_external_pku_data.py
python .\scripts\process_gse294755.py --matrix .\data\external\GSE294755_series_matrix.txt.gz
python .\scripts\process_gse148349.py --matrix-dir .\data\external
python .\scripts\audit_external_sources.py
python .\scripts\run_attached_pipeline.py
python .\scripts\audit_virome_evidence.py
python .\scripts\train_gse294755_classifier.py
streamlit run .\app.py
```

The external pipeline downloads public GEO matrices and raw archives documented
in `data/external_sources_catalog.csv`. GSE294755 is a 19-sample patient-derived
cell experiment, not a 19-patient tissue cohort. GSE148349 is a mixed mouse and
cell-line study, not a human patient cohort. Neither the catalog nor the attached
data establishes a matched patient virome. The dashboard therefore treats virome
output as unavailable until a shotgun/metavirome cohort is supplied.

## Virtual patients, metavirome uploads and intervention ranking

```powershell
python .\scripts\generate_virtual_pku_patients.py --n 30 --seed 42
python .\scripts\rank_virtual_interventions.py
python .\scripts\import_virome_abundance.py --input .\path\to\virome_abundance.csv
streamlit run .\app.py
```

- `data/virtual_patient_template.csv` documents the external patient CSV schema.
- Virtual patients are synthetic and must be displayed as such; they are not
  clinical records.
- Intervention rankings use transparent synthetic rules, not patient-outcome
  machine learning or a clinical recommendation.
- The dashboard accepts measured virome abundance CSVs with `sample_id`,
  `virus_name`, and `relative_abundance`. It does not infer viruses from 16S data.
- The docking section renders only user-supplied ligand/target binding-affinity
  CSV results. It does not fabricate docking scores or replace structural work.
