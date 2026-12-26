# PKU Multi-Omics Project Handoff

## Purpose

This package contains the PKU gut, urine, graph, GSE294755, GSE148349,
intervention and dashboard work. It does not contain a clinically validated
PKU patient classifier or a measured PKU virome cohort.

## Start here

1. Install dependencies:
   `python -m pip install -r requirements.txt`
2. Run reproducible gut/urine/graph preprocessing:
   `python scripts/run_attached_pipeline.py`
3. Generate virtual patients and intervention rankings:
   `python scripts/generate_virtual_pku_patients.py`
   `python scripts/rank_virtual_interventions.py`
4. Run the dashboard:
   `streamlit run app.py`

## Important evidence boundaries

- GTEx is healthy-reference tissue expression, not PKU patient data.
- GSE294755 is 19 patient-derived iPSC microarray samples, not 19 independent
  organ-tissue patients.
- GSE148349 is a mixed mouse/cell-line base-editing study.
- PRJNA1161376 is 16S bacterial stool sequencing. It does not contain measured
  gut virome abundance.
- ST002297 is an alkaptonuria trial and is used only as a positive control.
- The intervention rankings are synthetic transparent rules, not trained ML or
  clinical recommendations.
- External patient CSVs must not contain direct identifiers. Virtual patients
  are simulations and must remain labelled as such.

## Main models and analyses

- `scripts/train_gse294755_classifier.py`: nearest-centroid LOOCV classifier
  on GSE294755 expression, with top-feature filtering.
- `scripts/build_hierarchical_gnn.py`: graph propagation and spectral embedding
  over a knowledge graph. This is ranking/embedding, not a trained GNN.
- `scripts/preprocess_attached_tracks.py`: gut 16S statistics, urine arm
  analysis and source exclusions.
- `scripts/import_virome_abundance.py`: validates a measured shotgun/metavirome
  abundance table.
- `scripts/rank_virtual_interventions.py`: bounded synthetic intervention
  ranking rules.

## External patient CSV schema

The dashboard accepts `patient_id`, `age`, `phenotype`, `phe_umol_l`,
`tyr_umol_l`, `diet_adherence`, and `bh4_responsive`. Optional fields include
`metabolic_control`, `pah_residual_activity`, `slc7a5_carrier`, and
`data_origin`.

`data/virtual_patient_template.csv` is a ready example.

## Measured virome CSV schema

Required columns:

- `sample_id`
- `virus_name`
- `relative_abundance`

Optional columns:

- `group`
- `taxonomy`
- `run_id`
- `detected_contig`

The file must come from validated metavirome or shotgun virome processing.
Do not upload 16S abundance as virome abundance.

## Downloaded data provenance

GEO data and external source information are in `data/external/` and
`data/external_sources_catalog.csv`. The scripts reproduce acquisition where
URLs are available. Do not interpret the raw GSE148349 platform matrices as a
single homogeneous human PKU cohort.
