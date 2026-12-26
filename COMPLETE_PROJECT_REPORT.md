# PKU Multi-Omics Project: Complete Report

**Report date:** 2026-12-26  
**Project:** Hierarchical multi-organ PKU analysis, gut microbiome/virome integration, intervention exploration and dashboard  
**Status:** Research prototype; not a clinical diagnostic or treatment system

## 1. Executive summary

This project contains:

- an audited and cleaned GTEx reference-expression package;
- a four-organ hierarchical graph for liver, brain, gut and kidney;
- a PKU module spanning Phe metabolism, BH4 synthesis, tryptophan metabolism and neurotransmitter pathways;
- pediatric PKU/control gut 16S statistics;
- an alkaptonuria urine positive-control analysis;
- GSE294755 iPSC carrier/Phe-condition expression analysis;
- GSE148349 mouse/cell-line base-editing dataset auditing;
- external PKU microbiome cohort discovery;
- synthetic virtual-patient profiles;
- intervention ranking and observed-versus-predicted Phe visualizations;
- measured metavirome upload support;
- a Streamlit dashboard with patient selection, plots, heatmaps and evidence-limit cards.

The project does **not** contain a clinically validated PKU classifier, a matched patient multi-organ dataset or a matched PKU metavirome cohort.

The only separate real PKU/control datasets currently suitable for small exploratory modeling are:

1. 9 pediatric stool 16S samples: 5 PKU and 4 controls.
2. 19 GSE294755 iPSC microarray samples: 10 carrier and 9 noncarrier, with 10 low-Phe and 9 high-Phe conditions.

Neither can support clinical validation. GSE294755 is cultured iPSC material, not independent patient organ tissue.

---

## 2. Scientific objective

The original objective was to model PKU as a hierarchical multi-organ system:

- **Layer 1 - intra-organ:** organ-to-gene, organ-to-pathway and gene-to-pathway links.
- **Layer 2 - inter-organ:** same-gene links across biologically relevant organs.

The kidney was added because it is a biologically relevant clearance and urinary-metabolite organ, and because the project contains urine/metabolite evidence. The final graph currently uses:

- liver
- brain
- gut
- kidney

It is not a complete tissue-specific molecular model. Organ membership is based on the fixed PKU module and existing project knowledge tables, not on a tissue-wide experimentally validated interaction model.

---

## 3. Datasets included

### 3.1 GTEx healthy-reference expression

GTEx v11 sample and donor information was included to provide normal tissue-expression context.

Key characteristics:

- 117 complete three-organ GTEx donors
- 1,450 tissue samples across liver, brain and broad gut
- 205 measured expression genes in the complete curated package
- kidney retained as a separate reference, not part of the original complete cohort
- expression unit: TPM
- missing expression cells are preserved as missing
- no GTEx values are replaced with zero

Use:

- healthy tissue-reference expression
- organ/gene graph context
- not PKU diagnosis
- not PKU/control supervised learning

Primary sources:

- `GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt`
- `GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt`
- GTEx v11 GCT URL
- tissue consensus and GTEx tissue summary tables

### 3.2 Pediatric stool 16S cohort

**BioProject:** PRJNA1161376

Data:

- 9 matched stool samples
- 5 PKU
- 4 control
- genus-count table
- 327 genera before prevalence filtering
- 204 genera after 20% prevalence filtering

Files:

- `data/attached/PRJNA1161376_genus_abundance (Padiatric Cohort).csv`
- `data/attached/pediatric_labels.csv`

Results:

- Shannon diversity p = 0.111
- PERMANOVA pseudo-F = 0.6726
- PERMANOVA p = 0.495
- genera with FDR q < 0.1 = 0

Interpretation:

- Shannon diversity showed a trend lower in PKU but was not significant.
- PERMANOVA found no detectable community separation.
- This result is a small-sample null, not evidence that no difference exists.

This is bacterial 16S data. It does not contain direct virome abundance.

### 3.3 Urine alkaptonuria positive-control cohort

**Study:** ST002297 / SONIA 2

Data:

- 103 patients
- 53 treated
- 50 untreated
- visits V1, V4 and V6
- 14 retained metabolites after the repeated-value filter
- duplicate clinical sample columns P63/P64/P65 and `.1` suffixes were preserved as replicates

File:

- `data/attached/ST002297_AN003752_urine_metabolites.csv`

Key interpretation:

- this is an **alkaptonuria** trial, not a PKU trial;
- nitisinone treatment explains the treated-versus-untreated metabolite pattern;
- it is useful as a positive control for change-from-baseline code;
- values are scaled intensities, not µM concentrations;
- it must not be presented as PKU urine evidence.

### 3.4 GSE294755 iPSC microarray

**GEO:** GSE294755  
**BioProject:** PRJNA1251554  
**Platform:** GPL21185

Data:

- 19 patient-derived iPSC microarray samples
- 10 carrier of rs113883650
- 9 noncarrier
- 10 low-Phe conditions
- 9 high-Phe conditions
- 58,341 expression rows in the downloaded matrix

Files:

- `data/external/GSE294755_series_matrix.txt.gz`
- `data/external/GSE294755_RAW.tar`
- `processed/external/gse294755_expression.parquet`
- `processed/external/gse294755_sample_labels.csv`

Interpretation:

- it is useful for PKU-variant and Phe-condition mechanism analysis;
- it is not a 19-patient independent organ-tissue cohort;
- it should not be described as 19 independent clinical patients.

### 3.5 GSE148349 mouse/cell-line base-editing study

**GEO:** GSE148349  
**BioProject:** PRJNA623983

Data:

- 66 total GEO samples
- 40 mouse Pah-enu2 liver/model samples
- 26 human cell-line samples

Files:

- `data/external/GSE148349-GPL24247_series_matrix.txt.gz`
- `data/external/GSE148349-GPL24676_series_matrix.txt.gz`
- `processed/external/gse148349_sample_metadata.csv`

Interpretation:

- mouse Pah-enu2 samples are useful for PKU mouse-model evidence;
- human cell-line samples belong to a base-editing safety experiment;
- the mouse and human platforms are not combined into one classification cohort.

### 3.6 Published 2025 human PKU urine study

**PMCID:** PMC12732599

Data reported in the article:

- 36 adult PKU patients
- 34 healthy controls
- untargeted HPLC-QTOF-MS urine metabolomics
- 73 differential metabolites reported
- Phe-derived, tryptophan, acylcarnitine, diet/microbiota and micronutrient signatures

The raw individual-sample matrix was not confirmed or added to the model package.

### 3.7 Published 2025 plasma/lipidomics study

**PMCID:** PMC12346085

Data reported in the article:

- 73 patients:
  - 35 PKU
  - 22 mild HPA
  - 16 BH4-responsive HPA
- 20 controls
- plasma quantitative amino-acid analysis
- untargeted metabolomics
- lipidomics

The raw individual-sample matrix was not confirmed or added to the model package.

### 3.8 Additional PKU 16S cohorts catalogued

The external catalog contains:

| Project | Claimed cohort | Availability | Use |
|---|---:|---|---|
| PRJNA447916 | 18 PKU and 19 MHP/comparison children | 37 ENA runs | evidence expansion only |
| PRJNA355863 | 8 PKU and 10 healthy controls | 1 ENA run | evidence expansion only |
| PRJNA908845 | 1 elderly PKU and 1 control | 2 ENA runs | too limited for training |

These are 16S projects. Their raw genus/OTU tables were not harmonized and were not silently pooled into the classifier.

### 3.9 Excluded datasets

#### PRJEB43936 marine metagenomics

- 65 ENA records
- `scientific_name = marine metagenome`
- no PKU labels
- excluded as a marine dataset

#### PRJNA816829 rat gut metagenomics

- 9 rat stool metagenome records
- no validated PKU phenotype
- excluded from human PKU analysis

### 3.10 Virome and metavirome evidence

No matched PKU patient metavirome or virome reads are included.

The current stool 16S data cannot prove:

- bacteriophage presence
- bacteriophage abundance
- eukaryotic-virus presence
- temperate-phage activation
- free-virion abundance
- lysogenic copy number
- longitudinal patient virome dynamics

An external stool VLP-metagenomic study was catalogued:

- VEO-IBD: 54
- healthy controls: 23
- DNA and RNA sequencing of purified virus-like particles
- detailed quality control, contig assignment and differential-analysis methods
- source: [PMC7648169](https://pmc.ncbi.nlm.nih.gov/articles/PMC7648169/)

This is not PKU evidence. It supplies a real metavirome method and reference population.

---

## 4. Fixed 22-gene module

The fixed module contains 22 genes:

- PAH
- GCH1
- PTS
- QDPR
- PCBD1
- SPR
- DHFR
- TAT
- HPD
- HGD
- FAH
- GSTZ1
- TH
- DDC
- DBH
- TPH1
- TPH2
- MAOA
- MAOB
- COMT
- SLC6A3
- SLC6A4

The module is split into biological groups:

- PKU/BH4 axis
- tyrosine catabolism
- neurotransmitter synthesis and degradation
- Phe/large-neutral-amino-acid transport

Additional organ-specific transporter genes include SLC7A5, SLC3A2, SLC7A8, SLC16A10 and SLC43A2.

Gene membership is a knowledge prior. It is not direct evidence of causal interaction in every organ.

---

## 5. Organ-specific graph

### 5.1 Liver

Genes:

- PAH
- GCH1
- PTS
- QDPR
- PCBD1
- SPR
- DHFR
- TAT
- HPD
- HGD
- FAH
- GSTZ1

Pathways:

- Phe metabolism
- BH4 synthesis

### 5.2 Brain

Genes:

- TH
- DDC
- DBH
- TPH1
- TPH2
- MAOA
- MAOB
- COMT
- SLC6A3
- SLC6A4

Pathways:

- tryptophan metabolism
- serotonin/dopamine

### 5.3 Gut

Genes:

- SLC7A5
- SLC3A2
- SLC7A8
- SLC16A10
- SLC43A2

Pathways:

- Phe metabolism
- gut-bacteria Phe handling

Gut genera are attached to the gut organ node from the pediatric 16S analysis.

### 5.4 Kidney

Genes:

- TAT
- HPD
- HGD
- FAH
- GSTZ1
- SLC7A5
- SLC3A2
- SLC16A10
- SLC43A2

Pathways:

- Tyr catabolism
- urinary metabolite clearance

The kidney is included as a metabolite-clearance and urine-linked organ. It is a graph hypothesis, not proof of kidney expression for every listed gene.

---

## 6. Two-layer hierarchical GNN

### 6.1 Layer 1: intra-organ propagation

The first layer:

- organ → gene
- organ → pathway
- gene → pathway
- gut organ → stool genera

Edges are classified as intra-organ with layer `1`.

### 6.2 Layer 2: inter-organ propagation

The second layer connects matching genes across organs only where the gene belongs to both organ sets.

Examples:

- liver TAT → kidney TAT
- gut SLC7A5 → kidney SLC7A5
- liver FAH → kidney FAH

Edges are classified as inter-organ with layer `2`.

### 6.3 Backend model

The current GNN implementation is a NumPy two-layer message-propagation model followed by an sklearn logistic-regression classifier.

It should be described as:

> a hierarchical graph-informed logistic classifier

It should not be described as an independently trained PyTorch Geometric GNN.

The implementation:

1. builds organ-specific gene and pathway nodes;
2. creates intra-organ and inter-organ adjacency matrices;
3. propagates stool-genera or virtual activation values through layer 1;
4. propagates the resulting node states through layer 2;
5. creates graph-node features;
6. trains logistic regression on the nine stool samples using leave-one-out cross-validation.

The final graph backend is not an actual PKU diagnostic model.

---

## 7. Classifier results

### 7.1 Hierarchical pediatric stool classifier

Training data:

- 9 samples
- 5 PKU
- 4 controls

Observed LOOCV metrics:

- accuracy = 1.000
- balanced accuracy = 1.000
- F1 = 1.000
- ROC-AUC = 1.000
- permutation ROC-AUC p = 0.004975
- 200 permutations

Clinical status:

- feasibility-only
- insufficient independent samples
- no external validation

The permutation p-value does not repair the small-sample problem. Perfect LOOCV scores can be caused by memorization, cohort structure or feature leakage.

### 7.2 GSE294755 iPSC classifier

The GSE294755 nearest-centroid/selected-feature LOOCV classifier has two tasks:

#### Carrier vs noncarrier

- 19 samples
- 10 carrier
- 9 noncarrier
- accuracy = 1.000
- balanced accuracy = 1.000
- F1 = 1.000
- ROC-AUC = 1.000
- permutation p = 0.019608

#### Low-Phe vs high-Phe

- 19 samples
- 9 high-Phe
- 10 low-Phe
- accuracy = 0.315789
- balanced accuracy = 0.311111
- F1 = 0.235294
- ROC-AUC = 0.255556
- permutation p = 0.725490

Interpretation:

- carrier status may separate in this small culturing experiment;
- Phe-condition separation was poor;
- there is no independent holdout;
- this does not classify real PKU versus non-PKU patients.

### 7.3 Dashboard intervention “ML”

There is no trained treatment-response ML model.

Intervention scores are generated by a fixed rule table using:

- Phe
- Tyr
- Phe/Tyr ratio
- diet adherence
- BH4 responsiveness
- age
- SLC7A5 carrier status
- metabolic control

They are synthetic and must be displayed as decision-support rules, not patient-outcome predictions.

---

## 8. Intervention and drug features

### 8.1 Intervention catalog

The catalog includes:

| Intervention | Type | Mechanism |
|---|---|---|
| Sapropterin | pharmacotherapy | BH4-responsive PAH activity |
| Pegvaliase | pharmacotherapy | circulating Phe conversion |
| Large neutral amino acids | nutrient therapy | competition at LAT1 transport |
| Phe-free protein substitute | medical diet | Phe restriction with protein supplementation |
| Glycomacropeptide | medical diet | low-Phe protein alternative |
| Engineered E. coli Nissle | live biotherapeutic | gut Phe degradation |

### 8.2 Observed-versus-predicted Phe

The dashboard supports:

- synthetic baseline Phe versus predicted post-intervention Phe;
- external CSV upload with:
  - `intervention`
  - `observed_phe_umol_l`
  - `predicted_phe_umol_l`

No real outcome model or clinical response data are included.

### 8.3 Docking

The dashboard accepts docking CSVs with:

- ligand
- target
- binding_affinity_kcal_mol
- optional docking_method

It does not calculate, estimate or fabricate docking scores.

### 8.4 Mechanism graph

The mechanism graph maps each intervention to the general target:

- Phe metabolic exposure

It is not a molecular binding network and is not based on docking until external docking data are uploaded.

---

## 9. Dashboard features

The Streamlit dashboard has the following tabs.

### 9.1 Overview

- plain-language guide
- external patient CSV upload
- virtual patient dropdown
- Phe, Tyr, Phe/Tyr, diet adherence and BH4-response cards
- project sample-size cards
- evidence-confidence chart
- clinical-use warning

### 9.2 Gut microbiome

- Shannon diversity p-value
- PERMANOVA p-value
- FDR q-value count
- Bray-Curtis PCoA
- raw-p-value volcano-style plot
- genus CLR-difference bars
- downloadable genus table

### 9.3 PKU urine

- human PKU urine literature summary
- alkaptonuria positive-control caveat
- visit selector
- key metabolite median-change chart
- downloadable test table

### 9.4 GSE294755 classifier

- carrier/noncarrier counts
- Phe-condition counts
- LOOCV accuracy
- balanced accuracy
- ROC-AUC
- pseudo-R²
- permutation p-values
- top-probe heatmap
- sample-limit warning

### 9.5 Graph/GNN

- hierarchical graph metric cards
- Phe activation slider
- organ/gene/pathway/genus node filtering
- layer-1/layer-2 filtering
- spread-out two- and four-organ activation graph
- blue activation and red inhibition edges
- sample activation heatmap
- node and edge CSV download

### 9.6 Interventions

- patient-specific synthetic intervention ranking
- observed-versus-predicted Phe graph
- synthetic/real data upload modes
- intervention heatmap
- mechanism graph
- docking CSV upload
- intervention catalogue and risk warnings

### 9.7 Virome and limits

- measured metavirome CSV uploader
- top-virus bar chart
- group abundance box plot
- external metavirome reference table
- 16S-versus-virome distinction
- PKU virome limitation

---

## 10. Virtual patient and external patient features

### 10.1 Virtual patients

The virtual profile generator creates 30 synthetic records with:

- patient ID
- age
- phenotype
- Phe
- Tyr
- Phe/Tyr ratio
- diet adherence
- BH4 responsiveness
- metabolic control
- PAH residual activity
- SLC7A5 carrier status
- origin label

Virtual patients are demonstrations only.

### 10.2 External patient table

Required columns:

- patient_id
- age
- phenotype
- phe_umol_l
- tyr_umol_l
- diet_adherence
- bh4_responsive

Optional columns:

- metabolic_control
- pah_residual_activity
- slc7a5_carrier
- data_origin

External patient uploads must be de-identified and consented.

### 10.3 Measured virome table

Required columns:

- sample_id
- virus_name
- relative_abundance

Optional columns:

- group
- taxonomy
- run_id
- detected_contig

This should contain validated metavirome or shotgun-virome output. It should not contain 16S bacterial abundance.

---

## 11. Preprocessing and integration

### 11.1 Source identity rules

Datasets were separated by:

- species
- assay
- specimen
- cohort
- treatment
- PKU label quality
- donor/sample identifier

The project did not merge unrelated 16S, mouse, iPSC, urine, GTEx and viral datasets into one patient-level matrix.

### 11.2 16S cleaning

The pediatric counts:

- matched by accession
- preserved the PKU/control labels
- filtered genera below 20% prevalence
- used relative abundance
- calculated Shannon diversity
- calculated Bray-Curtis distances
- ran PERMANOVA
- ran univariate CLR-space Mann-Whitney tests
- calculated Benjamini-Hochberg q-values

Missing values were not replaced with zero in GTEx or biological measurements unless scientifically justified.

### 11.3 Urine cleaning

For ST002297:

- `.1` and `.1.1` columns remain replicate identifiers
- P63/P64/P65 are not silently renamed
- visit arms are inferred from the Factors row
- values remain scaled intensity
- change from V1 is calculated patient-wise
- Mann-Whitney and FDR tests are applied separately at V4 and V6

### 11.4 Gene and graph harmonization

The KEGG gene-set identifiers are normalized to gene symbols and Ensembl IDs where available.

Missing GTEx genes:

- absent curated genes remain absent
- missing genes are not replaced with zero

ClinVar variants:

- kept separate
- not joined to GTEx donors
- not treated as donor genotype data

---

## 12. Dashboard runtime fixes

The project found and corrected:

- wrong urine arm parsing
- duplicate-column interpretation
- Python heatmap variance error caused by mixed string/numeric columns
- embedding CSV index/column handling
- node overlap in the graph visualization
- kidney omitted from the organ graph
- repeated organ nodes from the old flat graph
- missing guard for empty or malformed uploaded tables
- ambiguous classifier descriptions

Remaining UI items should be considered design work, not scientific bugs.

---

## 13. Reproducibility

### 13.1 Setup

```powershell
python -m pip install -r requirements.txt
```

### 13.2 Main pipeline

```powershell
python .\scripts\run_attached_pipeline.py
python .\scripts\generate_virtual_pku_patients.py --n 30 --seed 42
python .\scripts\rank_virtual_interventions.py
python .\scripts\build_hierarchical_gnn.py
python .\scripts\build_external_training_catalog.py
python .\scripts\train_gse294755_classifier.py
streamlit run .\app.py
```

### 13.3 Tests

```powershell
python -m unittest tests/test_attached_tracks.py tests/test_preprocessing.py
python -m compileall -q .\scripts .\app.py
```

At the last validation pass:

- 17 tests passed
- Python scripts compiled successfully

---

## 14. Major scripts

| Script | Purpose |
|---|---|
| `preprocess_attached_tracks.py` | audit urine, 16S and excluded tracks |
| `run_attached_pipeline.py` | run attached-track pipeline |
| `build_hierarchical_gnn.py` | two-layer hierarchical graph and small-sample PKU/control feasibility classifier |
| `train_gse294755_classifier.py` | GSE294755 LOOCV classifier |
| `process_gse294755.py` | parse GSE294755 expression/labels |
| `process_gse148349.py` | split GSE148349 mouse/cell metadata |
| `download_external_pku_data.py` | download public GEO matrices |
| `build_external_training_catalog.py` | catalog external PKU 16S cohorts |
| `audit_virome_evidence.py` | verify whether the 16S files support virome analysis |
| `import_virome_abundance.py` | validate uploaded metavirome abundance |
| `generate_virtual_pku_patients.py` | generate clearly labeled virtual patients |
| `rank_virtual_interventions.py` | generate transparent intervention scores |
| `prepare_model_inputs.py` | prepare GTEx/model-ready graph package |
| `preprocess_pku_data.py` | audit and harmonize original GTEx/PKU inputs |
| `app.py` | Streamlit dashboard |

---

## 15. Limitations

### 15.1 No matched PKU patient classifier

The project has no single dataset containing matched:

- PKU versus control label
- liver expression
- brain expression
- kidney expression
- gut microbiome
- urine/metabolite profile
- genotype
- virome

No valid cross-organ patient classifier can be claimed.

### 15.2 Nine-sample gut classifier

The 9-sample gut cohort:

- is too small for clinical ML;
- can overfit severely;
- is affected by diet and cohort structure;
- has no independent test set;
- cannot establish generalizable PKU/control separation.

The LOOCV permutation result is only a feasibility check.

### 15.3 GSE294755

The iPSC dataset:

- is not independent patient tissue;
- was cultured under Phe conditions;
- does not contain direct patient phenotype labels;
- may have experimental batch effects;
- cannot validate clinical PKU classification.

### 15.4 GSE148349

The study:

- mixes mouse and human cell lines;
- is primarily a base-editing safety and efficacy study;
- is not a clean PKU-versus-control transcriptomic cohort.

### 15.5 Urine

The urine table:

- is alkaptonuria, not PKU;
- uses scaled intensity;
- does not validate a PKU biomarker.

The 2025 human PKU urine and plasma studies are article-evidence sources. Their raw patient-level matrices were not confirmed and should not be inferred into the dashboard.

### 15.6 16S does not measure virome

PRJNA1161376 and the additional PKU microbiome projects use 16S amplicon sequencing.

They cannot:

- identify viral contigs;
- quantify phage or eukaryotic viruses;
- establish bacteriophage activation;
- establish correlation of virome with PKU.

Virus-HostDB host associations are indirect knowledge links, not measured patient phage abundance.

### 15.7 Virome references

The VEO-IBD metavirome study is not PKU.

Any cross-disease virome inference is an exploratory transfer hypothesis.

### 15.8 Intervention and docking

Intervention ranking:

- uses synthetic rules;
- does not predict treatment response;
- does not account for dose, contraindication or adverse effects;
- is not an outcome-trained model.

Docking:

- requires external structures and computed outputs;
- does not infer binding from the dashboard without uploaded results.

### 15.9 Graph limitations

The graph:

- uses a fixed module;
- uses pathway membership and biologically selected gene lists;
- uses illustrative activation rules;
- may omit organ-specific post-translational, protein and metabolite context;
- does not prove causality;
- does not include phosphoproteomics or flux data.

---

## 16. Data leakage and validation rules

The project should enforce:

- split by donor/participant, never by tissue row;
- never split repeated iPSC samples from the same original source as independent independent training units;
- keep preprocessing fit only on training folds;
- use external cohorts only as independent validation;
- separate 16S, VLP sequencing, RNA-seq and microarray data;
- do not merge species or assay types;
- preserve original identifiers and source accession;
- report sample exclusion counts;
- report unmatched identifiers;
- report no-filled-zero rules;
- report permutation tests and confidence intervals;
- require independent replication before any PKU diagnosis claim.

---

## 17. Recommended next steps

### 17.1 Highest priority: patient-level PKU dataset

Build or obtain:

- at least 100-200 independent PKU patients
- an age-matched and diet-matched control cohort
- confirmed phenotype and metabolic control
- blood Phe/Tyr
- genotype/PAH variant data
- treatment/BH4 responsiveness
- stool 16S or shotgun metagenomics
- urine metabolomics
- liver/brain proxies or tissue-level expression where feasible

### 17.2 Process the external 16S cohorts

Download and harmonize PRJNA447916 and PRJNA355863:

- use a common primer region;
- use a common sequence classifier;
- export ASV/OTU abundance;
- preserve sample labels;
- test batch correction;
- keep cohort/source as a covariate;
- validate in a fully separate cohort.

Do not merge PRJNA908845 until the two-sample run context and phenotype labels are confirmed.

### 17.3 Add a true metavirome cohort

For virome correlation:

- matched PKU/control stool
- VLP-enriched metagenomics
- both DNA and RNA protocols
- negative controls
- duplicate/multiple stools
- matched bacteria shotgun data
- diet and Phe-control covariates
- independent validation

### 17.4 Improve the GNN

For an actual learnable GNN:

- install PyTorch and PyTorch Geometric;
- use organ-specific feature matrices;
- add node and edge learnable parameters;
- split by donor;
- train on patient labels;
- use nested cross-validation;
- report uncertainty;
- test against an independent external cohort;
- avoid synthetic activation values masquerading as learned expression.

### 17.5 Improve intervention prediction

Only after outcome data are available:

- patient baseline Phe
- treatment initiation
- observed post-treatment Phe
- drug/dose/adherence
- adverse events
- response/nonresponse labels
- external outcome validation

Train and validate only with actual clinical outcomes.

### 17.6 Improve the dashboard

Add:

- data provenance badges
- evidence strength badges
- direct download links
- API for data upload
- de-identification checks
- model-card page
- cohort/sample exclusion page
- explicit audit trail
- confidence intervals
- observed-model-calibration plot
- independent holdout label
- privacy and safety wording

---

## 18. Recommended project conclusions

1. The project has a strong reproducible data preprocessing and knowledge-graph foundation.
2. The graph is now organ-specific and includes liver, brain, gut and kidney.
3. The 9-row gut classifier is a feasibility check only.
4. GSE294755 shows potentially useful iPSC carrier/Phe-condition signals but is not a clinical PKU classifier.
5. The urine positive control is alkaptonuria and should not be interpreted as PKU evidence.
6. The gut 16S data are underpowered.
7. No matched PKU metavirome dataset is present.
8. Intervention ranking is synthetic and not clinical ML.
9. The next decisive step is to acquire or safely collect a matched, patient-level PKU cohort with microbiome, urine, genotype and outcome data.

---

## 19. Key files

- `app.py`
- `PROJECT_HANDOFF.md`
- `COMPLETE_PROJECT_REPORT.md`
- `requirements.txt`
- `scripts/`
- `tests/`
- `data/attached/`
- `data/external/`
- `processed/attached_tracks/`
- `processed/external/`
- `processed/gnn/`
- `processed/model_ready/`

For another AI or collaborator, start with:

1. this report;
2. `PROJECT_HANDOFF.md`;
3. `scripts/README.md`;
4. `app.py`;
5. `scripts/build_hierarchical_gnn.py`;
6. `scripts/train_gse294755_classifier.py`;
7. the relevant data and manifest files.
