# PKU Multi-Organ Analysis Dashboard: Current App Guide

**Updated:** 2026-12-31

**Purpose:** Explain the datasets, methods, results, and limitations represented by the current Streamlit app. This report describes the current tabs only; retired dashboard sections are intentionally omitted.

## 1. What the app currently contains

The app has seven top-level tabs:

1. **Overview** — project data snapshot and external resources.
2. **Gut microbiome** — pediatric stool 16S community and genus comparisons.
3. **GSE294755 iPSC validation** — unsupervised PCA of cultured cell-line arrays.
4. **Hierarchical graph** — interactive, illustrative activity propagation over a curated organ/gene/pathway/microbe graph.
5. **GTEx empirical graph** — donor-level, covariate-adjusted gene-expression associations across liver, brain, and gut.
6. **PKU severity classifier** — exploratory PPML label classification, genotype lookup, confusion matrix, and allele/BLOSUM association.
7. **PAH variants** — ClinVar variant track and linked protein structure, BLOSUM62 distribution, and healthy GTEx expression.

The app subtitle is **“PAH variants | Protein structure | Genotype–severity patterns | Cross-organ gene coupling | Organ-level gene networks.”** Collapsible cards labelled **Data sources & methods** summarize the source and analysis for the relevant views.

## 2. Data sources and how they are used

| Source | Current use in the app | Scope and caveats |
|---|---|---|
| Pediatric 16S study PRJNA1161376 | Gut microbiome tab | 9 stool samples: 5 PKU and 4 controls. This is a small cohort and is not a clinical prediction dataset. |
| GSE294755 | iPSC validation tab | 19 cultured iPSC arrays from 10 inferred cell-line groups: 10 carrier and 9 noncarrier arrays, with 10 low-Phe and 9 high-Phe conditions. Nine lines have both conditions; one line has only a low-Phe array. |
| GTEx v11 healthy bulk RNA-seq | PAH expression panel and empirical cross-organ graph | The empirical graph uses 117 complete liver–brain–gut donors and 205 genes. The PAH expression panel uses the available target-organ samples, including kidney. Healthy reference tissue is not PKU patient tissue. |
| Supplied PPML severity archives and feature dictionary | Severity classifier, genotype lookup, and allele-severity analyses | The three class archives provide aligned, headerless feature matrices. The files do not provide verified patient/sample identifiers, named feature columns, or severity thresholds. |
| ClinVar PAH variant records | Variant track and missense summaries | Clinical classifications are catalogue annotations; they are not patient-level outcomes for the PPML cohort. |
| Biopython BLOSUM62 | Missense substitution scores | A substitution-matrix score is not a clinical pathogenicity probability. |
| RCSB PDB 1J8U and UniProtKB P00439 | Linked PAH structure viewer and domain annotation | PDB 1J8U resolves residues 118–424. UniProt annotates the ACT domain at residues 36–114. |
| GSE148349 | Overview snapshot only | The Overview lists this study with n=40, but no current graph, chart, or model tab uses it. It should not be described as a result in the current analyses. |

The Overview also links GTEx, NCBI GEO/SRA, ClinVar, Biopython BLOSUM62, RCSB PDB 1J8U, and UniProtKB P00439.

## 3. Current tabs and results

### 3.1 Overview

The Overview is an inventory rather than an analysis. It lists the pediatric 16S cohort (n=9), GSE294755 (n=19), GSE148349 (n=40; inventory only), GTEx, 1,729 ClinVar PAH variants, and 789 parseable BLOSUM-scored missense records.

GTEx's “117 donors” refers specifically to the complete liver–brain–gut cohort for the empirical coupling analysis. It is not the total number of GTEx donors or samples used for the PAH expression panel.

### 3.2 Gut microbiome

**Data and preparation**

- PRJNA1161376 pediatric stool genus abundance: 5 PKU and 4 control samples.
- 327 genera were present before prevalence filtering; 204 remain after requiring presence in at least 20% of samples.
- Relative abundance is used for community distances. Genus comparisons use a centered log-ratio (CLR) value with a 0.5 pseudocount, followed by two-sided Mann–Whitney tests and Benjamini–Hochberg correction across genera.

**Views and interpretation**

- **Bray–Curtis PCoA:** one point per stool sample; proximity represents more similar relative-abundance profiles.
- **Shannon diversity:** displayed p = 0.11. This does not support a clear diversity difference in this small cohort.
- **PERMANOVA:** pseudo-F = 0.673, p = 0.495. The overall community comparison is not significant.
- **Genus bar chart and detail:** show PKU-minus-control median CLR differences and, for the selected genus, mean relative abundance, p, and q.
- No genera pass q < 0.1. The smallest genus-level raw p is 0.0159, with adjusted q = 0.175. For example, Eggerthella has a positive median CLR difference (+4.27), while Collinsella has a negative difference (-6.42); neither is significant after multiple-testing correction.

These are exploratory cohort comparisons, not evidence that PKU causes a microbiome change. With only 5 cases and 4 controls, estimates are imprecise and the absence of significance does not establish equivalence.

### 3.3 GSE294755 iPSC validation

**Data:** 19 cultured iPSC arrays across 10 inferred cell lines. There are 10 carrier and 9 noncarrier arrays, and 10 low-Phe versus 9 high-Phe arrays. Nine lines have a low/high pair; one noncarrier line has only a low-Phe array.

**Analysis and current view:** the app standardizes each finite expression feature across samples and performs two-component PCA. Each point is an array, colored by Phe condition and marked by cell line. The PCA uses 58,341 finite feature columns.

- PC1 explains 21.74% of variance; PC2 explains 11.23%.
- The lowest-PC1 sample is GSM8919044 (high-Phe); the highest is GSM8919028 (low-Phe).
- The plot is an unsupervised overview. The extreme samples do not establish a condition effect, and no paired differential-expression test, probe-level result table, or classifier is displayed.

### 3.4 Hierarchical graph

**Graph data:** the underlying graph files contain 60 nodes—36 genes, 12 genus nodes, 8 pathways, and 4 organs—and 137 edges—128 intra-organ and 9 inter-organ. The renderer also draws a Blood hub. The graph tab provides:

- Layer and node-type filters.
- A **PAH residual activity (%)** slider that seeds liver PAH from 0 to 100%.
- A **Focus node** selector to emphasize a node's neighborhood, plus an **All gut microbes** option.
- A collapsed gut-microbe cluster that can be expanded into individual genus nodes.

**What the slider does:** nodes begin at a neutral value of 0.5. The selected liver PAH value is held fixed and deviation from the neutral baseline is propagated with strength 0.8, using two intra-organ steps and one inter-organ step when both layers are enabled. Node colors visualize this deterministic propagation relative to the baseline.

This view is **not the output of a trained neural network** and is not a patient-specific or clinical activity estimate. Its lines represent curated associations, not causal paths; the slider is illustrative. Red and blue/pink edges encode the graph's signs as described in the legend.

**Separate graph-model artifact, not rendered in this view:** `scripts/build_hierarchical_gnn.py` also generates graph-propagated features from the same 9-sample stool cohort and evaluates a graph-informed logistic regression with leave-one-out CV. Its saved metrics are accuracy = 1.00, balanced accuracy = 1.00, F1 = 1.00, and AUROC = 1.00, with a 200-permutation AUROC p = 0.00498. This is feasibility-only: n=9 is far too small for a generalization claim. The current interactive tab does not load or display these metrics/embeddings; it uses the graph nodes and edges and recalculates the fixed-baseline slider visualization.

### 3.5 GTEx empirical cross-organ graph

**Cohort and method**

- GTEx v11 healthy-reference expression: 117 donors complete across liver, brain, and gut; 205 measured genes.
- Expression is adjusted for age, sex, ischemic time, RIN, death circumstance, and sequencing batch.
- For each gene and organ pair, the app uses donor-level partial Spearman correlation, with 1,000 permutations for p-values.
- Benjamini–Hochberg correction is applied across gene–organ-pair tests. Retained edges require |r| ≥ 0.20 and q ≤ 0.05; 64 edges pass.

**Current view and example**

- The gene selector names the gene and organ pair (not an index or r/q value).
- A triangle shows that gene across liver, brain, and gut. Only BH-retained edges are drawn; line width scales with |r|, and r/q labels are shown on the edges. A donor-level residual-expression scatter is provided for the selected pair.
- The current initial example is **ALPG, liver–gut**: partial Spearman r = 0.66, BH q = 0.02, permutation p = 0.001. This is a healthy-tissue association, not evidence of causal transfer or a PKU-specific relationship.

**Kidney coverage:** kidney is available for the PAH expression panel (115 samples from 111 donors), but only 31 donors overlap the complete three-organ cohort. Adding kidney to the coupling analysis would reduce the matched cohort from 117 to 31, so kidney is not included in this graph. The app keeps the explanation and coverage note in a collapsible card.

### 3.6 PKU severity classifier

**Labels and data preparation**

- The displayed severity order is MHP = 0 (mild hyperphenylalaninemia), MPKU = 1 (mild phenylketonuria), CPKU = 2 (classical phenylketonuria).
- The supplied files do not define diagnostic Phe thresholds. The app therefore does not apply the conventional <600, 600–1200, or >1200 µmol/L cutoffs as if they were PPML-provided definitions.
- The three supplied class archives are aligned into 1,392 rows with 30 anonymous features. The source does not identify patient/sample IDs or map those columns to named biological variables; despite field names in accompanying documentation, no supplied feature can be verified as blood Phe or a specific allele.
- Data-flow line shown in the app: **1,392 aligned rows → 767 unique patterns → 80 ambiguous patterns excluded → 687 cleaned patterns → 647 genotype-grouped evaluation rows**. The final reduction is from excluding conflicting allele-pair groups and deduplicating after dropping features 11–13.
- Feature 11 is excluded as low-confidence; features 12–13 are constant. The main tabular model uses the remaining 27 features.

**Main classifier result**

The visible primary model is histogram gradient boosting, evaluated with stratified 5-fold cross-validation on the 687 cleaned patterns:

| Measure | Result |
|---|---:|
| Accuracy | 0.56 |
| Balanced accuracy | 0.53 |
| 95% Wilson interval for accuracy | 0.53–0.60 |
| Majority-class baseline | 279/687 = 40.60% |

The saved metrics also report macro-F1 = 0.527 and macro one-vs-rest AUROC = 0.739; those two metrics are not shown as headline cards in the tab. This is exploratory validation on anonymous, deduplicated patterns, not an external patient-level test. The primary stratified evaluation is not grouped by reconstructed genotype, so related genotype patterns may occur across folds.

**Allele-pair lookup**

The lookup table compares observed class counts with averaged held-out probabilities from a separate 5-fold GroupKFold evaluation that holds reconstructed allele pairs out of training. Dropdown entries are sorted by observation count, include n, and use readable allele notation. For groups with n < 5, the app displays counts without percentages; one observation is too sparse to assess agreement. Counts are genotype rows, not verified distinct patients.

Example shown by the current data: `c.1252A>C (p.Thr418Pro) / c.617A>G` has one observed row (MPKU) and model probabilities of approximately MHP 79.8%, MPKU 15.0%, and CPKU 5.2%. With n=1, this is not evidence that the model was right or wrong.

**Confusion matrix**

The row-shaded table is from the separate sequence-and-graph-feature evaluation, with genotype-grouped 5-fold CV and n=647. Rows are actual labels; columns are predicted labels:

| Actual \ Predicted | MHP | MPKU | CPKU | Recall |
|---|---:|---:|---:|---:|
| MHP | 149 (61%) | 40 (16%) | 54 (22%) | 0.61 |
| MPKU | 64 (44%) | 34 (23%) | 49 (33%) | 0.23 |
| CPKU | 52 (20%) | 43 (17%) | 162 (63%) | 0.63 |

The key limitation is MPKU: only 23% of actual MPKU rows are recovered as MPKU. The grouped evaluation has accuracy 0.533. It is distinct from the main histogram-gradient-boosting metrics above.

**PPML allele severity versus BLOSUM62**

- Exact coding-change matching to ClinVar yields 139 matched missense changes; the primary plot retains 45 alleles with at least 5 PPML genotype rows.
- The scatter plots BLOSUM62 score against mean observed severity (MHP=0, MPKU=1, CPKU=2), sizes points by row count, labels the largest points, and reports Spearman r = -0.24, 95% bootstrap CI [-0.50, 0.06], p = 0.11, n = 45.
- The direction is compatible with more conservative substitutions having lower severity, but the association is small and not statistically significant.
- Severity depends on both alleles in a genotype. An allele's average is therefore mixed with its partner allele; the plotted association is descriptive and is not a single-variant causal effect.

### 3.7 PAH variants

The PAH tab has three sub-tabs: **Variant analysis**, **BLOSUM62 baseline**, and **Expression and regulation**.

#### Variant analysis: ClinVar track and linked structure

**ClinVar preparation:** the current integrated table contains 1,729 PAH variant records; 789 missense records have parseable BLOSUM62 scores, and 98 are classified as nonsense/stop-gained. The track merges pathogenic, likely pathogenic, and pathogenic/likely pathogenic missense records, retains distinct ClinVar allele IDs, and excludes missing or out-of-range positions.

**Interactive residue track**

- Bars count distinct ClinVar variant records per 10-residue bin, not patients. Clicking a position updates the selected variant and the adjacent structure view.
- The track annotates p.Arg243Gln and p.Arg408Trp as frequently reported examples. Catalogue density is not a mutation rate or proof of a biological hotspot.
- Domain shading is based on UniProt/PDB spans. The current counts and rates are:

| Region | Distinct records | Residues | Records per residue |
|---|---:|---:|---:|
| ACT (36–114) | 64 | 79 | 0.81 |
| Catalytic (118–424) | 431 | 307 | 1.40 |
| Other/unresolved spans | 14 | 66 | 0.21 |

**Linked 3D viewer and structural results**

- Structure: human PAH PDB 1J8U, 1.5 Å resolution, with iron and BH4 shown. UniProtKB P00439 supplies the ACT-domain annotation.
- The selected variant determines the highlighted residue. The viewer labels and zooms to it, and shows distance to the active-site iron and relative solvent-accessible surface area (SASA) as a burial measure.
- The resolved structure covers residues 118–424 only. Outside that interval, the viewer cannot provide a residue distance or burial metric.
- The default p.Arg408Trp view reports about 21.90 Å to iron and 7.98% relative SASA (classified as buried).
- Structural features are joined to the 45 PPML alleles with n ≥ 5; 40 fall within the structure. Across those 40 alleles, distance to iron has Spearman ρ = -0.20, p = 0.22, 95% bootstrap CI [-0.50, 0.13]. Relative SASA has ρ = -0.20, p = 0.22, 95% CI [-0.53, 0.14]. These are exploratory, weak associations, not validated predictors.

#### BLOSUM62 baseline

- The score distribution covers the 509 distinct pathogenic-like missense records with parseable BLOSUM62 scores; scores range from -3 to +3.
- **40.28%** (displayed as 40%) have BLOSUM62 ≥ 0. This is a sensitivity summary of conservative substitutions among pathogenic-like catalogue records, not a pathogenicity classifier.
- The chart groups only the pathogenic-like records. The one likely-benign p.Lys274Glu record is an annotation, not a separate bar or a benign comparison group.
- The app does not report a pathogenic-versus-benign AUROC: the bundled ClinVar subset does not supply enough records in both exact classes for that comparison.
- Three parseable records match human PAH position 263. This is a catalogue cross-reference, not a functional assay.

#### Expression and regulation

This panel currently displays **healthy GTEx PAH expression**, not a regulatory assay or PKU patient expression. It uses 6,497 target-organ samples across all available samples in the selected organs:

| Organ | Samples | PAH median TPM |
|---|---:|---:|
| Liver | 262 | 278.77 |
| Kidney | 115 | 31.38 |
| Brain | 3,030 | 0.70 |
| Gut | 3,090 | 0.036 |

The distribution shows highest PAH expression in liver, moderate expression in kidney, and low typical expression in brain and gut. These are tissue-level healthy-reference summaries, not evidence of patient-specific regulation or disease severity.

## 4. Interpretation limits that apply across tabs

1. **Healthy reference versus disease:** GTEx describes healthy tissues. Its expression and coupling results do not establish PKU patient biology.
2. **Association versus causation:** neither graph draws causal flow. Correlations and curated edges are not mechanisms.
3. **Small cohorts:** the pediatric stool cohort has only 9 samples; GSE294755 has 19 arrays and one unpaired line.
4. **Anonymous severity features:** the PPML feature matrices lack verified feature names and patient IDs. The row counts in lookup and correlation analyses must not be presented as numbers of distinct patients.
5. **Classifier generalization:** no independent external test cohort is available. The primary stratified CV and the separate genotype-grouped CV answer different questions and have different n.
6. **Variant catalogue bias:** ClinVar record counts reflect reported catalogue entries, not population mutation rates, patient counts, or hotspot activity.
7. **BLOSUM limits:** substitution scores summarize evolutionary substitution tendencies; they are not clinical pathogenicity probabilities.
8. **Structure coverage:** only residues 118–424 are resolved in PDB 1J8U; structural measurements cannot be assigned outside this range.

## 5. Reproducibility and current analysis artifacts

The app reads the prepared artifacts rather than repeating every source-data analysis at page load. Relevant scripts and output locations include:

| Current view | Analysis/preparation scripts | Main artifacts consumed by the app |
|---|---|---|
| Gut microbiome | `scripts/preprocess_attached_tracks.py` | `processed/attached_tracks/gut_pediatric_genus_tests.csv`, `gut_pediatric_pcoa.csv`, `attached_track_audit.csv` |
| iPSC PCA | `scripts/process_gse294755.py` | `processed/external/gse294755_expression.parquet`, `gse294755_sample_labels.csv` |
| Hierarchical graph | `scripts/build_hierarchical_gnn.py`, `scripts/graph_activity.py` | `processed/gnn/hierarchical_graph_nodes.csv`, `hierarchical_graph_edges.csv`, `hierarchical_graph_node_ranking.csv`; separate model outputs in the same folder are not displayed in the current graph tab |
| GTEx empirical graph | `scripts/build_empirical_gtex_graph.py`, `scripts/empirical_graph_view.py` | `processed/gnn_empirical/empirical_graph_manifest.json`, `empirical_gene_couplings.csv`, `empirical_graph_nodes.csv`; complete-donor GTEx expression and metadata under `processed/cleaned/` |
| Severity classifier | `scripts/train_severity_classifier.py`, `scripts/build_ppml_genotype_lookup.py`, `scripts/train_ppml_ablation.py` | `processed/severity/severity_data_audit.json`, `severity_model_metrics.csv`, `ppml_genotype_lookup.csv`, `ppml_genotype_grouped_oof_predictions.csv`, `ppml_ablation.json` |
| PAH BLOSUM and structure | `scripts/score_pah_blosum.py`, `scripts/pah_structure_features.py` | `processed/variant_evidence/blosum62_manifest.json`, `pah_blosum62_missense.csv`, `pah_1j8u_structure_manifest.json`, `pah_1j8u_residue_features.csv`, `pah_1j8u_ppml_structural_join.csv`, and the 1J8U viewer structure |
| GTEx PAH expression | GTEx v11 extraction and harmonization outputs | `processed/cleaned/gtex_target_organs_all_available_expression.parquet`, `gtex_target_sample_metadata.parquet`, `gtex_gene_mapping.csv` |

The current UI's fixed-baseline graph propagation is implemented in `scripts/graph_activity.py`; it does not depend on fitting a classifier during interaction. Re-running source pipelines may require the original input data and environment dependencies, but the app itself uses the existing prepared artifacts.
