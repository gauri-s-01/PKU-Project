"""Interactive Streamlit dashboard for the PKU evidence and graph project."""

from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st


ROOT = Path(__file__).resolve().parent
TRACKS = ROOT / "processed" / "attached_tracks"
GNN = ROOT / "processed" / "gnn"
EXTERNAL = ROOT / "processed" / "external"

st.set_page_config(
    page_title="PKU Evidence Explorer",
    page_icon=":test_tube:",
    layout="wide",
)

st.markdown(
    """
    <style>
    .stApp { background: linear-gradient(135deg, #eef8ff 0%, #f7fbff 55%, #edf7ff 100%); }
    [data-testid="stAppViewContainer"] { background: transparent; }
    [data-testid="stHeader"] { background: rgba(238, 248, 255, 0.75); }
    [data-testid="stVerticalBlockBorderWrapper"] {
        background: rgba(255, 255, 255, 0.92);
        border: 1px solid #c9dcef;
        border-radius: 16px;
        padding: 14px;
        box-shadow: 0 6px 18px rgba(37, 99, 235, 0.06);
    }
    [data-testid="stMetric"] {
        background: white;
        border: 1px solid #ececf4;
        border-radius: 16px;
        padding: 14px;
        box-shadow: 0 4px 16px rgba(78, 69, 130, 0.08);
    }
    .hero {
        background: linear-gradient(120deg, #4338ca 0%, #7c3aed 55%, #db2777 100%);
        color: white;
        padding: 24px 28px;
        border-radius: 20px;
        margin-bottom: 18px;
    }
    .hero h1 { color: white; margin-bottom: 4px; }
    .hero p { color: #f5f3ff; margin: 0; }
    </style>
    """,
    unsafe_allow_html=True,
)

st.markdown(
    """
    <div class="hero">
      <h1>PKU Multi-Omics Evidence Explorer</h1>
      <p>Gut 16S | PKU cell expression | urine/metabolomics | graph propagation | intervention evidence</p>
    </div>
    """,
    unsafe_allow_html=True,
)

with st.sidebar:
    st.markdown("## Quick guide")
    st.markdown(
        """
        **1. Start with Overview**  
        See what evidence is available and how strong it is.

        **2. Select a virtual patient**  
        Change the Phe, Tyr and treatment-response values shown.

        **3. Explore one topic at a time**  
        Gut bacteria, urine metabolites, gene/cell data, interventions or virome.

        **4. Read the coloured labels**  
        Blue means reference/data, pink means a PKU-related result, grey means no data.
        """
    )
    st.divider()
    st.markdown("### Plain-language terms")
    st.markdown(
        """
        **Phe:** Phenylalanine, an amino acid that can become too high in PKU.  
        **ROC-AUC:** How often a model separates two groups; 0.5 is chance.  
        **p-value:** Chance of seeing a result by random variation.  
        **q-value:** A p-value adjusted for many comparisons.  
        **Virtual patient:** A simulated example, not a real person.
        """
    )
    st.info("This is a research explorer. It does not diagnose or prescribe treatment.")

tabs = st.tabs([
    "Overview",
    "Gut microbiome",
    "PKU urine",
    "GSE294755 classifier",
    "Graph/GNN",
    "Interventions",
    "Virome & limits",
])

with tabs[0]:
    st.subheader("Project snapshot")
    with st.expander("How to use this dashboard", expanded=True):
        st.markdown(
            """
            **For a first-time user:** use the tabs from left to right.

            - **Overview:** understand the scope of the project.
            - **Gut microbiome:** compare bacteria found in stool samples.
            - **PKU urine:** view PKU metabolite evidence and the separate non-PKU positive control.
            - **GSE294755 classifier:** see whether iPSC expression separates carrier/noncarrier or Phe-condition groups.
            - **Graph/GNN:** explore connections among genes, pathways, organs and genera.
            - **Interventions:** compare mechanisms and synthetic patient-specific rankings.
            - **Virome & limits:** upload true metavirome abundance data or see why 16S cannot answer virus questions.

            A green, red or high number does **not** automatically mean a treatment should be used.
            """
        )
    virtual_path = EXTERNAL / "virtual_pku_patients.csv"
    if not virtual_path.exists():
        st.info("Generate virtual patients by running scripts/generate_virtual_pku_patients.py.")
        patients = pd.DataFrame()
    else:
        patients = pd.read_csv(virtual_path)

    uploaded_patients = st.file_uploader(
        "Load external patient table (optional CSV)",
        type=["csv"],
        key="patient_external",
        help="Required columns: patient_id, age, phenotype, phe_umol_l, tyr_umol_l, diet_adherence, bh4_responsive.",
    )
    if uploaded_patients is not None:
        external = pd.read_csv(uploaded_patients)
        required = {
            "patient_id", "age", "phenotype", "phe_umol_l", "tyr_umol_l",
            "diet_adherence", "bh4_responsive",
        }
        missing = sorted(required - set(external.columns))
        if missing:
            st.error(f"Patient CSV is missing required columns: {missing}")
        else:
            external["data_origin"] = "external uploaded"
            patients = pd.concat([patients, external], ignore_index=True)

    if not patients.empty:
        patient_id = st.selectbox(
            "Select patient",
            patients["patient_id"].tolist(),
        )
        selected = patients.loc[patients["patient_id"] == patient_id].iloc[0]
        st.markdown("#### Selected patient")
        m1, m2, m3, m4, m5 = st.columns(5)
        m1.metric("Phe", f"{selected['phe_umol_l']:.1f} µmol/L")
        m2.metric("Tyr", f"{selected['tyr_umol_l']:.1f} µmol/L")
        m3.metric("Phe/Tyr", f"{selected['phe_umol_l'] / selected['tyr_umol_l']:.2f}")
        m4.metric("Diet adherence", f"{float(selected['diet_adherence']):.0%}")
        m5.metric("BH4 responsive", "Yes" if int(selected["bh4_responsive"]) == 1 else "No")

        if str(selected["data_origin"]).startswith("synthetic"):
            st.warning("Virtual patient: generated for interface demonstration and not medical evidence.")
        else:
            st.info("External patient: verify institutional consent, de-identification and data provenance.")

    c1, c2, c3, c4, c5, c6 = st.columns(6)
    c1.metric("Pediatric gut samples", "9", "5 PKU / 4 control")
    c2.metric("GSE294755 iPSC samples", "19", "10 carrier / 9 noncarrier")
    c3.metric("GSE294755 Phe conditions", "19", "10 low / 9 high")
    c4.metric("Alkaptonuria trial patients", "103", "53 treated / 50 untreated")
    c5.metric("Direct PKU virome samples", "0", "not available")
    c6.metric("External PKU 16S cohorts", "3", "raw features not harmonized")

    st.markdown("### Evidence confidence")
    evidence = pd.DataFrame([
        {"track": "Pediatric gut 16S", "patient-linked": "Yes", "n": 9, "analysis_level": "Exploratory", "confidence": 2},
        {"track": "GSE294755 iPSC", "patient-linked": "Partial", "n": 19, "analysis_level": "Cell model", "confidence": 3},
        {"track": "GSE148349 mouse", "patient-linked": "Mouse model", "n": 40, "analysis_level": "Model organism", "confidence": 3},
        {"track": "PKU urine 2025", "patient-linked": "Yes", "n": 70, "analysis_level": "Raw data under confirmation", "confidence": 4},
        {"track": "PKU plasma 2025", "patient-linked": "Yes", "n": 93, "analysis_level": "Raw data under confirmation", "confidence": 4},
        {"track": "PKU virome", "patient-linked": "No", "n": 0, "analysis_level": "No public cohort", "confidence": 0},
    ])
    fig = px.bar(
        evidence,
        x="confidence",
        y="track",
        color="patient-linked",
        orientation="h",
        text="n",
        title="Evidence maturity by track",
        color_discrete_sequence=["#4338ca", "#7c3aed", "#db2777", "#0d9488", "#f59e0b"],
        range_x=[0, 5],
    )
    fig.update_layout(height=420, plot_bgcolor="rgba(0,0,0,0)")
    st.plotly_chart(fig, use_container_width=True)

    external_manifest = EXTERNAL / "external_training_manifest.json"
    if external_manifest.exists():
        with st.expander("Additional external PKU microbiome cohorts"):
            import json
            manifest = json.loads(external_manifest.read_text(encoding="utf-8"))
            st.warning(
                "These cohorts are catalogued for evidence expansion. Their 16S data are "
                "not harmonized and they are not current GNN features."
            )
            st.dataframe(
                pd.DataFrame(manifest["cohorts"]),
                use_container_width=True,
            )

    st.info(
        "This dashboard is a research tool, not a clinical diagnosis or treatment recommender. "
        "The classifier outputs are exploratory leave-one-out estimates with extreme small-sample risk."
    )

with tabs[1]:
    st.subheader("Pediatric gut 16S - 9 stool samples")
    with st.expander("What am I looking at?"):
        st.markdown(
            """
            This tab compares bacteria in stool from **5 children with PKU and 4 controls**.

            - **PCoA:** each dot is one stool sample. Points that overlap mean the bacterial communities looked similar.
            - **Shannon p-value:** whether bacterial diversity differed. A p-value above 0.05 is not enough to claim a difference.
            - **PERMANOVA p-value:** whether the overall bacterial community differed.
            - **q-value:** the same idea as a p-value, after accounting for testing many bacteria.

            The study is too small to prove that PKU changes the microbiome.
            """
        )
    genus_path = TRACKS / "gut_pediatric_genus_tests.csv"
    pcoa_path = TRACKS / "gut_pediatric_pcoa.csv"
    audit_path = TRACKS / "attached_track_audit.csv"

    if genus_path.exists():
        genus = pd.read_csv(genus_path)
        pcoa = pd.read_csv(pcoa_path)
        gut_audit = pd.read_csv(audit_path)
        gut_audit = gut_audit[gut_audit["dataset"] == "pediatric gut"].iloc[0]

        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Shannon p", f"{float(gut_audit['shannon_p_value']):.3f}", "n.s.")
        c2.metric("PERMANOVA p", f"{float(gut_audit['permanova_p_value']):.3f}", "n.s.")
        c3.metric("Genera q < 0.1", int((genus["q_value"] < 0.1).sum()))
        c4.metric("Null-risk sample size", "9", "exploratory")

        left, right = st.columns([1.25, 1])
        with left:
            fig = px.scatter(
                pcoa,
                x="PCoA1",
                y="PCoA2",
                color="group",
                symbol="group",
                hover_data=["sample_accession"],
                title="Bray-Curtis PCoA",
                color_discrete_map={"PKU": "#db2777", "control": "#2563eb"},
            )
            fig.update_traces(marker=dict(size=13, line=dict(width=1, color="white")))
            fig.update_layout(height=430, plot_bgcolor="#fafafa")
            st.plotly_chart(fig, use_container_width=True)
        with right:
            top_n = st.slider("Top genera", 5, min(30, len(genus)), 12)
            volcano = genus.head(top_n).copy()
            volcano["minus_log10_p"] = -np.log10(volcano["p_value"].clip(lower=1e-300))
            fig = px.scatter(
                volcano,
                x="median_clr_difference_pku_minus_control",
                y="minus_log10_p",
                size="mean_relative_abundance",
                color="q_value",
                hover_name="genus",
                title="Raw p-value plot",
                color_continuous_scale="Turbo",
            )
            fig.add_hline(y=-np.log10(0.05), line_dash="dash", line_color="#dc2626")
            fig.update_layout(height=430)
            st.plotly_chart(fig, use_container_width=True)

        top_n = st.slider("Bar chart genera", 5, min(30, len(genus)), 10, key="gut_bar")
        bar = genus.head(top_n).sort_values("median_clr_difference_pku_minus_control")
        fig = px.bar(
            bar,
            x="median_clr_difference_pku_minus_control",
            y="genus",
            orientation="h",
            color="median_clr_difference_pku_minus_control",
            color_continuous_scale="RdBu",
            title="PKU minus control median CLR difference",
        )
        st.plotly_chart(fig, use_container_width=True)
        st.dataframe(genus, use_container_width=True)
        st.download_button("Download gut genus tests", genus.to_csv(index=False), "gut_genus_tests.csv")
    else:
        st.info("Run scripts/preprocess_attached_tracks.py first.")

with tabs[2]:
    st.subheader("Urine/metabolomics evidence")
    with st.expander("How to interpret the urine evidence"):
        st.markdown(
            """
            **Human PKU urine:** patient and control samples are described from an existing 2025 PKU study.
            The actual raw PKU table is not assumed to be bundled here.

            **Alkaptonuria plot:** the attached red/blue comparison is a positive control.
            It shows whether the method detects a known drug effect, but it is **not evidence about PKU patients**.

            **Scaled intensity:** values are relative, not blood or urine concentrations in µM.
            """
        )
    left, right = st.columns([1.2, 1])
    with left:
        st.markdown(
            """
            **Human PKU urine study (2025)**
            - 36 PKU adults + 34 healthy controls
            - 73 differential metabolites reported
            - Phe, indoles, acylcarnitines and diet/microbiota compounds

            **Attached SONIA 2 table**
            - Alkaptonuria trial, not PKU
            - Used as a positive control for change-from-baseline statistics
            """
        )
    with right:
        st.metric("Human PKU urine cohort", "70", "36 PKU / 34 control")

    test_path = TRACKS / "urine_treated_vs_untreated_tests.csv"
    if test_path.exists():
        tests = pd.read_csv(test_path)
        visit = st.selectbox("Visit", sorted(tests["visit"].unique()), index=max(0, sorted(tests["visit"].unique()).index("V6")))
        subset = tests[tests["visit"] == visit].copy()
        subset = subset.sort_values("q_value")

        key_names = {"hga", "tyrosine", "hppa", "hpla"}
        key = subset[subset["metabolite"].str.lower().isin(key_names)]
        if not key.empty:
            fig = px.bar(
                key,
                x="median_difference",
                y="metabolite",
                orientation="h",
                color="q_value",
                title=f"Treated minus untreated median change at {visit}",
                color_continuous_scale="Viridis",
            )
            fig.update_layout(height=420)
            st.plotly_chart(fig, use_container_width=True)
        st.dataframe(subset, use_container_width=True)
        st.download_button("Download urine tests", subset.to_csv(index=False), f"urine_{visit}.csv")
        st.warning("All values are scaled intensities. This is alkaptonuria positive-control data, not PKU.")

with tabs[3]:
    st.subheader("GSE294755 exploratory classifier")
    with st.expander("What do accuracy and ROC-AUC mean?"):
        st.markdown(
            """
            This classifier uses 19 cultured iPSC samples, not 19 independent organ samples from patients.
            Every listed model score is a research estimate.

            - **Accuracy:** fraction of samples placed in the correct group.
            - **Balanced accuracy:** accuracy corrected for unequal group sizes.
            - **ROC-AUC:** ability to rank the two groups; 1.0 is perfect, 0.5 is random, below 0.5 is worse than chance.
            - **McFadden pseudo-R²:** a logistic-model fit measure, not a percentage of variance explained.
            - **Permutation p-value:** how unusual a result is after labels are shuffled. “N/A” means it was not computed.

            These results cannot predict a real patient's diagnosis or treatment response.
            """
        )
    metrics_path = EXTERNAL / "gse294755_loocv_metrics.csv"
    labels_path = EXTERNAL / "gse294755_sample_labels.csv"

    if labels_path.exists():
        labels = pd.read_csv(labels_path)
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Samples", len(labels))
        c2.metric("Carrier", int((labels["slc7a5_group"] == "carrier").sum()))
        c3.metric("Noncarrier", int((labels["slc7a5_group"] == "noncarrier").sum()))
        c4.metric("Phe conditions", labels["phe_condition"].nunique())

    if metrics_path.exists():
        metrics = pd.read_csv(metrics_path)
        for _, row in metrics.iterrows():
            title = "SLC7A5 carrier status" if row["task"] == "carrier" else "High vs low Phe condition"
            st.markdown(f"### {title}")
            c1, c2, c3, c4, c5 = st.columns(5)
            c1.metric("LOOCV accuracy", f"{row['accuracy']:.3f}")
            c2.metric("Balanced accuracy", f"{row['balanced_accuracy']:.3f}")
            c3.metric("ROC-AUC", f"{row['roc_auc']:.3f}")
            c4.metric("McFadden pseudo-R²", f"{row['mcfadden_pseudo_r2']:.3f}")
            permutation_p = row["permutation_roc_auc_p_value"]
            c5.metric(
                "Permutation p",
                "N/A" if pd.isna(permutation_p) else f"{permutation_p:.3f}",
            )
        st.dataframe(metrics, use_container_width=True)
        st.warning(
            "LOOCV metrics are highly unstable at n=19. McFadden pseudo-R² is for logistic "
            "model fit, not ordinary OLS R². No independent external validation exists."
        )
    else:
        st.info("Run scripts/train_gse294755_classifier.py first.")

    if labels_path.exists():
        expression_path = EXTERNAL / "gse294755_expression.parquet"
        if expression_path.exists():
            expression = pd.read_parquet(expression_path)
            sample_columns = [column for column in expression.columns if column.startswith("expr__GSM")]
            X = expression[sample_columns].T
            X.index = [column.removeprefix("expr__") for column in X.index]
            variances = X.var(axis=0).sort_values(ascending=False)
            top = X[variances.head(30).index].copy()
            top.index.name = "gsm"
            top = top.join(labels.set_index("gsm")[["slc7a5_group", "phe_condition"]])
            heat = top.drop(columns=["slc7a5_group", "phe_condition"]).T
            heat_z = (heat - heat.mean(axis=1).values[:, None]) / heat.std(axis=1).replace(0, 1).values[:, None]
            fig = px.imshow(
                heat_z,
                aspect="auto",
                color_continuous_scale="RdBu_r",
                title="Top 30 most variable GSE294755 probes (z-score)",
                labels={"x": "GSM sample", "y": "ID_REF"},
            )
            fig.update_layout(height=560)
            st.plotly_chart(fig, use_container_width=True)

with tabs[4]:
    st.subheader("Hierarchical graph/GNN")
    with st.expander("How to read the graph"):
        st.markdown(
            """
            The graph connects organs, genes, pathways and stool bacteria.

            - **Node:** a gene, pathway, organ or bacterium.
            - **Line:** an association; it does not prove cause and effect.
            - **Layer 1:** intra-organ gene/pathway and organ/gut-bacteria propagation.
            - **Layer 2:** same-gene propagation from one organ to another.
            - **Red edge:** inhibitory sign in the illustrative graph.
            - **Blue edge:** activating/positive association.
            - **Phage links:** known bacterium–phage host relationships, not measured viruses in PKU stool.

            The classifier below uses real stool abundance to train a hierarchical graph-informed
            logistic model. It is small-sample and not a clinical diagnosis.
            """
        )
    ranking_path = GNN / "hierarchical_graph_node_ranking.csv"
    edges_path = GNN / "hierarchical_graph_edges.csv"
    metrics_path = GNN / "hierarchical_gnn_metrics.csv"
    embeddings_path = GNN / "hierarchical_gnn_sample_embeddings.csv"

    if metrics_path.exists():
        gnn_metrics = pd.read_csv(metrics_path).iloc[0]
        c1, c2, c3, c4, c5 = st.columns(5)
        c1.metric("PKU/control LOOCV accuracy", f"{gnn_metrics['accuracy']:.3f}")
        c2.metric("Balanced accuracy", f"{gnn_metrics['balanced_accuracy']:.3f}")
        c3.metric("F1", f"{gnn_metrics['f1']:.3f}")
        c4.metric("ROC-AUC", f"{gnn_metrics['roc_auc']:.3f}")
        c5.metric("Samples", int(gnn_metrics["n_samples"]))
        st.warning(
            "Perfect LOOCV scores are not proof of generalization: only 9 stool samples "
            "(5 PKU, 4 control) are available and no independent external cohort is used."
        )
        permutation_p = gnn_metrics.get("permutation_roc_auc_p_value")
        if pd.notna(permutation_p):
            st.caption(
                f"Permutation-test p-value for the LOOCV ROC-AUC: "
                f"{float(permutation_p):.3f} ({int(gnn_metrics.get('permutation_count', 0))} permutations)"
            )

    if ranking_path.exists():
        ranking = pd.read_csv(ranking_path)
        st.markdown("### Interactive activation graph")
        control_phe = st.slider(
            "Illustrative Phe level (µmol/L)",
            100,
            1800,
            600,
            50,
        )
        selected_layers = st.multiselect(
            "Graph layers",
            ["1 - intra-organ", "2 - inter-organ"],
            default=["1 - intra-organ", "2 - inter-organ"],
        )
        selected_node_types = st.multiselect(
            "Node types",
            sorted(ranking["node_type"].unique()),
            default=["organ", "gene", "pathway", "genus"],
        )

        nodes = pd.read_csv(GNN / "hierarchical_graph_nodes.csv")
        edges = pd.read_csv(edges_path)
        allowed_layers = {layer.split(" - ")[0] for layer in selected_layers}
        edges = edges[edges["layer"].astype(str).isin(allowed_layers)]
        nodes = nodes[nodes["node_type"].isin(selected_node_types)].copy()
        allowed_ids = set(nodes["node_id"])

        organ_x = {"liver": 0, "brain": 1, "gut": 2, "kidney": 3}
        positions = {}
        for organ in ("liver", "brain", "gut", "kidney"):
            organ_nodes = nodes[
                (nodes["organ"] == organ)
                | (nodes["node_id"] == f"organ::{organ}")
            ].copy()
            gene_nodes = organ_nodes[organ_nodes["node_type"] == "gene"]
            for i, row in enumerate(gene_nodes.itertuples(index=False)):
                positions[row.node_id] = (
                    organ_x[organ] + (-0.08 if i % 2 else 0.08),
                    0.72 - i * 0.035,
                )
            pathway_nodes = organ_nodes[organ_nodes["node_type"] == "pathway"]
            for i, row in enumerate(pathway_nodes.itertuples(index=False)):
                positions[row.node_id] = (organ_x[organ], 0.88 - i * 0.09)
            if f"organ::{organ}" in allowed_ids:
                positions[f"organ::{organ}"] = (organ_x[organ], 1.0)

        genus_nodes = nodes[nodes["node_type"] == "genus"]
        for i, row in enumerate(genus_nodes.itertuples(index=False)):
            positions[row.node_id] = (2.15, 0.55 - i * 0.06)

        unpositioned = [node_id for node_id in allowed_ids if node_id not in positions]
        for i, node_id in enumerate(unpositioned):
            positions[node_id] = (1.0, 0.5 - i * 0.05)

        phe_norm = np.clip(control_phe / 1800.0, 0, 1)
        fig = go.Figure()

        visible_edges = edges[
            edges["source"].isin(allowed_ids) & edges["target"].isin(allowed_ids)
        ]
        for edge in visible_edges.itertuples(index=False):
            if edge.source not in positions or edge.target not in positions:
                continue
            x0, y0 = positions[edge.source]
            x1, y1 = positions[edge.target]
            color = "#ef4444" if edge.sign == "-" else "#2563eb"
            fig.add_trace(go.Scatter(
                x=[x0, x1, None],
                y=[y0, y1, None],
                mode="lines",
                line=dict(color=color, width=1.2),
                hoverinfo="skip",
                showlegend=False,
            ))

        for _, node in nodes.iterrows():
            node_id = node["node_id"]
            if node_id not in positions:
                continue
            x, y = positions[node_id]
            name = node["name"]
            if node["node_type"] == "gene":
                if name == "PAH":
                    activation = 1.0 - phe_norm
                    state = "inactivated by high Phe" if activation < 0.5 else "relatively active"
                else:
                    activation = float(np.clip(0.5 + (phe_norm - 0.5) * 0.15, 0.0, 1.0))
                    state = "activated" if activation >= 0.5 else "inactivated"
                color = "#ef4444" if activation < 0.5 else "#2563eb"
            elif node["node_type"] == "organ":
                activation = float(np.clip(phe_norm if name != "liver" else 1.0 - phe_norm, 0.0, 1.0))
                state = "active" if activation >= 0.5 else "reference"
                color = "#0d9488" if activation >= 0.5 else "#94a3b8"
            else:
                activation = float(np.clip(0.5 + 0.5 * phe_norm, 0.0, 1.0))
                state = "association"
                color = "#7c3aed"
            fig.add_trace(go.Scatter(
                x=[x],
                y=[y],
                mode="markers+text",
                marker=dict(
                    size=18 if node["node_type"] == "organ" else 11,
                    color=color,
                    line=dict(width=1, color="white"),
                ),
                text=name[:14],
                textposition="top center",
                name=node["node_type"],
                hovertext=f"{name}<br>{state}<br>activation={activation:.2f}",
                hoverinfo="text",
                showlegend=False,
            ))

        fig.update_layout(
            title="Two-layer hierarchical activation graph",
            height=650,
            plot_bgcolor="#f8fbff",
            xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
            yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
        )
        st.plotly_chart(fig, use_container_width=True)

        if embeddings_path.exists():
            st.markdown("### Hierarchical GNN sample activation heatmap")
            embedding = pd.read_csv(embeddings_path)
            group = embedding.pop("group")
            embedding = embedding.select_dtypes(include=[np.number])
            variance_score = embedding.var(axis=0).sort_values(ascending=False)
            top_columns = variance_score.head(25).index
            heatmap = embedding[top_columns].copy()
            heatmap_z = (heatmap - heatmap.mean()) / heatmap.std().replace(0, 1)
            heatmap_z.index = [f"{g} ({label})" for g, label in zip(heatmap.index, group)]
            fig = px.imshow(
                heatmap_z,
                aspect="auto",
                color_continuous_scale="RdBu_r",
                title="Top 25 hierarchical graph embeddings by sample",
                labels={"x": "Graph node embedding", "y": "Sample", "color": "z-score"},
            )
            fig.update_layout(height=520)
            st.plotly_chart(fig, use_container_width=True)
    else:
        st.info("Run scripts/build_hierarchical_gnn.py first.")

with tabs[5]:
    st.subheader("PKU interventions and treatment options")
    with st.expander("How to interpret intervention scores"):
        st.markdown(
            """
            The ranking is based on simple transparent rules and synthetic patient values:
            Phe level, BH4 responsiveness, age, diet adherence and SLC7A5 carriership.

            - A **higher score** means “more potentially relevant by the rule model.”
            - It does **not** predict success, dose, safety or whether a clinician should prescribe it.
            - The scores are not trained on real treatment outcomes.
            - Docking affinities are displayed only when you upload a real result table.

            Always use a specialist and approved PKU treatment guidance for actual decisions.
            """
        )
    intervention = pd.read_csv(ROOT / "data" / "intervention_catalog.csv")
    rankings_path = EXTERNAL / "virtual_intervention_rankings.csv"
    if rankings_path.exists():
        rankings = pd.read_csv(rankings_path)
        patient_ids = sorted(rankings["patient_id"].unique())
        intervention_patient = st.selectbox(
            "Virtual patient for intervention ranking",
            patient_ids,
            key="intervention_patient",
        )
        patient_ranking = rankings[rankings["patient_id"] == intervention_patient].sort_values(
            "score", ascending=False
        )
        r1, r2 = st.columns([1.15, 1])
        with r1:
            fig = px.bar(
                patient_ranking,
                x="score",
                y="intervention",
                orientation="h",
                color="score",
                color_continuous_scale="Blues",
                text="score",
                title=f"Synthetic intervention score: {intervention_patient}",
                range_x=[0, 100],
            )
            fig.update_layout(height=430)
            st.plotly_chart(fig, use_container_width=True)
        with r2:
            st.dataframe(patient_ranking, use_container_width=True)
            st.caption("Scores are a transparent synthetic rule model, not trained on patient outcomes.")

        st.markdown("### Observed vs predicted Phe response")
        response_upload = st.file_uploader(
            "Upload external response table (optional)",
            type=["csv"],
            key="response_upload",
            help="Columns: intervention, observed_phe_umol_l, predicted_phe_umol_l.",
        )
        if response_upload is not None:
            response = pd.read_csv(response_upload)
            required = {"intervention", "observed_phe_umol_l", "predicted_phe_umol_l"}
            missing = sorted(required - set(response.columns))
            if missing:
                st.error(f"Response CSV missing columns: {missing}")
            else:
                response["observed_phe_umol_l"] = pd.to_numeric(response["observed_phe_umol_l"], errors="coerce")
                response["predicted_phe_umol_l"] = pd.to_numeric(response["predicted_phe_umol_l"], errors="coerce")
                fig = px.scatter(
                    response,
                    x="observed_phe_umol_l",
                    y="predicted_phe_umol_l",
                    color="intervention",
                    hover_data=response.columns,
                    title="Observed Phe vs predicted Phe",
                    color_discrete_sequence=px.colors.qualitative.Bold,
                )
                fig.add_shape(
                    type="line",
                    x0=0,
                    y0=0,
                    x1=max(response[["observed_phe_umol_l", "predicted_phe_umol_l"]].max()),
                    y1=max(response[["observed_phe_umol_l", "predicted_phe_umol_l"]].max()),
                    line=dict(dash="dash", color="#94a3b8"),
                )
                st.plotly_chart(fig, use_container_width=True)
        else:
            virtual_patients_path = EXTERNAL / "virtual_pku_patients.csv"
            if virtual_patients_path.exists():
                patient_row = pd.read_csv(virtual_patients_path)
                patient_row = patient_row[patient_row["patient_id"] == intervention_patient]
                if not patient_row.empty:
                    phe = float(patient_row.iloc[0]["phe_umol_l"])
                    effect = {
                        "Phe-free protein substitute": 0.35,
                        "Sapropterin": 0.45 if int(patient_row.iloc[0]["bh4_responsive"]) == 1 else 0.05,
                        "Pegvaliase": 0.55,
                        "Large neutral amino acids": 0.25,
                        "Engineered E. coli Nissle": 0.30,
                        "Glycomacropeptide medical food": 0.20,
                    }
                    response = pd.DataFrame([
                        {
                            "intervention": name,
                            "observed_phe_umol_l": phe,
                            "predicted_phe_umol_l": phe * (1 - reduction),
                        }
                        for name, reduction in effect.items()
                    ])
                    fig = px.scatter(
                        response,
                        x="observed_phe_umol_l",
                        y="predicted_phe_umol_l",
                        color="intervention",
                        hover_data=["intervention", "predicted_phe_umol_l"],
                        title="Synthetic observed baseline vs predicted post-intervention Phe",
                        color_discrete_sequence=px.colors.qualitative.Bold,
                    )
                    fig.add_shape(
                        type="line",
                        x0=0,
                        y0=0,
                        x1=phe,
                        y1=phe,
                        line=dict(dash="dash", color="#94a3b8"),
                    )
                    st.plotly_chart(fig, use_container_width=True)
                    st.caption(
                        "Synthetic demonstration only. 'Observed' is the virtual baseline Phe, "
                        "not a measured treatment outcome."
                    )

        st.markdown("### Intervention heatmap")
        heatmap = rankings.pivot(index="patient_id", columns="intervention", values="score")
        fig = px.imshow(
            heatmap,
            aspect="auto",
            color_continuous_scale="Blues",
            title="Synthetic intervention scores across virtual patients",
            labels={"x": "Intervention", "y": "Virtual patient", "color": "Score"},
        )
        fig.update_layout(height=520)
        st.plotly_chart(fig, use_container_width=True)

    st.markdown("### Intervention mechanism and graph")
    graph_rows = []
    for _, row in intervention.iterrows():
        graph_rows.append({
            "source": row["name"],
            "target": "Phe metabolic exposure",
            "value": 1,
            "type": row["type"],
        })
    graph = pd.DataFrame(graph_rows)
    fig = px.scatter(
        graph,
        x="target",
        y="source",
        color="type",
        size="value",
        title="Intervention-to-mechanism links",
        color_discrete_sequence=px.colors.qualitative.Pastel,
    )
    fig.update_traces(marker=dict(sizemin=18))
    fig.update_layout(height=420)
    st.plotly_chart(fig, use_container_width=True)

    types = st.multiselect(
        "Treatment category",
        sorted(intervention["type"].unique()),
        default=sorted(intervention["type"].unique()),
    )
    selected = intervention[intervention["type"].isin(types)]
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Catalog entries", len(selected))
    c2.metric("Pharmacotherapy", int((selected["type"] == "pharmacotherapy").sum()))
    c3.metric("Medical diet", int((selected["type"] == "medical diet").sum()))
    c4.metric("Live biotherapeutic", int((selected["type"] == "live biotherapeutic").sum()))
    st.dataframe(selected, use_container_width=True)
    st.markdown("### Molecular docking interactions")
    docking_file = st.file_uploader(
        "Load docking result CSV",
        type=["csv"],
        key="docking_upload",
        help="Columns: ligand, target, binding_affinity_kcal_mol, docking_method.",
    )
    if docking_file is not None:
        docking = pd.read_csv(docking_file)
        required = {"ligand", "target", "binding_affinity_kcal_mol"}
        missing = sorted(required - set(docking.columns))
        if missing:
            st.error(f"Docking CSV missing columns: {missing}")
        else:
            docking["binding_affinity_kcal_mol"] = pd.to_numeric(
                docking["binding_affinity_kcal_mol"], errors="coerce"
            )
            fig = px.scatter(
                docking,
                x="ligand",
                y="binding_affinity_kcal_mol",
                color="target",
                hover_data=docking.columns,
                title="Docking binding-affinity results",
                color_discrete_sequence=px.colors.qualitative.Vivid,
            )
            fig.update_layout(height=430)
            st.plotly_chart(fig, use_container_width=True)
            st.dataframe(docking, use_container_width=True)
    else:
        st.info(
            "Docking requires a ligand structure, target structure and an explicit engine. "
            "No binding affinity is fabricated in this dashboard."
        )
    st.warning(
        "Decision-support only. These entries do not constitute medical advice, dosing, "
        "contraindication, efficacy guarantees or an individual recommendation."
    )

with tabs[6]:
    st.subheader("Virome evidence")
    with st.expander("Can I upload bacteria/16S data as a virome?", expanded=True):
        st.markdown(
            """
            **No.** 16S sequencing identifies bacteria. It does not recover virus genomes or virus abundance reliably.

            Upload a virome table only when it comes from:
            - shotgun metagenomic/metatranscriptomic sequencing, or
            - viral-like-particle enrichment/metavirome sequencing.

            Required fields are `sample_id`, `virus_name` and `relative_abundance`.
            Optional fields can include `group`, `taxonomy`, `run_id` and `detected_contig`.
            """
        )
    virome_upload = st.file_uploader(
        "Load measured metavirome/shotgun virome abundance CSV",
        type=["csv"],
        key="virome_upload",
        help="Required: sample_id, virus_name, relative_abundance. Optional: group, taxonomy.",
    )
    if virome_upload is not None:
        virome = pd.read_csv(virome_upload)
        required = {"sample_id", "virus_name", "relative_abundance"}
        missing = sorted(required - set(virome.columns))
        if missing:
            st.error(f"Virome CSV missing required columns: {missing}")
        else:
            virome["relative_abundance"] = pd.to_numeric(
                virome["relative_abundance"], errors="coerce"
            )
            c1, c2, c3 = st.columns(3)
            c1.metric("Virome samples", virome["sample_id"].nunique())
            c2.metric("Virus labels", virome["virus_name"].nunique())
            c3.metric("Rows", len(virome))

            top = (
                virome.groupby("virus_name", as_index=False)["relative_abundance"]
                .mean()
                .sort_values("relative_abundance", ascending=False)
                .head(20)
            )
            fig = px.bar(
                top,
                x="relative_abundance",
                y="virus_name",
                orientation="h",
                color="relative_abundance",
                title="Top measured virus signals",
                color_continuous_scale="Blues",
            )
            fig.update_layout(height=500)
            st.plotly_chart(fig, use_container_width=True)

            if "group" in virome.columns:
                fig = px.box(
                    virome,
                    x="group",
                    y="relative_abundance",
                    color="group",
                    points="all",
                    title="Virome abundance by cohort group",
                    color_discrete_sequence=["#2563eb", "#db2777", "#0d9488"],
                )
                fig.update_layout(height=430)
                st.plotly_chart(fig, use_container_width=True)
            st.dataframe(virome, use_container_width=True)
            st.caption(
                "Upload only values from validated metavirome/shotgun viral detection. "
                "16S tables should not be uploaded as virome abundance."
            )

    c1, c2, c3 = st.columns(3)
    c1.metric("Measured PKU virome reads", "0")
    c2.metric("16S bacterial samples", "9")
    c3.metric("Direct virome correlation", "Not possible")

    st.error(
        "PRJNA1161376 is 16S rRNA V4 amplicon sequencing. It does not provide direct "
        "gut virus abundance. Therefore a bacterial 16S table cannot prove that a virus "
        "is present in the gut or correlate a virome with PKU."
    )

    st.markdown(
        """
        ### What can be inferred
        - **Direct:** bacterial taxonomic composition and abundance.
        - **Indirect:** known bacterium-to-phage host associations in Virus-Host DB.
        - **Not measured:** eukaryotic viruses, temperate phage activation, free virions,
          viral abundance, lysogenic copy number or within-patient virome dynamics.

        ### Strongest feasible virome protocol
        1. Match stool samples to PKU/control and diet/metabolic-control labels.
        2. Use shotgun metagenomics and, for stronger viral resolution, viral-like-particle enrichment.
        3. Add negative controls, host-depletion and extraction controls.
        4. Build a phage/bacterium/host-protein tripartite network.
        5. Test differential viral contigs with exact cohort and diet covariates.
        6. Validate in an independent PKU cohort before clinical application.
        """
    )

    st.markdown("### External metavirome-relevant evidence")
    external_virome_sources = pd.DataFrame([
        {
            "study": "Dynamics of the stool virome in VEO-IBD",
            "accession": "PMC7648169",
            "cohort": "54 VEO-IBD + 23 healthy controls",
            "assay": "VLP DNA/RNA metagenomic sequencing",
            "PKU_relevance": "Reference assay and analysis method only",
        },
        {
            "study": "Gut virome global atlas / population virome work",
            "accession": "See external literature table",
            "cohort": "Heterogeneous external cohorts",
            "assay": "Shotgun or VLP virome",
            "PKU_relevance": "No PKU labels; useful only as virome reference",
        },
    ])
    st.dataframe(external_virome_sources, use_container_width=True)

    catalog = ROOT / "data" / "external_sources_catalog.csv"
    if catalog.exists():
        st.dataframe(pd.read_csv(catalog), use_container_width=True)
