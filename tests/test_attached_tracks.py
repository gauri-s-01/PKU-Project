import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from preprocess_attached_tracks import fdr_bh, parse_urine, process_pediatric_gut
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from process_gse294755 import read_series_matrix


class AttachedTrackTests(unittest.TestCase):
    def test_hierarchical_graph_has_organ_specific_nodes_and_kidney(self):
        root = Path(__file__).resolve().parents[1]
        nodes = pd.read_csv(root / "processed" / "gnn" / "hierarchical_graph_nodes.csv")
        gene_nodes = nodes[nodes["node_type"] == "gene"]
        self.assertIn("kidney", set(nodes["organ"].dropna()))
        liver_genes = set(gene_nodes.loc[gene_nodes["organ"] == "liver", "name"])
        brain_genes = set(gene_nodes.loc[gene_nodes["organ"] == "brain", "name"])
        gut_genes = set(gene_nodes.loc[gene_nodes["organ"] == "gut", "name"])
        kidney_genes = set(gene_nodes.loc[gene_nodes["organ"] == "kidney", "name"])
        self.assertIn("PAH", liver_genes)
        self.assertIn("TPH2", brain_genes)
        self.assertIn("SLC7A5", gut_genes)
        self.assertIn("SLC7A5", kidney_genes)
        self.assertFalse(liver_genes == brain_genes)

    def test_hierarchical_gnn_metrics_are_explicitly_feasibility_only(self):
        root = Path(__file__).resolve().parents[1]
        metrics = root / "processed" / "gnn" / "hierarchical_gnn_metrics.json"
        if not metrics.exists():
            self.skipTest("Hierarchical GNN metrics not generated")
        import json
        result = json.loads(metrics.read_text(encoding="utf-8"))
        self.assertEqual(result["n_samples"], 9)
        self.assertIn("insufficient", result["clinical_status"])
        self.assertIn("generalization_warning", result)

    def test_virtual_patient_template_has_required_schema(self):
        root = Path(__file__).resolve().parents[1]
        template = pd.read_csv(root / "data" / "virtual_patient_template.csv")
        required = {
            "patient_id", "age", "phenotype", "phe_umol_l", "tyr_umol_l",
            "diet_adherence", "bh4_responsive",
        }
        self.assertTrue(required.issubset(template.columns))

    def test_virtual_patients_are_generated_and_clearly_labeled(self):
        root = Path(__file__).resolve().parents[1]
        patients = root / "processed" / "external" / "virtual_pku_patients.csv"
        if not patients.exists():
            self.skipTest("Virtual patient file not generated")
        frame = pd.read_csv(patients)
        self.assertEqual(len(frame), 30)
        self.assertTrue((frame["data_origin"] == "synthetic virtual").all())
        self.assertIn("phe_umol_l", frame.columns)

    def test_intervention_ranking_has_bounded_scores(self):
        root = Path(__file__).resolve().parents[1]
        ranking = root / "processed" / "external" / "virtual_intervention_rankings.csv"
        if not ranking.exists():
            self.skipTest("Virtual intervention ranking not generated")
        frame = pd.read_csv(ranking)
        self.assertGreater(len(frame), 100)
        self.assertTrue(frame["score"].between(0, 100).all())

    def test_virome_audit_is_conservative(self):
        root = Path(__file__).resolve().parents[1]
        audit = root / "processed" / "attached_tracks" / "virome_eligibility.json"
        if audit.exists():
            import json
            result = json.loads(audit.read_text(encoding="utf-8"))
            self.assertFalse(result["direct_virome_reads"])
            self.assertFalse(result["can_correlate_measured_virome_to_pku"])
    def test_gse294755_labels_and_expression_dimensions(self):
        root = Path(__file__).resolve().parents[1]
        matrix = root / "data" / "external" / "GSE294755_series_matrix.txt.gz"
        if not matrix.exists():
            self.skipTest("GSE294755 matrix not downloaded")
        labels, expression = read_series_matrix(matrix)
        self.assertEqual(len(labels), 19)
        self.assertEqual(labels["phe_condition"].value_counts()["low_Phe"], 10)
        self.assertEqual(labels["phe_condition"].value_counts()["high_Phe"], 9)
        self.assertEqual(labels["slc7a5_group"].value_counts()["carrier"], 10)
        self.assertEqual(labels["slc7a5_group"].value_counts()["noncarrier"], 9)
        gsm_columns = [column for column in expression.columns if column.startswith("expr__GSM")]
        self.assertEqual(len(gsm_columns), 19)
    def test_fdr_bh_basic_monotonic_output(self):
        p = pd.Series([0.01, 0.04, 0.50])
        q = fdr_bh(p)
        self.assertGreaterEqual(q.min(), 0)
        self.assertLessEqual(q.max(), 1)
        self.assertLessEqual(q.iloc[0], q.iloc[1])

    def test_attached_gut_labels_and_sizes(self):
        root = Path(__file__).resolve().parents[1]
        counts = root / "data" / "attached" / "PRJNA1161376_genus_abundance (Padiatric Cohort).csv"
        labels = root / "data" / "attached" / "pediatric_labels.csv"
        diversity, genus, summary, pcoa = process_pediatric_gut(counts, labels)
        self.assertEqual(len(diversity), 9)
        self.assertEqual(summary["n_pku"], 5)
        self.assertEqual(summary["n_control"], 4)
        self.assertEqual(len(pcoa), 9)
        self.assertIn("genus", genus.columns)

    def test_attached_urine_is_preserved_as_alkaptonuria(self):
        root = Path(__file__).resolve().parents[1]
        urine = root / "data" / "attached" / "ST002297_AN003752_urine_metabolites.csv"
        long, tests, metadata = parse_urine(urine)
        self.assertEqual(metadata["disease_context"], "alkaptonuria, not PKU")
        self.assertIn("P63", set(long["patient_id"]))
        self.assertIn("replicate_id", long.columns)
        self.assertIn("scaled_intensity", long.columns)
        self.assertNotIn("PKU", set(long["disease_context"]))


if __name__ == "__main__":
    unittest.main()
