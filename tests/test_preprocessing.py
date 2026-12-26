import gzip
import io
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from extract_gtex_v11_colab import canonical_ensembl_id, stream_gct
from prepare_model_inputs import build_gene_graph_tables, prepare_clinvar_variants
from preprocess_pku_data import assign_organ, derive_subject_id, parse_gene_set


class PreprocessingTests(unittest.TestCase):
    def test_gene_set_parsing_preserves_cds_metadata(self):
        parsed = parse_gene_set(
            "CDS\t12:complement(102836889..102958441)\tPAH"
        )
        self.assertEqual(parsed["gene_raw"], "CDS\t12:complement(102836889..102958441)\tPAH")
        self.assertEqual(parsed["gene_symbol"], "PAH")
        self.assertEqual(parsed["sequence_type"], "CDS")
        self.assertEqual(
            parsed["genomic_location"], "12:complement(102836889..102958441)"
        )

    def test_core_gene_symbol_is_kept_as_custom_entry(self):
        parsed = parse_gene_set("PAH")
        self.assertEqual(parsed["gene_symbol"], "PAH")
        self.assertEqual(parsed["sequence_type"], "CUSTOM")
        self.assertTrue(str(parsed["genomic_location"]) == "<NA>")

    def test_tissue_mapping_keeps_spinal_cord_out_of_brain(self):
        self.assertEqual(assign_organ("Brain - Cortex"), "brain")
        self.assertIsNone(assign_organ("Brain - Spinal cord (cervical c-1)"))
        self.assertEqual(assign_organ("Small Intestine - Terminal Ileum"), "gut")
        self.assertEqual(assign_organ("Kidney - Cortex"), "kidney")

    def test_donor_and_ensembl_version_normalization(self):
        self.assertEqual(
            derive_subject_id("GTEX-1117F-0005-SM-HL9SH"), "GTEX-1117F"
        )
        self.assertEqual(
            canonical_ensembl_id("ENSG00000171759.14"), "ENSG00000171759"
        )

    def test_streaming_gct_filters_genes_and_preserves_missing_tpm(self):
        sample_ids = [
            "GTEX-TEST1-0001-SM-AAAA",
            "GTEX-TEST1-0002-SM-BBBB",
            "GTEX-TEST1-0003-SM-CCCC",
            "GTEX-TEST1-0004-SM-DDDD",
        ]
        sample_attributes = pd.DataFrame(
            {
                "SAMPID": sample_ids,
                "SMAFRZE": ["RNASEQ"] * 4,
                "SMTSD": [
                    "Liver",
                    "Brain - Cortex",
                    "Colon - Sigmoid",
                    "Kidney - Cortex",
                ],
            }
        )
        gct_text = "\n".join(
            [
                "#1.2",
                "2\t4",
                "Name\tDescription\t" + "\t".join(sample_ids),
                "ENSG00000000001.1\tGENE1\t1.0\t2.0\t3.0\t4.0",
                "ENSG00000000002.3\tGENE2\t5.0\t\t7.0\t8.0",
            ]
        )

        class FakeResponse(io.BytesIO):
            status = 200
            headers = {}

            def __enter__(self):
                return self

            def __exit__(self, *_args):
                self.close()

        gene_crosswalk = pd.DataFrame(
            {
                "gene_symbol": ["GENE1", "GENE2"],
                "ensembl_gene_id": [
                    "ENSG00000000001",
                    "ENSG00000000002",
                ],
            }
        )
        gene_crosswalk.loc[len(gene_crosswalk)] = [
            "GENE3",
            "ENSG00000000003",
        ]
        with tempfile.TemporaryDirectory() as temporary_dir:
            root = Path(temporary_dir)
            output_dir = root / "output"
            output_dir.mkdir()
            sample_attributes.to_csv(
                root / "GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt",
                sep="\t",
                index=False,
            )
            pd.DataFrame(
                {"SUBJID": ["GTEX-TEST1"], "DTHHRDY": ["2"]}
            ).to_csv(
                root / "GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt",
                sep="\t",
                index=False,
            )
            response = FakeResponse(gzip.compress(gct_text.encode("utf-8")))
            with patch("extract_gtex_v11_colab.urlopen", return_value=response):
                (
                    expression,
                    source_info,
                    selected,
                    complete_donors,
                    mapping,
                    sample_count,
                    _annotation_count,
                    _phenotype_count,
                ) = stream_gct("https://example.test/data.gct.gz", root, gene_crosswalk, output_dir)

        self.assertEqual(sample_count, 4)
        self.assertEqual(source_info["gene_rows_read"], 2)
        self.assertEqual(len(selected), 4)
        self.assertEqual(len(complete_donors), 1)
        self.assertEqual(
            mapping.loc[~mapping["present_in_gct"], "ensembl_gene_id"].tolist(),
            ["ENSG00000000003"],
        )
        self.assertEqual(source_info["selected_gene_ids_found"], 2)
        self.assertEqual(len(expression), 4)
        self.assertEqual(
            expression.loc[0, "expr__ENSG00000000001"],
            1.0,
        )
        self.assertTrue(
            pd.isna(expression.loc[1, "expr__ENSG00000000002"])
        )

    def test_graph_tables_keep_pathway_membership_and_filter_unmeasured_gene(self):
        crosswalk = pd.DataFrame(
            {
                "ensembl_gene_id": ["ENSG1", "ENSG2", "ENSG3"],
                "gene_symbol": ["GENE1", "GENE2", "GENE3"],
            }
        )
        gene_sets = pd.DataFrame(
            {
                "gene_symbol": ["GENE1", "GENE2", "GENE3", "GENE1"],
                "set": ["PATH_A", "PATH_A", "PATH_B", "PATH_B"],
                "set_name": ["Path A", "Path A", "Path B", "Path B"],
            }
        )
        tables = build_gene_graph_tables(
            crosswalk,
            gene_sets,
            {"ENSG1", "ENSG2"},
            organs=("liver", "brain"),
        )
        self.assertEqual(len(tables["gene_nodes"]), 3)
        self.assertEqual(len(tables["organ_gene_nodes"]), 4)
        self.assertEqual(len(tables["curated_gene_set_memberships"]), 4)
        self.assertEqual(len(tables["intraorgan_gene_pathway_edges"]), 6)
        self.assertEqual(len(tables["interorgan_same_gene_edges"]), 2)
        self.assertNotIn(
            "ENSG3",
            set(tables["organ_gene_nodes"]["ensembl_gene_id"]),
        )

    def test_clinvar_preprocessing_uses_vcf_alleles(self):
        clinvar = pd.DataFrame(
            {
                "#AlleleID": [123],
                "Type": ["single nucleotide variant"],
                "Name": ["PAH:c.1A>G"],
                "GeneID": [5053],
                "GeneSymbol": ["PAH"],
                "HGNC_ID": ["HGNC:8582"],
                "ClinicalSignificance": ["Pathogenic"],
                "PhenotypeList": ["Phenylketonuria"],
                "Origin": ["germline"],
                "Assembly": ["GRCh38"],
                "Chromosome": [12],
                "Start": ["102840399"],
                "Stop": ["102840399"],
                "ReferenceAlleleVCF": ["A"],
                "AlternateAlleleVCF": ["G"],
                "ReviewStatus": ["reviewed by expert panel"],
                "NumberSubmitters": [3],
                "LastEvaluated": ["2026-01-01"],
            }
        )
        variants = prepare_clinvar_variants(clinvar)
        self.assertEqual(variants.loc[0, "ref_allele_vcf"], "A")
        self.assertEqual(variants.loc[0, "alt_allele_vcf"], "G")
        self.assertEqual(variants.loc[0, "start"], 102840399)


if __name__ == "__main__":
    unittest.main()
