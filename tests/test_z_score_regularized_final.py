import importlib.util
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT_PATH = Path(__file__).parents[1] / "scripts" / "z_score_regularized_final.py"
SPEC = importlib.util.spec_from_file_location("z_score_regularized_final", SCRIPT_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class AoULpsTests(unittest.TestCase):
    def test_reference_motif_longest_perfect_segment(self):
        length, motif = MODULE.find_aou_lps_for_allele(
            "CAGCAGCAGCAACAGCAG", ["CAG"]
        )
        self.assertEqual(length, 9)
        self.assertEqual(motif, "CAG")
        self.assertEqual(MODULE.lps_repeat_count(length, motif), 3)

    def test_novel_motif_discovery_resolves_ambiguous_catalog_motif(self):
        length, motif = MODULE.find_aou_lps_for_allele(
            "GCGGCGGCGTT", ["GCN"]
        )
        self.assertEqual(length, 9)
        self.assertEqual(motif, "GCG")
        self.assertEqual(MODULE.lps_repeat_count(length, motif), 3)

    def test_repeated_novel_motif_is_reduced_to_primitive_unit(self):
        length, motif = MODULE.find_aou_lps_for_allele(
            "CAGCAGCAGCAG", []
        )
        self.assertEqual(length, 12)
        self.assertEqual(motif, "CAG")
        self.assertEqual(MODULE.lps_repeat_count(length, motif), 4)

    def test_missing_allele_returns_missing_count(self):
        length, motif = MODULE.find_aou_lps_for_allele(None, ["CAG"])
        self.assertEqual(length, -1)
        self.assertIsNone(motif)
        self.assertTrue(math.isnan(MODULE.lps_repeat_count(length, motif)))


class MotifSelectionTests(unittest.TestCase):
    def test_cyclic_rotation_matches_population_motif(self):
        info = {
            "stranno_motif": "GCN|GGC|GGC",
            "stranno_motif_status": "E|R|R",
        }
        self.assertEqual(MODULE.select_motif_index(info, "GCG"), 1)

    def test_no_match_does_not_fall_back_to_first_motif(self):
        info = {
            "stranno_motif": "A|A",
            "stranno_motif_status": "N|N",
        }
        self.assertIsNone(MODULE.select_motif_index(info, "GAA"))


class VcfIntegrationTests(unittest.TestCase):
    def test_cli_uses_sequence_lps_and_preserves_atarva_lps(self):
        info = ";".join([
            "MOTIF=GCN", "PERIOD=3",
            "stranno_motif=GCN|GGC",
            "stranno_motif_counts=1,1|1,1",
            "stranno_motif_status=E|R",
            "stranno_tenk10k_median=0|4",
            "stranno_tenk10k_stdev=0|1",
            "stranno_aou1027_median=0|4",
            "stranno_aou1027_stdev=0|1",
            "stranno_hprc256_median=0|4",
            "stranno_hprc256_stdev=0|1",
            "stranno_hprc256totallength_median=3|3",
            "stranno_hprc256totallength_stdev=1|1",
        ])
        vcf = "\n".join([
            "##fileformat=VCFv4.2",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
            "##FORMAT=<ID=AL,Number=2,Type=Integer,Description=\"Allele lengths\">",
            "##FORMAT=<ID=LPS,Number=2,Type=Integer,Description=\"ATaRVa LPS\">",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
            f"chr1\t100\t.\tGCGGCGGCG\tGCGGCGGCGGCG\t.\tPASS\t{info}\tGT:AL:LPS\t0/1:9,12:3,4",
            "",
        ])

        with tempfile.TemporaryDirectory() as tmpdir:
            input_path = Path(tmpdir) / "input.vcf"
            output_path = Path(tmpdir) / "output.vcf"
            input_path.write_text(vcf, encoding="utf-8")
            subprocess.run(
                [sys.executable, str(SCRIPT_PATH), str(input_path), "S1", str(output_path)],
                check=True,
                capture_output=True,
                text=True,
            )
            record = next(
                line for line in output_path.read_text(encoding="utf-8").splitlines()
                if line and not line.startswith("#")
            )
            output_info = MODULE.parse_info(record.split("\t")[7])

        self.assertEqual(output_info["TR_H1_ATARVA_LPS"], "3")
        self.assertEqual(output_info["TR_H2_ATARVA_LPS"], "4")
        self.assertEqual(output_info["TR_H1_LPS_MOTIF"], "GCG")
        self.assertEqual(output_info["TR_H2_LPS_MOTIF"], "GCG")
        self.assertEqual(output_info["TR_H1_LPS"], "3")
        self.assertEqual(output_info["TR_H2_LPS"], "4")
        self.assertEqual(output_info["TR_H1_MATCHED_MOTIF"], "GGC")
        self.assertEqual(output_info["TR_H2_MATCHED_MOTIF"], "GGC")
        self.assertEqual(output_info["TR_H1_MATCHED_MOTIF_INDEX"], "1")
        self.assertEqual(output_info["TR_H2_MATCHED_MOTIF_INDEX"], "1")


if __name__ == "__main__":
    unittest.main()
