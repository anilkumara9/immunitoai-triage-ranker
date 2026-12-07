"""Unit tests. Run: python3 -m unittest discover -s tests -v"""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.metrics import (
    aggregation_windows,
    cdr_h3,
    clean,
    isoelectric_point,
    liabilities,
    net_charge,
)
from src.ranker import read_fasta, score_candidate

# Trastuzumab variable domains, from KEGG D03257, first 120 / 107 residues.
TRASTUZUMAB_VH = (
    "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTI"
    "SADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
)
TRASTUZUMAB_VL = (
    "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDF"
    "TLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK"
)


class TestMetrics(unittest.TestCase):
    def test_clean_rejects_bad_amino_acid(self):
        with self.assertRaises(ValueError):
            clean("ACDX")

    def test_charge_sign(self):
        self.assertGreater(net_charge("KKKK"), 0)
        self.assertLess(net_charge("DDDD"), 0)

    def test_pi_is_between_acidic_and_basic(self):
        pi = isoelectric_point("ACDEFGHIKLMNPQRSTVWY")
        self.assertGreater(pi, 3.0)
        self.assertLess(pi, 11.0)

    def test_aggregation_window_counts_hot_patch(self):
        self.assertEqual(aggregation_windows("IIIII")["hot_windows"], 1)
        self.assertEqual(aggregation_windows("AAAAA")["hot_windows"], 0)

    def test_cdr_h3_trastuzumab(self):
        result = cdr_h3(TRASTUZUMAB_VH)
        self.assertTrue(result["found"])
        self.assertEqual(result["length"], 13)
        self.assertEqual(result["sequence"], "SRWGGDGFYAMDY")

    def test_liabilities_find_ng_with_position(self):
        found = liabilities("ACNGDE", "H")
        self.assertEqual(len([x for x in found if x["motif"] == "NG"]), 1)
        self.assertEqual(found[0]["position"], 3)


class TestRanker(unittest.TestCase):
    def test_trastuzumab_scores_in_range(self):
        result = score_candidate("trastuzumab", TRASTUZUMAB_VH, TRASTUZUMAB_VL)
        self.assertGreaterEqual(result["total_score"], 0)
        self.assertLessEqual(result["total_score"], 100)
        self.assertIn(result["verdict"], ("pass", "warn", "reject"))

    def test_more_liabilities_lowes_liability_score(self):
        good = score_candidate("good", TRASTUZUMAB_VH, TRASTUZUMAB_VL)
        bad_vh = TRASTUZUMAB_VH.replace("GFNIK", "NGNGK").replace("DTYIH", "DGNGH")
        bad = score_candidate("bad", bad_vh, TRASTUZUMAB_VL)
        self.assertLess(bad["liability_score"], good["liability_score"])

    def test_read_fasta_pairs_heavy_and_light(self):
        text = ">ab_H\n" + TRASTUZUMAB_VH + "\n>ab_L\n" + TRASTUZUMAB_VL + "\n"
        with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False) as handle:
            handle.write(text)
            path = handle.name
        pairs = read_fasta(path)
        self.assertEqual(len(pairs), 1)
        self.assertEqual(pairs[0][0], "ab")
        self.assertEqual(pairs[0][1], TRASTUZUMAB_VH)
        self.assertEqual(pairs[0][2], TRASTUZUMAB_VL)


if __name__ == "__main__":
    unittest.main()
