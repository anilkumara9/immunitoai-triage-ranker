"""v2 tests. Run: python3 -m unittest discover -s tests -v

Covers the audit fixes: benchmark loading, flag verdicts, truncation
on full length chains, CDR-H3 misses, Pareto ranking, duplicate
headers, CLI skip-bad, humanness, liability dedupe, and Met counting.
"""
import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.metrics import cdr_h3, liabilities, variable_domain
from src.ranker import read_fasta, score_candidate
from src.v2.benchmark import load_assays, ASSAYS_137
from src.v2.humanness import load_germlines
from src.v2.pareto import dominates, pareto_fronts
from src.v2.ranker import make_ctx, rank_candidates, score_candidate_v2

ROOT = Path(__file__).resolve().parent.parent
GERMLINES = load_germlines(ROOT / "data" / "reference" / "human_germline_v.fasta")
CTX = make_ctx(GERMLINES)

TRASTUZUMAB_VH = (
    "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTI"
    "SADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
)
TRASTUZUMAB_VL = (
    "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDF"
    "TLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK"
)


class TestBenchmarkLoads(unittest.TestCase):
    def test_jain_137_loads_five_assays(self):
        rows = load_assays(ASSAYS_137)
        self.assertEqual(len(rows), 137)
        for row in rows:
            for assay in ASSAYS_137:
                self.assertIn(assay, row)

    def test_jain_2024_loads_and_has_no_overlap(self):
        from src.v2.benchmark import ASSAYS_2024
        rows24 = load_assays(ASSAYS_2024)
        self.assertEqual(len(rows24), 43)
        rows137 = load_assays(ASSAYS_137)
        pairs137 = {(r["heavy"], r["light"]) for r in rows137}
        overlap = sum(1 for r in rows24 if (r["heavy"], r["light"]) in pairs137)
        self.assertEqual(overlap, 0)


class TestTruncation(unittest.TestCase):
    def test_full_length_chains_cut_at_constant_region(self):
        seqs = {}
        name, parts = None, []
        for line in open(ROOT / "examples" / "therapeutics.fasta"):
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(parts)
                name, parts = line[1:], []
            elif line:
                parts.append(line)
        if name:
            seqs[name] = "".join(parts)
        expected = {
            "trastuzumab_H": 120, "trastuzumab_L": 107,
            "nivolumab_H": 113, "adalimumab_H": 121, "durvalumab_H": 121,
            "ipilimumab_L": 108, "avelumab_L": 110,
        }
        for header, want in expected.items():
            cut, method = variable_domain(seqs[header], header[-1])
            self.assertEqual(len(cut), want, f"{header} cut {len(cut)} != {want}")
            self.assertEqual(method, "fr4-motif", f"{header} used {method}")

    def test_short_chain_returned_as_is(self):
        cut, method = variable_domain(TRASTUZUMAB_VH, "H")
        self.assertEqual(cut, TRASTUZUMAB_VH)
        self.assertEqual(method, "as-is")


class TestCdrH3(unittest.TestCase):
    def test_yfc_start_found(self):
        # Jain row 60 style: FYC start, WGQG end.
        vh = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTALFYCARHRSGYFSMDYWGQGTSVTVSS"
        result = cdr_h3(vh)
        self.assertTrue(result["found"])
        self.assertEqual(result["sequence"], "ARHRSGYFSMDY")

    def test_lcg_start_found(self):
        vh = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYLCGREGIRYYGLLGDYWGQGTLVTVSS"
        result = cdr_h3(vh)
        self.assertTrue(result["found"])
        self.assertEqual(result["sequence"], "GREGIRYYGLLGDY")

    def test_wgag_end_found(self):
        vh = TRASTUZUMAB_VH.replace("WGQGTLVTVSS", "WGAGTLVTVSS")
        result = cdr_h3(vh)
        self.assertTrue(result["found"])
        self.assertEqual(result["length"], 13)

    def test_earliest_end_motif_wins(self):
        # WGRG early, WGQG later: the loop must return the earliest position.
        vh = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARWGRGAAAAWGQGTLVTVSS"
        result = cdr_h3(vh)
        self.assertTrue(result["found"])
        self.assertEqual(result["sequence"], "AR")

    def test_jain_137_miss_rate_is_zero(self):
        rows = load_assays(ASSAYS_137)
        misses = sum(1 for r in rows if not cdr_h3(r["heavy"])["found"])
        self.assertEqual(misses, 0)


class TestLiabilities(unittest.TestCase):
    def test_same_asparagine_not_counted_twice(self):
        # N at position 2 is both an NG motif and an NGS sequon.
        found = liabilities("ANGS", "H")
        at_two = [x for x in found if x["position"] == 2]
        self.assertEqual(len(at_two), 1)
        self.assertEqual(at_two[0]["type"], "deamidation+N-glycosylation")

    def test_met_count_scored_not_just_presence(self):
        one_met = score_candidate("one", TRASTUZUMAB_VH, TRASTUZUMAB_VL)
        many_met = score_candidate("many", TRASTUZUMAB_VH.replace("LRAEDT", "MMAEDM"), TRASTUZUMAB_VL)
        self.assertGreater(many_met["liabilities_m_count"], one_met["liabilities_m_count"])
        self.assertLess(many_met["liability_score"], one_met["liability_score"])

    def test_liability_positions_kept_in_output(self):
        result = score_candidate("t", TRASTUZUMAB_VH, TRASTUZUMAB_VL)
        self.assertTrue(result["liability_positions"])
        self.assertIn(":", result["liability_positions"])


class TestPareto(unittest.TestCase):
    def test_dominance_is_asymmetric(self):
        axes = ["a", "b"]
        good = {"a": 0.0, "b": 0.0}
        bad = {"a": 5.0, "b": 5.0}
        self.assertTrue(dominates(good, bad, axes))
        self.assertFalse(dominates(bad, good, axes))

    def test_missing_axis_never_dominates(self):
        # Shared axes decide. A missing axis is ignored, so two candidates
        # that tie on every shared axis never dominate each other.
        axes = ["a", "b"]
        partial = {"a": 5.0, "b": None}
        full = {"a": 5.0, "b": 5.0}
        self.assertFalse(dominates(partial, full, axes))
        self.assertFalse(dominates(full, partial, axes))
        # And a candidate that wins on a shared axis still dominates.
        better = {"a": 0.0, "b": None}
        self.assertTrue(dominates(better, full, axes))

    def test_fronts_spread_on_jain(self):
        rows = load_assays(ASSAYS_137)
        scored = [score_candidate_v2(f"j{i}", r["heavy"], r["light"], CTX) for i, r in enumerate(rows)]
        rank_candidates(scored)
        fronts = {c["pareto_front"] for c in scored}
        self.assertIn(1, fronts)
        self.assertGreater(max(fronts), 3)
        front1 = [c for c in scored if c["pareto_front"] == 1]
        self.assertLess(len(front1), 30)
        for cand in scored:
            self.assertIn(cand["action"], ("make first", "review flags first", "later", "deprioritise"))


class TestVerdicts(unittest.TestCase):
    def test_detection_failure_is_not_a_flag(self):
        # A VH with no CDR motifs: no CDR flag, and the total still computes.
        vh = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARGGGGGGGGGGGGGGGGGGGGGG"
        result = score_candidate("nocdr", vh, TRASTUZUMAB_VL)
        self.assertFalse(result["cdr_h3_found"])
        self.assertNotIn("CDR-H3 not found", result["flags"])

    def test_flag_based_verdict(self):
        # Trastuzumab warns, not passes: its CDR-H3 holds a methionine,
        # which is a real flag, not a scoring artefact.
        trast = score_candidate("t", TRASTUZUMAB_VH, TRASTUZUMAB_VL)
        self.assertEqual(trast["verdict"], "warn")
        self.assertIn("methionine in CDR-H3", trast["flags"])
        # The same antibody with the CDR-H3 methionine removed passes.
        no_met_vh = TRASTUZUMAB_VH.replace("YAMDY", "YAADY")
        clean_result = score_candidate("clean", no_met_vh, TRASTUZUMAB_VL)
        self.assertEqual(clean_result["verdict"], "pass")
        bad_vh = TRASTUZUMAB_VH.replace("GFNIK", "NGNGK").replace("DTYIH", "DGNGH")
        bad_vh = "IIIII" + bad_vh
        bad = score_candidate("bad", bad_vh, TRASTUZUMAB_VL)
        self.assertEqual(bad["verdict"], "reject")


class TestFastaAndCli(unittest.TestCase):
    def test_duplicate_header_is_an_error(self):
        text = ">ab_H\n" + TRASTUZUMAB_VH + "\n>ab_H\n" + TRASTUZUMAB_VH + "\n"
        with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False) as handle:
            handle.write(text)
            path = handle.name
        with self.assertRaises(ValueError):
            read_fasta(path)

    def test_cli_skips_bad_candidate_and_writes_partial_output(self):
        text = (">good_H\n" + TRASTUZUMAB_VH + "\n>good_L\n" + TRASTUZUMAB_VL + "\n"
                ">bad_H\nACDX\n>bad_L\n" + TRASTUZUMAB_VL + "\n")
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "in.fasta"
            out = Path(tmp) / "out.csv"
            fasta.write_text(text)
            proc = subprocess.run(
                [sys.executable, "-m", "src.v2.cli", str(fasta), "-o", str(out)],
                cwd=str(ROOT), capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with open(out) as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["name"], "good")
            self.assertTrue((Path(str(out) + ".errors.txt")).exists())

    def test_v2_cli_version(self):
        proc = subprocess.run([sys.executable, "-m", "src.v2.cli", "--version"],
                              cwd=str(ROOT), capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0)
        self.assertIn("2.0.0", proc.stdout)


class TestHumanness(unittest.TestCase):
    def test_germline_set_loads(self):
        self.assertEqual(len(GERMLINES), 129)

    def test_cetuximab_vh_is_less_human_than_trastuzumab(self):
        seqs = {}
        name, parts = None, []
        for line in open(ROOT / "examples" / "therapeutics.fasta"):
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(parts)
                name, parts = line[1:], []
            elif line:
                parts.append(line)
        if name:
            seqs[name] = "".join(parts)
        from src.v2.humanness import best_identity
        cetux_vh = seqs["cetuximab_H"][:119]
        trast_vh = seqs["trastuzumab_H"][:120]
        cetux_id, _ = best_identity(cetux_vh, [g for g in GERMLINES if g[1] == "IGHV"])
        trast_id, _ = best_identity(trast_vh, [g for g in GERMLINES if g[1] == "IGHV"])
        self.assertLess(cetux_id, trast_id)


if __name__ == "__main__":
    unittest.main()
