"""Tests for the unified CLI: python3 -m src.cli

Run: python3 -m unittest discover -s tests -v

Covers: help and version, config loading and equality with the
values in code, rank with and without a DeepSP descriptor file,
bad FASTA handling, JSON output, cards, targets, feedback, the
DeepSP descriptor loader, and the deprecated v2 shim.
"""
import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.config import DEFAULTS, load_config
from src.ranker import WEIGHTS
from src.v2.metrics.deepsp import load_descriptor_map
from src.v2.reference import REFERENCE

ROOT = Path(__file__).resolve().parent.parent
EXAMPLES = ROOT / "examples" / "therapeutics.fasta"
DEEPSP_THERAPEUTICS = ROOT / "results" / "deepsp_therapeutics.csv"


def _run(*args):
    return subprocess.run(
        [sys.executable, "-m", "src.cli", *args],
        cwd=str(ROOT), capture_output=True, text=True)


def _example_seqs():
    seqs = {}
    name, parts = None, []
    with open(EXAMPLES) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(parts)
                name, parts = line[1:], []
            elif line:
                parts.append(line)
    if name:
        seqs[name] = "".join(parts)
    return seqs


class TestHelpAndVersion(unittest.TestCase):
    def test_help_lists_all_subcommands(self):
        proc = _run("--help")
        self.assertEqual(proc.returncode, 0)
        for cmd in ("rank", "benchmark", "feedback", "cards", "targets"):
            self.assertIn(cmd, proc.stdout)

    def test_version(self):
        proc = _run("--version")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("3.1.0", proc.stdout)
        self.assertIn("2.0.0", proc.stdout)

    def test_each_subcommand_has_help(self):
        for cmd in ("rank", "benchmark", "feedback", "cards", "targets"):
            proc = _run(cmd, "--help")
            self.assertEqual(proc.returncode, 0, cmd)
            self.assertIn(cmd, proc.stdout)

    def test_unknown_subcommand_fails(self):
        proc = _run("nope")
        self.assertEqual(proc.returncode, 2)


class TestConfig(unittest.TestCase):
    def test_config_file_matches_defaults(self):
        on_disk = json.loads((ROOT / "config.json").read_text())
        self.assertEqual(on_disk, DEFAULTS)
        self.assertEqual(load_config(), DEFAULTS)
        self.assertEqual(load_config()["version"], "3.1.0")

    def test_config_weights_match_code(self):
        self.assertEqual(load_config()["weights"], WEIGHTS)

    def test_config_percentiles_match_reference(self):
        ref = {k: list(v) for k, v in REFERENCE.items()}
        self.assertEqual(load_config()["reference_percentiles"], ref)

    def test_config_flag_cuts_match_reference(self):
        cuts = load_config()["flag_cuts"]
        self.assertEqual(cuts["hot_windows"], 8)
        self.assertEqual(cuts["deepsp_sap_pos_cdr"], 34.42)
        self.assertEqual(cuts["cdr_len_low"], 8)
        self.assertEqual(cuts["cdr_len_high"], 18)


class TestRank(unittest.TestCase):
    def test_rank_no_deepsp(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "ranked.csv"
            proc = _run("rank", str(EXAMPLES), "-o", str(out))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("DeepSP axis absent", proc.stdout)
            with open(out) as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 10)
            self.assertIn("sap_pos_cdr", rows[0])
            self.assertIn("deepsp_note", rows[0])
            for row in rows:
                self.assertEqual(row["sap_pos_cdr"], "")
                self.assertEqual(row["deepsp_note"], "DeepSP axis absent")
            self.assertEqual(rows[0]["name"], "durvalumab")
            self.assertEqual(rows[0]["action"], "make first")

    def test_rank_with_deepsp(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "ranked.csv"
            proc = _run("rank", str(EXAMPLES), "-o", str(out),
                        "--deepsp", str(DEEPSP_THERAPEUTICS))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("DeepSP SAP_pos_CDR loaded for 10 of 10", proc.stdout)
            with open(out) as handle:
                rows = {r["name"]: r for r in csv.DictReader(handle)}
            self.assertEqual(len(rows), 10)
            self.assertAlmostEqual(float(rows["trastuzumab"]["sap_pos_cdr"]), 37.1998, places=3)
            self.assertAlmostEqual(float(rows["nivolumab"]["sap_pos_cdr"]), 18.7768, places=3)
            # Atezolizumab SAP 38.1 is over the 34.42 cut, so it is flagged
            # and moves from make first to review flags first.
            self.assertIn("high DeepSP SAP_pos_CDR (HIC risk)", rows["atezolizumab"]["flags"])
            self.assertEqual(rows["atezolizumab"]["action"], "review flags first")
            self.assertEqual(rows["atezolizumab"]["deepsp_note"], "HIC only")
            # Nivolumab SAP 18.8 is under the cut, so no DeepSP flag.
            self.assertNotIn("DeepSP", rows["nivolumab"]["flags"])

    def test_rank_json_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "ranked.csv"
            js = Path(tmp) / "ranked.json"
            proc = _run("rank", str(EXAMPLES), "-o", str(out), "--json", str(js),
                        "--deepsp", str(DEEPSP_THERAPEUTICS))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            payload = json.loads(js.read_text())
            self.assertEqual(payload["version"], "3.1.0")
            self.assertEqual(payload["config_version"], "3.1.0")
            self.assertTrue(payload["deepsp"]["supplied"])
            self.assertEqual(payload["deepsp"]["candidates_with_value"], 10)
            self.assertIn("HIC risk axis only", payload["deepsp"]["note"])
            self.assertEqual(len(payload["candidates"]), 10)
            self.assertEqual(payload["counts"]["ranked"], 10)

    def test_rank_bad_candidate_skipped_partial_output(self):
        seqs = _example_seqs()
        text = (">good_H\n" + seqs["trastuzumab_H"] + "\n>good_L\n" + seqs["trastuzumab_L"] + "\n"
                ">bad_H\nACDX\n>bad_L\n" + seqs["trastuzumab_L"] + "\n")
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "in.fasta"
            out = Path(tmp) / "out.csv"
            fasta.write_text(text)
            proc = _run("rank", str(fasta), "-o", str(out))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with open(out) as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["name"], "good")
            self.assertTrue(Path(str(out) + ".errors.txt").exists())

    def test_rank_missing_file_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            proc = _run("rank", str(Path(tmp) / "nope.fasta"), "-o", str(Path(tmp) / "o.csv"))
            self.assertEqual(proc.returncode, 2)

    def test_rank_empty_fasta_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "empty.fasta"
            fasta.write_text("")
            proc = _run("rank", str(fasta), "-o", str(Path(tmp) / "o.csv"))
            self.assertEqual(proc.returncode, 2)


class TestCardsAndTargets(unittest.TestCase):
    def test_cards_writes_one_per_antibody(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "cards"
            proc = _run("cards", str(EXAMPLES), "-o", str(out))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            cards = sorted(out.glob("*.md"))
            self.assertEqual(len(cards), 10)
            text = (out / "durvalumab.md").read_text()
            self.assertIn("durvalumab", text)
            self.assertIn("sap_pos_cdr", text)
            self.assertIn("no DeepSP descriptor supplied", text)

    def test_cards_with_deepsp_shows_value(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "cards"
            proc = _run("cards", str(EXAMPLES), "-o", str(out),
                        "--deepsp", str(DEEPSP_THERAPEUTICS), "--top", "1")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            text = (out / "durvalumab.md").read_text()
            self.assertIn("32.17", text)

    def test_targets_lists_all_three(self):
        proc = _run("targets")
        self.assertEqual(proc.returncode, 0)
        for target in ("CD40", "GITR", "CXCR4"):
            self.assertIn(target, proc.stdout)
        self.assertIn("selicrelumab", proc.stdout)
        self.assertIn("15 competitors listed", proc.stdout)

    def test_targets_filter_and_json(self):
        proc = _run("targets", "--target", "GITR", "--format", "json")
        self.assertEqual(proc.returncode, 0)
        rows = json.loads(proc.stdout)
        self.assertEqual(len(rows), 5)
        self.assertTrue(all(r["target"] == "GITR" for r in rows))

    def test_targets_unknown_fails(self):
        proc = _run("targets", "--target", "PD1")
        self.assertEqual(proc.returncode, 2)


class TestFeedback(unittest.TestCase):
    def _fixture(self, tmp):
        # Test-only outcomes, invented for this test. They are not lab
        # data and must never be quoted as results.
        seqs = _example_seqs()
        outcomes = {"trastuzumab": "pass", "pembrolizumab": "pass",
                    "nivolumab": "fail", "cetuximab": "fail",
                    "durvalumab": "pass", "atezolizumab": "pass",
                    "adalimumab": "fail", "avelumab": "pass",
                    "cemiplimab": "fail", "ipilimumab": "pass"}
        path = Path(tmp) / "past.csv"
        with open(path, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["name", "heavy", "light", "lab_outcome", "failure_mode"])
            for base, outcome in outcomes.items():
                writer.writerow([base, seqs[base + "_H"], seqs[base + "_L"], outcome, ""])
        return path

    def test_feedback_json(self):
        with tempfile.TemporaryDirectory() as tmp:
            inp = self._fixture(tmp)
            out = Path(tmp) / "fb.json"
            proc = _run("feedback", str(inp), "-o", str(out), "--format", "json")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            payload = json.loads(out.read_text())
            self.assertEqual(payload["n"], 10)
            self.assertEqual(payload["n_failed"], 4)
            self.assertEqual(payload["n_passed"], 6)
            self.assertIn("false_negative_rate", payload)
            self.assertIn("flags", payload)
            for flag, rep in payload["flags"].items():
                self.assertIn("precision", rep)
                self.assertIn("recall", rep)

    def test_feedback_missing_column_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            bad = Path(tmp) / "bad.csv"
            bad.write_text("name,heavy\nab,ACDE\n")
            proc = _run("feedback", str(bad))
            self.assertEqual(proc.returncode, 2)


class TestDeepSPMap(unittest.TestCase):
    def test_name_only_file_loads_by_name(self):
        by_seq, by_name, errors = load_descriptor_map(DEEPSP_THERAPEUTICS)
        self.assertEqual(errors, [])
        self.assertEqual(len(by_name), 10)
        self.assertAlmostEqual(by_name["trastuzumab"], 37.1998, places=3)
        # This file has no sequence columns, so there is no by_seq map.
        self.assertEqual(by_seq, {})

    def test_sequence_file_loads_by_seq(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "desc.csv"
            path.write_text("Name,Heavy_Chain,Light_Chain,SAP_pos_CDR\n"
                            "ab,EVQLVES,DIQMTQS,30.0\n"
                            "bad,EVQLVES,DIQMTQS,not-a-number\n")
            by_seq, by_name, errors = load_descriptor_map(path)
            self.assertEqual(by_seq[("EVQLVES", "DIQMTQS")], 30.0)
            self.assertEqual(by_name["ab"], 30.0)
            self.assertEqual(len(errors), 1)

    def test_missing_value_column_raises(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "desc.csv"
            path.write_text("Name,Heavy_Chain,Light_Chain\nab,EVQLVES,DIQMTQS\n")
            with self.assertRaises(ValueError):
                load_descriptor_map(path)


class TestDeprecatedShim(unittest.TestCase):
    def test_v2_cli_version_still_works(self):
        proc = subprocess.run(
            [sys.executable, "-m", "src.v2.cli", "--version"],
            cwd=str(ROOT), capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0)
        self.assertIn("2.0.0", proc.stdout)

    def test_v2_cli_rank_still_works(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "ranked.csv"
            proc = subprocess.run(
                [sys.executable, "-m", "src.v2.cli", str(EXAMPLES), "-o", str(out)],
                cwd=str(ROOT), capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("deprecated", proc.stderr)
            with open(out) as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 10)


if __name__ == "__main__":
    unittest.main()
