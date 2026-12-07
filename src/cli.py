"""Antibody Triage Ranker: one entry point.

Usage:
    python3 -m src.cli --help
    python3 -m src.cli --version
    python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked.csv
    python3 -m src.cli rank input.fasta -o out.csv --json out.json --deepsp results/deepsp_therapeutics.csv
    python3 -m src.cli rank input.fasta -o out.csv --cards results/cards
    python3 -m src.cli benchmark
    python3 -m src.cli feedback past_designs.csv -o results/feedback.json --format json
    python3 -m src.cli cards examples/therapeutics.fasta -o results/cards
    python3 -m src.cli targets --target CD40

Subcommands:
- rank: Pareto rank a FASTA file. CSV out, optional JSON out, optional cards.
- benchmark: rerun the v2 benchmark, write results/benchmark_v2.md, and
  append DeepSP SAP_pos_CDR stats when the descriptor CSVs are present.
- feedback: score past designs with known lab outcomes and report which
  flags predicted failure, with precision, recall, and false negative rate.
- cards: write one Markdown candidate card per antibody.
- targets: print the CD40, GITR, CXCR4 competitor table.

One bad candidate never aborts a run. Bad candidates are skipped,
logged to stderr, and listed in <output>.errors.txt. If no candidate
scores, exit code is 2. FASTA files over the config cap (50 MB) are
rejected. Plain text output only, no colours, no emojis, so output
can be piped. This tool does not predict binding.
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.config import load_config
from src.ranker import VERSION as RANKER_VERSION, read_fasta
from src.v2 import benchmark as v2_benchmark
from src.v2.humanness import load_germlines
from src.v2.lab_feedback import analyse as lab_analyse
from src.v2.lab_feedback import report_text as lab_report_text
from src.v2.metrics.deepsp import load_descriptor_map
from src.v2.ranker import make_ctx, rank_candidates, score_candidate_v2, triage_reason
from src.v2.report import candidate_card
from src.v2.targets import TARGETS, load_competitors

VERSION = "3.1.0"
ROOT = Path(__file__).resolve().parent.parent

COLUMNS = [
    "name", "version", "vh_len", "vl_len", "vh_method", "vl_method",
    "pareto_front", "dominated_by", "action", "flags",
    "agg_hot_windows", "mean_kd", "liabilities_total",
    "acsins_charge_risk", "hic_charge_risk", "cdr_h3_len_risk", "humanness",
    "fv_charge", "fv_pi", "vh_charge", "vl_charge",
    "cdr_h3_len", "cdr_h3_seq", "cdr_h3_found",
    "motif_liabilities", "met_count", "liability_positions", "hot_positions",
    "vh_identity", "vl_identity", "mean_identity",
    "total_score", "equal_total", "reason",
    "sap_pos_cdr", "deepsp_note",
]


def _row(cand: dict) -> dict:
    """One scored candidate as a plain dict with native types."""
    axes = cand["axes"]
    det = cand["details"]
    hum = det["humanness"]
    sap = axes.get("sap_pos_cdr")
    return {
        "name": cand["name"],
        "version": cand["version"],
        "vh_len": cand["vh_len"],
        "vl_len": cand["vl_len"],
        "vh_method": cand["vh_method"],
        "vl_method": cand["vl_method"],
        "pareto_front": cand["pareto_front"],
        "dominated_by": cand["dominated_by"],
        "action": cand["action"],
        "flags": "; ".join(cand["flags"]),
        "agg_hot_windows": axes["agg_hot_windows"],
        "mean_kd": round(axes["mean_kd"], 3) if axes["mean_kd"] is not None else None,
        "liabilities_total": axes["liabilities_total"],
        "acsins_charge_risk": round(axes["acsins_charge_risk"], 2) if axes["acsins_charge_risk"] is not None else None,
        "hic_charge_risk": round(axes["hic_charge_risk"], 2) if axes["hic_charge_risk"] is not None else None,
        "cdr_h3_len_risk": axes["cdr_h3_len_risk"],
        "humanness": hum.get("mean_identity", ""),
        "fv_charge": det["acsins_charge_risk"]["fv_charge"],
        "fv_pi": det["acsins_charge_risk"]["fv_pi"],
        "vh_charge": det["acsins_charge_risk"]["vh_charge"],
        "vl_charge": det["acsins_charge_risk"]["vl_charge"],
        "cdr_h3_len": det["cdr_h3_len_risk"].get("cdr_h3_len", ""),
        "cdr_h3_seq": det["cdr_h3_len_risk"].get("cdr_h3_seq", ""),
        "cdr_h3_found": det["cdr_h3_len_risk"].get("cdr_h3_found", False),
        "motif_liabilities": det["liabilities_total"]["motif_count"],
        "met_count": det["liabilities_total"]["met_count"],
        "liability_positions": det["liabilities_total"]["positions"],
        "hot_positions": det["agg_hot_windows"]["hot_positions"],
        "vh_identity": hum.get("vh_identity", ""),
        "vl_identity": hum.get("vl_identity", ""),
        "mean_identity": hum.get("mean_identity", ""),
        "total_score": cand["total_score"],
        "equal_total": cand["equal_total"],
        "reason": triage_reason(cand),
        "sap_pos_cdr": sap,
        "deepsp_note": "HIC only" if sap is not None else "DeepSP axis absent",
    }


def _csv_rows(rows: list[dict]) -> list[dict]:
    """CSV form of native rows: None becomes an empty cell."""
    return [{k: ("" if v is None else v) for k, v in row.items()} for row in rows]


def _check_size(path: str, max_mb: int) -> int:
    """Return 0 if the file is within the cap, else print an error and return 2."""
    try:
        size_mb = Path(path).stat().st_size / (1024 * 1024)
    except OSError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if size_mb > max_mb:
        print(f"error: {path} is {size_mb:.1f} MB, over the {max_mb} MB cap "
              f"(raise with --max-mb)", file=sys.stderr)
        return 2
    return 0


def _load_germlines(config: dict, no_humanness: bool) -> list:
    """Load the human germline set, or return an empty list when skipped."""
    if no_humanness:
        return []
    germline_path = ROOT / config["paths"]["germline"]
    if germline_path.exists():
        germlines = load_germlines(germline_path)
        print(f"loaded {len(germlines)} human germline V genes")
        return germlines
    print("warning: germline file not found, humanness axis will be missing "
          "(run python3 data/build_germlines.py)", file=sys.stderr)
    return []


def _load_deepsp(path: str | None) -> tuple[dict, dict, list[str]]:
    """Load a DeepSP descriptor CSV. Returns (by_seq, by_name, errors)."""
    if not path:
        return {}, {}, []
    try:
        return load_descriptor_map(path)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        raise SystemExit(2)


def _score_pairs(pairs: list, germlines: list, deepsp: tuple[dict, dict, list[str]]):
    """Score every pair. Returns (scored, errors, deepsp_hits).

    The DeepSP value is looked up per candidate, by full heavy and
    light chain first, then by candidate name. A candidate with no
    descriptor keeps an empty SAP axis, exactly as v2 did.
    """
    by_seq, by_name, _ = deepsp
    base_ctx = make_ctx(germlines)
    scored, errors = [], []
    hits = 0
    for name, heavy, light in pairs:
        if not heavy:
            errors.append(f"{name}: no heavy chain")
            print(f"warning: skipped {name}: no heavy chain", file=sys.stderr)
            continue
        ctx = dict(base_ctx)
        value = by_seq.get((heavy, light))
        if value is None:
            value = by_name.get(name)
        if value is not None:
            ctx["deepsp_sap_pos_cdr"] = value
            hits += 1
        try:
            scored.append(score_candidate_v2(name, heavy, light, ctx))
        except ValueError as exc:
            errors.append(f"{name}: {exc}")
            print(f"warning: skipped {name}: {exc}", file=sys.stderr)
    if scored:
        rank_candidates(scored)
        scored.sort(key=lambda r: (r["pareto_front"], -r["total_score"]))
    return scored, errors, hits


def _read_pairs(path: str, max_mb: int):
    """Read a FASTA file. Returns (pairs, exit_code)."""
    if _check_size(path, max_mb):
        return None, 2
    try:
        pairs = read_fasta(path)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return None, 2
    if not pairs:
        print("error: no sequences found", file=sys.stderr)
        return None, 2
    return pairs, 0


def _write_errors(output: str, errors: list[str]) -> None:
    if errors:
        Path(output + ".errors.txt").write_text("\n".join(errors) + "\n")


def cmd_rank(args, config: dict) -> int:
    pairs, rc = _read_pairs(args.fasta, args.max_mb)
    if rc:
        return rc
    germlines = _load_germlines(config, args.no_humanness)
    deepsp = _load_deepsp(args.deepsp)
    if args.deepsp:
        for err in deepsp[2]:
            print(f"warning: DeepSP file, skipped row: {err}", file=sys.stderr)
    scored, errors, hits = _score_pairs(pairs, germlines, deepsp)
    if not scored:
        print("error: no candidate scored", file=sys.stderr)
        return 2
    rows = [_row(c) for c in scored]
    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(_csv_rows(rows))
    _write_errors(args.output, errors)
    if args.cards:
        cards_dir = Path(args.cards)
        cards_dir.mkdir(parents=True, exist_ok=True)
        for cand in scored:
            if cand["pareto_front"] == 1:
                (cards_dir / f"{cand['name']}.md").write_text(candidate_card(cand))
    if args.json:
        payload = {
            "tool": "antibody-triage-ranker",
            "version": VERSION,
            "ranker_version": RANKER_VERSION,
            "config_version": config.get("version"),
            "deepsp": {
                "supplied": bool(args.deepsp),
                "candidates_with_value": hits,
                "note": "SAP_pos_CDR is a HIC risk axis only. It does not predict "
                        "AC-SINS or binding, and it is not part of the total score.",
            } if args.deepsp else {
                "supplied": False,
                "candidates_with_value": 0,
                "note": "DeepSP axis absent. No descriptor file was given, so "
                        "sap_pos_cdr is empty on every row.",
            },
            "counts": {
                "ranked": len(scored),
                "skipped": len(errors),
                "actions": {a: sum(1 for r in rows if r["action"] == a)
                            for a in sorted({r["action"] for r in rows})},
            },
            "candidates": rows,
        }
        with open(args.json, "w") as handle:
            json.dump(payload, handle, indent=2)
            handle.write("\n")
    show = scored[: args.top] if args.top else scored
    for cand in show:
        sap = cand["axes"].get("sap_pos_cdr")
        sap_text = f"  SAP {sap:.1f}" if sap is not None else ""
        print(f"front {cand['pareto_front']}  {cand['action']:20s}  {cand['name']}{sap_text}")
    actions = {}
    for cand in scored:
        actions[cand["action"]] = actions.get(cand["action"], 0) + 1
    if args.deepsp:
        print(f"DeepSP SAP_pos_CDR loaded for {hits} of {len(scored)} candidates (HIC only)")
    else:
        print("note: DeepSP axis absent, no descriptor file given (HIC only axis, see README)")
    print(f"ranked {len(scored)} candidates -> {args.output} {actions}, skipped {len(errors)}")
    return 0


def _deepsp_section(out_path: Path, config: dict) -> bool:
    """Append DeepSP SAP_pos_CDR stats to the benchmark report.

    Returns True when the section was written, False when the
    descriptor CSVs are not present. Uses the same join and good
    definition as the benchmark: HIC under 10 and AC-SINS under 5.
    """
    from scipy.stats import spearmanr

    path137 = ROOT / config["paths"]["deepsp_jain137"]
    path2024 = ROOT / config["paths"]["deepsp_jain2024"]
    if not path137.exists() or not path2024.exists():
        print("DeepSP descriptor CSVs not found, section skipped")
        return False
    rows137 = v2_benchmark.load_assays(v2_benchmark.ASSAYS_137)
    rows2024 = v2_benchmark.load_assays(v2_benchmark.ASSAYS_2024)
    lines = ["", "## DeepSP SAP_pos_CDR (HIC only)", "",
             f"Config: config.json version {config.get('version')}.",
             "Descriptor CSVs: results/deepsp_jain137.csv and results/deepsp_jain2024.csv. "
             "SAP_pos_CDR is a HIC risk axis only. It does not predict AC-SINS or binding, "
             "and it is not part of the total score.", ""]
    for label, path, rows in (("Jain 137", path137, rows137), ("Jain 2024", path2024, rows2024)):
        assay = {(r["heavy"], r["light"]): r for r in rows}
        sap, hic, good = [], [], []
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle):
                key = (row["Heavy_Chain"], row["Light_Chain"])
                if key not in assay:
                    continue
                sap.append(float(row["SAP_pos_CDR"]))
                hic.append(assay[key]["HIC"])
                good.append(assay[key]["HIC"] < 10.0 and assay[key]["ACSINS"] < 5.0)
        rho, p = spearmanr(sap, hic)
        oriented_auc = v2_benchmark.auc([-v for v in sap], good, True)
        good_vals = [v for v, g in zip(sap, good) if g]
        bad_vals = [v for v, g in zip(sap, good) if not g]
        med_good = v2_benchmark.percentile(good_vals, 50)
        med_bad = v2_benchmark.percentile(bad_vals, 50)
        lines.append(f"- {label}: n={len(sap)}, HIC rho {rho:.3f} (p {p:.3g}), "
                     f"oriented AUC {oriented_auc:.3f}, median good {med_good:.2f}, "
                     f"median not good {med_bad:.2f}.")
        print(f"DeepSP {label}: HIC rho {rho:.3f} (p {p:.3g}), oriented AUC {oriented_auc:.3f}")
    with open(out_path, "a") as handle:
        handle.write("\n".join(lines) + "\n")
    return True


def cmd_benchmark(args, config: dict) -> int:
    rc = v2_benchmark.main()
    if rc:
        return rc
    default_out = ROOT / config["paths"]["benchmark_output"]
    out = Path(args.output) if args.output else default_out
    if out.resolve() != default_out.resolve():
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(default_out, out)
    _deepsp_section(out, config)
    print(f"benchmark written -> {out}")
    return 0


def cmd_feedback(args, config: dict) -> int:
    try:
        with open(args.input, newline="") as handle:
            reader = csv.DictReader(handle)
            fields = {(f or "").strip().lower() for f in (reader.fieldnames or [])}
            missing = {"name", "heavy", "light", "lab_outcome"} - fields
            if missing:
                print(f"error: {args.input} is missing columns: {', '.join(sorted(missing))}. "
                      f"Needed: name, heavy, light, lab_outcome, failure_mode optional.",
                      file=sys.stderr)
                return 2
            raw = list(reader)
    except OSError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    records, skipped = [], []
    for i, row in enumerate(raw, start=2):
        low = {(k or "").strip().lower(): (v or "") for k, v in row.items()}
        outcome = low.get("lab_outcome", "").strip().lower()
        if not low.get("heavy", "").strip():
            skipped.append(f"row {i}: no heavy chain")
        elif outcome not in ("pass", "fail"):
            skipped.append(f"row {i}: lab_outcome must be pass or fail, got {outcome!r}")
        else:
            records.append({
                "name": low.get("name", f"row-{i}").strip() or f"row-{i}",
                "heavy": low["heavy"].strip(),
                "light": low.get("light", "").strip(),
                "lab_outcome": outcome,
                "failure_mode": low.get("failure_mode", "").strip(),
            })
    for msg in skipped:
        print(f"warning: skipped {msg}", file=sys.stderr)
    if not records:
        print("error: no valid records with a heavy chain and a pass/fail outcome", file=sys.stderr)
        return 2
    germlines = _load_germlines(config, args.no_humanness)
    result = lab_analyse(records, make_ctx(germlines))
    fnr = (result["passed_in_deprioritise"] / result["n_passed"]
           if result["n_passed"] else None)
    result["false_negative_rate"] = round(fnr, 3) if fnr is not None else None
    text = lab_report_text(result)
    text += (f"\nFalse negative rate: {result['false_negative_rate']} "
             f"({result['passed_in_deprioritise']} of {result['n_passed']} real passes "
             f"deprioritised).")
    if args.format == "json":
        payload = {
            "tool": "antibody-triage-ranker",
            "version": VERSION,
            "config_version": config.get("version"),
            "input": args.input,
            "skipped_rows": len(skipped),
            **result,
        }
        out_text = json.dumps(payload, indent=2)
    else:
        out_text = text
    print(out_text)
    if args.output:
        Path(args.output).write_text(out_text + "\n")
        print(f"feedback written -> {args.output}")
    return 0


def cmd_cards(args, config: dict) -> int:
    pairs, rc = _read_pairs(args.fasta, args.max_mb)
    if rc:
        return rc
    germlines = _load_germlines(config, args.no_humanness)
    deepsp = _load_deepsp(args.deepsp)
    if args.deepsp:
        for err in deepsp[2]:
            print(f"warning: DeepSP file, skipped row: {err}", file=sys.stderr)
    scored, errors, hits = _score_pairs(pairs, germlines, deepsp)
    if not scored:
        print("error: no candidate scored", file=sys.stderr)
        return 2
    cards_dir = Path(args.output)
    cards_dir.mkdir(parents=True, exist_ok=True)
    show = scored[: args.top] if args.top else scored
    for cand in show:
        (cards_dir / f"{cand['name']}.md").write_text(candidate_card(cand))
    if args.deepsp:
        print(f"DeepSP SAP_pos_CDR loaded for {hits} of {len(scored)} candidates (HIC only)")
    print(f"wrote {len(show)} cards -> {cards_dir}, skipped {len(errors)}")
    _write_errors(str(cards_dir / "errors.txt"), errors)
    return 0


def cmd_targets(args, config: dict) -> int:
    if args.target and args.target not in TARGETS:
        print(f"error: unknown target {args.target!r}, known targets: {', '.join(TARGETS)}",
              file=sys.stderr)
        return 2
    rows = load_competitors(args.target)
    if args.format == "json":
        print(json.dumps(rows, indent=2))
        return 0
    print("target | competitor | modality | sponsor | mechanism | status | note")
    for row in rows:
        print(" | ".join(str(row.get(k, "")) for k in
                         ("target", "competitor", "modality", "sponsor",
                          "mechanism", "status", "note")))
    print(f"{len(rows)} competitors listed. Status is a snapshot from 3 Dec 2026, "
          "check ClinicalTrials.gov before quoting a phase in a meeting.")
    return 0


def _add_common(parser) -> None:
    parser.add_argument("--config", help="config file, default config.json at the repo root")
    parser.add_argument("--no-humanness", action="store_true",
                        help="skip the germline identity axis")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="triage",
        description="Antibody Triage Ranker: rank candidates by developability, "
                    "from sequence only. It does not predict binding.")
    parser.add_argument("--version", action="version",
                        version=f"triage {VERSION} (ranker {RANKER_VERSION})")
    sub = parser.add_subparsers(dest="command", required=True)

    p_rank = sub.add_parser("rank", help="rank a FASTA file, CSV out, optional JSON out")
    p_rank.add_argument("fasta", help="FASTA file, headers ending in _H and _L")
    p_rank.add_argument("-o", "--output", required=True, help="output CSV path")
    p_rank.add_argument("--json", help="also write the ranked rows as JSON to this path")
    p_rank.add_argument("--top", type=int, default=0, help="print only the top N rows")
    p_rank.add_argument("--cards", help="write one candidate card per front 1 candidate into this folder")
    p_rank.add_argument("--deepsp", help="DeepSP descriptor CSV (Name and SAP_pos_CDR; Heavy_Chain and Light_Chain optional). "
                                         "Adds a HIC risk axis only, never part of the total score.")
    p_rank.add_argument("--max-mb", type=int, default=None,
                        help="reject FASTA files larger than this many MB (default from config.json, 50)")
    _add_common(p_rank)
    p_rank.set_defaults(func=cmd_rank)

    p_bench = sub.add_parser("benchmark", help="rerun the v2 benchmark, write results/benchmark_v2.md")
    p_bench.add_argument("--output", help="also write the report to this path")
    p_bench.add_argument("--config", help="config file, default config.json at the repo root")
    p_bench.set_defaults(func=cmd_benchmark)

    p_fb = sub.add_parser("feedback", help="score past designs with known lab outcomes, report which flags predicted failure")
    p_fb.add_argument("input", help="CSV with name, heavy, light, lab_outcome (pass/fail), failure_mode optional")
    p_fb.add_argument("-o", "--output", help="write the report to this path")
    p_fb.add_argument("--format", choices=("text", "json"), default="text",
                      help="report format (default text)")
    _add_common(p_fb)
    p_fb.set_defaults(func=cmd_feedback)

    p_cards = sub.add_parser("cards", help="write one Markdown candidate card per antibody")
    p_cards.add_argument("fasta", help="FASTA file, headers ending in _H and _L")
    p_cards.add_argument("-o", "--output", required=True, help="folder to write the cards into")
    p_cards.add_argument("--top", type=int, default=0, help="write cards for only the top N candidates")
    p_cards.add_argument("--deepsp", help="DeepSP descriptor CSV (Name and SAP_pos_CDR; Heavy_Chain and Light_Chain optional)")
    p_cards.add_argument("--max-mb", type=int, default=None,
                         help="reject FASTA files larger than this many MB (default from config.json, 50)")
    _add_common(p_cards)
    p_cards.set_defaults(func=cmd_cards)

    p_tgt = sub.add_parser("targets", help="print the CD40, GITR, CXCR4 competitor table")
    p_tgt.add_argument("--target", choices=TARGETS, help="show only one target")
    p_tgt.add_argument("--format", choices=("text", "json"), default="text",
                       help="table format (default text)")
    p_tgt.add_argument("--config", help="config file, default config.json at the repo root")
    p_tgt.set_defaults(func=cmd_targets)

    args = parser.parse_args(argv)
    config = load_config(getattr(args, "config", None))
    if hasattr(args, "max_mb"):
        args.max_mb = args.max_mb if args.max_mb is not None else config.get("max_mb", 50)
    return args.func(args, config)


if __name__ == "__main__":
    raise SystemExit(main())
