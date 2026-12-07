"""Antibody Triage Ranker v2.

Main output: Pareto front rank plus per-axis scores plus hard flags.
The total score is a secondary sort only, with its limits stated.

Layout, so a future engineer can add a metric without rewriting the ranker:
- src/v2/metrics/: one module per metric. Each module exposes run(vh, vl, ctx)
  and returns a MetricResult: a named value, a direction, and a reason.
  Add a module, add one line to src/v2/metrics/__init__.py REGISTRY.
- src/v2/pareto.py: non-dominated sorting over the metric values.
- src/v2/flags.py: hard flags from real Jain percentiles.
- src/v2/ranker.py: assembles metrics, Pareto fronts, flags, triage actions.
- src/v2/numbering.py: ANARCII numbering when installed, motif fallback otherwise.
- src/v2/humanness.py: germline identity against the IMGT human germline set.
- src/v2/targets.py, src/v2/lab_feedback.py, src/v2/report.py: working
  modules for target data, lab feedback, and candidate cards.
- src/v2/benchmark.py: the benchmark harness. Run it with
  python3 -m src.v2.benchmark. It writes results/benchmark_v2.md.
- src/v2/cli.py: the hardened command line tool.
"""
VERSION = "2.0.0"
