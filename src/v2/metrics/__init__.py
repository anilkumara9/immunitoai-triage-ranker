"""Metric registry. One module per metric, one interface for all of them.

Interface: run(vh, vl, ctx) -> MetricResult
- vh, vl: variable domain sequences (strings, already cut).
- ctx: a dict with anything the metric needs, for example the germline
  list for humanness or the reference percentiles. A metric that does
  not need ctx ignores it.
- MetricResult: name, value (float or None when the metric could not
  be computed), lower_is_better (True means smaller values are better),
  reason (one plain sentence a human can act on), details (a dict of
  the numbers behind the value, kept for the CSV and the candidate card).

To add a metric: write a new module in this folder with a run()
function, then add it to REGISTRY below. Nothing else changes. The
ranker, the Pareto sort, the flags, the CLI, and the benchmark all
read REGISTRY.
"""
from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class MetricResult:
    name: str
    value: float | None
    lower_is_better: bool
    reason: str
    details: dict = field(default_factory=dict)


def _load_registry():
    from src.v2.metrics import (
        aggregation,
        cdr_h3,
        charge,
        deepsp,
        humanness,
        liabilities,
        solubility,
    )

    return [
        aggregation.run,
        solubility.run,
        liabilities.run,
        charge.run,
        charge.run_hic,
        cdr_h3.run,
        humanness.run,
        deepsp.run,
    ]


REGISTRY = _load_registry()
