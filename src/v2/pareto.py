"""Pareto ranking: non-dominated sorting, pure Python.

A candidate is dominated if another candidate is at least as good on
every axis where both have a value, and strictly better on at least
one of those axes. A missing axis value (for example a CDR-H3 that
was not found) is never used to dominate or to be dominated: the
comparison uses only the axes both candidates have.

Front 1 is the set nobody dominates. Front 2 is the set nobody
dominates after front 1 is removed, and so on. Lower front is better.
dominated_by counts how many candidates dominate this one.
dominates counts how many candidates this one dominates: inside a
front, a candidate that dominates more others ranks higher.
"""
from __future__ import annotations


def dominates(a: dict, b: dict, axes: list[str]) -> bool:
    """True if candidate a dominates candidate b on the shared axes."""
    shared = [ax for ax in axes if a.get(ax) is not None and b.get(ax) is not None]
    if not shared:
        return False
    better = False
    for ax in shared:
        if a[ax] > b[ax]:
            return False
        if a[ax] < b[ax]:
            better = True
    return better


def pareto_fronts(candidates: list[dict], axes: list[str]) -> list[dict]:
    """Assign front (1-based) and dominated_by to each candidate dict,
    in place, and return the list. Axes are read from cand["axes"]."""
    remaining = list(range(len(candidates)))
    front = 1
    dominated_by = {i: 0 for i in remaining}
    dominates_count = {i: 0 for i in remaining}
    for i in remaining:
        for j in remaining:
            if i != j and dominates(candidates[j]["axes"], candidates[i]["axes"], axes):
                dominated_by[i] += 1
            if i != j and dominates(candidates[i]["axes"], candidates[j]["axes"], axes):
                dominates_count[i] += 1
    total_dominated_by = dict(dominated_by)
    for i in remaining:
        candidates[i]["dominates"] = dominates_count[i]
        candidates[i]["dominated_by"] = total_dominated_by[i]
    while remaining:
        this_front = [i for i in remaining if dominated_by[i] == 0]
        if not this_front:
            this_front = [min(remaining, key=lambda i: dominated_by[i])]
        for i in this_front:
            candidates[i]["pareto_front"] = front
        remaining = [i for i in remaining if i not in this_front]
        for i in remaining:
            for j in this_front:
                if dominates(candidates[j]["axes"], candidates[i]["axes"], axes):
                    dominated_by[i] -= 1
        front += 1
    return candidates
