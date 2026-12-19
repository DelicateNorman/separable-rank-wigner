"""Exact cut test for rational squared amplitudes (not an optimizer)."""

import json
from fractions import Fraction as Q
from pathlib import Path
import sys


def cuts(weights):
    """Full feasibility and a necessary rank lower bound, conditional on visibility."""
    if (
        not isinstance(weights, list)
        or not weights
        or not all(type(x) is int and x >= 0 for x in weights)
    ):
        raise ValueError("expected a nonempty list of nonnegative integers")
    total = sum(weights)
    if total == 0:
        raise ValueError("zero vector")
    n = len(weights) - 1
    low = high = last = 0
    forced = []
    prefix = []
    for j in range((n + 1) // 2):
        low += weights[j]
        high += weights[n - j]
        rhs = Q(4 * high, total + 3 * high)
        if Q(low, total) < rhs:
            return {
                "feasible": False,
                "violated_cut": j,
                "low": str(Q(low, total)),
                "required": str(rhs),
            }
        # Count disjoint windows in each of which at least one pivot is forced.
        if Q(last, total) < rhs:
            forced.append(j)
            last = low
        prefix.append((str(Q(low, total)), str(rhs)))
    return {
        "feasible": True,
        "prefix": prefix,
        "window_ends": forced,
        "rank_at_least": max(1, 2 * len(forced)),
    }


def read(name):
    value = json.loads(Path(name).read_text())
    return cuts(value)


if __name__ == "__main__":
    try:
        print(json.dumps(read(sys.argv[1]), sort_keys=True))
    except (IndexError, ValueError, OSError) as exc:
        raise SystemExit(f"invalid input: {exc}")
