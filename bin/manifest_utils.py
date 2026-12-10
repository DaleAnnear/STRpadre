"""Locus selection shared by STRpadre's manifest readers."""
from __future__ import annotations

from collections import Counter


def exclude_shared_starts(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Keep only loci whose chromosome/start occurs exactly once, in input order."""
    counts = Counter((row["chr"].strip(), int(row["start"])) for row in rows)
    return [row for row in rows if counts[(row["chr"].strip(), int(row["start"]))] == 1]
