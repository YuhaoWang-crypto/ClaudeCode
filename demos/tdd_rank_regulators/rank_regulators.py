"""Rank transcription-factor regulators by how many distinct targets they hit."""
from collections import Counter


def rank_regulators(edges):
    """Return [(regulator, n_distinct_targets)], most targets first, ties A→Z."""
    counts = Counter(regulator for regulator, _target in set(edges))
    return sorted(counts.items(), key=lambda item: (-item[1], item[0]))
