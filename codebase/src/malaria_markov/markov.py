"""Small Markov-chain utilities used by the analysis scripts."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable


def transition_counts(sequences: Iterable[Iterable[str]]) -> dict[tuple[str, str], int]:
    """Count adjacent state transitions across a collection of sequences."""
    counts: Counter[tuple[str, str]] = Counter()
    for sequence in sequences:
        states = list(sequence)
        for current_state, next_state in zip(states, states[1:]):
            counts[(current_state, next_state)] += 1
    return dict(counts)


def normalize_transition_counts(counts: dict[tuple[str, str], int]) -> dict[tuple[str, str], float]:
    """Convert transition counts into row-normalized transition probabilities."""
    row_totals: defaultdict[str, int] = defaultdict(int)
    for (current_state, _next_state), count in counts.items():
        row_totals[current_state] += count

    probabilities: dict[tuple[str, str], float] = {}
    for transition, count in counts.items():
        current_state, _next_state = transition
        probabilities[transition] = count / row_totals[current_state]
    return probabilities
