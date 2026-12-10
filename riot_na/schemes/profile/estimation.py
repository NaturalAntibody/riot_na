"""Sequence weights, emission probabilities and pseudocounts."""

from functools import cache
from typing import Hashable, Sequence

import numpy as np

from riot_na.data.constants import BLOSUM_62
from riot_na.schemes.profile.params import ProfileParams

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
AA_INDEX = {aa: i for i, aa in enumerate(ALPHABET)}

# Robinson & Robinson (1991) background frequencies, as used by NCBI BLAST with BLOSUM62
_BACKGROUND = {
    "A": 0.07805, "R": 0.05129, "N": 0.04487, "D": 0.05364, "C": 0.01925, "Q": 0.04264, "E": 0.06295,
    "G": 0.07377, "H": 0.02199, "I": 0.05142, "L": 0.09019, "K": 0.05744, "M": 0.02243, "F": 0.03856,
    "P": 0.05203, "S": 0.07120, "T": 0.05841, "W": 0.01330, "Y": 0.03216, "V": 0.06441,
}  # fmt: skip
BACKGROUND = np.array([_BACKGROUND[aa] for aa in ALPHABET])
BACKGROUND = BACKGROUND / BACKGROUND.sum()

Column = Hashable
# one aligned row: column -> residue (only columns where the sequence has a residue)
Row = dict[Column, str]


@cache
def blosum_conditional() -> np.ndarray:
    """P(a | b) as matrix [b, a], from BLOSUM62 target frequencies p_ab = q_a q_b 2^(S_ab / 2)."""
    scores = np.array([[BLOSUM_62[a][b] for b in ALPHABET] for a in ALPHABET])
    joint = np.outer(BACKGROUND, BACKGROUND) * np.power(2.0, scores / 2.0)
    joint = (joint + joint.T) / 2
    return joint / joint.sum(axis=1, keepdims=True)


def henikoff_weights(rows: Sequence[Row], scaling: str = "neff") -> np.ndarray:
    """
    Position-based weights (Henikoff & Henikoff 1994), gaps ignored. Scaled to sum to the effective number of
    sequences N_eff = exp(mean column entropy of the weighted columns) or to N.
    """
    n = len(rows)
    if n == 0:
        return np.zeros(0)
    columns: dict[Column, list[tuple[int, str]]] = {}
    for i, row in enumerate(rows):
        for column, residue in row.items():
            if residue in AA_INDEX:
                columns.setdefault(column, []).append((i, residue))

    raw = np.zeros(n)
    for entries in columns.values():
        counts: dict[str, int] = {}
        for _, residue in entries:
            counts[residue] = counts.get(residue, 0) + 1
        distinct = len(counts)
        for i, residue in entries:
            raw[i] += 1.0 / (distinct * counts[residue])

    if raw.sum() == 0:
        raw = np.ones(n)
    weights = raw / raw.sum()
    if scaling == "n":
        return weights * n
    return weights * effective_count(rows, weights)


def effective_count(rows: Sequence[Row], weights: np.ndarray) -> float:
    entropies = []
    columns: dict[Column, np.ndarray] = {}
    for row, weight in zip(rows, weights):
        for column, residue in row.items():
            if residue in AA_INDEX:
                columns.setdefault(column, np.zeros(len(ALPHABET)))[AA_INDEX[residue]] += weight
    for counts in columns.values():
        p = counts / counts.sum()
        p = p[p > 0]
        entropies.append(-(p * np.log(p)).sum())
    if not entropies:
        return 1.0
    return float(np.exp(np.mean(entropies)))


def residue_counts(residues: Sequence[tuple[str, float]]) -> np.ndarray:
    counts = np.zeros(len(ALPHABET))
    for residue, weight in residues:
        if residue in AA_INDEX:
            counts[AA_INDEX[residue]] += weight
    return counts


def emission_probabilities(
    counts: np.ndarray, params: ProfileParams, coverage: float = 1.0, strength: float | None = None
) -> np.ndarray:
    """
    Weighted residue counts of a column -> emission probabilities. Only the frequencies are used from the counts; the
    confidence is params.emission_strength x coverage (fraction of germline weight with a residue on the column).
    """
    total = counts.sum()
    if total <= 0 or coverage <= 0:
        return BACKGROUND.copy()
    frequencies = counts / total
    if params.pseudocount_mode == "background":
        pseudo = BACKGROUND
    elif params.pseudocount_mode == "blosum62":
        pseudo = frequencies @ blosum_conditional()
    else:
        raise ValueError(f"unknown pseudocount mode {params.pseudocount_mode}")
    strength = (params.emission_strength if strength is None else strength) * min(coverage, 1.0)
    beta = params.pseudocount_strength
    return (strength * frequencies + beta * pseudo) / (strength + beta)


def log_odds(probabilities: np.ndarray) -> np.ndarray:
    return np.log(probabilities / BACKGROUND)
