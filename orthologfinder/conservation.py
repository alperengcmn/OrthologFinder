"""Alignment statistics: column conservation, gaps, identity and identity clusters."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from orthologfinder.alignment import GAP, Alignment
from orthologfinder.models import MoleculeType
from orthologfinder.validation import ambiguous_codes

CONSERVED, VARIABLE, UNINFORMATIVE = "conserved", "variable", "uninformative"


@dataclass(frozen=True)
class ConservationProfile:
    """Per-column table plus summary values."""

    columns: pd.DataFrame
    summary: dict[str, Any]


def column_conservation(residues: list[str], n_rows: int, alphabet_size: int) -> float | None:
    """Gap-weighted Shannon conservation of one column, between 0 and 1.

    ``C = (1 - H / log2(min(K, N))) * n / N`` where H is the Shannon entropy (bits) of the n
    unambiguous residues, N the number of sequences and K the alphabet size (20 or 4).
    None when the column has no unambiguous residue or the alignment has one sequence.
    """
    n = len(residues)
    if n == 0 or n_rows < 2:
        return None
    frequencies = np.array(list(Counter(residues).values())) / n
    entropy = float(-(frequencies * np.log2(frequencies)).sum())
    return max(0.0, 1 - entropy / float(np.log2(min(alphabet_size, n_rows)))) * n / n_rows


def conservation_profile(alignment: Alignment, molecule: MoleculeType) -> ConservationProfile:
    """Classify and score every column.

    * conserved: every sequence has the same unambiguous residue, no gaps
    * variable: at least two different unambiguous residues
    * uninformative: anything else (one residue type plus gaps or ambiguity codes)
    """
    matrix = alignment.matrix
    n_rows = len(alignment.ids)
    skip = ambiguous_codes(molecule) | {GAP}
    size = 4 if molecule.is_nucleotide else 20
    rows = []
    for index in range(alignment.length):
        column = matrix[:, index].tolist()
        residues = [c for c in column if c not in skip]
        counts = Counter(residues)
        if len(counts) >= 2:
            kind = VARIABLE
        elif len(residues) == n_rows:
            kind = CONSERVED
        else:
            kind = UNINFORMATIVE
        rows.append(
            {
                "position": index + 1,
                "conservation": column_conservation(residues, n_rows, size),
                "gap_fraction": column.count(GAP) / n_rows,
                "n_states": len(counts),
                # at least two residues that each occur in two or more sequences
                "parsimony_informative": sum(v >= 2 for v in counts.values()) >= 2,
                "category": kind,
            }
        )
    table = pd.DataFrame(rows)
    scores = table["conservation"].dropna().astype(float)
    summary = {
        "n_sequences": n_rows,
        "alignment_length": alignment.length,
        "gap_percent": 100 * float((matrix == GAP).mean()),
        "conserved_positions": int((table["category"] == CONSERVED).sum()),
        "variable_positions": int((table["category"] == VARIABLE).sum()),
        "uninformative_positions": int((table["category"] == UNINFORMATIVE).sum()),
        "parsimony_informative_positions": int(table["parsimony_informative"].sum()),
        "mean_conservation": float(scores.mean()) if len(scores) else None,
        "mean_pairwise_identity": mean_pairwise_identity(alignment, molecule),
    }
    return ConservationProfile(table, summary)


def identity_matrix(alignment: Alignment, molecule: MoleculeType) -> np.ndarray:
    """Pairwise identity (0-1) over columns where both residues are unambiguous.

    Pairs without a comparable column are NaN. This differs from BLAST identity, whose
    denominator includes gap columns of a local alignment.
    """
    matrix = alignment.matrix
    valid = ~np.isin(matrix, sorted(ambiguous_codes(molecule) | {GAP}))
    n = len(alignment.ids)
    result = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            both = valid[i] & valid[j]
            total = int(both.sum())
            value = float((matrix[i] == matrix[j])[both].sum()) / total if total else np.nan
            result[i, j] = result[j, i] = value
    return result


def mean_pairwise_identity(alignment: Alignment, molecule: MoleculeType) -> float | None:
    n = len(alignment.ids)
    if n < 2:
        return None
    values = identity_matrix(alignment, molecule)[np.triu_indices(n, 1)]
    values = values[~np.isnan(values)]
    return float(values.mean()) if len(values) else None


def pair_alignment_quality(alignment: Alignment, first: str, second: str) -> float:
    """Columns with a residue in both sequences / columns with a residue in at least one."""
    matrix = alignment.matrix
    a = matrix[alignment.ids.index(first)] != GAP
    b = matrix[alignment.ids.index(second)] != GAP
    return float((a & b).sum() / (a | b).sum())


def gap_distribution(alignment: Alignment) -> dict[str, float]:
    """Gap percentage of each sequence."""
    return {
        name: 100 * row.count(GAP) / alignment.length
        for name, row in zip(alignment.ids, alignment.rows, strict=True)
    }


def identity_clusters(
    alignment: Alignment, molecule: MoleculeType, min_identity: float
) -> dict[str, int]:
    """Average-linkage clusters of ``1 - identity``, cut at ``1 - min_identity``.

    This groups similar sequences. It is not a phylogenetic inference.
    """
    if len(alignment.ids) < 2:
        return dict.fromkeys(alignment.ids, 1)
    distance = 1 - np.nan_to_num(identity_matrix(alignment, molecule), nan=0.0)
    np.fill_diagonal(distance, 0.0)
    tree = linkage(squareform(distance, checks=False), method="average")
    labels = fcluster(tree, t=1 - min_identity, criterion="distance")
    return {name: int(label) for name, label in zip(alignment.ids, labels, strict=True)}
