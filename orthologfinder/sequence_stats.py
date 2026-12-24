"""Descriptive sequence statistics.

(The module is not called ``statistics`` so that it cannot be mistaken for the standard
library module of that name.)
"""

from __future__ import annotations

from collections import Counter

import numpy as np
import pandas as pd

from orthologfinder.models import MoleculeType, SequenceRecord
from orthologfinder.validation import STANDARD_AMINO_ACIDS, ambiguous_codes


def gc_percent(sequence: str) -> float | None:
    """100 * (G + C) / (A + C + G + T + U). Ambiguity codes are excluded; None if undefined."""
    counts = Counter(sequence.upper())
    total = sum(counts[c] for c in "ACGTU")
    return 100 * (counts["G"] + counts["C"]) / total if total else None


def ambiguous_percent(sequence: str, molecule: MoleculeType) -> float:
    """Percentage of all residues that are IUPAC ambiguity codes."""
    if not sequence:
        return 0.0
    codes = ambiguous_codes(molecule)
    return 100 * sum(c in codes for c in sequence.upper()) / len(sequence)


def amino_acid_composition(sequence: str) -> dict[str, float]:
    """Percentage of each standard amino acid among the standard residues."""
    counts = Counter(c for c in sequence.upper() if c in STANDARD_AMINO_ACIDS)
    total = sum(counts.values())
    return {aa: 100 * counts[aa] / total if total else 0.0 for aa in sorted(STANDARD_AMINO_ACIDS)}


def sequence_table(records: list[SequenceRecord], molecule: MoleculeType) -> pd.DataFrame:
    """One row per sequence."""
    rows = []
    for r in records:
        row: dict[str, object] = {
            "sequence_id": r.original_id,
            "species": r.species,
            "species_source": r.species_source,
            "gene_id": r.gene_id,
            "source_file": r.source_file,
            "description": r.description,
            "length": len(r),
            "ambiguous_percent": round(ambiguous_percent(r.sequence, molecule), 3),
        }
        if molecule.is_nucleotide:
            gc = gc_percent(r.sequence)
            row["gc_percent"] = None if gc is None else round(gc, 3)
        rows.append(row)
    return pd.DataFrame(rows)


def species_summary(records: list[SequenceRecord], molecule: MoleculeType) -> pd.DataFrame:
    """Length distribution and composition per species."""
    rows = []
    for species in sorted({r.species for r in records}):
        group = [r for r in records if r.species == species]
        lengths = np.array([len(r) for r in group])
        quartiles = np.percentile(lengths, [0, 25, 50, 75, 100])
        pooled = "".join(r.sequence for r in group)
        row: dict[str, object] = {
            "species": species,
            "n_sequences": len(group),
            "total_residues": int(lengths.sum()),
            "length_min": int(quartiles[0]),
            "length_q1": float(quartiles[1]),
            "length_median": float(quartiles[2]),
            "length_mean": round(float(lengths.mean()), 2),
            "length_q3": float(quartiles[3]),
            "length_max": int(quartiles[4]),
            "ambiguous_percent": round(ambiguous_percent(pooled, molecule), 4),
        }
        if molecule.is_nucleotide:
            gc = gc_percent(pooled)
            row["gc_percent"] = None if gc is None else round(gc, 3)
        rows.append(row)
    return pd.DataFrame(rows)


def composition_table(records: list[SequenceRecord]) -> pd.DataFrame:
    """Pooled amino acid composition (percent) per species."""
    rows = []
    for species in sorted({r.species for r in records}):
        pooled = "".join(r.sequence for r in records if r.species == species)
        rows.append({"species": species, **amino_acid_composition(pooled)})
    return pd.DataFrame(rows)
