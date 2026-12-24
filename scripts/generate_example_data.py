#!/usr/bin/env python3
"""Generate the synthetic example data set with a known evolutionary history.

    python scripts/generate_example_data.py [output directory, default: data]

Four invented species evolve along (((alpha, beta), gamma), delta). Every gene family has
an explicit gene tree whose nodes are speciations (S) or duplications (D), so the true
orthologs are known: two genes are orthologs when their last common ancestor is an S node
(Fitch's definition). Nothing in these files represents a real organism.
"""

from __future__ import annotations

import csv
import gzip
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from Bio.Align import substitution_matrices

SEED = 20260103
AA = "ACDEFGHIKLMNPQRSTVWY"
# Typical amino acid background frequencies, rounded and renormalised.
BACKGROUND = dict(zip(AA, [
    .078, .019, .054, .063, .039, .074, .022, .051, .057, .090,
    .022, .045, .052, .043, .051, .071, .058, .064, .013, .032], strict=True))  # fmt: skip
# One fixed codon per amino acid: nucleotide similarity then mirrors protein similarity.
CODON = dict(
    zip(
        AA,
        [
            "GCT",
            "TGC",
            "GAT",
            "GAA",
            "TTC",
            "GGT",
            "CAC",
            "ATT",
            "AAA",
            "CTG",
            "ATG",
            "AAC",
            "CCG",
            "CAG",
            "CGT",
            "TCT",
            "ACC",
            "GTT",
            "TGG",
            "TAC",
        ],
        strict=True,
    )
)
SPECIES = {
    "alpha": "Exemplum alpha", "beta": "Exemplum beta",
    "gamma": "Exemplum gamma", "delta": "Exemplum delta",
}  # fmt: skip
SHORT = {"alpha": "alp", "beta": "bet", "gamma": "gam", "delta": "del"}


@dataclass
class Node:
    """Gene tree node; ``event`` is S, D or empty for a leaf named ``species_gene``."""

    length: float
    event: str = ""
    children: list[Node] = field(default_factory=list)
    species: str = ""
    copy: str = ""


def leaf(species: str, length: float, copy: str = "") -> Node:
    return Node(length, species=species, copy=copy)


def species_tree(
    copy: str = "",
    lost: tuple[str, ...] = (),
    stem: float = 0.0,
    duplicated: tuple[str, ...] = (),
    age: float = 0.06,
) -> Node:
    """Gene tree that follows the species tree, with optional losses and recent duplicates."""

    def tip(name: str, length: float) -> Node | None:
        if name in lost:
            return None
        if name in duplicated:
            return Node(
                length - age, "D", [leaf(name, age, copy + "p1"), leaf(name, age, copy + "p2")]
            )
        return leaf(name, length, copy)

    def join(length: float, *children: Node | None) -> Node | None:
        present = [c for c in children if c is not None]
        if not present:
            return None
        if len(present) == 1:
            present[0].length += length
            return present[0]
        return Node(length, "S", present)

    ab = join(0.10, tip("alpha", 0.15), tip("beta", 0.15))
    abc = join(0.15, ab, tip("gamma", 0.25))
    tree = join(stem, abc, tip("delta", 0.40))
    assert tree is not None
    return tree


def families() -> dict[str, tuple[Node, str]]:
    """Family name -> (gene tree, description of the scenario)."""
    result: dict[str, tuple[Node, str]] = {}
    for n in [*range(1, 13), *range(22, 27)]:
        result[f"F{n:02d}"] = (species_tree(), "single copy in every species")
    result["F13"] = (species_tree(duplicated=("alpha",)), "recent duplication in alpha")
    result["F14"] = (
        species_tree(duplicated=("alpha", "beta")),
        "independent recent duplications in alpha and beta",
    )
    result["F15"] = (
        Node(0, "D", [species_tree("a", stem=0.45), species_tree("b", stem=0.45)]),
        "duplication before all speciations; both copies kept everywhere",
    )
    result["F16"] = (
        Node(0, "D", [species_tree("a", ("beta",), 0.45), species_tree("b", ("alpha",), 0.45)]),
        "ancient duplication with reciprocal loss: alpha keeps a, beta keeps b",
    )
    result["F17"] = (species_tree(duplicated=("beta",), age=0.0), "identical duplicates in beta")
    result["F18"] = (species_tree(), "beta gene truncated to 35 % (incomplete assembly)")
    result["F19"] = (leaf("alpha", 0.0), "present in alpha only")
    result["F20"] = (species_tree(lost=("gamma",)), "lost in gamma")
    result["F21"] = (species_tree(), "fast-evolving single copy family (rate x 2.2)")
    return result


CHROMOSOME_1 = ["F01", "F02", "F13", "F03", "F04", "F15a", "F05", "F06", "F16a", "F07", "F08",
                "F14", "F09", "F10", "F15b", "F11", "F12", "F17", "F18", "F20", "F16b", "F21",
                "F22", "F19"]  # fmt: skip
CHROMOSOME_2 = ["F23", "F24", "F25", "F26"]


class Evolver:
    """Substitutions drawn from BLOSUM62 odds, gamma rates across sites, rare short indels."""

    def __init__(self, rng: np.random.Generator) -> None:
        self.rng = rng
        blosum = substitution_matrices.load("BLOSUM62")
        p = np.array([BACKGROUND[a] for a in AA])
        self.background = p / p.sum()
        self.change = np.array(
            [[0 if a == b else BACKGROUND[b] * 2 ** (blosum[a, b] / 2) for b in AA] for a in AA]
        )
        self.change /= self.change.sum(axis=1, keepdims=True)

    def root(self, length: int) -> tuple[np.ndarray, np.ndarray]:
        sequence = self.rng.choice(20, length, p=self.background)
        sequence[0] = AA.index("M")
        rates = self.rng.gamma(0.9, 1 / 0.9, length)
        rates[0] = 0
        return sequence, rates

    def branch(
        self, sequence: np.ndarray, rates: np.ndarray, t: float
    ) -> tuple[np.ndarray, np.ndarray]:
        hit = self.rng.random(len(sequence)) < 1 - np.exp(-t * rates)
        new = sequence.copy()
        for i in np.flatnonzero(hit):
            new[i] = self.rng.choice(20, p=self.change[sequence[i]])
        for _ in range(self.rng.poisson(0.004 * t * len(new))):
            size = int(self.rng.integers(1, 5))
            at = int(self.rng.integers(5, len(new) - size - 5))
            if self.rng.random() < 0.5:
                new = np.delete(new, slice(at, at + size))
                rates = np.delete(rates, slice(at, at + size))
            else:
                new = np.insert(new, at, self.rng.choice(20, size, p=self.background))
                rates = np.insert(rates, at, np.ones(size))
        return new, rates


def simulate(seed: int = SEED) -> tuple[dict[str, dict[str, str]], list[tuple[str, str, str, str]]]:
    """Return (species -> gene -> protein) and truth rows (gene, gene, family, relation)."""
    evolver = Evolver(np.random.default_rng(seed))
    proteins: dict[str, dict[str, str]] = {s: {} for s in SPECIES}
    truth: list[tuple[str, str, str, str]] = []
    for name, (tree, _) in sorted(families().items()):
        speed = 2.2 if name == "F21" else 1.0
        sequence, rates = evolver.root(int(evolver.rng.integers(180, 420)))

        def descend(
            node: Node, seq: np.ndarray, rate: np.ndarray, family: str = name, x: float = speed
        ) -> list[str]:
            seq, rate = evolver.branch(seq, rate, node.length * x)
            if not node.children:
                gene = f"{SHORT[node.species]}_{family}{node.copy}"
                protein = "".join(AA[i] for i in seq)
                if family == "F18" and node.species == "beta":
                    protein = protein[: math.floor(0.35 * len(protein))]
                proteins[node.species][gene] = protein
                return [gene]
            sides = [descend(c, seq, rate) for c in node.children]
            relation = "ortholog" if node.event == "S" else "paralog"
            for i, left in enumerate(sides):
                for right in sides[i + 1 :]:
                    truth.extend((a, b, family, relation) for a in left for b in right)
            return [g for side in sides for g in side]

        descend(tree, sequence, rates)
    return proteins, truth


def gene_order(species: str, genes: dict[str, str]) -> dict[str, list[str]]:
    """Chromosome -> ordered genes. In gamma, F07 moved to chromosome 2."""

    def find(slot: str) -> list[str]:
        prefix = f"{SHORT[species]}_{slot}"
        return sorted(g for g in genes if g == prefix or g.startswith(prefix + "p"))

    first, second = list(CHROMOSOME_1), list(CHROMOSOME_2)
    if species == "gamma":
        first.remove("F07")
        second.insert(2, "F07")
    return {
        "chr1": [g for s in first for g in find(s)],
        "chr2": [g for s in second for g in find(s)],
    }


def write_all(target: Path, seed: int = SEED) -> None:
    proteins, truth = simulate(seed)
    sequences, metadata = target / "example_sequences", target / "example_metadata"
    cds = target / "example_cds"
    for folder in (sequences, metadata, cds):
        folder.mkdir(parents=True, exist_ok=True)

    def fasta(items: list[tuple[str, str]]) -> str:
        return "".join(
            f">{name}\n" + "".join(s[i : i + 60] + "\n" for i in range(0, len(s), 60))
            for name, s in items
        )

    for species, genes in proteins.items():
        order = gene_order(species, genes)
        ordered = [g for contig in order.values() for g in contig]
        assert sorted(ordered) == sorted(genes)
        rows = [(f"{g} synthetic protein", genes[g]) for g in ordered]
        (sequences / f"{species}.faa").write_text(fasta(rows), encoding="utf-8", newline="\n")
        coding = [(g, "".join(CODON[a] for a in genes[g]) + "TAA") for g in ordered]
        with (
            (cds / f"{species}.fna.gz").open("wb") as raw,
            gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle,
        ):
            handle.write(fasta(coding).encode())
        lines = ["##gff-version 3", f"# synthetic annotation of {SPECIES[species]}"]
        for contig, names in order.items():
            position = 1000
            for gene in names:
                end = position + 3 * len(genes[gene]) + 2
                strand = "+" if sum(map(ord, gene[4:7])) % 3 else "-"
                for kind, attributes in (
                    ("gene", f"ID=gene-{gene};Name={gene}"),
                    ("CDS", f"ID=cds-{gene};Parent=gene-{gene};protein_id={gene}"),
                ):
                    phase = "0" if kind == "CDS" else "."
                    lines.append(
                        "\t".join(
                            [
                                contig,
                                "synthetic",
                                kind,
                                str(position),
                                str(end),
                                ".",
                                strand,
                                phase,
                                attributes,
                            ]
                        )
                    )
                position = end + 800
        (metadata / f"{species}.gff3").write_text(
            "\n".join(lines) + "\n", encoding="utf-8", newline="\n"
        )

    with (metadata / "species_metadata.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["file", "species", "gff", "note"])
        for species, label in SPECIES.items():
            writer.writerow(
                [f"{species}.faa", label, f"{species}.gff3", "synthetic, not a real organism"]
            )
    with (metadata / "cds_metadata.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["file", "species", "gff", "note"])
        for species, label in SPECIES.items():
            writer.writerow(
                [f"{species}.fna.gz", label, f"{species}.gff3", "synthetic, not a real organism"]
            )
    with (metadata / "true_relationships.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_a", "gene_b", "family", "relation"])
        writer.writerows(sorted(truth))
    with (metadata / "family_scenarios.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["family", "scenario"])
        writer.writerows((n, d) for n, (_, d) in sorted(families().items()))


if __name__ == "__main__":
    destination = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data")
    write_all(destination)
    print(f"synthetic example data written to {destination}/")
