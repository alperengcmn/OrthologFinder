"""Optional gene tree evidence: FastTree, user Newick trees and the species-overlap test.

A gene tree is not a species tree. The species-overlap rule (Huerta-Cepas et al. 2007)
labels a node as a duplication when the species on both sides overlap. It depends on the
rooting, on complete sampling of gene copies and on a correct tree, so its outcome is
reported as evidence and never as proof.
"""

from __future__ import annotations

import io
import math
import tempfile
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from Bio import Phylo
from Bio.Phylo.BaseTree import Tree

from orthologfinder.alignment import Alignment
from orthologfinder.errors import InputError, ToolExecutionError
from orthologfinder.models import MoleculeType
from orthologfinder.utils import find_tool, require_tool, run_tool

FASTTREE_NAMES = ("FastTree", "fasttree", "FastTreeMP")
SPECIATION, DUPLICATION = "speciation_consistent", "duplication_consistent"
UNRESOLVED, UNINFORMATIVE, NOT_ASSESSED = "unresolved", "uninformative", "not_assessed"


@dataclass(frozen=True)
class TreeEvidence:
    status: str
    support: float | None = None
    note: str = ""


def fasttree_available() -> bool:
    return find_tool(FASTTREE_NAMES) is not None


def run_fasttree(alignment: Alignment, molecule: MoleculeType) -> str:
    """Return a Newick string (LG for proteins, GTR for nucleotides; SH-like supports)."""
    if len(alignment.ids) < 3:
        raise InputError("a phylogenetic tree needs at least three sequences")
    executable = require_tool(FASTTREE_NAMES, "FastTree")
    model = ["-nt", "-gtr"] if molecule.is_nucleotide else ["-lg"]
    with tempfile.TemporaryDirectory(prefix="orthologfinder_") as tmp:
        source = Path(tmp) / "alignment.fasta"
        source.write_text(alignment.to_fasta(), encoding="utf-8")
        result = run_tool([executable, *model, "-quiet", "-nopr", str(source)], "FastTree")
    newick = result.stdout.strip()
    tips = tip_names(parse_newick(newick, ToolExecutionError))
    if sorted(tips) != sorted(alignment.ids):
        raise ToolExecutionError("FastTree output does not contain the input sequences")
    return newick


def parse_newick(text: str, error: type[Exception] = InputError) -> Tree:
    """Parse a single Newick tree with unique, non-empty tip names."""
    if not text.strip().endswith(";"):
        raise error("not a Newick tree: the terminating ';' is missing")
    try:
        tree = Phylo.read(io.StringIO(text), "newick")
    except Exception as exc:
        raise error(f"cannot parse Newick tree: {exc}") from exc
    names = tip_names(tree)
    if not all(names) or len(set(names)) != len(names):
        raise error("tree tips must have unique, non-empty names")
    return tree


def read_newick(path: Path) -> Tree:
    try:
        return parse_newick(path.read_text(encoding="utf-8"))
    except OSError as exc:
        raise InputError(f"cannot read tree {path}: {exc}") from exc


def to_newick(tree: Tree) -> str:
    buffer = io.StringIO()
    Phylo.write(tree, buffer, "newick")
    return buffer.getvalue().strip()


def tip_names(tree: Tree) -> list[str]:
    return [str(t.name) if t.name else "" for t in tree.get_terminals()]


def rename_tips(newick: str, names: Mapping[str, str]) -> str:
    """Replace tip names; characters with a meaning in Newick are quoted by Biopython."""
    tree = parse_newick(newick)
    for tip in tree.get_terminals():
        tip.name = names.get(tip.name, tip.name)
    return to_newick(tree)


def _split(tips: Iterable[str], everything: frozenset[str]) -> frozenset[str]:
    """Rooting-independent name of a bipartition: the side without the first tip."""
    side = frozenset(tips)
    return everything - side if min(everything) in side else side


def split_supports(tree: Tree) -> dict[frozenset[str], float]:
    """Support of each internal branch, keyed by bipartition; percentages become fractions."""
    everything = frozenset(tip_names(tree))
    supports: dict[frozenset[str], float] = {}
    for clade in tree.get_nonterminals():
        if clade.confidence is not None:
            tips = [t.name for t in clade.get_terminals()]
            if 1 < len(tips) < len(everything) - 1:
                # Both children of a bifurcating root describe one branch; keep the lower value.
                key, value = _split(tips, everything), float(clade.confidence)
                supports[key] = min(value, supports.get(key, value))
    if supports and max(supports.values()) > 1:
        supports = {k: v / 100 for k, v in supports.items()}
    return supports


def root_tree(tree: Tree, rooting: str) -> Tree:
    """Midpoint-root in place unless the given root should be kept."""
    if rooting == "midpoint" and tree.total_branch_length() > 0:
        tree.root_at_midpoint()
    return tree


def pair_evidence(
    tree: Tree,
    pairs: Iterable[tuple[str, str]],
    species_of: Mapping[str, str],
    rooting: str = "midpoint",
    min_support: float = 0.7,
) -> dict[tuple[str, str], TreeEvidence]:
    """Species-overlap status of the last common ancestor node of each pair."""
    pairs = list(pairs)
    tips = tip_names(tree)
    everything = frozenset(tips)
    if len({species_of[t] for t in tips}) == len(tips):
        note = "one copy per species: the species-overlap test cannot detect a duplication"
        return {p: TreeEvidence(UNINFORMATIVE, None, note) for p in pairs}
    if rooting == "midpoint" and not (tree.total_branch_length() or 0) > 0:
        note = "all branch lengths are zero or missing; the tree cannot be midpoint-rooted"
        return {p: TreeEvidence(UNRESOLVED, None, note) for p in pairs}
    supports = split_supports(tree)
    root_tree(tree, rooting)
    members: dict[Any, frozenset[str]] = {
        id(c): frozenset(t.name for t in c.get_terminals()) for c in tree.find_clades()
    }
    result = {}
    for a, b in pairs:
        node = tree.root
        while True:  # descend while one child contains both sequences
            child = next((c for c in node.clades if {a, b} <= members[id(c)]), None)
            if child is None:
                break
            node = child
        side_a = next(c for c in node.clades if a in members[id(c)])
        side_b = next(c for c in node.clades if b in members[id(c)])
        at_root = node is tree.root
        # Both children of a bifurcating root describe the same branch of the unrooted tree.
        branch = members[id(side_a)] if at_root else members[id(node)]
        support = supports.get(_split(branch, everything))
        overlap = {species_of[t] for t in members[id(side_a)]} & {
            species_of[t] for t in members[id(side_b)]
        }
        note = f"common ancestor is the root ({rooting} rooting)" if at_root else ""
        if len(node.clades) > 2:
            result[a, b] = TreeEvidence(UNRESOLVED, support, "multifurcating ancestor node")
        elif support is not None and support < min_support:
            result[a, b] = TreeEvidence(UNRESOLVED, support, f"node support below {min_support:g}")
        elif overlap:
            shared = ", ".join(sorted(overlap))
            note = "; ".join(filter(None, [f"both lineages contain {shared}", note]))
            result[a, b] = TreeEvidence(DUPLICATION, support, note)
        else:
            result[a, b] = TreeEvidence(SPECIATION, support, note)
    return result


def prune_to(tree: Tree, names: Iterable[str]) -> Tree:
    """Copy of the tree restricted to the given tips."""
    keep = set(names)
    copy = parse_newick(to_newick(tree))
    for tip in [t for t in copy.get_terminals() if t.name not in keep]:
        copy.prune(tip)
    return copy


def tree_summary(tree: Tree, species_of: Mapping[str, str]) -> dict[str, Any]:
    """Tip counts, length and support overview."""
    names = tip_names(tree)
    supports = [v for v in split_supports(tree).values() if math.isfinite(v)]
    copies: dict[str, int] = {}
    for name in names:
        species = species_of.get(name, "unknown")
        copies[species] = copies.get(species, 0) + 1
    return {
        "n_tips": len(names),
        "copies_per_species": dict(sorted(copies.items())),
        "total_branch_length": float(tree.total_branch_length() or 0),
        "min_support": min(supports) if supports else None,
        "mean_support": sum(supports) / len(supports) if supports else None,
    }
