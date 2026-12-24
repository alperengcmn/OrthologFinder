"""Optional synteny evidence from GFF3 gene order. Independent of the RBH workflow."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import unquote

import networkx as nx

from orthologfinder.config import SyntenyConfig
from orthologfinder.errors import InputError
from orthologfinder.models import SequenceRecord
from orthologfinder.utils import open_text

GENE_TYPES = frozenset(
    {
        "gene",
        "protein_coding_gene",
        "pseudogene",
        "mRNA",
        "transcript",
        "CDS",
        "ORF",
    }
)
_ALIAS_ATTRIBUTES = ("ID", "Name", "protein_id", "transcript_id", "locus_tag", "gene_id", "gene")
_ID_PREFIXES = ("gene-", "rna-", "cds-", "gene:", "transcript:", "CDS:")
SUPPORTED, PARTIAL = "supported", "partial"
NOT_CONSERVED, NOT_ASSESSABLE = "not_conserved", "not_assessable"


@dataclass
class Locus:
    contig: str
    start: int
    end: int
    strand: str
    aliases: set[str] = field(default_factory=set)
    keys: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class SyntenyEvidence:
    status: str
    score: float | None = None
    shared: int = 0
    shared_same_side: int = 0
    assessable_a: int = 0
    assessable_b: int = 0
    note: str = ""


def parse_attributes(text: str) -> dict[str, str]:
    """Parse the ninth GFF3 column (``key=value;key=value``, URL-encoded)."""
    result = {}
    for part in text.strip().split(";"):
        key, separator, value = part.strip().partition("=")
        if separator:
            result[key] = unquote(value)
    return result


def parse_gff(path: Path) -> list[Locus]:
    """Read gene loci. Child features (mRNA, CDS) contribute aliases to their top parent."""
    loci: dict[str, Locus] = {}
    parent_of: dict[str, str] = {}
    rows: list[tuple[str, int, int, str, dict[str, str], str]] = []
    try:
        with open_text(path) as handle:
            for number, line in enumerate(handle, start=1):
                if line.startswith("##FASTA"):
                    break
                if not line.strip() or line.startswith("#"):
                    continue
                columns = line.rstrip("\r\n").split("\t")
                if len(columns) != 9:
                    raise InputError(
                        f"{path}, line {number}: GFF3 rows have 9 columns, found {len(columns)}"
                    )
                if columns[2] not in GENE_TYPES:
                    continue
                try:
                    start, end = int(columns[3]), int(columns[4])
                except ValueError as exc:
                    raise InputError(f"{path}, line {number}: invalid coordinates") from exc
                if start < 1 or end < start:
                    raise InputError(f"{path}, line {number}: invalid coordinates {start}-{end}")
                attributes = parse_attributes(columns[8])
                identifier = attributes.get("ID", f"line{number}")
                parent = attributes.get("Parent", "").split(",")[0]
                if parent:
                    parent_of[identifier] = parent
                rows.append((columns[0], start, end, columns[6], attributes, identifier))
    except (OSError, EOFError, UnicodeDecodeError) as exc:
        raise InputError(f"cannot read annotation {path}: {exc}") from exc
    if not rows:
        raise InputError(f"{path} contains no gene, mRNA or CDS features")

    known = {row[5] for row in rows}

    def top(identifier: str) -> str:
        seen = set()
        while identifier in parent_of and parent_of[identifier] in known:
            if identifier in seen:
                raise InputError(f"{path}: circular Parent attribute at {identifier}")
            seen.add(identifier)
            identifier = parent_of[identifier]
        return identifier

    for contig, start, end, strand, attributes, identifier in rows:
        locus = loci.setdefault(top(identifier), Locus(contig, start, end, strand))
        if identifier == top(identifier):  # multi-line features such as CDS segments
            locus.start, locus.end = min(locus.start, start), max(locus.end, end)
            locus.strand = strand
        for name in _ALIAS_ATTRIBUTES:
            value = attributes.get(name)
            if value:
                locus.aliases.add(value)
                for prefix in _ID_PREFIXES:
                    if value.startswith(prefix):
                        locus.aliases.add(value.removeprefix(prefix))
    return list(loci.values())


class GeneOrder:
    """Order, along each contig, of the genes of one species that have a sequence."""

    def __init__(self, loci: list[Locus], records: Iterable[SequenceRecord]) -> None:
        by_alias: dict[str, list[Locus]] = defaultdict(list)
        for locus in loci:
            locus.keys = []
            for alias in locus.aliases:
                by_alias[alias].append(locus)
        self.unmapped: list[str] = []
        for record in records:
            matches = by_alias.get(record.original_id) or by_alias.get(record.gene_id, [])
            if len(matches) == 1:
                matches[0].keys.append(record.key)
            else:  # absent, or an alias shared by several loci
                self.unmapped.append(record.original_id)
        self.contigs: dict[str, list[Locus]] = defaultdict(list)
        for locus in sorted(loci, key=lambda x: (x.contig, x.start, x.end)):
            if locus.keys:
                self.contigs[locus.contig].append(locus)
        self.position = {
            key: (contig, index)
            for contig, ordered in self.contigs.items()
            for index, locus in enumerate(ordered)
            for key in locus.keys
        }

    def locus(self, key: str) -> Locus | None:
        where = self.position.get(key)
        return self.contigs[where[0]][where[1]] if where else None

    def neighbors(self, key: str, window: int) -> tuple[list[Locus], list[Locus]]:
        """(upstream, downstream) neighbours relative to the gene's own strand."""
        contig, index = self.position[key]
        ordered = self.contigs[contig]
        left = ordered[max(0, index - window) : index][::-1]
        right = ordered[index + 1 : index + 1 + window]
        return (right, left) if ordered[index].strand == "-" else (left, right)


def assess_pair(
    key_a: str,
    key_b: str,
    order_a: GeneOrder | None,
    order_b: GeneOrder | None,
    candidate_pairs: set[tuple[str, str]],
    family_of: Mapping[str, str],
    config: SyntenyConfig,
) -> SyntenyEvidence:
    """Compare the neighbourhoods of a candidate pair.

    ``score = M / min(n_a, n_b)``: M is the size of a maximum one-to-one matching between
    neighbours that are themselves ortholog candidates, n_a and n_b the numbers of
    neighbours examined. Neighbours from the pair's own family are ignored, so tandem
    duplicates cannot support themselves.
    """
    if order_a is None or order_b is None:
        return SyntenyEvidence(NOT_ASSESSABLE, note="no gene annotation for one or both species")
    if key_a not in order_a.position or key_b not in order_b.position:
        return SyntenyEvidence(NOT_ASSESSABLE, note="gene coordinates not found in the annotation")
    own = {family_of.get(key_a), family_of.get(key_b)} - {None}

    def usable(order: GeneOrder, key: str) -> list[tuple[Locus, int]]:
        sides = order.neighbors(key, config.window)
        return [
            (locus, side)
            for side, group in enumerate(sides)
            for locus in group
            if not own & {family_of.get(k) for k in locus.keys}
        ]

    near_a, near_b = usable(order_a, key_a), usable(order_b, key_b)
    n_a, n_b = len(near_a), len(near_b)
    if min(n_a, n_b) < config.min_assessable:
        return SyntenyEvidence(
            NOT_ASSESSABLE,
            assessable_a=n_a,
            assessable_b=n_b,
            note=f"fewer than {config.min_assessable} neighbouring genes with sequences",
        )
    graph: nx.Graph = nx.Graph()
    top = [("a", i) for i in range(n_a)]
    graph.add_nodes_from(top)
    for i, (locus_a, _) in enumerate(near_a):
        for j, (locus_b, _) in enumerate(near_b):
            if any((x, y) in candidate_pairs for x in locus_a.keys for y in locus_b.keys):
                graph.add_edge(("a", i), ("b", j))
    matching = nx.bipartite.maximum_matching(graph, top_nodes=top)
    matched = [(node[1], matching[node][1]) for node in top if node in matching]
    same_side = sum(near_a[i][1] == near_b[j][1] for i, j in matched)
    score = len(matched) / min(n_a, n_b)
    if len(matched) >= config.supported_min_shared and score >= config.supported_score:
        status = SUPPORTED
    else:
        status = PARTIAL if matched else NOT_CONSERVED
    return SyntenyEvidence(
        status,
        score,
        len(matched),
        same_side,
        n_a,
        n_b,
        f"{len(matched)} of {min(n_a, n_b)} neighbours matched",
    )
