"""Relationship classification, multi-species groups, paralog candidates, gene families.

The in-paralog rule follows the idea used by InParanoid (Remm, Storm & Sonnhammer 2001):
a gene a' joins the seed pair (a, b) as a co-ortholog candidate when it is more similar to
a than a is to b, which suggests a duplication after the species split. Overlapping
groups are merged as connected components, which is simpler than InParanoid's own rules.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field

import networkx as nx

from orthologfinder.config import SearchConfig
from orthologfinder.models import (
    Candidate,
    Confidence,
    Hit,
    ParalogCandidate,
    RBHResult,
    Relationship,
)
from orthologfinder.similarity import passes_thresholds

SpeciesPair = tuple[str, str]


@dataclass
class PairGroup:
    """Co-ortholog candidates between exactly two species."""

    species_a: str
    species_b: str
    members_a: list[str]
    members_b: list[str]

    @property
    def relationship(self) -> Relationship:
        many_a, many_b = len(self.members_a) > 1, len(self.members_b) > 1
        if many_a and many_b:
            return Relationship.MANY_TO_MANY
        if many_a:
            return Relationship.MANY_TO_ONE
        return Relationship.ONE_TO_MANY if many_b else Relationship.ONE_TO_ONE


@dataclass
class OrthologGroup:
    """Connected component of candidate pairs over all species.

    ``consistency`` is the fraction of cross-species member pairs that are themselves
    candidates. Below 1, the pairwise calls contradict each other somewhere.
    """

    group_id: str
    members: list[str]
    species: list[str]
    consistency: float


@dataclass
class Classification:
    candidates: list[Candidate] = field(default_factory=list)
    groups: list[OrthologGroup] = field(default_factory=list)
    pair_groups: list[PairGroup] = field(default_factory=list)
    paralogs: list[ParalogCandidate] = field(default_factory=list)


def index_hits(hits: Iterable[Hit]) -> dict[tuple[str, str], Hit]:
    return {(h.query, h.subject): h for h in hits}


def inparalogs(
    seed: str, cross_score: float, within: Mapping[str, list[Hit]], search: SearchConfig
) -> list[str]:
    """Genes of the same species that score higher against ``seed`` than its RBH partner."""
    return [
        h.subject
        for h in within.get(seed, [])
        if h.subject != seed and h.bitscore > cross_score and passes_thresholds(h, search)
    ]


def classify(
    rbh_results: list[RBHResult],
    hits_by_pair: Mapping[SpeciesPair, list[Hit]],
    species_of: Mapping[str, str],
    search: SearchConfig,
    assess_inparalogs: bool = True,
) -> Classification:
    """Build candidate pairs, relationship classes, groups and paralog candidates."""
    result = Classification()
    within: dict[str, list[Hit]] = defaultdict(list)
    for (a, b), hits in hits_by_pair.items():
        if a == b:
            for hit in hits:
                within[hit.query].append(hit)

    seeds: dict[SpeciesPair, list[RBHResult]] = defaultdict(list)
    for r in rbh_results:
        if r.is_reciprocal and r.passes_thresholds:
            seeds[r.species_a, r.species_b].append(r)
    all_edges: nx.Graph = nx.Graph()
    for (sp_a, sp_b), pair_seeds in sorted(seeds.items()):
        graph: nx.Graph = nx.Graph()
        for r in pair_seeds:
            graph.add_edge(r.seq_a, r.seq_b)
            if not assess_inparalogs or r.forward is None or r.reverse is None:
                continue
            cross = (r.forward.bitscore + r.reverse.bitscore) / 2
            for seed in (r.seq_a, r.seq_b):
                graph.add_edges_from((seed, p) for p in inparalogs(seed, cross, within, search))
        forward = index_hits(hits_by_pair.get((sp_a, sp_b), []))
        reverse = index_hits(hits_by_pair.get((sp_b, sp_a), []))
        seed_of = {(r.seq_a, r.seq_b): r for r in pair_seeds}
        for component in sorted(map(sorted, nx.connected_components(graph))):
            group = PairGroup(
                sp_a,
                sp_b,
                [m for m in component if species_of[m] == sp_a],
                [m for m in component if species_of[m] == sp_b],
            )
            result.pair_groups.append(group)
            for a in group.members_a:
                for b in group.members_b:
                    rbh = seed_of.get((a, b))
                    all_edges.add_edge(a, b)
                    result.candidates.append(
                        Candidate(
                            candidate_id="",
                            group_id="",
                            species_a=sp_a,
                            species_b=sp_b,
                            seq_a=a,
                            seq_b=b,
                            relationship=group.relationship,
                            role="seed_rbh" if rbh else "co_ortholog",
                            status=rbh.status if rbh else None,
                            confidence=rbh.confidence if rbh else Confidence.NOT_RBH,
                            forward=forward.get((a, b)),
                            reverse=reverse.get((b, a)),
                            inparalogs_assessed=assess_inparalogs,
                        )
                    )
    _number_groups(result, all_edges, species_of)
    result.paralogs = _paralogs(within, result.pair_groups, species_of, search)
    return result


def _number_groups(result: Classification, edges: nx.Graph, species_of: Mapping[str, str]) -> None:
    components = sorted(
        (sorted(c) for c in nx.connected_components(edges)), key=lambda c: (-len(c), c)
    )
    group_of: dict[str, str] = {}
    for number, members in enumerate(components, start=1):
        group_id = f"OG{number:05d}"
        counts: dict[str, int] = defaultdict(int)
        for m in members:
            group_of[m] = group_id
            counts[species_of[m]] += 1
        size = len(members)
        possible = (size * (size - 1) - sum(c * (c - 1) for c in counts.values())) // 2
        observed = edges.subgraph(members).number_of_edges()
        result.groups.append(OrthologGroup(group_id, members, sorted(counts), observed / possible))
    result.candidates.sort(
        key=lambda c: (group_of[c.seq_a], c.species_a, c.species_b, c.seq_a, c.seq_b)
    )
    for number, candidate in enumerate(result.candidates, start=1):
        candidate.candidate_id = f"C{number:06d}"
        candidate.group_id = group_of[candidate.seq_a]


def _paralogs(
    within: Mapping[str, list[Hit]],
    pair_groups: list[PairGroup],
    species_of: Mapping[str, str],
    search: SearchConfig,
) -> list[ParalogCandidate]:
    """Classify within-species homologs relative to each compared species.

    * in-paralog candidate: same co-ortholog group for at least one other species
    * out-paralog candidate: always in different groups where both could be placed
    * unresolved: no other species in which both genes could be placed
    """
    placement: dict[str, dict[str, int]] = defaultdict(dict)
    for number, group in enumerate(pair_groups):
        for m in group.members_a:
            placement[m][group.species_b] = number
        for m in group.members_b:
            placement[m][group.species_a] = number
    best: dict[tuple[str, str], Hit] = {}
    for hits in within.values():
        for hit in hits:
            if hit.query == hit.subject or not passes_thresholds(hit, search):
                continue
            pair = (min(hit.query, hit.subject), max(hit.query, hit.subject))
            if pair not in best or hit.bitscore > best[pair].bitscore:
                best[pair] = hit
    paralogs = []
    for (p, q), hit in sorted(best.items()):
        shared = sorted(placement[p].keys() & placement[q].keys())
        together = [s for s in shared if placement[p][s] == placement[q][s]]
        if together:
            category, relative = "in_paralog_candidate", together
        elif shared:
            category, relative = "out_paralog_candidate", shared
        else:
            category, relative = "unresolved_paralog_candidate", []
        cov_p, cov_q = hit.query_coverage, hit.subject_coverage
        if hit.query != p:
            cov_p, cov_q = cov_q, cov_p
        paralogs.append(
            ParalogCandidate(
                species_of[p],
                p,
                q,
                hit.pident,
                cov_p,
                cov_q,
                hit.evalue,
                hit.bitscore,
                category,
                relative,
            )
        )
    return paralogs


def gene_families(hits: Iterable[Hit], search: SearchConfig) -> list[list[str]]:
    """Single-linkage clusters over all hits passing the thresholds, largest first.

    A family contains orthologs and paralogs alike. Single linkage can chain unrelated
    proteins through shared domains; the two-sided coverage thresholds limit this.
    """
    graph: nx.Graph = nx.Graph()
    graph.add_edges_from(
        (h.query, h.subject) for h in hits if h.query != h.subject and passes_thresholds(h, search)
    )
    return sorted((sorted(c) for c in nx.connected_components(graph)), key=lambda c: (-len(c), c))
