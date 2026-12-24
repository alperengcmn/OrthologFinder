# Methodology

## 1. Input

Species come from the metadata table, by `sequence_id` first and by `file` second. If neither applies, an
organism that is named explicitly in the FASTA header (`[Homo sapiens]` or `[organism=Homo sapiens]`) is used and
reported with a warning. File names are used only with `--species-from-filename`. Identifiers such as
`TP53_HUMAN` are never interpreted.

| Check | Result |
|---|---|
| Empty sequence, invalid character, internal stop codon, gap character | error |
| Duplicate identifier within a species | error |
| Species missing | error |
| Same identifier in several species | warning |
| Identical sequences within a species | warning, because they cause tied best hits |
| Ambiguity codes (`N`, `R`, `Y` ...; `X`, `B`, `Z`, `J`) | warning with percentage |

Selenocysteine (`U`) and pyrrolysine (`O`) are valid residues. Normalisation converts lower case to upper case,
removes one terminal `*` from proteins, and converts U to T in RNA for the search. Every change is logged.

## 2. Similarity search

Each species is searched against every other species in both directions and against itself. Default BLAST+
options are `-evalue 1e-5 -max_target_seqs 50 -seg yes -soft_masking true -use_sw_tback`. Soft masking and
Smith-Waterman traceback gave the highest numbers of detected orthologs in the comparison by Moreno-Hagelsieb and
Latimer (2008).

**Threads.** BLAST+ 2.12.0 returned different results from run to run when `-use_sw_tback` was combined with
`-num_threads 2`, and some HSPs were missing. Single-threaded output was stable and identical to searching each
query alone. OrthologFinder therefore splits the queries over single-threaded processes when this option is on.

**HSP merging.** All HSPs of a query-subject pair are combined. For nucleotides, only HSPs on the strand of the
best HSP are used.

- Bit score and E-value: best HSP.
- Identity: mean of the HSP identities, weighted by alignment length.
- Query coverage: `100 × |union of the aligned query intervals| / query length`.
- Subject coverage: the same for the subject.

Coverage is not alignment length divided by sequence length. The alignment length includes gap columns, and
overlapping HSPs would be counted twice. The order of HSPs along the sequences is not checked.

**Built-in engine.** Without BLAST+, exact Smith-Waterman alignments are calculated with Biopython.

| | Scoring | λ | K |
|---|---|---:|---:|
| Protein | BLOSUM62, gap open 11, extend 1 | 0.267 | 0.041 |
| Nucleotide | +2 / −3, gap open 5, extend 2 | 0.625 | 0.410 |

`bits = (λ × raw − ln K) / ln 2` and `E = m × n × 2^(−bits)`, where m is the query length and n the total length of
the subject set. The parameters are those printed by BLAST+ for the same scoring systems. Length and composition
corrections are not applied, so the E-values are approximate.

## 3. Reciprocal best hits

1. For each query, find the highest bit score. All subjects within `tie_tolerance_bits` of it are best hits.
2. A pair is reciprocal when each sequence is among the best hits of the other.
3. Apply the identity and coverage thresholds to both directions of the pair.

Thresholds are applied after step 1 on purpose. If a best hit were removed first, the second best hit would take
its place and could form a false pair. The E-value limit is part of the search and applies before step 1.

| Status | Meaning |
|---|---|
| `reciprocal_unique` | each is the only best hit of the other |
| `reciprocal_tied` | reciprocal, but at least one side has several equally good hits |
| `not_reciprocal` | the partner has a better hit |
| `no_return_hit` | the partner has no hit back within the E-value limit |

| Confidence | Criteria (defaults) |
|---|---|
| `high` | unique, thresholds passed, identity ≥ 40 %, all coverages ≥ 80 %, E ≤ 1e-20, second-best/best bit score ≤ 0.9 |
| `moderate` | unique, thresholds passed, at least one criterion for `high` failed (the reason is listed) |
| `low` | tied, thresholds passed |
| `below_threshold` | reciprocal, but identity or coverage too low |
| `not_rbh` | not reciprocal |

These categories describe the RBH call. They are not probabilities of orthology.

## 4. Relationship classification

For each species pair, accepted RBH pairs are seeds. A gene a′ joins the seed (a, b) when

`bits(a, a′) > mean(bits(a→b), bits(b→a))`

and the hit a–a′ passes the thresholds. This means that a′ is closer to a than a is to b, as expected for a
duplication after the species split. The idea is taken from InParanoid (Remm et al. 2001). Overlapping groups are
merged as connected components, which is simpler than the rules of InParanoid.

The class follows from the group size on both sides. Classes from similarity scores are candidates; unequal
evolutionary rates can make them wrong.

**Paralog candidates** are within-species hits that pass the thresholds:

- *in-paralog candidate*: both genes are in the same group relative to at least one other species
- *out-paralog candidate*: the genes are in different groups in every species where both could be placed
- *unresolved*: no species allows a decision

**Ortholog groups** are connected components of candidate pairs over all species. `consistency` is the number of
candidate pairs divided by the number of possible cross-species pairs. A value below 1 means that the pairwise
results disagree.

**Gene families** are single-linkage clusters of all hits that pass the thresholds. They contain orthologs and
paralogs.

## 5. Alignment and conservation

One MAFFT alignment is made per gene family. The output is accepted only if its ungapped rows equal the input.
Group alignments are taken from the family alignment without all-gap columns.

`C = (1 − H / log2(min(K, N))) × n / N`

H is the Shannon entropy of the n unambiguous residues of a column, N the number of sequences and K the alphabet
size (20 or 4). Capra and Singh (2007) compare entropy scores of this kind with alternatives. With few sequences, C has few
possible values, and sequences are not weighted for redundancy.

## 6. Gene trees

FastTree uses the LG model for proteins and GTR for nucleotides. A user tree replaces it for each family whose
members are all among its tips. The tree is midpoint-rooted by default.

The last common ancestor of a candidate pair is examined with the species-overlap test (Huerta-Cepas et al. 2007):

| Status | Condition |
|---|---|
| `duplication_consistent` | the two lineages share at least one species |
| `speciation_consistent` | they share none |
| `unresolved` | support below 0.7, multifurcation, or no branch lengths |
| `uninformative` | every species has one copy, so the test could not detect a duplication |
| `not_assessed` | fewer than three sequences, or no tree |

`uninformative` is kept apart because a single-copy tree always passes the test. Counting it as support would
reward missing data.

## 7. Synteny

Genes are ordered by position on each contig. Only genes with a sequence in the data set are used. The five nearest
genes on each side are compared; a neighbour counts as shared when it is a candidate partner of a neighbour in the
other species, with one-to-one matching. Members of the pair's own gene family are ignored.

`score = shared neighbours / min(neighbours in A, neighbours in B)`

| Status | Condition (defaults) |
|---|---|
| `supported` | at least 2 shared neighbours and score ≥ 0.5 |
| `partial` | at least 1 shared neighbour |
| `not_conserved` | none |
| `not_assessable` | no annotation, gene not found, or fewer than 2 usable neighbours |

Shared neighbours come from the same similarity search, so synteny is not fully independent evidence.
