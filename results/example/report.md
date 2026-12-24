# Ortholog candidate analysis

Generated 2026-12-24T20:45:52+00:00 by OrthologFinder 1.0.0.

## Executive summary

110 protein sequences from 4 species were compared.

- 164 cross-species candidate pairs form 26 groups. All of them are computational candidates; none is experimentally validated.
- 160 pairs: candidate supported by a gene tree node or by conserved synteny, in addition to similarity.
- 3 pairs: reciprocal best hit without additional evolutionary evidence.
- 1 pair: the gene tree suggests that the pair is paralogous.
- 1 group with internal inconsistency: some members are not candidates of each other. Hidden paralogy, fragments or fast evolution are possible reasons; inspect such groups before using them.
- 6 reciprocal best hit pairs with tied scores. All tied partners are listed, because the scores cannot decide between them.
- 3 reciprocal best hits not accepted, because identity or coverage is below the thresholds.

All results are computational candidates. Sequence similarity and reciprocal best hits suggest orthology but do not prove it.

## Methods

- **Search:** NCBI BLAST+ blastp (blastp: 2.12.0+); E-value <= 1e-05, identity >= 30.0 %, query coverage >= 70.0 %, subject coverage >= 70.0 %, max_target_seqs 50. Coverage is the union of aligned intervals divided by the full sequence length.
- **Reciprocal best hits:** highest bit score in both directions, tie tolerance 0.0 bits. Ties are kept. Thresholds are applied after the best hits have been determined.
- **Classification:** a gene joins a reciprocal pair as a co-ortholog candidate when it is more similar to its own species' member than the pair members are to each other.
- **Alignment:** MAFFT, one alignment per gene family.
- **Gene trees:** species-overlap test, midpoint rooting.
- **Synteny:** window of 5 genes on each side.
- **Score:** weighted mean of the available evidence components. Weights are conventions, not biological standards.

## Results

### Species

| Species | Assigned from | Sequences | Median length | Ambiguous residues (%) |
|---|---|---:|---:|---:|
| *Exemplum alpha* | metadata (file) | 29 | 286 | 0.00 |
| *Exemplum beta* | metadata (file) | 28 | 284 | 0.00 |
| *Exemplum delta* | metadata (file) | 27 | 282 | 0.00 |
| *Exemplum gamma* | metadata (file) | 26 | 280 | 0.00 |

Validation: 0 errors, 1 warnings.

### Relationship classes

| Class | Groups over all species pairs |
|---|---:|
| one-to-one | 140 |
| one-to-many | 1 |
| many-to-one | 9 |
| many-to-many | 1 |

### Evidence levels

| Level | Candidate pairs |
|---|---:|
| candidate with additional evidence | 160 |
| rbh candidate only | 3 |
| similarity based candidate only | 0 |
| conflicting evidence | 1 |

### Reciprocal best hit outcomes

| Outcome | Best-hit pairs |
|---|---:|
| not reciprocal | 14 |
| reciprocal tied | 6 |
| reciprocal unique | 151 |

### Candidate table

The 25 highest scores of 164 are shown. The complete list is in `tables/ortholog_candidates.tsv`.

| Group | Sequence A | Sequence B | Identity (%) | Cov. A (%) | Cov. B (%) | E-value | Relationship | Score | Evidence |
|---|---|---|---:|---:|---:|---:|---|---:|---|
| OG00003 | alp_F13p2 | bet_F13 | 76.6 | 100.0 | 100.0 | 2.4e-177 | many-to-one | 0.979 | candidate with additional evidence |
| OG00024 | alp_F26 | bet_F26 | 77.9 | 100.0 | 100.0 | 5.1e-159 | one-to-one | 0.975 | candidate with additional evidence |
| OG00023 | alp_F25 | bet_F25 | 75.1 | 100.0 | 100.0 | 3.2e-122 | one-to-one | 0.972 | candidate with additional evidence |
| OG00021 | alp_F23 | bet_F23 | 74.6 | 100.0 | 100.0 | 0 | one-to-one | 0.972 | candidate with additional evidence |
| OG00022 | alp_F24 | bet_F24 | 74.0 | 100.0 | 100.0 | 0 | one-to-one | 0.971 | candidate with additional evidence |
| OG00003 | alp_F13p2 | gam_F13 | 66.2 | 100.0 | 100.0 | 4.7e-152 | many-to-one | 0.969 | candidate with additional evidence |
| OG00003 | bet_F13 | gam_F13 | 64.6 | 100.0 | 100.0 | 5.3e-146 | one-to-one | 0.968 | candidate with additional evidence |
| OG00006 | bet_F02 | gam_F02 | 71.6 | 100.0 | 100.0 | 4.1e-118 | one-to-one | 0.967 | candidate with additional evidence |
| OG00007 | alp_F03 | gam_F03 | 71.5 | 99.3 | 99.3 | 2.6e-153 | one-to-one | 0.965 | candidate with additional evidence |
| OG00004 | del_F17 | gam_F17 | 59.9 | 100.0 | 100.0 | 9.1e-115 | one-to-one | 0.964 | candidate with additional evidence |
| OG00005 | bet_F01 | gam_F01 | 66.9 | 100.0 | 100.0 | 2.2e-130 | one-to-one | 0.963 | candidate with additional evidence |
| OG00024 | bet_F26 | gam_F26 | 67.3 | 100.0 | 100.0 | 1.0e-132 | one-to-one | 0.963 | candidate with additional evidence |
| OG00002 | alp_F14p1 | bet_F14p2 | 79.5 | 100.0 | 100.0 | 0 | many-to-many | 0.961 | candidate with additional evidence |
| OG00022 | bet_F24 | gam_F24 | 64.0 | 100.0 | 100.0 | 4.3e-170 | one-to-one | 0.960 | candidate with additional evidence |
| OG00003 | alp_F13p2 | del_F13 | 58.1 | 99.1 | 99.1 | 4.3e-124 | many-to-one | 0.960 | candidate with additional evidence |
| OG00002 | alp_F14p1 | del_F14 | 56.8 | 100.0 | 100.0 | 2.6e-146 | many-to-one | 0.959 | candidate with additional evidence |
| OG00023 | alp_F25 | gam_F25 | 65.2 | 100.0 | 100.0 | 1.3e-98 | one-to-one | 0.959 | candidate with additional evidence |
| OG00024 | alp_F26 | gam_F26 | 69.1 | 98.2 | 96.8 | 9.0e-135 | one-to-one | 0.958 | candidate with additional evidence |
| OG00021 | alp_F23 | gam_F23 | 63.6 | 100.0 | 100.0 | 1.2e-167 | one-to-one | 0.958 | candidate with additional evidence |
| OG00021 | bet_F23 | gam_F23 | 63.4 | 100.0 | 100.0 | 4.6e-163 | one-to-one | 0.958 | candidate with additional evidence |
| OG00022 | alp_F24 | gam_F24 | 62.1 | 100.0 | 100.0 | 1.1e-169 | one-to-one | 0.958 | candidate with additional evidence |
| OG00003 | bet_F13 | del_F13 | 54.8 | 99.4 | 99.4 | 7.9e-112 | one-to-one | 0.957 | candidate with additional evidence |
| OG00007 | del_F03 | gam_F03 | 61.6 | 99.6 | 99.6 | 2.5e-125 | one-to-one | 0.957 | candidate with additional evidence |
| OG00003 | del_F13 | gam_F13 | 55.1 | 98.8 | 98.8 | 9.7e-113 | one-to-one | 0.956 | candidate with additional evidence |
| OG00023 | bet_F25 | gam_F25 | 64.2 | 98.6 | 98.6 | 4.1e-92 | one-to-one | 0.955 | candidate with additional evidence |

### Pairs with conflicting evidence

| Sequence A | Sequence B | Group | Identity (%) | Gene tree | Synteny |
|---|---|---|---:|---|---|
| alp_F16a | bet_F16b | OG00001 | 41.4 | both lineages contain Exemplum delta, Exemplum gamma; common ancestor is the root (midpoint rooting) | not conserved |

### Figures

**Sequence identity heatmap.** Mean percentage identity of the candidate pairs in each group. Empty cells have no candidate pair for that species pair.

![Sequence identity heatmap](figures/identity_heatmap.png)

**Ortholog candidate network.** Each point is a sequence. Edges join candidate pairs; a dashed red edge marks a pair whose gene tree suggests a duplication, i.e. paralogy.

![Ortholog candidate network](figures/candidate_network.png)

**Species comparison matrix.** Number of candidate relationship groups for each species pair.

![Species comparison matrix](figures/species_matrix.png)

**Query versus subject coverage.** Coverage is calculated separately for query and subject from the union of aligned intervals. Points far from the diagonal indicate fragments or partial matches.

![Query versus subject coverage](figures/coverage.png)

**E-value distribution.** Hits between species, both search directions.

![E-value distribution](figures/evalue_distribution.png)

**Bit score distribution.** Hits between species, both search directions.

![Bit score distribution](figures/bitscore_distribution.png)

**Relationship classification.** Classes of the co-ortholog candidate groups. They are computational candidates, not confirmed orthology relationships.

![Relationship classification](figures/relationship_classes.png)

**Alignment conservation profile.** Gap-weighted Shannon conservation for the group that covers most species.

![Alignment conservation profile](figures/conservation_profile.png)

**Gene family comparison.** Copy number of each similarity-based gene family. A zero means that no homolog passed the thresholds, which is not proof of gene loss.

![Gene family comparison](figures/gene_families.png)

**Gene tree.** Values at the nodes are the branch supports given by the tree source. A gene tree is not a species tree, and its root position is an assumption.

![Gene tree](figures/gene_tree.png)

## Interpretation

- **candidate with additional evidence**: candidate supported by a gene tree node or by conserved synteny, in addition to similarity
- **rbh candidate only**: reciprocal best hit without additional evolutionary evidence
- **similarity based candidate only**: co-ortholog candidate derived from similarity scores, without additional evidence
- **conflicting evidence**: the gene tree suggests that the pair is paralogous

The composite score orders candidates by the amount and agreement of evidence. It is not a probability of orthology.

## Limitations

- Reciprocal best hits are a heuristic. Reciprocal loss of different gene copies makes paralogs look like one-to-one orthologs, and recent duplications hide true co-orthologs.
- Genes missing from an assembly or annotation cannot be found. The absence of a hit is not evidence of gene loss.
- Unequal evolutionary rates can make a paralog the best hit instead of the true ortholog.
- Fragmented gene models and proteins with shared domains can pass or fail the coverage thresholds for reasons unrelated to orthology.
- Several isoforms per gene mimic recent duplications. Supply one sequence per gene, or gene_id metadata together with the longest-isoform option.
- Gene trees depend on the alignment, the model, the sampled copies and the root position. A gene tree is not a species tree.
- Synteny decays with divergence. Missing synteny does not refute orthology, and synteny support uses neighbouring candidates that come from the same similarity search.
- Score weights and thresholds are configurable conventions. The composite score is not a probability, and identity, E-value and coverage are correlated.

## References

1. Fitch WM (1970) Distinguishing homologous from analogous proteins. Systematic Zoology 19:99-113. https://doi.org/10.2307/2412448
2. Koonin EV (2005) Orthologs, paralogs, and evolutionary genomics. Annual Review of Genetics 39:309-338. https://doi.org/10.1146/annurev.genet.39.073003.114725
3. Camacho C et al. (2009) BLAST+: architecture and applications. BMC Bioinformatics 10:421. https://doi.org/10.1186/1471-2105-10-421
4. Moreno-Hagelsieb G, Latimer K (2008) Choosing BLAST options for better detection of orthologs as reciprocal best hits. Bioinformatics 24:319-324. https://doi.org/10.1093/bioinformatics/btm585
5. Dalquen DA, Dessimoz C (2013) Bidirectional best hits miss many orthologs in duplication-rich clades such as plants and animals. Genome Biology and Evolution 5:1800-1806. https://doi.org/10.1093/gbe/evt132
6. Remm M, Storm CEV, Sonnhammer ELL (2001) Automatic clustering of orthologs and in-paralogs from pairwise species comparisons. Journal of Molecular Biology 314:1041-1052. https://doi.org/10.1006/jmbi.2000.5197
7. Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software version 7. Molecular Biology and Evolution 30:772-780. https://doi.org/10.1093/molbev/mst010
8. Capra JA, Singh M (2007) Predicting functionally important residues from sequence conservation. Bioinformatics 23:1875-1882. https://doi.org/10.1093/bioinformatics/btm270
9. Price MN, Dehal PS, Arkin AP (2010) FastTree 2 - approximately maximum-likelihood trees for large alignments. PLoS ONE 5:e9490. https://doi.org/10.1371/journal.pone.0009490
10. Huerta-Cepas J et al. (2007) The human phylome. Genome Biology 8:R109. https://doi.org/10.1186/gb-2007-8-6-r109
11. Cock PJA et al. (2009) Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics 25:1422-1423. https://doi.org/10.1093/bioinformatics/btp163
