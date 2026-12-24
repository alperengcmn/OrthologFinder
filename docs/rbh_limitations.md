# Limits of reciprocal best hits

RBH asks which genes are most similar. Orthology asks which genes were separated by a speciation. The answers often
agree, but not always.

| Situation | Effect on RBH | What OrthologFinder reports |
|---|---|---|
| Duplication after the split | Only one of several co-orthologs is found | within-species search adds co-ortholog candidates |
| Identical or almost identical copies | The best hit is arbitrary | all tied partners, confidence `low` |
| Reciprocal loss of different copies | Paralogs become a perfect one-to-one RBH | visible only through a third species, a gene tree or synteny |
| Incomplete assembly or annotation | A missing gene makes a paralog the best hit | cannot be detected from the sequences alone |
| Truncated gene model | Low coverage, wrong best hit | separate query and subject coverage, `below_threshold` |
| Unequal evolutionary rates | A slow paralog scores higher than a fast ortholog | partly visible through group consistency and gene trees |
| Shared domains, gene fusion | High local similarity without common origin of the whole gene | two-sided coverage thresholds |
| Several isoforms per gene | Isoforms look like recent duplicates | warning; `--longest-isoform` with `gene_id` metadata |
| Horizontal transfer | The best hit does not follow the species history | not detected |

Dalquen and Dessimoz (2013) reported that up to 60 % of orthologous relations are missed by bidirectional best hits
in duplication-rich groups such as plants and animals.

## Worked example from the test data

Family F16 of the synthetic data was duplicated before the four species split. Species alpha kept copy *a* and lost
*b*; beta kept *b* and lost *a*; gamma and delta kept both.

- `alp_F16a` and `bet_F16b` are reciprocal best hits with 41 % identity, 99 % coverage and confidence `high`.
- They are paralogs by construction.
- The gene tree shows gamma and delta on both sides of their common ancestor: `duplication_consistent`.
- Their neighbourhoods share no genes: `not_conserved`.
- The group has a consistency of 0.54, and the pair is reported as `conflicting_evidence`.

With only alpha and beta in the analysis, and no tree or annotation, nothing would reveal the mistake. The test
`test_basic_run_without_external_programs` documents exactly that.
