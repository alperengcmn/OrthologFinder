# Scoring methodology

## Four things that are kept apart

1. **Raw measurements**: identity, coverage, E-value, bit score, neighbour counts, branch support.
2. **Evidence categories**: reciprocal status, tree status, synteny status, evidence level.
3. **Composite score**: a number for sorting, defined below.
4. **Biological interpretation**: made by a person who looks at all of them.

## Components

All components are between 0 and 1.

| Component | Definition | Weight |
|---|---|---:|
| `identity` | mean of percent identity over both directions / 100 | 1 |
| `query_coverage` | mean coverage of sequence A over both directions / 100 | 1 |
| `subject_coverage` | mean coverage of sequence B over both directions / 100 | 1 |
| `evalue` | `min(1, max(0, −log10(E) / 50))` with the larger E of both directions; 1 if E is printed as 0 | 1 |
| `reciprocity` | unique RBH 1, tied RBH 0.5, otherwise 0 | 2 |
| `alignment_quality` | family alignment columns with both residues / columns with at least one of the two | 1 |
| `phylogeny` | speciation-consistent 1, duplication-consistent 0, otherwise missing | 2 |
| `synteny` | shared neighbours / smaller number of neighbours, otherwise missing | 2 |

## Composite

$$S = \frac{\sum_{i \in A} w_i x_i}{\sum_{i \in A} w_i} \qquad\qquad
\text{completeness} = \frac{\sum_{i \in A} w_i}{\sum_i w_i}$$

A is the set of components that could be measured. Missing evidence is left out and does not count as zero; the
completeness shows how much is missing. Compare scores only when their completeness is similar.

Bands: `strong` from 0.8, `moderate` from 0.6, `weak` below.

### Example

Identity 0.70, coverages 0.95 and 0.90, E-value 1e-40 (0.80), unique RBH (1), alignment quality 0.90, no tree, no
synteny:

`S = (0.70 + 0.95 + 0.90 + 0.80 + 2 × 1 + 0.90) / 7 = 0.893`, `completeness = 7 / 11 = 0.636`

## Assumptions

- The weights are conventions of this software. No calibration against curated orthologs has been made.
- The score is not a probability.
- Identity, E-value and coverage are correlated, so similarity is counted several times.
- The E-value depends on sequence length and database size.
- Co-ortholog candidates that are not RBH pairs lose the reciprocity points by definition. A lower score does not mean
  that they are worse co-orthologs.
- Synteny decreases with divergence. For distant species, consider a lower weight.

## Sensitivity analysis

Each run repeats the scoring with every weight multiplied by 0.5 and 1.5, and with 200 random weight vectors (uniform
over the simplex, fixed seed). `tables/score_sensitivity.tsv` lists the rank correlation with the default weights,
the largest score change and the percentage of candidates that change their band. If conclusions change under
moderate changes of the weights, base them on the evidence categories and not on the score.

## Changing the weights

```yaml
scoring:
  weights:
    synteny: 0        # ignore a component
    phylogeny: 3
  strong_band: 0.85
```
