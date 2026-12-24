# Interpreting the results

## Terms

- **Homologs** share an ancestor.
- **Orthologs** are homologs whose last common ancestor was at a speciation (Fitch 1970).
- **Paralogs** are homologs whose last common ancestor was at a duplication.
- **In-paralogs** were duplicated after the speciation in question. Together they are **co-orthologs** of the gene in
  the other species. **Out-paralogs** were duplicated before it.

Orthology is a statement about history, not about function. Orthologs can differ in function.

## Seven levels that must not be mixed up

| # | Level | Where it appears | What it does not show |
|---|---|---|---|
| 1 | Sequence similarity | `hits.tsv` | orthology, function |
| 2 | Ortholog candidate | `ortholog_candidates.tsv` | confirmed orthology |
| 3 | Paralog candidate | `paralog_candidates.tsv` | time of the duplication |
| 4 | One-to-one | `relationship` | absence of lost or missing copies |
| 5 | One-to-many | `relationship` | which copy keeps the ancestral function |
| 6 | Many-to-many | `relationship` | the order of duplications |
| 7 | Candidate with additional evidence | `evidence_level` | experimental or definitive validation |

## Evidence levels

| Value | Reading |
|---|---|
| `candidate_with_additional_evidence` | A gene tree node or conserved synteny agrees with orthology. |
| `rbh_candidate_only` | Reciprocal best hit; nothing else could be assessed or nothing agreed. |
| `similarity_based_candidate_only` | Co-ortholog candidate from similarity scores only. |
| `conflicting_evidence` | The gene tree places a duplication between the genes. Treat the pair as probably paralogous until examined. |

The level depends on the kinds of evidence, not on the score. A conflicting tree is always reported, even if synteny
agrees.

## Suggested order of inspection

1. Read the notices and the validation messages.
2. Look at the pairs with conflicting evidence and at groups with `consistency` below 1.
3. Check `reciprocal_tied` pairs. The software lists all partners and does not choose one.
4. For important genes, open the alignment and the tree. Add more species, especially an outgroup.
5. Do not read "no hit" as gene loss before checking the assembly, the annotation and the thresholds.
