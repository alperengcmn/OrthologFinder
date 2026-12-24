# Architecture

## Data flow

`pipeline.analyze` returns one plain dictionary. It is written as `results.json`, and the tables, figures and
reports are made from that dictionary alone. `orthologfinder report` can therefore rebuild every output without
repeating the analysis, and the analysis code knows nothing about plotting or HTML.

```mermaid
flowchart LR
    CLI[cli] --> P[pipeline]
    P --> I[parser, metadata, validation, preprocessing, sequence_stats]
    P --> S[blast, similarity]
    P --> R[rbh, classification]
    P --> E[alignment, conservation, phylogeny, synteny]
    P --> C[scoring]
    P --> J[(results.json)]
    J --> V[visualization]
    J --> O[reporting]
    CLI --> V
    CLI --> O
```

## Modules

| Module | Task |
|---|---|
| `models` | Data classes and enumerations shared by all modules |
| `errors` | Exceptions, each with its exit code |
| `config` | Defaults, YAML loading, overrides, range checks |
| `parser` | FASTA reading and writing |
| `validation` | IUPAC alphabets, duplicates, molecule type detection |
| `metadata` | Mapping of files or identifiers to species |
| `preprocessing` | Logged normalisation, isoform selection |
| `sequence_stats` | Length, GC, composition, ambiguity |
| `blast` | BLAST+ databases, searches, output parser |
| `similarity` | Search interface, HSP merging, coverage, built-in engine |
| `rbh` | Best hits, ties, reciprocity, confidence |
| `classification` | Relationship classes, groups, paralogs, families |
| `alignment` | MAFFT and alignment validation |
| `conservation` | Column scores, gaps, identity, clusters |
| `phylogeny` | FastTree, Newick, species-overlap test |
| `synteny` | GFF3 and neighbourhood comparison |
| `scoring` | Evidence components, composite score, sensitivity |
| `pipeline` | Order of the steps, result dictionary |
| `visualization` | Ten figures |
| `reporting` | HTML, Markdown, JSON, TSV |
| `utils` | External programs, files, checksums |
| `cli` | Commands and messages |

## Differences from the original plan

- `templates/` and the default configuration are inside the package. Files next to the package would be missing
  after `pip install`.
- `statistics.py` is called `sequence_stats.py`, so that it cannot be confused with the standard library.
- `pipeline.py`, `models.py` and `errors.py` were added to keep the CLI thin and the modules independent.
- scikit-learn is not a dependency. Clustering needs only average linkage, which SciPy provides.

## Adding a search engine

A backend is any object that satisfies `similarity.SimilarityBackend`:

```python
class MyBackend:
    name = "my engine"
    version = "1.0"

    def search(self, queries, subjects, label="search"):
        """Return a list of models.HSP. Use record.key as the identifier."""
        ...
```

Return it from `pipeline.make_backend` for a new value of `search.engine`. HSP merging, coverage, thresholds, RBH
and all later steps work unchanged. Scores must be comparable within one search direction.

## Identifiers

Each sequence receives an internal key such as `SEQ0000001`. Only keys are passed to external programs, because
BLAST+ interprets characters like `|`, and Newick reserves several others. The key is listed in
`tables/sequences.tsv` and is needed only to read the raw files in `blast/`.
