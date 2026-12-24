# OrthologFinder

**Comparative genomics and ortholog candidate detection toolkit**

OrthologFinder compares the genes of two or more species and finds candidates for orthology. It starts with
reciprocal best hits (RBH) and then collects further evidence: gene duplications, gene trees and conserved gene
order. For each candidate pair it reports what was measured, what agrees, what conflicts and what is missing.

![HTML report](docs/images/report_preview.png)

> **Results are candidates.** Similar sequences are not necessarily orthologs, and a reciprocal best hit is a
> heuristic. OrthologFinder never reports a pair as confirmed.

## Contents

- **Start:** [Description](#description) · [Motivation](#scientific-motivation) · [Features](#key-features) ·
  [Input](#supported-input-formats) · [Installation](#installation) · [Usage](#usage) · [CLI](#command-line-reference)
- **Methods:** [Preprocessing](#sequence-preprocessing) · [BLAST](#blast-methodology) ·
  [RBH](#reciprocal-best-hits) · [Classification](#orthology-classification) ·
  [Alignment](#multiple-sequence-alignment) · [Gene trees](#evolutionary-evidence) · [Synteny](#synteny-evidence) ·
  [Scoring](#candidate-scoring)
- **Results:** [Gallery](#visualization-gallery) · [Report](#html-report) · [Example](#example-results) ·
  [Interpretation](#scientific-interpretation) · [Limitations](#limitations)
- **Project:** [Architecture](#architecture) · [Configuration](#configuration) · [Reproducibility](#reproducibility) ·
  [Testing](#testing) · [Structure](#project-structure) · [Dependencies](#dependencies) · [Citation](#citation) ·
  [License](#license) · [Contributing](#contributing) · [Roadmap](#roadmap) · [Author](#author) ·
  [References](#references)

## Description

The input is one FASTA file per species, or files with sequences of several species, and a small table that names the
species. The output is an HTML report, a Markdown report, a JSON file with all results, TSV tables, ten figures,
alignments and gene trees.

BLAST+, MAFFT and FastTree are optional. Without them, a built-in aligner replaces BLAST+ for small data sets, and
alignments and gene trees are left out and reported as missing.

## Scientific motivation

Orthologs are genes separated by a speciation; paralogs are genes separated by a duplication (Fitch 1970). The
difference matters for species trees, for the transfer of annotations and for studies of selection.

RBH is popular because it is simple. It asks which genes are most similar, though, and not which event separated them.

| What happened | What RBH shows |
|---|---|
| One gene was duplicated recently in one species | only one of several co-orthologs |
| Two species lost different copies of an old duplicate | a perfect one-to-one pair of **paralogs** |
| A gene is missing in the assembly | the next best paralog as partner |
| Two copies are identical | an arbitrary choice |

OrthologFinder keeps the simple method and shows where it is weak.
More in [docs/rbh_limitations.md](docs/rbh_limitations.md).

## Key features

- **Validation first.** IUPAC alphabets, duplicates, empty and ambiguous sequences. Species are never guessed from
  identifiers.
- **Correct coverage.** Query and subject coverage are calculated separately from the union of aligned intervals.
- **Ties stay ties.** Equally good hits are all reported.
- **Relationship classes.** One-to-one, one-to-many, many-to-one and many-to-many, with in-paralog and out-paralog
  candidates.
- **Additional evidence.** Species-overlap test on gene trees, and gene order from GFF3 files.
- **Transparent score.** Documented formulas, configurable weights, completeness value, sensitivity analysis.
- **Honest gaps.** Evidence that could not be assessed is reported as missing and does not count as zero.
- **Complete record.** Versions, parameters, commands and checksums of the input files are stored with the results.

## Supported input formats

| Input | Formats | Required |
|---|---|---|
| Protein or nucleotide sequences | `.fasta`, `.fa`, `.faa`, `.fna`, each also as `.gz` | yes |
| Species metadata | `.csv`, `.tsv` | recommended |
| Gene annotation | GFF3, also `.gz` | for synteny |
| Gene trees | Newick | no |

The metadata table connects files or single sequences with species:

```csv
file,species,gff
human.faa,Homo sapiens,human.gff3
mouse.faa,Mus musculus,mouse.gff3
```

| Column | Meaning |
|---|---|
| `species` | species name (required) |
| `file` | FASTA file name; applies to all its sequences |
| `sequence_id` | single sequence; takes precedence over `file` |
| `gene_id` | gene of the sequence, used with `--longest-isoform` |
| `gff` | annotation file, relative to the table |
| other columns | kept as species information |

Without metadata, organism names in NCBI-style headers (`[Homo sapiens]`) are used and reported with a warning.

**Use one protein per gene.** Several isoforms look like recent duplicates.

## Architecture

```mermaid
flowchart TB
    subgraph Input
        F[FASTA] --> P[Parsing and validation]
        M[Species metadata] --> P
    end
    subgraph Core
        P --> S[Similarity search]
        S --> R[Reciprocal best hits]
        R --> C[Relationship classification]
    end
    subgraph Evidence [Optional evidence]
        A[Alignment and conservation]
        T[Gene trees]
        Y[Synteny]
    end
    C --> A --> T
    C --> Y
    A --> E[Evidence scoring]
    T --> E
    Y --> E
    E --> J[(results.json)]
    J --> H[Reports]
    J --> V[Figures]
    J --> B[Tables]
```

Figures and reports are made only from `results.json`. They can be rebuilt without repeating the analysis. Details are
in [docs/architecture.md](docs/architecture.md).

### Workflow for one pair of species

```mermaid
flowchart LR
    AB[Search A in B] --> BH[Best hits, ties kept]
    BA[Search B in A] --> BH
    BH --> Q{Reciprocal?}
    Q -- no --> N[Reported with reason]
    Q -- yes --> TH{Identity and coverage}
    TH -- too low --> L[Below threshold]
    TH -- passed --> SD[Seed pair]
    AA[Search within A and B] --> IP[Add in-paralogs]
    SD --> IP --> CL[1:1, 1:n, n:1, n:n candidate]
```

## Installation

Python 3.11 or newer is required. Download or clone the repository and open a terminal in its directory.

### Conda installation

This installs OrthologFinder and all optional programs:

```bash
conda env create -f environment.yml
conda activate orthologfinder
orthologfinder tools
```

### pip installation

```bash
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
python -m pip install .
orthologfinder --version
```

### BLAST+ installation

| System | Command |
|---|---|
| Conda (Linux, macOS including Apple Silicon) | `conda install -c conda-forge -c bioconda blast` |
| Homebrew (macOS) | `brew install blast` |
| Debian, Ubuntu | `sudo apt install ncbi-blast+` |
| Windows | installer from the [NCBI download page](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html) |

### MAFFT installation

| System | Command |
|---|---|
| Conda | `conda install -c conda-forge mafft` |
| Homebrew | `brew install mafft` |
| Debian, Ubuntu | `sudo apt install mafft` |
| Windows | see the [MAFFT website](https://mafft.cbrc.jp/alignment/software/) |

FastTree: `conda install -c conda-forge -c bioconda fasttree`, `brew install fasttree` or `sudo apt install fasttree`.

**What was tested.** The pip installation and the apt packages were tested on Linux x86-64 with Python 3.11, 3.12 and
3.13. For Conda, only the availability of the packages for Linux and Apple Silicon was checked. Homebrew, macOS and
Windows were not tested by hand; the CI workflow includes unit tests for both systems.

## Usage

Run the example that comes with the repository:

```bash
orthologfinder analyze \
  --input data/example_sequences \
  --metadata data/example_metadata/species_metadata.csv \
  --output results/my_example \
  --method rbh \
  --identity 30 \
  --coverage 70 \
  --evalue 1e-5
```

Then open `results/my_example/report.html`.

```bash
# Check the input first
orthologfinder validate --input data/example_sequences --metadata data/example_metadata/species_metadata.csv

# Coding sequences instead of proteins
orthologfinder analyze -i data/example_cds -m data/example_metadata/cds_metadata.csv -o results/cds

# Only reciprocal best hits, as a table
orthologfinder rbh -i data/example_sequences -m data/example_metadata/species_metadata.csv -o results/rbh.tsv

# One file against another
orthologfinder blast -q data/example_sequences/alpha.faa -s data/example_sequences/beta.faa -o results/hits.tsv

# Alignment with conservation profile, then a gene tree
orthologfinder align -i data/example_sequences/alpha.faa -o results/alignment
orthologfinder tree -i results/alignment/alignment.fasta -o results/tree.nwk

# Rebuild figures and reports
orthologfinder report -i results/my_example
```

The `align` example only shows the command. A meaningful alignment needs homologous sequences, for example one group from
`results/example/alignments/`.

### Output

| Path | Content |
|---|---|
| `report.html`, `report.md` | reports |
| `results.json` | all results, configuration and metadata |
| `tables/ortholog_candidates.tsv` | candidate pairs with measurements, classes, evidence and score |
| `tables/reciprocal_best_hits.tsv` | all best-hit pairs, including rejected ones, with reasons |
| `tables/ortholog_groups.tsv`, `gene_families.tsv`, `paralog_candidates.tsv` | groups, families, paralogs |
| `figures/` | ten figures as PNG (300 dpi) and SVG |
| `alignments/`, `trees/`, `blast/` | alignments with conservation tables, Newick trees, raw BLAST output |

## Command line reference

| Command | Task |
|---|---|
| `analyze` | complete workflow |
| `validate` | check sequences and metadata |
| `blast` | search one FASTA file against another (`blastp`, `blastn`, `blastx`) |
| `rbh` | reciprocal best hits only |
| `align` | MAFFT alignment and conservation; `--aligned` for existing alignments |
| `tree` | FastTree tree from an alignment, or check and root a Newick tree |
| `report` | rebuild tables, figures and reports from `results.json` |
| `config` | print the default configuration |
| `tools` | show the installed optional programs |

Main options of `analyze`:

| Option | Default | Meaning |
|---|---|---|
| `--input`, `-i` | required | FASTA file or directory |
| `--metadata`, `-m` | none | species table |
| `--output`, `-o` | `results` | output directory |
| `--config`, `-c` | none | YAML file |
| `--method` | `rbh` | `rbh`, or `rbh-only` without in-paralog assessment |
| `--engine` | `auto` | `auto`, `blast` or `builtin` |
| `--identity` | 30 | minimum identity (%) |
| `--coverage` | 70 | minimum query and subject coverage (%) |
| `--query-coverage`, `--subject-coverage` | as `--coverage` | separate limits |
| `--evalue` | 1e-5 | maximum E-value |
| `--max-target-seqs` | 50 | hits kept per query |
| `--threads`, `-t` | 1 | CPU threads |
| `--gff` | none | `"Species name=file.gff3"`, repeatable |
| `--gene-tree` | none | Newick file, repeatable |
| `--skip-invalid` | off | exclude invalid sequences instead of stopping |
| `--species-from-filename` | off | accept file names as species names |
| `--longest-isoform` | off | keep the longest sequence per `gene_id` |

`orthologfinder COMMAND --help` lists all options.

| Exit code | Meaning |
|---:|---|
| 0 | success |
| 1 | unexpected failure |
| 2 | wrong usage |
| 3 | invalid input or configuration |
| 4 | external program not installed |
| 5 | external program failed |

## Sequence preprocessing

1. Parse FASTA files and keep the original identifiers and sequences.
2. Assign species and report the source of each assignment.
3. Detect the molecule type, or take it from `--molecule`.
4. Check alphabets, empty sequences, duplicate identifiers and identical sequences. Errors stop the run.
5. Normalise a working copy: upper case, no terminal `*`, U→T for RNA searches. Every change is logged.
6. Calculate length, GC content, amino acid composition and the percentage of ambiguous residues.

## BLAST methodology

Every species is searched against every other in both directions, and against itself to find recent duplicates.
`blastp` is used for proteins and `blastn` for nucleotides. Soft masking and Smith-Waterman traceback are on by
default, following Moreno-Hagelsieb and Latimer (2008).

If a query and a subject share several aligned segments (HSPs), the segments are combined:

$$\text{query coverage} = 100 \cdot \frac{|\bigcup_h [q^{start}_h, q^{end}_h]|}{\text{query length}} \qquad
\text{subject coverage} = 100 \cdot \frac{|\bigcup_h [s^{start}_h, s^{end}_h]|}{\text{subject length}}$$

Coverage is not the alignment length divided by the sequence length: gaps lengthen an alignment, and overlapping
segments would be counted twice.

> **BLAST+ threads.** With BLAST+ 2.12.0, `-use_sw_tback` together with several threads gave different results from run
> to run and lost some HSPs. OrthologFinder runs several single-threaded processes instead, so the results do not
> depend on `--threads`.

## Reciprocal best hits

1. Search A in B, and B in A.
2. Take the highest bit score of each query. All equally good subjects are kept.
3. A pair is reciprocal if each sequence is a best hit of the other.
4. Apply the identity and coverage thresholds.

Thresholds come last on purpose. If they came first, a rejected best hit would be replaced by the second best, which may
be a paralog.

| Confidence | Meaning (default criteria) |
|---|---|
| `high` | unique pair; identity ≥ 40 %, coverage ≥ 80 %, E ≤ 1e-20, no close competitor |
| `moderate` | unique pair above the search thresholds; the failed criterion is named |
| `low` | tied best hits |
| `below_threshold` | reciprocal, but identity or coverage too low |

**Why RBH is not proof.** RBH compares similarity and does not look at history. If a gene was duplicated before two
species split, and each species later lost a different copy, the remaining genes are paralogs. They are still each
other's best hit, because nothing better is left. The [example data](#example-results) contain such a case, and RBH
rates it with `high` confidence.

## Orthology classification

A gene joins an RBH pair as a co-ortholog candidate if it is more similar to the member from its own species than the two
members of the pair are to each other. This idea is taken from InParanoid (Remm et al. 2001); overlapping groups are
merged in a simpler way.

| Class | Interpretation |
|---|---|
| one-to-one | no recent duplicate found on either side |
| one-to-many, many-to-one | possible duplication in one species after the split |
| many-to-many | possible duplications in both species after the split |

Pairs of all species are joined to **ortholog groups**. Their `consistency` is the fraction of possible cross-species
pairs that are candidates. Values below 1 point to hidden paralogy, fragments or fast evolution.

## Multiple sequence alignment

MAFFT aligns each gene family. The result is accepted only if its ungapped sequences equal the input. The conservation of
a column is

$$C = \left(1 - \frac{H}{\log_2 \min(K, N)}\right) \cdot \frac{n}{N}$$

with the Shannon entropy *H* of the *n* unambiguous residues, *N* sequences and an alphabet of size *K* (20 or 4). Also
reported: gap percentage, conserved and variable positions, pairwise identity and identity clusters.

## Evolutionary evidence

FastTree builds a gene tree for each family with at least three sequences. You can also supply trees with `--gene-tree`.
For each candidate pair, the last common ancestor in the tree is examined. If the same species occurs on both sides, the
node looks like a duplication (Huerta-Cepas et al. 2007).

| Status | Meaning |
|---|---|
| `speciation_consistent` | no species on both sides |
| `duplication_consistent` | a species occurs on both sides; the pair may be paralogous |
| `unresolved` | low branch support or no clear branching |
| `uninformative` | one copy per species; the test could not find a duplication |

A gene tree is not a species tree. The result depends on the alignment, the model and the root (midpoint by default).

## Synteny evidence

If GFF3 files are available, the five nearest genes on each side of both genes are compared. A neighbour is shared if it
is itself a candidate partner of a neighbour in the other species.

$$\text{synteny score} = \frac{\text{shared neighbours}}{\min(\text{neighbours in A}, \text{neighbours in B})}$$

Without coordinates or with too few neighbours, the status is `not_assessable`, never `not_conserved`.

## Candidate scoring

$$S = \frac{\sum_{i \in A} w_i x_i}{\sum_{i \in A} w_i} \qquad
\text{completeness} = \frac{\sum_{i \in A} w_i}{\sum_i w_i}$$

*A* is the set of components that could be measured.

| Component | Value between 0 and 1 | Weight |
|---|---|---:|
| identity | percent identity / 100 | 1 |
| query coverage, subject coverage | coverage / 100 | 1 each |
| E-value | min(1, −log₁₀(E) / 50) | 1 |
| reciprocity | unique RBH 1, tied 0.5, otherwise 0 | 2 |
| alignment quality | columns with both residues / columns with at least one | 1 |
| gene tree | speciation 1, duplication 0, otherwise missing | 2 |
| synteny | synteny score, otherwise missing | 2 |

The weights are conventions of this software and not biological standards. They were not calibrated with curated
orthologs, and the score is not a probability. Each run tests how strongly the ranking depends on the weights. See
[docs/scoring_methodology.md](docs/scoring_methodology.md).

## Visualization gallery

All figures come from the example run in `results/example/`.

| | |
|---|---|
| ![Network](docs/images/candidate_network.png) **Candidate network.** The dashed red edge is an RBH that the gene tree identifies as probable paralogy. | ![Gene tree](docs/images/gene_tree.png) **Gene tree** of that family. Gamma and delta occur on both sides of the root. |
| ![Identity](docs/images/identity_heatmap.png) **Sequence identity** per group and species pair. | ![Families](docs/images/gene_families.png) **Gene copies** per family and species. |
| ![Species matrix](docs/images/species_matrix.png) **Species comparison matrix.** | ![Coverage](docs/images/coverage.png) **Query and subject coverage.** The outliers are pairs with a truncated gene. |
| ![E-values](docs/images/evalue_distribution.png) **E-value distribution.** | ![Bit scores](docs/images/bitscore_distribution.png) **Bit score distribution.** |
| ![Classes](docs/images/relationship_classes.png) **Relationship classes.** | ![Conservation](docs/images/conservation_profile.png) **Conservation profile.** |

## HTML report

The report is a single file with embedded figures, shown at the top of this page. The candidate table can be searched,
filtered and sorted. The report also contains the methods, all parameters, the limitations and the reproducibility data.
Open [`results/example/report.html`](results/example/report.html) in a browser.

## Example results

The example data are **synthetic**. Four invented species evolve along a known tree, and every gene family has a defined
history of duplications, losses and other events. The true orthologs are therefore known. The simulator is
[`scripts/generate_example_data.py`](scripts/generate_example_data.py).

| Example run (BLAST+ 2.12.0, MAFFT 7.505, FastTree 2.1.11) | |
|---|---:|
| Sequences | 110 |
| Candidate pairs | 164 |
| True ortholog pairs found | 163 of 166 |
| Missed: pairs with a gene truncated to 35 %, below the coverage threshold | 3 |
| False pair: reciprocal loss in family F16, reported as conflicting | 1 |

The false pair shows why more than RBH is needed:

| `alp_F16a` – `bet_F16b` | |
|---|---|
| Reciprocal best hit | yes, unique, confidence `high` |
| Identity, coverage | 41 %, 99 % |
| Gene tree | `duplication_consistent` |
| Synteny | `not_conserved` |
| Group consistency | 0.54 (all other groups: 1.00) |
| Evidence level | `conflicting_evidence` |

These numbers check that the software works as intended. **They are not a benchmark**, because simulated families are much
simpler than real genomes.

**Run on real sequences.** As a technical test, four *Mycoplasma* proteomes (2,733 proteins, taken from the example data of
[OrthoFinder](https://github.com/davidemms/OrthoFinder)) were analysed without annotation files. The run gave 1,547
candidate pairs in 456 groups, with 11 pairs of conflicting evidence, in about 3.5 minutes on two CPU cores. The results
with one and two threads were identical. They were not compared with curated orthologs, so nothing is known about their
accuracy.

## Configuration

```bash
orthologfinder config > my_config.yaml
orthologfinder analyze -i data/example_sequences -m data/example_metadata/species_metadata.csv \
  -o results/custom --config my_config.yaml
```

Defaults are overridden by the file, and the file by command line options. Unknown options and values out of range are
errors.

| Section | Controls |
|---|---|
| `preprocessing` | molecule type, invalid records, isoforms |
| `search` | engine, thresholds, threads, BLAST options |
| `rbh` | method, tie tolerance, confidence criteria |
| `alignment` | MAFFT strategy, limits, cluster identity |
| `phylogeny` | rooting, minimum support |
| `synteny` | window, minimum neighbours, status limits |
| `scoring` | weights, bands, sensitivity analysis |
| `visualization` | resolution, label limits |

All options are explained in [`default.yaml`](orthologfinder/defaults/default.yaml).

## Scientific interpretation

| `evidence_level` | How to read it |
|---|---|
| `candidate_with_additional_evidence` | a gene tree or conserved synteny agrees with orthology |
| `rbh_candidate_only` | reciprocal best hit without further support |
| `similarity_based_candidate_only` | co-ortholog candidate from similarity scores only |
| `conflicting_evidence` | the gene tree suggests paralogy |

Start with the conflicting pairs, the groups with a consistency below 1 and the tied pairs. For important genes, look at
the alignment and the tree, and add more species. Orthology does not prove equal function.
See [docs/orthology_interpretation.md](docs/orthology_interpretation.md).

## Limitations

- RBH misses co-orthologs and can pair paralogs. Group consistency, trees and synteny reveal only part of these errors.
- Missing genes in an assembly or annotation cannot be detected. No hit does not mean gene loss.
- In-paralogs are inferred from similarity scores, which assumes roughly equal evolutionary rates.
- Trees with one copy per species cannot support or reject orthology with the test used here.
- Synteny uses candidates from the same search, so it is not fully independent.
- Horizontal gene transfer, gene fusion and domain shuffling are not modelled.
- Gene trees are not reconciled with a species tree.
- The number of searches grows with the square of the number of species. The software is meant for a few species, not for
  hundreds of genomes.
- The built-in aligner is meant for small data sets, and its E-values are approximate.

## Reproducibility

- `results.json` and the reports contain the version, configuration, commands, package and tool versions and SHA-256
  checksums of the input.
- Random steps use a fixed seed. Results do not depend on the number of threads.
- Set `SOURCE_DATE_EPOCH` to fix the timestamp.
- Other versions of BLAST+, MAFFT or FastTree can change the results slightly.

## Testing

```bash
python -m pip install -e ".[dev]"
pytest                               # all tests; integration tests need the external programs
pytest -m "not integration"          # without external programs
pytest --cov                         # with coverage
```

The suite has 245 tests. Unit tests replace external programs by deterministic stand-ins, and calculations are
compared with values worked out by hand or by SciPy. Integration tests run the real BLAST+, MAFFT and FastTree. The last
complete run, with all programs installed, reached 99 % coverage including branches.

## Project structure

```text
OrthologFinder/
├── orthologfinder/        Python package
│   ├── defaults/          default configuration
│   ├── templates/         HTML and Markdown report templates
│   └── *.py               analysis, reporting and CLI modules
├── data/                  synthetic example data and true relationships
├── docs/                  methodology, architecture, interpretation, limits, scoring
├── results/example/       complete output of the example run
├── scripts/               generator of the example data
├── tests/                 unit and integration tests
├── .github/workflows/     continuous integration
├── environment.yml        Conda environment
├── pyproject.toml         package metadata and tool settings
└── Makefile               shortcuts for development
```

## Dependencies

| Package | Used for |
|---|---|
| Biopython | pairwise alignment, substitution matrices, Newick trees |
| NumPy, SciPy, pandas | calculations, clustering, tables |
| NetworkX | groups, families, neighbour matching |
| Matplotlib, Seaborn | figures |
| Jinja2, PyYAML | reports, configuration |
| Typer, Rich | command line |
| BLAST+, MAFFT, FastTree | optional external programs |

scikit-learn is not used, because the only clustering step is covered by SciPy.

## Citation

Citation data are in [`CITATION.cff`](CITATION.cff). There is no publication or DOI yet. Please also cite BLAST+, MAFFT
and FastTree if they were used in your run.

## License

[MIT](LICENSE)

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) and [SECURITY.md](SECURITY.md).

## Roadmap

Ideas for later versions, not promises:

- comparison with curated orthologs from a public benchmark
- a faster search engine, such as DIAMOND or MMseqs2
- reconciliation of gene trees with a species tree
- search with translated nucleotides in both directions

## Author

**Alperen Göçmen**, Department of Molecular Biology and Genetics, Faculty of Engineering and Natural Sciences, Uşak
University, Türkiye.

OrthologFinder is project 03 of a challenge to build ten bioinformatics tools in Python within 14 days.

## References

1. Fitch WM (1970) Distinguishing homologous from analogous proteins. *Systematic Zoology* 19:99–113.
   [doi:10.2307/2412448](https://doi.org/10.2307/2412448)
2. Koonin EV (2005) Orthologs, paralogs, and evolutionary genomics. *Annual Review of Genetics* 39:309–338.
   [doi:10.1146/annurev.genet.39.073003.114725](https://doi.org/10.1146/annurev.genet.39.073003.114725)
3. Camacho C et al. (2009) BLAST+: architecture and applications. *BMC Bioinformatics* 10:421.
   [doi:10.1186/1471-2105-10-421](https://doi.org/10.1186/1471-2105-10-421)
4. Moreno-Hagelsieb G, Latimer K (2008) Choosing BLAST options for better detection of orthologs as reciprocal best
   hits. *Bioinformatics* 24:319–324. [doi:10.1093/bioinformatics/btm585](https://doi.org/10.1093/bioinformatics/btm585)
5. Dalquen DA, Dessimoz C (2013) Bidirectional best hits miss many orthologs in duplication-rich clades such as plants
   and animals. *Genome Biology and Evolution* 5:1800–1806.
   [doi:10.1093/gbe/evt132](https://doi.org/10.1093/gbe/evt132)
6. Remm M, Storm CEV, Sonnhammer ELL (2001) Automatic clustering of orthologs and in-paralogs from pairwise species
   comparisons. *Journal of Molecular Biology* 314:1041–1052.
   [doi:10.1006/jmbi.2000.5197](https://doi.org/10.1006/jmbi.2000.5197)
7. Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software version 7. *Molecular Biology and Evolution*
   30:772–780. [doi:10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010)
8. Capra JA, Singh M (2007) Predicting functionally important residues from sequence conservation. *Bioinformatics*
   23:1875–1882. [doi:10.1093/bioinformatics/btm270](https://doi.org/10.1093/bioinformatics/btm270)
9. Price MN, Dehal PS, Arkin AP (2010) FastTree 2 – approximately maximum-likelihood trees for large alignments. *PLoS
   ONE* 5:e9490. [doi:10.1371/journal.pone.0009490](https://doi.org/10.1371/journal.pone.0009490)
10. Huerta-Cepas J et al. (2007) The human phylome. *Genome Biology* 8:R109.
    [doi:10.1186/gb-2007-8-6-r109](https://doi.org/10.1186/gb-2007-8-6-r109)
11. Cock PJA et al. (2009) Biopython: freely available Python tools for computational molecular biology and
    bioinformatics. *Bioinformatics* 25:1422–1423.
    [doi:10.1093/bioinformatics/btp163](https://doi.org/10.1093/bioinformatics/btp163)
