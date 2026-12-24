# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/).

## [1.0.0] - 2026-12-24

### Added

- FASTA input (plain or gzip) with validation, explicit species metadata and a normalisation log.
- Similarity search with BLAST+ (`blastp`, `blastn`, `blastx`) and a built-in Smith-Waterman engine.
- Reciprocal best hits with unresolved ties, confidence categories and stated reasons.
- One-to-one, one-to-many, many-to-one and many-to-many candidate classification, paralog candidates,
  multi-species groups with a consistency value, and gene families.
- MAFFT alignment, conservation profiles, gap statistics and identity clusters.
- Gene tree evidence (FastTree or user Newick trees) with the species-overlap test.
- Synteny evidence from GFF3 gene order.
- Configurable evidence score with completeness and sensitivity analysis.
- Ten figures (PNG and SVG), and HTML, Markdown, JSON and TSV output.
- Synthetic example data with a known evolutionary history.

### Notes

- `blastp` searches with `-use_sw_tback` are parallelised over single-threaded processes, because BLAST+ 2.12.0
  gives varying results when this option is combined with several threads.
