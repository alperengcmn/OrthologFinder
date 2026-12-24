# Security policy

## Supported versions

| Version | Supported |
|---|---|
| 1.0.x | yes |

## Reporting a vulnerability

Please do not describe security problems in a public issue. Use the private vulnerability reporting of the
hosting platform (on GitHub: *Security* → *Report a vulnerability*, if enabled by the maintainer).

## Scope

- OrthologFinder runs `blastp`, `blastn`, `blastx`, `makeblastdb`, `mafft` and `FastTree` found on `PATH`. It
  does not use a shell, and sequence identifiers are never passed to these programs.
- It makes no network connections and does not upload sequences.
- YAML is read with the safe loader. Text from input files is escaped in HTML reports.
- `analyze` deletes the sub-directories `blast`, `tables`, `figures`, `alignments` and `trees` of the output
  directory when that directory contains a `results.json` from an earlier run.
