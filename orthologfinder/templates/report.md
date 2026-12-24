# Ortholog candidate analysis

Generated {{ a.timestamp }} by OrthologFinder {{ r.software.version }}.

## Executive summary

{{ a.n_sequences }} {{ a.molecule }} sequences from {{ r.species|length }} species were compared.

{% for line in interpretation %}
- {{ line }}
{% endfor %}

All results are computational candidates. Sequence similarity and reciprocal best hits suggest orthology but do not prove it.
{% if r.notices %}

### Notices for this run

{% for n in r.notices %}
- {{ n }}
{% endfor %}
{% endif %}

## Methods

- **Search:** {{ r.search.engine }} ({{ r.search.engine_version }}); E-value <= {{ cfg.search.evalue }}, identity >= {{ cfg.search.min_identity }} %, query coverage >= {{ cfg.search.min_query_coverage }} %, subject coverage >= {{ cfg.search.min_subject_coverage }} %, max_target_seqs {{ cfg.search.max_target_seqs }}. Coverage is the union of aligned intervals divided by the full sequence length.
- **Reciprocal best hits:** highest bit score in both directions, tie tolerance {{ cfg.rbh.tie_tolerance_bits }} bits. Ties are kept. Thresholds are applied after the best hits have been determined.
{% if cfg.rbh.method == "rbh" %}
- **Classification:** a gene joins a reciprocal pair as a co-ortholog candidate when it is more similar to its own species' member than the pair members are to each other.
{% else %}
- **Classification:** within-species searches were disabled, so in-paralogs were not assessed.
{% endif %}
- **Alignment:** {{ "MAFFT, one alignment per gene family" if r.alignments else "not performed" }}.
- **Gene trees:** {{ "species-overlap test, " ~ (cfg.phylogeny.rooting|words) ~ " rooting" if r.trees else "not assessed" }}.
- **Synteny:** {{ "window of " ~ cfg.synteny.window ~ " genes on each side" if r.synteny else "not assessed, no genomic coordinates" }}.
- **Score:** weighted mean of the available evidence components. Weights are conventions, not biological standards.

## Results

### Species

| Species | Assigned from | Sequences | Median length | Ambiguous residues (%) |
|---|---|---:|---:|---:|
{% for s in r.species %}
| *{{ s.species|cell }}* | {{ s.assigned_from }} | {{ s.n_sequences }} | {{ s.length_median|num(0) }} | {{ s.ambiguous_percent|num(2) }} |
{% endfor %}

Validation: {{ r.validation.n_errors }} errors, {{ r.validation.n_warnings }} warnings.

### Relationship classes

| Class | Groups over all species pairs |
|---|---:|
{% for k in ["one-to-one", "one-to-many", "many-to-one", "many-to-many"] %}
| {{ k }} | {{ relationship_counts[k] }} |
{% endfor %}

### Evidence levels

| Level | Candidate pairs |
|---|---:|
{% for k in levels %}
| {{ k|words }} | {{ level_counts[k] }} |
{% endfor %}

### Reciprocal best hit outcomes

| Outcome | Best-hit pairs |
|---|---:|
{% for k, v in rbh_counts|dictsort %}
| {{ k|words }} | {{ v }} |
{% endfor %}

### Candidate table

{% if ranked|length > limit %}
The {{ limit }} highest scores of {{ ranked|length }} are shown. The complete list is in `tables/ortholog_candidates.tsv`.

{% endif %}
| Group | Sequence A | Sequence B | Identity (%) | Cov. A (%) | Cov. B (%) | E-value | Relationship | Score | Evidence |
|---|---|---|---:|---:|---:|---:|---|---:|---|
{% for c in ranked[:limit] %}
| {{ c.group_id }} | {{ c.query_id|cell }} | {{ c.subject_id|cell }} | {{ c.identity|num }} | {{ c.query_coverage|num }} | {{ c.subject_coverage|num }} | {{ c.evalue|evalue }} | {{ c.relationship }} | {{ c.composite_score|num(3) }} | {{ c.evidence_level|words }} |
{% endfor %}
{% if conflicts %}

### Pairs with conflicting evidence

| Sequence A | Sequence B | Group | Identity (%) | Gene tree | Synteny |
|---|---|---|---:|---|---|
{% for c in conflicts[:limit] %}
| {{ c.query_id|cell }} | {{ c.subject_id|cell }} | {{ c.group_id }} | {{ c.identity|num }} | {{ c.phylogeny_note|cell }} | {{ c.synteny_status|words }} |
{% endfor %}
{% endif %}

### Figures

{% for f in figures %}
{% if f.png %}
**{{ f.title }}.** {{ f.caption }}

![{{ f.title }}]({{ f.png }})

{% else %}
**{{ f.title }}.** Not available: {{ f.unavailable }}.

{% endif %}
{% endfor %}
## Interpretation

{% for k, text in levels.items() %}
- **{{ k|words }}**: {{ text }}
{% endfor %}

The composite score orders candidates by the amount and agreement of evidence. It is not a probability of orthology.

## Limitations

{% for l in limitations %}
- {{ l }}
{% endfor %}

## References

{% for text, doi in references %}
{{ loop.index }}. {{ text }} https://doi.org/{{ doi }}
{% endfor %}
