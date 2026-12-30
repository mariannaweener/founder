# Reproducing the ocular atlas audit

## What this code does

Audits the supplied manually curated workbook and generates descriptive tables,
an annotated supplementary workbook, and four figures. It does not query ancient
genomes, validate pathogenicity, reconstruct haplotypes, infer founder ancestry,
estimate allele frequencies, design therapeutic editors, or predict clinical efficacy.

## Run

Python 3.11 was used. Install the pinned packages in `requirements.txt`, then run:

```bash
python analyze_atlas.py \
  --input "/path/to/Founder_IRD_atlas_curated_final.xlsx" \
  --output "/path/to/new_output_folder"
python -m unittest discover -s . -p 'test_atlas.py' -v
```

Use a new output directory to retain the delivered results unchanged.
The expected input SHA-256 is
`9015bd09fdfa205d5f5451ac88a0c36de6a16e52ec1aebfbd0c311e8efd723e9`.
The code reads the sheet `Founder variants`; the delivered input contained
769 rows and 10 fields. Runtime is a few seconds to minutes on an ordinary
computer. No random seeds or external services are used.

## Units and annotation rules

- All 769 rows are retained in input order. `record_id` OCF0001–OCF0769 and
  `source_excel_row` link every result to the original workbook.
- Original source values are retained verbatim after spreadsheet import; cleaned
  comparison strings use Unicode NFKC normalization and collapsed whitespace.
- Exact gene–description pairs are text keys, not normalized biological alleles.
  Repeated descriptions and conflicting protein strings are flagged, not repaired.
- Nonblank fields measure metadata presence, not verified correctness. Integer
  position strings are a syntactic subset; noninteger strings include legitimate
  intervals, complex descriptions, and values requiring normalization.
- No reference FASTA, transcript accession, strand reconciliation, or reference/
  alternate allele validation was performed.
- Consequence display groups are mutually exclusive and are derived ONLY from
  the supplied consequence field. Priority: regional/hotspot; structural/mobile
  element; mitochondrial; splice/intronic; frameshift; nonsense/early termination;
  missense; in-frame; start/stop loss; synonymous; repeat; other noncoding; other/
  unspecified. See `consequence_label()` for the exact regular expressions.
  These categories intentionally mix annotation granularity where the source
  does; they are NOT Sequence Ontology predictions. Other independent flags may
  overlap them.
- A strict single substitution must match
  `^(?:c|m)\.[*+\-\d]+([ACGT])>([ACGT])$`.
  This is not a complete HGVS validator. Complex alleles, brackets, additional
  notes, protein-only records, and other descriptions fall outside this screen;
  that does not mean they are biologically non-SNVs. Transition counts describe
  chemistry only, not guide/PAM eligibility or clinical editability.
- Time cues are literal year/generation/century/date expressions in the history
  field, not verified allele ages.
- Geographic grouping is a nonexclusive text crosswalk, NOT geocoding or inferred
  origins. Each record contributes at most once to each group. Denominator for
  geographic percentages is 717 nonblank provenance fields. A complete crosswalk
  and regular expressions are in S6–S7. Unspecified Jewish population labels,
  Amish/Hutterite/Mennonite labels, Mediterranean, "Caucasian", and generic
  "American" are not automatically assigned to locations. Place names and
  selected population descriptors (for example Druze, Navajo, Baloch, and
  Bukharan) receive broad dictionary assignments, not precise geocodes.
  Negative European ancestry wording is excluded; "Hispanic" is not matched
  as Spanish, and San Luis Potosí is not matched as a San population.
  Reported ancestry and reported residence are not distinguished by these rules.
- Traits/susceptibility, hotspot/cluster wording, conflicting duplicate protein
  strings, missing sources/positions, noninteger positions, and unassigned
  provenance are surfaced in S8; no row is excluded or clinically reclassified.
- Ties in gene counts are ordered alphabetically. Figure 2 includes all 20 genes
  with at least eight records, avoiding a cutoff within that tied group.

## Output map

`supplementary_atlas.xlsx` contains a contents sheet and S1–S9. CSV copies are
in `tables/`; `audit_summary.json` records totals, input hash, and software
versions. Figures are saved as 400 dpi PNG and SVG with editable text, using
Liberation Sans and colorblind-friendly blue/green/orange/gray.

The revised manuscript's Table S1–S9 citations refer to these new table
definitions, NOT to unprovided supplementary tables in the original manuscript.

## Publication prerequisites

The code and outputs are delivered files, not an already-public repository.
Authors must supply the actual curation/search history, resolve annotation
conflicts, perform source- and transcript-aware validation, confirm permissions/
licensing and ethics statements, and deposit a versioned release with a stable
identifier before claiming a public validated resource.
