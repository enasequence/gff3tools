# CLI Usage Guide

This guide covers all gff3tools subcommands with practical examples.

## Prerequisites

Build the shadow JAR first:

```bash
./gradlew shadowJar
```

The runnable JAR is written to `build/libs/gff3tools-<version>-all.jar`. The examples below
use the shell variable `$GFF3TOOLS` for brevity:

```bash
GFF3TOOLS="java -jar build/libs/gff3tools-*-all.jar"
```

Run without arguments to see the top-level help:

```bash
$GFF3TOOLS help
```

Add `help` after a subcommand name to see its options:

```bash
$GFF3TOOLS help conversion
$GFF3TOOLS help validation
$GFF3TOOLS help translate
```

---

## `conversion` — format conversions

Converts between EMBL flat file (`.embl`), GFF3 (`.gff3`), FASTA (`.fasta`), and TSV (`.tsv`).

### EMBL → GFF3

```bash
# Auto-detected from file extensions
$GFF3TOOLS conversion OZ026791.embl OZ026791.gff3

# Explicit format flags (required when the extension is non-standard)
$GFF3TOOLS conversion -f embl -t gff3 annotation.ff annotation.gff3
```

Each CDS row gets its own phase (column 8): the 5'-most row takes `/phase`, else `/codon_start` − 1,
and each later row follows from the lengths of the rows before it.

### GFF3 → EMBL

```bash
$GFF3TOOLS conversion OZ026791.gff3 OZ026791.embl
```

A flat file location is either on the forward strand or `complement(...)`, so it cannot express the GFF3
strands `.` (unstranded) and `?` (unknown). Both are written as forward strand and come back as `+`, so
GFF3 → EMBL → GFF3 may not reproduce the original strand column.

When a CDS has no `codon_start`, its reading frame is taken from the phase of its 5'-most row, and
`/codon_start` is written from it.

### FASTA → GFF3

The input FASTA must have sequence headers (plain sequences without `>` headers are not
supported because the header provides the sequence ID used in the GFF3 `seqid` column).

```bash
# Basic — gap features use the default minimum N-run length (10)
$GFF3TOOLS conversion genome.fasta genome.gff3

# Custom minimum gap length
$GFF3TOOLS conversion --min-gap-length 50 genome.fasta genome.gff3

# Annotate gaps as assembly_gap with a gap_type that does not require linkage evidence
$GFF3TOOLS conversion --gap-type "between scaffolds" genome.fasta genome.gff3

# Gap type that requires linkage evidence (within scaffold, repeat within scaffold, contamination)
$GFF3TOOLS conversion \
  --gap-type "within scaffold" \
  --linkage-evidence "paired-ends" \
  genome.fasta genome.gff3
```

### TSV → GFF3

```bash
# GFF3 output only
$GFF3TOOLS conversion annotation.tsv annotation.gff3

# GFF3 output + nucleotide sequences written to a separate FASTA file
$GFF3TOOLS conversion --output-sequence sequences.fasta annotation.tsv annotation.gff3
```

### Pipes (stdin / stdout)

When no output file is given, gff3tools writes converted data to stdout; `-` is also
accepted as an explicit stdout token. Informational log messages are suppressed to keep
stdout clean; warnings and errors still go to stderr.

```bash
# GFF3 → EMBL via pipe
cat OZ026791.gff3 | $GFF3TOOLS conversion -f gff3 -t embl > OZ026791.embl

# EMBL → GFF3 in a pipeline
$GFF3TOOLS conversion -f embl -t gff3 OZ026791.embl | gzip > OZ026791.gff3.gz

# Explicit '-' for stdout (equivalent to omitting the output argument)
$GFF3TOOLS conversion -f gff3 -t embl OZ026791.gff3 -
```

### Gzip-compressed input

gff3tools detects `.gz` files automatically; no extra flag is needed:

```bash
$GFF3TOOLS conversion OZ026791.embl.gz OZ026791.gff3
```

GFF3 → EMBL conversion cannot read translations from the `##FASTA` section of a compressed
(gzip or bgzip) GFF3 file: they are left out of the EMBL output and a warning is logged.
Decompress the file first to keep them:

```bash
gunzip -k OZ026791.gff3.gz
$GFF3TOOLS conversion -f gff3 -t embl OZ026791.gff3 OZ026791.embl
```

### Master entry (`--master-entry` / `-m`)

A master entry file provides metadata (organism, topology, molecule type, …) that is
merged into each converted entry. Accepted formats: MasterEntry JSON (`.json`) or EMBL
flat file (`.embl` / `.ff`).

```bash
# JSON master entry
$GFF3TOOLS conversion -m master.json OZ026791.embl OZ026791.gff3

# EMBL flat file master entry
$GFF3TOOLS conversion -m master.embl OZ026791.embl OZ026791.gff3
```

### Master entry output (`--output-master-entry` / `-om`)

An EMBL to GFF3 conversion can write a master entry JSON describing the input as a
by-product. The file follows the same schema `--master-entry` reads, so the output can be
converted back to EMBL later. It is written only when the conversion succeeds and describes
the first entry when the input holds several.

The output path must differ from the GFF3 output, the input, `--master-entry`,
`--output-sequence` and `--metrics` files; such a conflict is rejected before anything is written.
The master JSON is written after the GFF3 output has been completed and moved into place.

What the JSON holds: identity, dates, taxonomy, references, the DRs that are global (BioSample,
run accessions, `ENA; ...; SET`) and literature/database links such as EuropePMC with their
secondary ids. Entry-specific data is left out: no `sequenceLength` (the ID-line count is not a
per-entry length), no `md5`, and no ENA links to individual sequences.

**`sequenceVersion` (behaviour change).** The master now carries two versions: `version` is the
DT line's "Version N" (entry updates) and `sequenceVersion` is the ID line's "SV N". When a master
is read for GFF3 to EMBL conversion, the ID-line version is taken from the `##sequence-region`
accession version first, then `sequenceVersion`, and only then `version`. Previously `version` alone
drove the ID line, so a master with both fields now gives a different `SV` than before.

```bash
$GFF3TOOLS conversion -f embl -t gff3 --output-master-entry master.json OZ026791.embl OZ026791.gff3
```

### Sequence sources (`--sequence`)

Sequence data is required for validations that check nucleotide content (e.g. translation
checks). The `--sequence` option is repeatable.

```bash
# Single FASTA file — sequence IDs are taken from the FASTA headers
$GFF3TOOLS conversion --sequence sequences.fasta OZ026791.embl OZ026791.gff3

# Plain sequence file — key maps to GFF3 seqId (no / or \ in the key)
$GFF3TOOLS conversion --sequence "chr1:chr1.seq" OZ026791.embl OZ026791.gff3

# Multiple FASTA files
$GFF3TOOLS conversion \
  --sequence chr1.fasta \
  --sequence chr2.fasta \
  OZ026791.embl OZ026791.gff3

# Override format inference when the extension is non-standard
$GFF3TOOLS conversion --sequence sequences.txt --sequence-format fasta \
  OZ026791.embl OZ026791.gff3
```

---

## `validation` — validate a GFF3 file

Reads a GFF3 file, runs all active validation rules, and reports warnings and errors.
Exits with code `20` if any rule configured as `ERROR` is violated.

```bash
# Validate a file (report-only, nothing written)
$GFF3TOOLS validation annotation.gff3

# Validate from stdin
cat annotation.gff3 | $GFF3TOOLS validation

# With sequence data (enables nucleotide-level checks)
$GFF3TOOLS validation --sequence sequences.fasta annotation.gff3

# Stop on the first error instead of collecting all errors
$GFF3TOOLS validation --fail-fast annotation.gff3
```

A CDS fails when a row's phase is not 0, 1 or 2, when the phase of its 5'-most row disagrees with
`codon_start`, or when a later row's phase does not follow from the lengths of the rows before it
([2612091438_cds_phase.md](2612091438_cds_phase.md)).

### Writing fixed output

By default `validation` is report-only: it never writes a gff3 file, matching the
behaviour above. Passing an output argument switches it into fix-and-write mode: fixes
are applied and the resulting gff3 is written out, atomically for a file destination.
Gap generation, which is off in report-only mode, always runs when an output argument is
given (there is no flag to disable it, matching `conversion`'s FASTA → GFF3 behaviour).

Validation is intended for single-species GFF3 files. `merge` preserves all `##species`
lines, but when `validation` rewrites the merged file, only the last `##species` line is
written. Validate files separately by species before merging if you need to keep those lines.

| Output argument | Behaviour |
|------|------|
| _(absent)_ | Report-only (default); no gff3 is written |
| `-` | Write the fixed gff3 to stdout |
| any other path | Write the fixed gff3 to that file (atomic write) |

```bash
# Write the fixed gff3 to a file
$GFF3TOOLS validation annotation.gff3 annotation.fixed.gff3

# Write the fixed gff3 to stdout
$GFF3TOOLS validation annotation.gff3 - > annotation.fixed.gff3

# Custom gap-generation options (only meaningful when an output argument is given, and
# only take effect when --sequence is also provided, same as for `conversion`)
$GFF3TOOLS validation --sequence sequences.fasta --min-gap-length 50 \
  annotation.gff3 annotation.fixed.gff3
$GFF3TOOLS validation --sequence sequences.fasta \
  --gap-type "within scaffold" \
  --linkage-evidence "paired-ends" \
  annotation.gff3 annotation.fixed.gff3
```

As with `conversion`, informational log messages are suppressed while writing to stdout to
keep stdout clean; validation warnings, errors, and the final pass/fail summary still go to
stderr. Reading from stdin means the `##FASTA`/translation section, if any, cannot be
re-read and is omitted from the output (a warning is logged); gzip-compressed file input is
supported and round-trips the `##FASTA` section normally.

### Rules that depend on the analysis type

These rules need to know what kind of submission the file belongs to, and nothing in a GFF3
file says so:

| Rule | Runs only when |
|------|----------------|
| `LOCUS_TAG_EXISTS` | the analysis type is `SEQUENCE_ASSEMBLY`, and a registered `TaxonProvider` resolves the organism to a non-virus. Core ships no `TaxonProvider`. |
| `MOLECULE_TYPE_ANALYSIS_TYPE` | the analysis type is `SEQUENCE_ASSEMBLY` or `TRANSCRIPTOME_ASSEMBLY`, and the FASTA header declares a recognised molecule type |
| `ASSEMBLY_SEQUENCE_TOO_SHORT` | the analysis type is `SEQUENCE_ASSEMBLY`, the assembly type is a whole genome sequence one (`clone or isolate`, MAG, SAG or `COVID-19 outbreak`), and a registered sequence source knows the sequence's length |

The CLI has no option to set the analysis type or the assembly type, so these rules never fire
from `validation` or `conversion`. They run only when a library caller registers an
`AnalysisContext` with a real analysis type, plus a `TaxonProvider` for `LOCUS_TAG_EXISTS`:

```java
ValidationEngine engine = new ValidationEngineBuilder()
        .withProvider(new AnalysisContextProvider(
                AnalysisType.SEQUENCE_ASSEMBLY, 10, null, null, "CLONE OR ISOLATE"))
        .build();
```

The assembly type is optional and is only accepted with `SEQUENCE_ASSEMBLY`. For a decoupled
annotation, pass the parent analysis type of the analysis it annotates: there is no
`DECOUPLED_ANNOTATION` value. Without an analysis type the context defaults to `UNKNOWN`, meaning
no ENA submission context, and these rules stay off.

### Rules that depend on the FASTA header

Some rules read a sequence's molecule type, topology or chromosome fields from its FASTA header.
In `conversion`, when the FASTA files given with `--sequence` carry JSON headers,
`FASTA_HEADER_MAPPING` fails every annotated sequence without one (`--fasta-header` gives every
sequence a header). To accept those sequences, turn it off:

```bash
$GFF3TOOLS conversion --sequence genome.fasta --rules FASTA_HEADER_MAPPING:OFF annotation.gff3 annotation.embl
```

Without a header, the other rules skip, apply a more lenient limit, or assume the sequence is
linear. `validation` registers no header source, so there they always behave as if no header was
given. [2610231312_fasta_header_dependent_rules.md](2610231312_fasta_header_dependent_rules.md)
lists each rule.

---

## Metrics reports (`--metrics`)

Both `conversion` and `validation` can emit a metrics report summarising the features of each
annotation they read or produce: feature counts and base counts grouped by feature type, per
annotation (accession), plus totals. `bases` per type is the overlap-merged union of the
feature spans — how much of the sequence the features of that type actually cover. It is
strand-agnostic and scoped to one type per accession: overlapping same-type features (e.g.
mRNA isoforms sharing exons) count once, not once per feature. The annotation-level
`sequenceBases` is the span declared by the annotation's `##sequence-region` directive (0 when
absent), so `bases / sequenceBases` is coverage by a feature type, and
`sequenceBases - bases` the uncovered portion. The report is written even when the run fails
validation (exit code `20`), so the counts are available exactly when they are most useful.

| Invocation | Output |
|------|------|
| `--metrics metrics.json` | JSON to that file (default format for a file path) |
| `--metrics -` | Human-readable text to **stderr** (default format for `-`) |
| `--metrics - --metrics-format json` | JSON to stderr |
| `--metrics stats.txt --metrics-format text` | Text to that file |

`--metrics-format` accepts `json` or `text` (case-insensitive); when omitted, the format
follows the destination: JSON for a file path, text for `-`. Terminal output goes to stderr
because stdout carries the command's primary output (converted data or fixed gff3). The
option is inert without `--metrics`.

```bash
# JSON report to a file alongside a validation
$GFF3TOOLS validation --metrics metrics.json annotation.gff3

# Human-readable summary on the terminal
$GFF3TOOLS validation --metrics - annotation.gff3

# JSON on stderr, for pipelines that cannot take a second file
cat annotation.gff3 | $GFF3TOOLS validation --metrics - --metrics-format json

# Feature counts of the GFF3 read during a conversion
$GFF3TOOLS conversion --metrics converted-metrics.json OZ026791.gff3 OZ026791.embl
```

### JSON format

The JSON report is stable, pretty-printed, and maps directly onto the library's
`Gff3Metrics` record model, so it can also be parsed back programmatically:

```json
{
  "gff3Spec" : "3",
  "gff3toolsVersion" : "5.2.3",
  "totalFeatures" : 3,
  "annotations" : [ {
    "accession" : "seq1",
    "sequenceBases" : 200,
    "totalFeatures" : 2,
    "features" : [ {
      "name" : "CDS",
      "count" : 1,
      "bases" : 93
    }, {
      "name" : "gene",
      "count" : 1,
      "bases" : 100
    } ]
  }, {
    "accession" : "seq2",
    "sequenceBases" : 100,
    "totalFeatures" : 1,
    "features" : [ {
      "name" : "CDS",
      "count" : 1,
      "bases" : 93
    } ]
  } ]
}
```

Annotations appear in first-seen accession order; a GFF3 file with several accessions
produces one entry per accession. Feature counts are sorted by name.

`gff3Spec` carries the version declared by the input's `##gff-version` directive. It is
omitted when the run produces GFF3 without reading a version header (EMBL/FASTA/TSV
to GFF3). `gff3toolsVersion` carries the gff3tools build version that produced the
report.

### Text format

The text rendering is a summary for humans: one line per annotation, then a total.

```text
seq1: 2 features on 200 bases (CDS 1, 93 bases; gene 1, 100 bases)
seq2: 1 features on 100 bases (CDS 1, 93 bases)
total: 3 features
```

---

## `translate` — translate CDS features to protein sequences

Reads a GFF3 file and translates CDS features using the provided nucleotide sequences.
Requires at least one `--sequence` source.

### Output modes

| Mode | Flag | Output |
|------|------|--------|
| GFF3 + FASTA (default) | `--translation-mode gff3-fasta` | `<stem>.translated.gff3` containing the original GFF3 plus a `##FASTA` section with protein translations |
| FASTA only | `--translation-mode fasta` | `<stem>.translation.fasta` |
| Attribute only | `--translation-mode attribute` | Translations are added as in-memory attributes; no file is written |

```bash
# Default: GFF3 with embedded FASTA translations
$GFF3TOOLS translate --sequence sequences.fasta annotation.gff3
# Output: annotation.translated.gff3

# Protein FASTA only
$GFF3TOOLS translate \
  --translation-mode fasta \
  --sequence sequences.fasta \
  annotation.gff3
# Output: annotation.translation.fasta

# Explicit output path
$GFF3TOOLS translate \
  --translation-mode fasta \
  --sequence sequences.fasta \
  -o proteins.fasta \
  annotation.gff3
```

---

## `merge` — merge GFF3 files into one

Merges two or more GFF3 files into a single valid GFF3 document:

* one `##gff-version 3.1.26` header at the top (each file's own header is dropped)
* the annotation lines of every file, in input order
* one `##FASTA` directive, followed by the FASTA sequences of every file, in input order

```bash
# Merge files in the order given
$GFF3TOOLS merge -o merged.gff3 ERZ1.gff3 ERZ2.gff3 ERZ3.gff3

# Gzip-compressed inputs are read directly, and can be mixed with plain ones
$GFF3TOOLS merge -o merged.gff3 ERZ1.gff3.gz ERZ2.gff3

# Merge every *.gff3 and *.gff3.gz file in a directory, sorted by file name
$GFF3TOOLS merge -o merged.gff3 --input-dir ./analysis/

# Write to stdout, e.g. to compress the output
$GFF3TOOLS merge -o - ERZ1.gff3 ERZ2.gff3 | gzip > merged.gff3.gz
```

| Option | Description |
|--------|-------------|
| `-o`, `--output` | Output file ending in `.gff3` or `.txt`, or `-` for stdout. Required. The output is always uncompressed GFF3. |
| `-d`, `--input-dir` | Merge all `*.gff3` and `*.gff3.gz` files directly in this directory, sorted by file name. The output file is skipped if it is in the same directory. At least two files are needed. |
| `<input-file>...` | Two or more `.gff3` or `.gff3.gz` files, merged in the order given. Cannot be used with `--input-dir`. |

Example:

```text
ERZ1.gff3                                 ERZ2.gff3
##gff-version 3                           ##gff-version 3
seq1  ENA  gene  1  100  .  +  .  ID=g1   seq2  ENA  gene  1  50  .  +  .  ID=g2
##FASTA                                   ##FASTA
>seq1|g1                                  >seq2|g2
MKVLAAGIVG                                MTEYKLVVVG

merged.gff3
##gff-version 3.1.26
seq1  ENA  gene  1  100  .  +  .  ID=g1
seq2  ENA  gene  1  50  .  +  .  ID=g2
##FASTA
>seq1|g1
MKVLAAGIVG
>seq2|g2
MTEYKLVVVG
```

### How it works

The merge streams the files and does not parse or validate their contents, so it is fast and
uses little memory whatever the file size (one 256 KB buffer; a few GB merge with `-Xmx32m`).

### Input rules

The merge only checks what it needs to produce a well-formed file. To check the contents without
rewriting them, run `validation` on the merged output without an output argument.

**Merging different species:** `merge` preserves all `##species` lines, but
[validation with fixed output](#writing-fixed-output) keeps only the last one. If you need fixed
output for multiple species, validate each species separately before merging.

| Input | Result |
|-------|--------|
| Blank lines or single-`#` comments (e.g. `#!processor ENA`) before `##gff-version` | Skipped; comments after the header are copied |
| After any leading blanks and comments, the first line is `##gff-version` | Accepted regardless of version value; the output gets its own `##gff-version 3.1.26` header |
| A feature line or another `##` directive appears before `##gff-version`, or the header is missing | Fails (exit code `10`) |
| A non-comment line longer than 128 bytes while looking for the header | Fails (exit code `10`) |
| A line starting with `>` before any `##FASTA` line | Fails (exit code `10`); copying it would put sequences among the annotations |
| `##FASTA` with trailing spaces | Accepted; the output has a clean `##FASTA` line |
| A file that does not end with a newline | A newline is added, so lines from two files are never joined |
| A file without a FASTA section | Its annotations are merged; it adds nothing to the FASTA section |
| A gzip-compressed file (including bgzip) | Decompressed automatically. Gzip is detected from the file content, not the `.gz` name |
| A truncated or corrupt gzip file | Fails (exit code `10`), e.g. `Failed to read ERZ1: Unexpected end of ZLIB input stream` |
| An input file that does not exist | Fails (exit code `12`) |
| An input that is not a `.gff3` or `.gff3.gz` file (e.g. `.zip`, `.txt`) | Fails before it is read (exit code `2`): `Unrecognized file format: <file>; merge reads .gff3 and .gff3.gz files` |
| An output name that does not end in `.gff3` or `.txt` (e.g. `merged.zip`, `merged.gff3.gz`) | Fails before any input is read (exit code `2`): `Unrecognized output format: <file>; merge writes .gff3 or .txt files` |
| Only one input (one file given, or one file in `--input-dir`) | Fails (exit code `2`): `Only 1 GFF3 file found (<file>); merge needs at least 2` |
| No `.gff3` or `.gff3.gz` files in `--input-dir` | Fails (exit code `2`): `No .gff3 or .gff3.gz files found in <dir>` |
| No inputs, or both `--input-dir` and file paths | Fails (exit code `2`) |
| The output cannot be written (e.g. disk full, no permission) | Fails (exit code `11`) |
| Writing to stdout (`-o -`) fails (e.g. disk full on the redirect target, or the receiving program exits early) | Fails (exit code `11`): `Failed to write merged GFF3 to stdout; the output may be incomplete`. The cause is not reported, because Java's stdout stream does not keep it |

Notes:

* Input files must not change while the merge runs, because each file is read twice.
* A gzip input takes longer than a plain one: the second pass cannot jump to `##FASTA` inside
  compressed data, so it decompresses the annotation part again. For example, merging
  2 × 500 MB took 1.6 s from plain files and 2.5 s from `.gz` files.
* `merge` does not take `--fail-fast`, `--rules` or `--fixes`.
* Validate the merged result if needed:

```bash
$GFF3TOOLS merge -o merged.gff3 ERZ1.gff3 ERZ2.gff3 && $GFF3TOOLS validation merged.gff3
```

---

## Common options (`conversion`, `validation`, `translate`)

### `--fail-fast`

Stop processing at the first error instead of collecting all errors before exiting.
Useful when running in pipelines where you want to fail early.

```bash
$GFF3TOOLS conversion --fail-fast OZ026791.embl OZ026791.gff3
$GFF3TOOLS validation --fail-fast annotation.gff3
```

### `--rules` — override validation rule severities

Configure individual rule severities as `RULE_NAME:SEVERITY` pairs (case-insensitive),
separated by commas.

Available severities: `OFF`, `WARN`, `ERROR`

Available rules:

| Rule | Default | Description |
|------|---------|-------------|
| `FLATFILE_NO_SOURCE` | `WARN` | The flat file contains no source feature |
| `FLATFILE_NO_ONTOLOGY_FEATURE` | `WARN` | The flat file feature does not exist in the ontology |
| `GFF3_INVALID_RECORD` | `ERROR` | The record does not conform with GFF3 format |
| `GFF3_INVALID_HEADER` | `ERROR` | Invalid GFF3 header |

```bash
# Treat missing source as an error; silence ontology warnings
$GFF3TOOLS conversion \
  --rules FLATFILE_NO_SOURCE:ERROR,FLATFILE_NO_ONTOLOGY_FEATURE:OFF \
  OZ026791.embl OZ026791.gff3

# Downgrade an error to a warning during development
$GFF3TOOLS validation \
  --rules GFF3_INVALID_RECORD:WARN \
  annotation.gff3
```

### `--fixes` — toggle individual auto-fixes

Configure individual auto-fixes as `FIX_NAME:ON` or `FIX_NAME:OFF` pairs (case-insensitive),
separated by commas. Unlike `--rules`, which only affects how a violation is reported, a fix
actually mutates the feature or annotation being converted or validated.

Some subcommands force a specific fix off or on regardless of `--fixes`, because that
subcommand's own output would make the fix meaningless or wrong — for example `GAP_GENERATION`
is always off for `validation` (which discards its output) and for `conversion` in every
direction except FASTA → GFF3 (the only direction that should synthesize new features). Those
structural overrides always take precedence over `--fixes`.

`--fixes` is method-level only, mirroring `--rules`: `FIX_NAME:ON` or `FIX_NAME:OFF` only ever
toggles that one fix method, never a whole class or an unrelated validation class that happens
to share the same name (e.g. `ATTRIBUTES_VALUE` and `CHROMOSOME_NAME` are also `@Gff3Validation`
class names). `PROTEIN_ID_REMOVE` and `TRANSFORM_EXCLUSIVE_ATTRIBUTE_TO_NOTE` are disabled at the class
level by default, so `--fixes` cannot turn them on; toggling those requires
`default-rule-severities.properties` or the Java builder API.

Available fixes:

| Fix | Default | Description |
|------|---------|-------------|
| `ATTRIBUTES_VALUE` | `ON` | Change the attribute value of mod_base. Refer: Modified base abbreviations |
| `CDS_RNA_LOCUS` | `ON` | Transfers gene, gene_synonym, and locus_tag attributes from gene features to their corresponding CDS, rRNA, and tRNA child features based on location overlap |
| `CHROMOSOME_NAME` | `ON` | Normalises the chromosome_name of the FASTA header registered for the annotation's accession |
| `EC_NUMBER` | `ON` | Remove invalid EC_NUMBER values |
| `FASTA_HEADER_VALUE_NORMALISATION` | `ON` | Folds FASTA header values to ASCII7 and normalises controlled vocabulary fields to their canonical form |
| `GAP_ESTIMATED_LENGTH` | `ON` | Set estimated_length for a gap feature |
| `GAP_GENERATION` | `ON` | Add gap features for runs of N bases that no existing gap feature covers (forced off outside FASTA → GFF3 conversion) |
| `GENE_ASSOCIATED_FEATURE_REMOVAL` | `ON` | Removes gene features entry if locations are identical with gene associated features (CDS, rRNA, tRNA) |
| `LOCUS_TAG_ADD_TO_FEATURES_SHARING_THE_GENE` | `ON` | Adds locus tag attribute to the features with the gene attribute, considering first-seen pair as the correct one |
| `LOCUS_TAG_TO_UPPERCASE` | `ON` | Update the locus_tag value to upper case |
| `PRODUCT_WITH_EC_NUMBER` | `ON` | Derive EC_NUMBER from PRODUCT and clean PRODUCT value |
| `PROTEIN_ID_REMOVE` | `OFF` | Removes the protein ID from feature |
| `PUSHING_GENE_SYNONYM_ATTRIBUTE_TO_PARENT_FEATURES_ONLY` | `ON` | Pushes gene_synonym attribute to only persist at a parent level |
| `REMOVE_ATTRIBUTES` | `ON` | Remove attributes citation & compare from old_sequence feature |
| `REMOVE_ATTRIBUTES_DUPLICATE_VALUE` | `ON` | Remove the duplicate values in the old_locus_tag and locus_tag |
| `REMOVE_PSEUDOGENE_QUOTE` | `ON` | Remove single quotes from Pseudogene value |
| `REMOVE_TRANSLATION_ATTRIBUTE` | `ON` | Capture existing translation attribute into TranslationState and remove it from the feature |
| `RENAME_ATTRIBUTES` | `ON` | Moves 'label' into 'Note' and renames 'mobile_element' to 'mobile_element_type' |
| `TRANSFORM_EXCLUSIVE_ATTRIBUTE_TO_NOTE` | `OFF` | Moves the value of one of the mutually exclusive feature attributes to the note attribute |
| `TRANSLATION` | `ON` | Translate CDS features and set the translation attribute |

```bash
# Disable locus_tag upper-casing while iterating on a submission
$GFF3TOOLS conversion \
  --fixes LOCUS_TAG_TO_UPPERCASE:OFF \
  OZ026791.embl OZ026791.gff3

# Skip EC_NUMBER cleanup during validation
$GFF3TOOLS validation \
  --fixes EC_NUMBER:OFF \
  annotation.gff3
```

---

## Memory

For large files, increase the JVM heap with `-Xmx`:

```bash
java -Xmx4G -jar gff3tools-*-all.jar conversion large_genome.embl large_genome.gff3
```

gff3tools will print a helpful message if it runs out of memory and exit with code `30`.
