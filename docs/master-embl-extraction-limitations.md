# EMBL master metadata extraction limitations

`--master-entry` / `-m` accepts an EMBL flatfile master. It is parsed with the
sequencetools `EmblEntryReader` and adapted by `EmblEntryMetadataSource` into the same
`MasterMetadata` model used for master JSON. The adaptation is partial and lossy; this
page lists exactly what is and is not carried over.

## Scope: a global fallback

An EMBL master is a **global fallback**: the same extracted metadata is applied to
**every** entry converted from the GFF3 input, whatever its seqId. Only information that
is valid for all of those entries should be propagated, which is why the length and most
DR lines are deliberately dropped (below).

The sequencetools reader never populates `contigDataclass` or a WGS set for an EMBL
master, so an EMBL master never triggers the WGS-contig mapping path (contig data class,
per-contig RP, `ENA; ...; SET` back-links, `KW WGS`). A SET accession alone is not treated
as WGS. The master's own ID-line data class (e.g. `SET`) is carried over as `dataClass`.

## ID-line length: not propagated

The number on the master's ID line is never a per-entry length: for a SET master
(`...; SET; INV; 63 SQ.`) it is the contig count, and for a CON master it is the length of
the assembled master sequence. The reader stores it as `idLineSequenceLength`
regardless, so the extractor ignores it and never sets `sequenceLength`.

Converted entries take their length from the GFF3 input instead: from attached sequence
data when `--sequence` is given, otherwise, when the master's data class is `SET` or
`CON`, from the `##sequence-region` extent. (An explicit `sequenceLength` in master JSON
keeps its existing behaviour; that path is unchanged.)

## DT dates

`DT` dates and release numbers are extracted. The reader turns each `DT` day into local
midnight in the JVM default time zone and the writer formats dates in the same zone, so
the extractor converts back with the same helper (`FlatFileDateUtils.getLocalDate`). The
calendar day therefore round-trips exactly whatever the default zone (no UTC shift).

## DR lines: allowlist

Only entry-level DR lines that describe the whole assembly are kept (database names
compared case-insensitively):

| DR database | Kept when | Effect |
| --- | --- | --- |
| `BioSample` | always | `DR BioSample` on every entry; also sets `sample` |
| `BioProject` | always | populates the project (`PR` line) when the master has no `PR`; the DR itself is suppressed |
| `ENA` | primary is a run accession (`ERR`/`SRR`/`DRR` + digits) | `DR ENA; <run>.` |
| `ENA` | secondary accession is `SET` | `DR ENA; <acc>; SET.` |

Every other DR is dropped, including sequence-specific ones such as `MD5`, `ENA-CON`,
`ENA` links to individual sequences, and literature links (`EuropePMC`, `PubMed`, ...).

BioProject DR publications remain suppressed under the existing JSON contract. Because
of that, the BioProject DR line and its secondary accession are not preserved. Changing
that contract needs an explicit decision.

When DR lines are written, duplicates are removed by database (case-insensitive),
primary and secondary accession. Explicit xrefs that differ only in their secondary
accession are intentionally kept as separate DR lines. A BioSample derived from
`sample` is not added when any BioSample DR (any secondary) already names it.

## Source qualifiers

- `/mol_type`: the ID-line molecule type is used. The `/mol_type` qualifier is used
  only as a fallback, and only when exactly one is present.
- `/chromosome`, `/plasmid`, `/segment`, `/linkage_group`: mapped only when exactly one
  qualifier of exactly one of these types is present. If the value is ambiguous (repeated,
  or more than one type), it is **dropped entirely**, not first-value-kept.
- `/organelle`: mapped only when exactly one is present; repeated values are dropped
  entirely. Values outside the supported controlled vocabulary cannot be emitted.
- `/organism`, `/db_xref="taxon:..."`: handled by the dedicated taxonomy path.
- All other qualifiers go into scalar search fields, which lose data:
  - a repeated qualifier keeps only its first valued occurrence (for example, only one
    non-taxon `/db_xref`);
  - valueless (flag) qualifiers are dropped;
  - `/country` is never emitted, and for WGS contig mapping `/geo_loc_name` and
    `/collection_date` are suppressed too.

## Not extracted

Rich EMBL references (`RN`/`RA`/`RT`/`RL`/`RX`/`RP`, including submission blocks) are not
reconstructed. Doing that needs a lossless reverse mapping onto the reference contract.
