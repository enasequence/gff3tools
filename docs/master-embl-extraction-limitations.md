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
master, so an EMBL master does not trigger the WGS-contig mapping path (contig data class
and `KW WGS`). A SET accession alone is not treated as WGS. The master's own ID-line
data class is carried over as `dataClass`. SET, WGS and CON masters can nevertheless
produce `ENA; ...; SET` back-links independently of that path: the master accession, and
a root-set accession when the master is set-shaped (prefix, version and number, such as
`CAXMYH010000000`, giving `CAXMYH000000000`). An ordinary accession such as `CM000001`
has no version part, so it gets only the master link. References use the output
entry range when its length is known, as described below.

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

Source qualifier occurrences retained by the parser are kept separately from scalar JSON
search fields. The sequencetools `FeatureReader` stores a `db_xref` only when it matches
`taxon:<id>` (as the source tax ID); any other `db_xref` value is not added to the
feature, so it cannot be recovered or propagated by this extractor. This is a
pre-existing parser limitation, outside TTENA-14 parity scope. Mapping emits distinct
name/value pairs once, including valueless flags.
Organism and taxon use the dedicated taxonomy path; the ID molecule type takes
precedence over the source qualifier. Chromosome and organelle occurrences are retained
even when the scalar representation is ambiguous.

The EMBL and JSON paths differ for `/country`: an EMBL master's `/country` is emitted as
written, as getsetff does, while the JSON `searchFields` path never emits it (it is in
`SEARCH_FIELDS_SKIP`; current masters use `geo_loc_name`).

## References

References are extracted via the typed reference mapper. Malformed references without a
publication are skipped; the mapper's supported identifier and location restrictions
remain. For EMBL and JSON masters, `MasterMetadataMapper` substitutes a full-entry
RP when the output length is positive. For a non-positive length it does not substitute a range. The two-entry EMBL
tests assert 1–500 and 1–600 output in both mapping orders. The reverse-order test
removes a location from the second entry's existing collection and verifies that the first
entry and the metadata reference snapshot remain unchanged.

### Reference rendering coverage and approved thesis difference

Rendered round-trip tests exercise the real submission, article and patent fixtures.
The thesis fixture renders with a double final period before mapping and a single final
period after mapping; the user approved the single period, and the test pins that difference.
This approval does not establish byte-for-byte equivalence.

The source-qualifier extraction test injects non-taxon xrefs into an in-memory Entry; it
does not prove that EMBL parsing preserves them. The parser loss described above is a
pre-existing limitation outside TTENA-14 parity scope.
