/*
 * Copyright 2025 EMBL - European Bioinformatics Institute
 * Licensed under the Apache License, Version 2.0 (the "License"); you may not use this
 * file except in compliance with the License. You may obtain a copy of the License at
 * http://www.apache.org/licenses/LICENSE-2.0
 * Unless required by applicable law or agreed to in writing, software distributed under the
 * License is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR
 * CONDITIONS OF ANY KIND, either express or implied. See the License for the
 * specific language governing permissions and limitations under the License.
 */
package uk.ac.ebi.embl.gff3tools.gff3toff;

import java.util.*;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import uk.ac.ebi.embl.api.AccessionMatcher;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.Text;
import uk.ac.ebi.embl.api.entry.XRef;
import uk.ac.ebi.embl.api.entry.feature.SourceFeature;
import uk.ac.ebi.embl.api.entry.location.*;
import uk.ac.ebi.embl.api.entry.qualifier.QualifierFactory;
import uk.ac.ebi.embl.api.entry.reference.*;
import uk.ac.ebi.embl.api.entry.sequence.Sequence;
import uk.ac.ebi.embl.gff3tools.gff3.directives.*;
import uk.ac.ebi.embl.gff3tools.metadata.CrossReference;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadata;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadataProvider;
import uk.ac.ebi.embl.gff3tools.metadata.ReferenceData;
import uk.ac.ebi.embl.gff3tools.metadata.SourceQualifierData;
import uk.ac.ebi.ena.taxonomy.taxon.Taxon;
import uk.ac.ebi.ena.taxonomy.taxon.TaxonFactory;

/** Maps master metadata without retaining per-entry conversion state. */
final class MasterMetadataMapper {
    /** Target content width for CC lines (80 total = 5-col prefix + 75). */
    private static final int CC_LINE_WIDTH = 75;
    // Preserve the original logging category for existing logging configuration.
    private static final Logger LOGGER = LoggerFactory.getLogger(GFF3Mapper.class);
    private final MasterMetadataProvider metadataProvider;
    private final SourceQualifierMapper sourceQualifierMapper;
    private final LocationFactory locationFactory = new LocationFactory();
    private final QualifierFactory qualifierFactory = new QualifierFactory();

    MasterMetadataMapper(MasterMetadataProvider metadataProvider, SourceQualifierMapper sourceQualifierMapper) {
        this.metadataProvider = metadataProvider;
        this.sourceQualifierMapper = sourceQualifierMapper;
    }

    /**
     * Applies MasterMetadata to the EMBL entry, sequence, and source feature.
     * Gracefully skips if no metadata provider is available or no metadata is found for the seqId.
     */
    List<Reference> apply(GFF3SequenceRegion sequenceRegion, Entry entry, Sequence sequence, SourceFeature sourceFt) {
        if (metadataProvider == null) {
            return List.of();
        }
        if (sequenceRegion == null) {
            return List.of();
        }

        Optional<MasterMetadata> opt = metadataProvider.getMetadata(sequenceRegion.lookupIds());
        if (opt.isEmpty()) {
            LOGGER.debug(
                    "No master metadata found for seqId '{}'; skipping metadata mapping", sequenceRegion.accession());
            return List.of();
        }

        MasterMetadata m = opt.get();

        // WGS set master entries describe a SET that contains many per-contig entries.
        // When converting one of those per-contig entries we must materialise contig-
        // level fields (dataClass=WGS, per-contig length, RP, SET cross-references)
        // instead of inheriting the SET-level master fields verbatim.
        boolean isWgsContig = "WGS".equalsIgnoreCase(m.getContigDataclass());
        long contigLength = isWgsContig ? sequenceRegion.end() - sequenceRegion.start() + 1 : 0L;

        mapEntryFields(m, sequenceRegion, entry, sequence, sourceFt, isWgsContig);
        mapTaxonomy(m, sourceFt, isWgsContig);
        mapDatesAndLength(m, sequenceRegion, entry, isWgsContig, contigLength);
        // Use the same selected length as the ID line, not the raw region length.
        List<Reference> references =
                mapReferencesAndCrossReferences(m, entry, isWgsContig, entry.getIdLineSequenceLength());
        mapSampleAndSearchFields(m, entry, sourceFt, isWgsContig);
        return references;
    }

    private void mapEntryFields(
            MasterMetadata m,
            GFF3SequenceRegion sequenceRegion,
            Entry entry,
            Sequence sequence,
            SourceFeature sourceFt,
            boolean isWgsContig) {
        // DE line: description (title as fallback)
        if (m.getDescription() != null) {
            entry.setDescription(new Text(m.getDescription()));
        } else if (m.getTitle() != null) {
            entry.setDescription(new Text(m.getTitle()));
        }

        // Molecule type: ID line field 4 + /mol_type source qualifier
        if (m.getMoleculeType() != null) {
            sequence.setMoleculeType(m.getMoleculeType());
            sourceFt.addQualifier("mol_type", m.getMoleculeType());
        }

        // Chromosome type and name
        if (m.getChromosomeType() != null) {
            sourceQualifierMapper.mapChromosomeType(m.getChromosomeType(), m.getChromosomeName(), sourceFt);
        } else if (m.getChromosomeName() != null) {
            sourceFt.addQualifier("chromosome", m.getChromosomeName());
        }

        // Chromosome location -> /organelle qualifier
        if (m.getChromosomeLocation() != null) {
            sourceQualifierMapper.mapChromosomeLocation(m.getChromosomeLocation(), sourceFt);
        }

        // Division: ID line taxonomic division field
        if (m.getDivision() != null) {
            entry.setDivision(m.getDivision());
        }

        // Data class: ID line data class field. For WGS contig entries the master's
        // dataClass is "SET" (it describes the containing set), so prefer the contig
        // dataClass when present.
        String effectiveDataClass = isWgsContig ? m.getContigDataclass() : m.getDataClass();
        if (effectiveDataClass != null) {
            entry.setDataClass(effectiveDataClass);
        }

        // Accession: primary accession (only when GFF3 ##sequence-region provides no accession)
        if (m.getAccession() != null && entry.getPrimaryAccession() == null) {
            entry.setPrimaryAccession(m.getAccession());
        }

        // Secondary accessions: AC line
        if (m.getSecondaryAccessions() != null) {
            for (String acc : m.getSecondaryAccessions()) {
                entry.addSecondaryAccession(new Text(acc));
            }
        }

        // The sequence-region version takes precedence, then the master's sequence version,
        // falling back to entry version for older masters.
        if (m.getVersion() != null) {
            entry.setVersion(m.getVersion());
        }
        if (sequenceRegion.accessionVersion().isEmpty()) {
            Integer sequenceVersion = m.getSequenceVersion() != null ? m.getSequenceVersion() : m.getVersion();
            if (sequenceVersion != null) {
                sequence.setVersion(sequenceVersion);
            }
        }

        // Keywords: KW line
        if (m.getKeywords() != null) {
            for (String kw : m.getKeywords()) {
                entry.addKeyword(new Text(kw));
            }
        }
        // For WGS contigs the reference flatfile carries `KW   WGS.`; add it when absent.
        if (isWgsContig) {
            boolean hasWgsKeyword = entry.getKeywords().stream()
                    .map(Text::getText)
                    .filter(Objects::nonNull)
                    .anyMatch("WGS"::equalsIgnoreCase);
            if (!hasWgsKeyword) {
                entry.addKeyword(new Text("WGS"));
            }
        }

        // Comment: CC line
        if (m.getComment() != null) {
            // Pre-wrap to EMBL's ~75-col content width. CCWriter preserves
            // submitter-provided line breaks but only force-breaks at 200 cols,
            // so an unwrapped master.json comment would emit as one or two
            // very long CC lines.
            entry.setComment(new Text(wrapCommentText(m.getComment(), CC_LINE_WIDTH)));
        }
    }

    private void mapTaxonomy(MasterMetadata m, SourceFeature sourceFt, boolean isWgsContig) {
        // Taxon: source feature /db_xref "taxon:<value>"
        if (m.getTaxon() != null) {
            sourceFt.addQualifier("db_xref", "taxon:" + m.getTaxon());
        }

        // Scientific name: source feature /organism
        if (m.getScientificName() != null) {
            sourceFt.addQualifier("organism", m.getScientificName());
        }

        // Common name: source feature /note with prefix.
        if (m.getCommonName() != null
                && sourceFt.getQualifiers("note").stream()
                        .noneMatch(q -> Objects.equals(q.getValue(), "common name: " + m.getCommonName()))) {
            sourceFt.addQualifier("note", "common name: " + m.getCommonName());
        }

        // Populate the SourceFeature Taxon whenever any taxon-shaped field is set.
        // The EMBL OS/OC writers read scientificName/lineage from sourceFeature.getTaxon();
        // building the Taxon only when lineage is set would silently drop OS for entries
        // that carry only scientificName or taxId.
        if (m.getLineage() != null
                || m.getScientificName() != null
                || m.getCommonName() != null
                || m.getTaxon() != null) {
            Taxon taxon = sourceFt.getTaxon();
            if (taxon == null) {
                taxon = new TaxonFactory().createTaxon();
                sourceFt.setTaxon(taxon);
            }
            if (m.getLineage() != null) {
                String lineage = m.getLineage();
                // The OC writer supplies the final period.
                taxon.setLineage(lineage.endsWith(".") ? lineage.substring(0, lineage.length() - 1) : lineage);
            }
            if (m.getScientificName() != null && taxon.getScientificName() == null) {
                taxon.setScientificName(m.getScientificName());
            }
            if (m.getCommonName() != null && taxon.getCommonName() == null) {
                taxon.setCommonName(m.getCommonName());
            }
            if (m.getTaxon() != null && taxon.getTaxId() == null) {
                try {
                    taxon.setTaxId(Long.parseLong(m.getTaxon()));
                } catch (NumberFormatException ignored) {
                    // taxon field is not numeric; skip
                }
            }
        }
    }

    private List<Reference> mapReferencesAndCrossReferences(
            MasterMetadata m, Entry entry, boolean isWgsContig, long idLineLength) {
        // Project: PR line
        if (m.getProject() != null) {
            entry.addProjectAccession(new Text(m.getProject()));
        }

        // All master references span the output entry when its length is known.
        Long rpLength = idLineLength > 0 ? idLineLength : null;
        List<Reference> references = new ArrayList<>();
        if (m.getReferences() != null) {
            for (ReferenceData refData : m.getReferences()) {
                references.add(mapReference(refData, entry, rpLength));
            }
        }

        // DR lines: database cross-references (ordered to match EMBL convention)
        if (m.getMd5() != null) {
            addXRefIfAbsent(entry, "MD5", m.getMd5(), null);
        }
        // SET links describe the master, independently of contig materialization. A WGS contig
        // master always carries them, whatever its own data class says.
        if (isWgsContig
                || "SET".equalsIgnoreCase(m.getDataClass())
                || "WGS".equalsIgnoreCase(m.getDataClass())
                || "CON".equalsIgnoreCase(m.getDataClass())) {
            if (m.getAccession() != null) {
                addXRefIfAbsent(entry, "ENA", m.getAccession(), "SET");
            }
            String rootSet = wgsRootSetAccession(m.getWgsSet());
            if (m.getWgsSet() == null && m.getAccession() != null) {
                // Only a set-shaped accession (prefix + version + number, e.g. CAXMYH010000000)
                // has a root set. An ordinary sequence accession such as CM000001 parses with no
                // version part, and padding its prefix would invent a link to a set that does
                // not exist.
                AccessionMatcher.Accession accession = AccessionMatcher.getSplittedAccession(m.getAccession());
                if (accession != null
                        && accession.prefix != null
                        && !accession.prefix.isEmpty()
                        && accession.version != null
                        && !accession.version.isEmpty()) {
                    rootSet = accession.prefix + "0".repeat(m.getAccession().length() - accession.prefix.length());
                }
            }
            if (rootSet != null) {
                addXRefIfAbsent(entry, "ENA", rootSet, "SET");
            }
        }
        if (m.getRunAccessions() != null) {
            for (String run : m.getRunAccessions()) {
                addXRefIfAbsent(entry, "ENA", run, null);
            }
        }
        // BioProject is never emitted as DR (existing contract).
        if (m.getPublications() != null) {
            for (CrossReference pub : m.getPublications()) {
                if (pub.getSource() != null && pub.getId() != null && !"BioProject".equalsIgnoreCase(pub.getSource())) {
                    addXRefIfAbsent(entry, pub.getSource(), pub.getId(), pub.getSecondaryId());
                }
            }
        }
        return references;
    }

    /** Xrefs that differ only by secondary accession are kept: the secondary is data. */
    private void addXRefIfAbsent(Entry entry, String database, String primary, String secondary) {
        if (entry.getXRefs().stream()
                .noneMatch(x -> sameDatabase(database, x.getDatabase())
                        && Objects.equals(primary, x.getPrimaryAccession())
                        && Objects.equals(secondary, x.getSecondaryAccession()))) {
            entry.addXRef(new XRef(database, primary, secondary));
        }
    }

    private static boolean sameDatabase(String a, String b) {
        return a == null ? b == null : a.equalsIgnoreCase(b);
    }

    private void mapDatesAndLength(
            MasterMetadata m, GFF3SequenceRegion sequenceRegion, Entry entry, boolean isWgsContig, long contigLength) {
        // DT lines: first public and last updated (dates + release numbers)
        if (m.getFirstPublic() != null) {
            Date date = ReferenceMapper.parseDate(m.getFirstPublic());
            if (date != null) {
                entry.setFirstPublic(date);
            }
        }
        if (m.getFirstPublicRelease() != null) {
            entry.setFirstPublicRelease(m.getFirstPublicRelease());
        }
        if (m.getLastUpdated() != null) {
            Date date = ReferenceMapper.parseDate(m.getLastUpdated());
            if (date != null) {
                entry.setLastUpdated(date);
            }
        }
        if (m.getLastUpdatedRelease() != null) {
            entry.setLastUpdatedRelease(m.getLastUpdatedRelease());
        }

        // Sequence length: ID line BP/SQ count.
        // For WGS contigs the master.json sequenceLength is the SET-level contig count
        // (e.g. 11435), not the per-contig length. The actual per-contig length comes
        // from the GFF3 ##sequence-region directive. The EMBL Sequence model only
        // surfaces a non-zero length when a byte buffer / contigs / AGP rows are
        // populated, none of which apply to a GFF3-only entry, so we route the per-
        // contig length through idLineSequenceLength + annotationOnlyCON the same way
        // we already do for non-SET non-WGS entries.
        // For non-WGS entries, the IDWriter only uses idLineSequenceLength for
        // SET/master/annotationOnlyCON entries, so for non-SET entries we set
        // annotationOnlyCON so the IDWriter picks up the length.
        // EMBL masters carry no length, so fall back to ##sequence-region; otherwise the entry is "0 BP".
        if (isWgsContig) {
            if (contigLength > 0) {
                entry.setIdLineSequenceLength(contigLength);
                entry.setAnnotationOnlyCON(true);
            }
        } else if (m.getSequenceLength() != null && m.getSequenceLength() > 0) {
            entry.setIdLineSequenceLength(m.getSequenceLength());
            if (!"SET".equals(entry.getDataClass())) {
                entry.setAnnotationOnlyCON(true);
            }
        } else {
            long regionLength = sequenceRegion.end() - sequenceRegion.start() + 1;
            if (regionLength > 0) {
                entry.setIdLineSequenceLength(regionLength);
                if (!"SET".equals(entry.getDataClass())) {
                    entry.setAnnotationOnlyCON(true);
                }
            }
        }
    }

    private void mapSampleAndSearchFields(MasterMetadata m, Entry entry, SourceFeature sourceFt, boolean isWgsContig) {
        // Sample: DR BioSample line. BioSample is a tripartite EBI/NCBI/DDBJ
        // collaboration, so SAMEA, SAMN, and SAMD are all valid BioSample accessions.
        // ERS accessions are ENA sample aliases, not BioSample identifiers, and are skipped.
        // The sample-derived DR has no secondary, so skip it if any BioSample DR already names it.
        if (m.getSample() != null
                && (m.getSample().startsWith("SAMEA")
                        || m.getSample().startsWith("SAMN")
                        || m.getSample().startsWith("SAMD"))
                && entry.getXRefs().stream()
                        .noneMatch(x -> sameDatabase("BioSample", x.getDatabase())
                                && Objects.equals(m.getSample(), x.getPrimaryAccession()))) {
            addXRefIfAbsent(entry, "BioSample", m.getSample(), null);
        }

        // Search fields: source feature qualifiers (geo_loc_name, collection_date, isolate, etc.)
        if (m.isEmblSource() && m.getSourceQualifiers() != null) {
            for (SourceQualifierData qualifier : m.getSourceQualifiers()) {
                String name = qualifier.name();
                String value = qualifier.value();
                if ("organism".equals(name)
                        || "mol_type".equals(name)
                        || ("db_xref".equals(name) && value != null && value.startsWith("taxon:"))) {
                    continue;
                }
                if ("db_xref".equals(name) && value != null && value.indexOf(':') > 0) {
                    int separator = value.indexOf(':');
                    XRef xref = new XRef(value.substring(0, separator), value.substring(separator + 1));
                    if (!SourceQualifierMapper.hasXRef(sourceFt, value)
                            && sourceFt.getQualifiers("db_xref").stream()
                                    .noneMatch(q -> Objects.equals(value, q.getValue()))) {
                        sourceFt.addXRef(xref);
                    }
                    continue;
                }
                boolean exists = sourceFt.getQualifiers(name).stream()
                        .anyMatch(q -> Objects.equals(value, q.getValue())
                                || ("organelle".equals(name) && value != null && value.equalsIgnoreCase(q.getValue())));
                if (!exists) {
                    if (value == null) {
                        sourceFt.addQualifier(qualifierFactory.createQualifier(name));
                    } else {
                        sourceFt.addQualifier(name, value);
                    }
                }
            }
        } else if (m.getSearchFields() != null) {
            mapSearchFields(m.getSearchFields(), sourceFt, isWgsContig);
        }
    }

    /**
     * Maps a ReferenceData to an EMBL Reference (see {@link ReferenceMapper}) and adds it to
     * the entry. When {@code rpLength} is non-null the Reference is given an RP range of
     * 1..rpLength, the length of the whole output entry.
     */
    private Reference mapReference(ReferenceData refData, Entry entry, Long rpLength) {
        Reference reference = ReferenceMapper.map(refData);

        if (rpLength != null && rpLength > 0) {
            Order<LocalRange> rpLocations = new Order<>();
            rpLocations.addLocation(locationFactory.createLocalRange(1L, rpLength));
            reference.setLocations(rpLocations);
        }

        entry.addReference(reference);
        return reference;
    }

    /** Align only references created from the master with the length the ID writer will emit. */
    void finalizeReferenceRanges(Entry entry, List<Reference> references) {
        Sequence sequence = entry.getSequence();
        if (sequence == null) {
            return;
        }
        long length = sequence.getLength();
        if (length == 0 && (entry.isMaster() || "SET".equals(entry.getDataClass()) || entry.isAnnotationOnlyCON())) {
            length = entry.getIdLineSequenceLength();
        }
        if (length <= 0) {
            return;
        }
        for (Reference reference : references) {
            Order<LocalRange> locations = new Order<>();
            locations.addLocation(locationFactory.createLocalRange(1L, length));
            reference.setLocations(locations);
        }
    }

    /**
     * Derives the WGS "root set" accession from the master entry's {@code wgsSet} field.
     *
     * <p>WGS set accessions come in two forms:
     * <ul>
     *   <li>4-letter prefix (legacy): {@code XXXX01} → {@code XXXX00000000} (12 chars)</li>
     *   <li>6-letter prefix (modern): {@code XXXXXX01} → {@code XXXXXX000000000} (15 chars)</li>
     * </ul>
     *
     * <p>Returns null when {@code wgsSet} is null or has fewer than 4 leading letters.
     */
    static String wgsRootSetAccession(String wgsSet) {
        if (wgsSet == null) {
            return null;
        }
        StringBuilder prefix = new StringBuilder();
        for (int i = 0; i < wgsSet.length() && prefix.length() < 6; i++) {
            char c = wgsSet.charAt(i);
            if (Character.isLetter(c)) {
                prefix.append(Character.toUpperCase(c));
            } else {
                break;
            }
        }
        if (prefix.length() < 4) {
            return null;
        }
        // Pad to 12 chars for 4-letter prefixes, 15 chars for 6-letter prefixes.
        int targetLength = prefix.length() <= 4 ? 12 : 15;
        while (prefix.length() < targetLength) {
            prefix.append('0');
        }
        return prefix.toString();
    }

    /**
     * Word-wrap a comment string to {@code maxWidth}-column lines, preserving any
     * existing line breaks. Words longer than {@code maxWidth} are kept on their own
     * line and not broken (CCWriter will force-break them if needed).
     */
    private static String wrapCommentText(String text, int maxWidth) {
        StringBuilder out = new StringBuilder();
        boolean firstParagraph = true;
        for (String paragraph : text.split("\n", -1)) {
            if (!firstParagraph) {
                out.append('\n');
            }
            firstParagraph = false;
            if (paragraph.isEmpty()) {
                continue;
            }
            StringBuilder line = new StringBuilder();
            for (String word : paragraph.split(" +")) {
                if (word.isEmpty()) {
                    continue;
                }
                if (line.length() == 0) {
                    line.append(word);
                } else if (line.length() + 1 + word.length() <= maxWidth) {
                    line.append(' ').append(word);
                } else {
                    out.append(line).append('\n');
                    line.setLength(0);
                    line.append(word);
                }
            }
            if (line.length() > 0) {
                out.append(line);
            }
        }
        return out.toString();
    }

    /**
     * Keys from searchFields that are already handled by other MasterMetadata fields
     * or are not valid source feature qualifiers. Skipping `chromosome`/`plasmid`/`segment`/
     * `linkage_group`/`organelle` avoids emitting these qualifiers twice when the same value
     * is present both at the top level (chromosomeName / chromosomeLocation) and inside
     * searchFields. `mol_type` and `organism` are likewise emitted from the dedicated
     * moleculeType/scientificName paths.
     */
    private static final Set<String> SEARCH_FIELDS_SKIP = Set.of(
            "organism",
            "mol_type",
            "topology",
            "tax_division",
            "md5_checksum",
            "country",
            "chromosome",
            "plasmid",
            "segment",
            "linkage_group",
            "organelle");

    /** Maps searchFields entries to source feature qualifiers. */
    private void mapSearchFields(Map<String, String> searchFields, SourceFeature sourceFt, boolean isWgsContig) {
        for (Map.Entry<String, String> field : searchFields.entrySet()) {
            String key = field.getKey();
            String value = field.getValue();
            if (value == null || value.isBlank() || SEARCH_FIELDS_SKIP.contains(key)) {
                continue;
            }
            // Taxon db_xref is emitted from the dedicated taxon path; skip duplicates here
            // while preserving legitimate non-taxon db_xref values.
            if ("db_xref".equals(key) && value.startsWith("taxon:")) {
                continue;
            }
            if (sourceFt.getQualifiers(key).stream().noneMatch(q -> Objects.equals(value, q.getValue()))
                    && !("db_xref".equals(key) && SourceQualifierMapper.hasXRef(sourceFt, value))) {
                sourceFt.addQualifier(key, value);
            }
        }
        // /environmental_sample is a valueless qualifier implied by metagenome_source
        String metagenomeSource = searchFields.get("metagenome_source");
        if (metagenomeSource != null && !metagenomeSource.isBlank()) {
            sourceFt.addQualifier(qualifierFactory.createQualifier("environmental_sample"));
        }
    }
}
