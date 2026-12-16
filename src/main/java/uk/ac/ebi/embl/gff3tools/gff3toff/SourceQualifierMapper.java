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

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.Collectors;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import uk.ac.ebi.embl.api.entry.feature.SourceFeature;
import uk.ac.ebi.embl.api.entry.qualifier.Qualifier;
import uk.ac.ebi.embl.api.entry.qualifier.QualifierFactory;
import uk.ac.ebi.embl.api.entry.sequence.Sequence;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.gff3.directives.*;
import uk.ac.ebi.embl.gff3tools.sequence.fasta.header.utils.ControlledVocabularyUtils;
import uk.ac.ebi.embl.gff3tools.utils.ConversionUtils;
import uk.ac.ebi.ena.taxonomy.taxon.Taxon;
import uk.ac.ebi.ena.taxonomy.taxon.TaxonFactory;

/** Source-only policy shared by landmarks, master metadata and FASTA fallback. */
final class SourceQualifierMapper {
    private static final Set<String> SOURCE_QUALIFIERS = loadSourceQualifiers();
    private static final Set<String> CHROMOSOME_TYPES = Set.of("chromosome", "plasmid", "segment", "linkage_group");
    private static final Set<String> SOURCE_FLAGS =
            Set.of("environmental_sample", "germline", "macronuclear", "proviral", "rearranged", "transgenic", "focus");

    private static Set<String> loadSourceQualifiers() {
        String resource = "/source-qualifiers.txt";
        InputStream stream = SourceQualifierMapper.class.getResourceAsStream(resource);
        if (stream == null) {
            throw new IllegalStateException("Missing source qualifier resource: " + resource);
        }
        try (BufferedReader reader = new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8))) {
            return reader.lines()
                    .map(String::trim)
                    .filter(line -> !line.isEmpty() && !line.startsWith("#"))
                    .collect(Collectors.toUnmodifiableSet());
        } catch (IOException | java.io.UncheckedIOException e) {
            throw new IllegalStateException("Failed to read source qualifier resource: " + resource, e);
        }
    }

    private static final Set<String> LANDMARK_SKIP = Set.of("ID", "Parent", "partial", "Is_circular");
    private static final Set<String> LANDMARK_SINGLETONS =
            Set.of("organism", "mol_type", "chromosome", "plasmid", "segment", "linkage_group", "organelle");
    // Preserve the original logging category for existing logging configuration.
    private static final Logger LOGGER = LoggerFactory.getLogger(GFF3Mapper.class);
    private final Map<String, String> qmap = ConversionUtils.getGFF32FFQualifierMap();
    private final QualifierFactory qualifierFactory = new QualifierFactory();

    void applyLandmark(
            GFF3Feature gff3Feature, GFF3SequenceRegion sequenceRegion, Sequence sequence, SourceFeature source) {
        if (sequenceRegion == null
                || !gff3Feature.accession().equals(sequenceRegion.accession())
                || gff3Feature.getStart() != sequenceRegion.start()
                || gff3Feature.getEnd() != sequenceRegion.end()) {
            return;
        }
        long landmarkChromosomeTypes = gff3Feature.getAttributeKeys().stream()
                .map(key -> qmap.getOrDefault(key, key))
                .filter(CHROMOSOME_TYPES::contains)
                .distinct()
                .count();
        for (String key : gff3Feature.getAttributeKeys()) {
            if (LANDMARK_SKIP.contains(key)) {
                continue;
            }
            String qualifierName = qmap.getOrDefault(key, key);
            if (!SOURCE_QUALIFIERS.contains(qualifierName) && !"linkage_group".equals(qualifierName)) {
                continue;
            }
            List<String> values = gff3Feature.getAttributeList(key).orElse(List.of());
            if ("db_xref".equals(qualifierName)
                    && source.getQualifiers("db_xref").stream()
                            .map(Qualifier::getValue)
                            .filter(Objects::nonNull)
                            .anyMatch(value -> value.startsWith("taxon:"))) {
                values = values.stream()
                        .filter(value -> !value.startsWith("taxon:"))
                        .toList();
            }
            if (CHROMOSOME_TYPES.contains(qualifierName)
                    && (hasChromosomeQualifier(source) || landmarkChromosomeTypes > 1)) {
                continue;
            }
            if (LANDMARK_SINGLETONS.contains(qualifierName)) {
                // Dedicated metadata wins. Only fill an absent singleton when the landmark
                // supplies one unambiguous value; subsequent landmarks cannot override it.
                if (!source.getQualifiers(qualifierName).isEmpty()) {
                    continue;
                }
                values = values.stream()
                        .filter(value -> value != null && !value.isBlank())
                        .distinct()
                        .toList();
                if (values.size() != 1) {
                    continue;
                }
            }
            for (String value : values) {
                if (SOURCE_FLAGS.contains(qualifierName)) {
                    if ("true".equals(value)
                            && source.getQualifiers(qualifierName).isEmpty()) {
                        source.addQualifier(qualifierFactory.createQualifier(qualifierName));
                    }
                } else if ("organelle".equals(qualifierName)) {
                    mapChromosomeLocation(value, source);
                } else if (!("db_xref".equals(qualifierName) && hasXRef(source, value))
                        && source.getQualifiers(qualifierName).stream()
                                .noneMatch(q -> Objects.equals(q.getValue(), value))) {
                    source.addQualifier(qualifierFactory.createQualifier(qualifierName, value));
                    if ("mol_type".equals(qualifierName)) {
                        sequence.setMoleculeType(value);
                    } else if ("organism".equals(qualifierName)) {
                        Taxon taxon = source.getTaxon();
                        if (taxon == null) {
                            taxon = new TaxonFactory().createTaxon();
                            source.setTaxon(taxon);
                        }
                        if (taxon.getScientificName() == null) {
                            taxon.setScientificName(value);
                        }
                    }
                }
            }
        }
    }

    /**
     * Whether the source already carries this {@code database:accession}. The writer prints only
     * database and primary accession, so an xref with a secondary accession renders the same
     * {@code /db_xref} line as a plain one; adding the plain value would print it twice.
     */
    static boolean hasXRef(SourceFeature source, String value) {
        return source.getXRefs().stream()
                .anyMatch(x -> Objects.equals(value, x.getDatabase() + ":" + x.getPrimaryAccession()));
    }

    boolean hasChromosomeQualifier(SourceFeature sourceFt) {
        return !sourceFt.getQualifiers("chromosome").isEmpty()
                || !sourceFt.getQualifiers("plasmid").isEmpty()
                || !sourceFt.getQualifiers("segment").isEmpty()
                || !sourceFt.getQualifiers("linkage_group").isEmpty();
    }

    /**
     * Maps chromosome_type to the appropriate EMBL source feature qualifier.
     * Uses chromosome_name as the qualifier value when available.
     *
     * @param chromosomeType  the chromosome type string from the FASTA header
     * @param chromosomeName  the chromosome name (nullable) used as qualifier value
     * @param sourceFt        the source feature to add the qualifier to
     */
    void mapChromosomeType(String chromosomeType, String chromosomeName, SourceFeature sourceFt) {
        String qualifierName;
        switch (chromosomeType.toLowerCase()) {
            case "chromosome":
                qualifierName = "chromosome";
                break;
            case "plasmid":
                qualifierName = "plasmid";
                break;
            case "segment":
                qualifierName = "segment";
                break;
            case "linkage group":
            case "linkage_group":
                qualifierName = "linkage_group";
                break;
            case "monopartite":
                // Monopartite is a valid type but produces no source qualifier
                return;
            default:
                LOGGER.warn("Unrecognised chromosome_type value '{}'; skipping qualifier mapping", chromosomeType);
                return;
        }

        if (chromosomeName != null) {
            sourceFt.addQualifier(qualifierName, chromosomeName);
        } else {
            sourceFt.addQualifier(qualifierName);
        }
    }

    /**
     * Maps chromosome_location to the EMBL /organelle qualifier on the source feature. "Nucleus"
     * (eukaryotic default) and "Cytoplasm" (prokaryotic/plasmid default) are allowed values that map
     * to no /organelle qualifier (handled case-insensitively). All other values are matched
     * case-insensitively against the INSDC {@code /organelle} controlled vocabulary
     * ({@link ControlledVocabularyUtils.ChromosomeLocation}); this tool now owns validation of that
     * vocabulary, so unrecognised values are rejected here rather than passed through to EMBL.
     *
     * @param chromosomeLocation  the chromosome location string from the FASTA header
     * @param sourceFt            the source feature to add the qualifier to
     */
    void mapChromosomeLocation(String chromosomeLocation, SourceFeature sourceFt) {
        if (ControlledVocabularyUtils.ChromosomeLocation.NUCLEUS.getValue().equalsIgnoreCase(chromosomeLocation)
                || ControlledVocabularyUtils.ChromosomeLocation.CYTOPLASM
                        .getValue()
                        .equalsIgnoreCase(chromosomeLocation)) {
            // Nucleus/Cytoplasm denote the default location -- no organelle qualifier needed
            return;
        }

        Optional<String> canonical = ControlledVocabularyUtils.canonicalise(
                ControlledVocabularyUtils.ChromosomeLocation.class, chromosomeLocation);
        if (canonical.isEmpty()) {
            LOGGER.warn(
                    "Unrecognised chromosome_location value '{}'; skipping organelle qualifier mapping",
                    chromosomeLocation);
            return;
        }

        sourceFt.addQualifier("organelle", canonical.get().toLowerCase());
    }
}
