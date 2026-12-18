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
package uk.ac.ebi.embl.gff3tools.gff3.reader;

import java.io.*;
import java.net.URLDecoder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import lombok.Getter;
import lombok.extern.slf4j.Slf4j;
import uk.ac.ebi.embl.gff3tools.exception.*;
import uk.ac.ebi.embl.gff3tools.gff3.*;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3Header;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3SequenceRegion;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3Species;
import uk.ac.ebi.embl.gff3tools.metrics.MetricsCollector;
import uk.ac.ebi.embl.gff3tools.utils.Gff3Utils;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;
import uk.ac.ebi.embl.gff3tools.validation.ValidationEngine;
import uk.ac.ebi.embl.gff3tools.validation.builtin.FastaSectionReadableValidation;
import uk.ac.ebi.embl.gff3tools.validation.provider.GFF3TranslationReaderProvider;
import uk.ac.ebi.embl.gff3tools.validation.provider.SequenceRegionProvider;
import uk.ac.ebi.embl.gff3tools.validation.provider.TaxonAccessionRegistry;
import uk.ac.ebi.embl.gff3tools.validation.provider.TaxonomyIdentifier;
import uk.ac.ebi.embl.gff3tools.validation.provider.TranslationState;

@Slf4j
public class GFF3FileReader implements AutoCloseable {

    static Pattern VERSION_DIRECTIVE = Pattern.compile(
            "^##gff-version (?<version>(?<major>[0-9]+)(\\.(?<minor>[0-9]+)(:?\\.(?<patch>[0-9]+))?)?)\\s*$");
    static Pattern SPECIES_DIRECTIVE = Pattern.compile("^##species (?<species>.*)$");
    static Pattern SPECIES_TAX_ID_PATTERN = Pattern.compile("(?:^|[?&])id=(?<taxId>[0-9]+)(?:&.*)?$");
    static Pattern SEQUENCE_REGION_DIRECTIVE = Pattern.compile(
            "^##sequence-region\\s+(?<accession>(?<accessionId>[^.]+)(?:\\.(?<accessionVersion>\\d+))?)\\s+(?<start>[0-9]+)\\s+(?<end>[0-9]+)$");
    static Pattern RESOLUTION_DIRECTIVE = Pattern.compile("^###$");
    static Pattern TRANSLATION_ID_PATTERN = Pattern.compile("^>(?<translationId>.*)");
    static Pattern COMMENT = Pattern.compile("^#.*$");
    static Pattern INSDC_VERSION_DIRECTIVE = Pattern.compile("^#!insdc-gff-version\\s+(?<version>\\S+)\\s*$");

    BufferedReader bufferedReader;
    int lineCount;
    GFF3Annotation currentAnnotation;
    String currentAccession;
    Map<String, GFF3SequenceRegion> accessionSequenceRegionMap = new TreeMap<>();

    @Getter
    ValidationEngine validationEngine;

    public GFF3Species gff3Species;
    // The value of the first #!insdc-gff-version line before the first feature; null if none.
    private String insdcGffVersion;
    private Long speciesTaxId;
    private final Set<String> processedAccessions;
    // Annotations end at ##FASTA. Once it is reached, only the regions without features are left to
    // return: reading on would hit the first translation header and end the file before them.
    private boolean fastaReached;

    private final GFF3TranslationReader translationReader;

    // Used by GFF3 conversion process
    public GFF3FileReader(ValidationEngine validationEngine, Reader reader, Path gff3Path) {
        this.validationEngine = validationEngine;
        this.bufferedReader = new BufferedReader(reader);
        lineCount = 0;
        currentAnnotation = new GFF3Annotation();
        processedAccessions = new HashSet<>();
        translationReader = new GFF3TranslationReader(validationEngine, gff3Path);
        registerTranslationReader();
    }

    // Used by GFF3 processing pipeline
    public GFF3FileReader(ValidationEngine validationEngine, Path gff3Path) throws IOException {
        this(validationEngine, Files.newBufferedReader(gff3Path), gff3Path);
    }

    public GFF3Annotation readAnnotation() throws IOException, ValidationException {

        String line;
        GFF3Feature feature;
        while (!fastaReached && (line = readLine()) != null) {
            if (line.isBlank()) {
                // Ignore blank lines
                continue;
            }
            if (line.startsWith("##FASTA")) {
                fastaReached = true;
                break;
            }
            Matcher m = SPECIES_DIRECTIVE.matcher(line);
            if (m.matches()) {
                // Create species
                String species = m.group("species");
                gff3Species = new GFF3Species(species);
                Long taxId = extractTaxId(species);
                if (taxId != null) {
                    speciesTaxId = taxId;
                }
            } else if ((m = INSDC_VERSION_DIRECTIVE.matcher(line)).matches()) {
                // Recorded, never validated. Only the first one before any feature counts; the
                // line is usually second, but VERIFY in webin-gff3-stages puts regions above it.
                if (insdcGffVersion == null && currentAccession == null) {
                    insdcGffVersion = m.group("version");
                }
            } else if ((m = SEQUENCE_REGION_DIRECTIVE.matcher(line)).matches()) {
                // Create directive
                GFF3SequenceRegion sequenceRegion = readSequenceRegion(m);
                accessionSequenceRegionMap.put(sequenceRegion.accession(), sequenceRegion);
                registerSequenceRegion(sequenceRegion);
                registerTaxon(sequenceRegion.accession());
            } else if (RESOLUTION_DIRECTIVE.matcher(line).matches()) {
                if (!currentAnnotation.getFeatures().isEmpty() || currentAnnotation.getSequenceRegion() != null) {
                    GFF3Annotation previousAnnotation = currentAnnotation;
                    currentAnnotation = new GFF3Annotation();
                    validationEngine.validate(previousAnnotation, lineCount);
                    // Record it like the other return paths, or the featureless-region pass at the
                    // end of the file would emit this accession again as an empty annotation.
                    processedAccessions.add(previousAnnotation.getAccession());
                    return previousAnnotation;
                }
                continue;
            } else if ((feature = readFeature(line)) != null) {
                if (!feature.accession().equals(currentAccession)) {
                    // In case of different accession create a new GFF3Annotation and return the
                    // previous one.
                    currentAccession = feature.accession();
                    registerTaxon(currentAccession);
                    GFF3Annotation previousAnnotation = currentAnnotation;
                    currentAnnotation = new GFF3Annotation();
                    currentAnnotation.addFeature(feature);

                    // Validate and set the corresponding sequence region to the current annotation
                    validateAndSetSequenceRegion();

                    if (!previousAnnotation.getFeatures().isEmpty()) {
                        validationEngine.validate(previousAnnotation, lineCount);
                        processedAccessions.add(previousAnnotation.getAccession());
                        return previousAnnotation;
                    }
                } else {
                    currentAnnotation.addFeature(feature);
                }
            } else if (COMMENT.matcher(line).matches()) {
                // Skip comment
                continue;
            } else if (TRANSLATION_ID_PATTERN.matcher(line).matches()) {
                // FASTA records need a ##FASTA line before them. Either way they end the
                // annotations, so the one being read is still returned below.
                validationEngine.handleSyntacticError(
                        new FastaDirectiveMissingException(
                                lineCount,
                                "Protein sequences start on this line without a ##FASTA line before them; add ##FASTA above the first \">\" line"));
                fastaReached = true;
                break;
            } else {
                validationEngine.handleSyntacticError(
                        new InvalidGFF3RecordException(lineCount, "Invalid gff3 record \"" + line + "\""));
            }
        }

        // Handle the final annotation
        if (!currentAnnotation.getFeatures().isEmpty() || currentAnnotation.getSequenceRegion() != null) {
            GFF3Annotation finalAnnotation = currentAnnotation;
            currentAnnotation = new GFF3Annotation();
            validationEngine.validate(finalAnnotation, lineCount);
            processedAccessions.add(finalAnnotation.getAccession());
            return finalAnnotation;
        }

        // Handle all the GFF3 annotations without features.
        for (String accession : accessionSequenceRegionMap.keySet()) {
            if (!processedAccessions.contains(accession)) {
                GFF3Annotation annotation = new GFF3Annotation();
                annotation.setSequenceRegion(accessionSequenceRegionMap.get(accession));
                validationEngine.validate(annotation, lineCount);
                processedAccessions.add(accession);
                return annotation;
            }
        }
        return null;
    }

    @FunctionalInterface
    public interface AnnotationHandler<T> {
        void handle(T entry) throws WriteException, ValidationException, ReadException;
    }

    public void read(AnnotationHandler<GFF3Annotation> annotationHandler)
            throws ValidationException, ReadException, WriteException {

        try {
            GFF3Annotation previousAnnotation = null;
            GFF3Annotation currentAnnotation;
            /**
             * The GFF3 reader returns an annotation every time it encounters a '###' directive or when the accession
             * number of a feature changes.
             * Since an EMBL Flat File (FF) cannot have multiple entries with the same accession, all annotations
             * pertaining to the same accession
             * must be merged into a single EmblEntry before being written to the output.
             */
            while ((currentAnnotation = readAnnotation()) != null) {
                // Merge the annotations if the accession is the same
                if (isSameAnnotation(previousAnnotation, currentAnnotation)) {
                    previousAnnotation.merge(currentAnnotation);
                } else {
                    // The accession is different, so write the previous annotation to EMBL
                    if (previousAnnotation != null) {
                        // writeEntry(mapper, previousAnnotation, writer);
                        annotationHandler.handle(previousAnnotation);
                        validationEngine.releaseSequence(previousAnnotation.getAccession());
                    }
                    previousAnnotation = currentAnnotation;
                }
            }
            // After the loop, handle the last accumulated annotation.
            annotationHandler.handle(previousAnnotation);
            if (previousAnnotation != null) {
                validationEngine.releaseSequence(previousAnnotation.getAccession());
            }

            // End-of-file rules, on the line where reading stopped: the ##FASTA line or the last one.
            validationEngine.validate(new GFF3FileSummary(processedAccessions), lineCount);
            validationEngine.executeExits();
            failIfFastaUnreadableUnreported();
        } catch (IOException e) {
            throw new ReadException(e);
        }
    }

    /**
     * An unreadable {@code ##FASTA} loses every submitted protein, so the read fails unless
     * {@code FASTA_SECTION_UNREADABLE} already reported it: the rule is off, a warning, its class is
     * disabled, or the engine is read-only and runs no validations at all.
     */
    private void failIfFastaUnreadableUnreported() throws ReadException {
        boolean wasAllreadyReportedUnreadable = validationEngine.getCollectedErrors().stream()
                .anyMatch(error -> FastaSectionReadableValidation.RULE.equals(error.getValidationRule()));
        if (!wasAllreadyReportedUnreadable) {
            // Try reading, if fails will bubble up as ReadException.
            translationReader.getTranslationOffsets();
        }
    }

    private boolean isSameAnnotation(GFF3Annotation previousAnnotation, GFF3Annotation currentAnnotation) {
        return previousAnnotation != null && currentAnnotation.getAccession().equals(previousAnnotation.getAccession());
    }

    /**
     * Extracts a numeric NCBI taxon ID from a {@code ##species} directive value, e.g.
     * {@code https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=9662} or a bare numeric
     * ID. Returns {@code null} when the value isn't a recognisable NCBI taxon reference, so
     * parsing never fails on an unsupported species value.
     */
    private static Long extractTaxId(String species) {
        if (species == null) {
            return null;
        }
        String trimmed = species.trim();
        try {
            if (trimmed.matches("[0-9]+")) {
                return Long.parseLong(trimmed);
            }
            Matcher m = SPECIES_TAX_ID_PATTERN.matcher(trimmed);
            if (m.find()) {
                return Long.parseLong(m.group("taxId"));
            }
        } catch (NumberFormatException e) {
            return null;
        }
        return null;
    }

    private void registerSequenceRegion(GFF3SequenceRegion sequenceRegion) {
        ValidationContext context = validationEngine.getContext();
        if (!context.contains(SequenceRegionProvider.class)) {
            context.register(SequenceRegionProvider.class, new SequenceRegionProvider());
        }
        context.get(SequenceRegionProvider.class).record(sequenceRegion);
    }

    /**
     * Makes the GFF3 file's {@code ##FASTA} index reachable from the validations that check the
     * section's readability and headers, which run long before the reader gets to {@code ##FASTA}.
     * The section is read through its own handle on first use, so nothing is read if reading is
     * never requested.
     */
    private void registerTranslationReader() {
        if (validationEngine == null) {
            return;
        }
        validationEngine
                .getContext()
                .register(GFF3TranslationReader.class, new GFF3TranslationReaderProvider(translationReader));
    }

    /**
     * Records the feature's {@code ##FASTA} protein as its old translation in {@link TranslationState},
     * once per feature ID, so validation compares against it. Skipped without a state (a read-only
     * engine). A section that can't be read is skipped here; {@code FASTA_SECTION_UNREADABLE} reports
     * it, or {@link #failIfFastaUnreadableUnreported()} fails the read when that rule doesn't.
     */
    private void recordFastaTranslation(GFF3Feature feature) {
        if (validationEngine == null || !validationEngine.getContext().contains(TranslationState.class)) {
            return;
        }
        String featureId = feature.getId().orElse(null);
        String key = TranslationState.buildKey(feature.accession(), featureId);
        TranslationState state = validationEngine.getContext().get(TranslationState.class);
        if (key == null || state.get(key) != null) {
            return;
        }
        try {
            translationReader
                    .getTranslation(feature.accession(), featureId)
                    .ifPresent(translation -> state.record(key, translation, null));
        } catch (ReadException e) {
            log.debug("##FASTA translations could not be read: {}", e.getMessage());
        }
    }

    private void registerTaxon(String accession) {
        if (accession == null || speciesTaxId == null) {
            return;
        }
        ValidationContext context = validationEngine.getContext();
        if (!context.contains(TaxonAccessionRegistry.class)) {
            context.register(TaxonAccessionRegistry.class, new TaxonAccessionRegistry());
        }
        context.get(TaxonAccessionRegistry.class).record(accession, new TaxonomyIdentifier.ByTaxId(speciesTaxId));
    }

    private GFF3SequenceRegion readSequenceRegion(Matcher m) {

        Optional<Integer> accessionVersion = parseVersion(m.group("accessionVersion"));
        String accessionId = accessionVersion.isPresent() ? m.group("accessionId") : m.group("accession");
        long start = Long.parseLong(m.group("start"));
        long end = Long.parseLong(m.group("end"));

        return new GFF3SequenceRegion(accessionId, accessionVersion, start, end);
    }

    private GFF3Feature readFeature(String line) throws ValidationException {

        String[] parts = line.split("\t");
        if (parts.length < 9) {
            return null; // GFF3 features must have at least 9 fields
        }
        String accession = parts[0];
        String source = parts[1];
        String name = parts[2];
        String start_str = parts[3];
        String end_str = parts[4];
        String score = parts[5];
        String strand = parts[6];
        String phase = parts[7];
        String attributes = parts[8];

        Map<String, List<String>> attributesMap = attributesFromString(attributes);

        Optional<String> id = Optional.ofNullable(attributesMap.get("ID"))
                .filter((l) -> !l.isEmpty())
                .map((l) -> l.get(0));
        Optional<String> parentId = Optional.ofNullable(attributesMap.get(GFF3Attributes.ATTRIBUTE_PARENT))
                .filter((l) -> !l.isEmpty())
                .map((l) -> l.get(0));

        if (!accession.isEmpty()
                && !source.isEmpty()
                && !name.isEmpty()
                && (strand.equals("+") || strand.equals("-") || strand.equals(".") || strand.equals("?"))
                && isValidNumber(start_str)
                && isValidNumber(end_str)) {

            String[] accessionParts = accession.split("\\.", 2);
            Optional<Integer> accessionVersion =
                    accessionParts.length > 1 ? parseVersion(accessionParts[1]) : Optional.empty();
            String accessionId = accessionVersion.isPresent() ? accessionParts[0] : accession;

            long start = Long.parseLong(start_str);
            long end = Long.parseLong(end_str);

            GFF3Feature feature = new GFF3Feature(
                    id, parentId, accessionId, accessionVersion, source, name, start, end, score, strand, phase);
            feature.addAttributes(attributesMap);
            feature.setLine(lineCount);

            recordFastaTranslation(feature);
            validationEngine.validate(feature, lineCount);
            return feature;
        } else {
            return null;
        }
    }

    // Keep non-numeric and out-of-range suffixes verbatim, as in TTENA-310.
    private static Optional<Integer> parseVersion(String value) {
        if (value == null || !value.matches("0|[1-9][0-9]*")) {
            return Optional.empty();
        }
        try {
            return Optional.of(Integer.parseInt(value));
        } catch (NumberFormatException ex) {
            return Optional.empty();
        }
    }

    private boolean isValidNumber(String n) {
        byte[] bytes = n.getBytes();
        for (byte aByte : bytes) {
            if (aByte < '0' || aByte > '9') {
                return false;
            }
        }
        return true;
    }

    private void validateAndSetSequenceRegion() throws ValidationException {
        if (accessionSequenceRegionMap.containsKey(currentAccession)) {
            GFF3SequenceRegion sequenceRegion = accessionSequenceRegionMap.get(currentAccession);
            currentAnnotation.setSequenceRegion(sequenceRegion);
        } else {
            validationEngine.handleSyntacticError(new UndefinedSeqIdException(
                    lineCount, "Undefined sequence region for accession \"" + currentAccession + "\""));
        }
    }

    public Map<String, List<String>> attributesFromString(String line) {
        Map<String, List<String>> attributes = new LinkedHashMap<>();
        String[] parts = line.split(";");
        for (String part : parts) {
            if (part.contains("=")) {
                String[] keyValue = part.split("=");
                if (keyValue.length == 2) {
                    String key = keyValue[0].trim();
                    List<String> values = Arrays.stream(keyValue[1].trim().split(","))
                            .map(GFF3FileReader::urlDecode)
                            .toList();
                    Gff3Utils.addAttributes(attributes, key, values);
                }
            }
        }
        return attributes;
    }

    public GFF3Header readHeader() throws IOException, ValidationException {
        String line;
        while ((line = readLine()) != null) {
            if (line.isBlank()) {
                continue;
            }

            Matcher m = VERSION_DIRECTIVE.matcher(line);
            if (m.matches()) {
                GFF3Header header = new GFF3Header(m.group("version"));
                // The version header is not a validation target; record the file's GFF3 spec
                // straight on the collector when --metrics attached one.
                MetricsCollector metrics = validationEngine.getMetricsCollector();
                if (metrics != null) {
                    metrics.recordGff3Spec(header.version());
                }
                return header;
            } else if (!COMMENT.matcher(line).matches()) {
                validationEngine.handleSyntacticError(
                        new InvalidGFF3HeaderException(lineCount, "Invalid gff3 header \"" + line + "\""));
            }
        }
        validationEngine.handleSyntacticError(new InvalidGFF3HeaderException(lineCount, "GFF3 header not found"));
        return null;
    }

    /**
     * The translations belonging to one annotation, keyed as {@code accession|featureId}, in the
     * offset map's order. A lookup into a map built once per reader, not a scan: one document is
     * commonly written out as several subsets.
     */
    public Map<String, Long> getTranslationOffsetForAnnotation(GFF3Annotation annotation) throws ReadException {
        return translationReader.getTranslationOffsetsForAccession(annotation.getAccession());
    }

    public Map<String, Long> getTranslationOffsetMap() throws ReadException {
        return translationReader.getTranslationOffsets();
    }

    public String getTranslation(Long id) throws ReadException {
        return translationReader.readTranslation(id);
    }

    public GFF3Species getSpecies() {
        return gff3Species;
    }

    /**
     * The value of the first {@code #!insdc-gff-version} line before the first feature, or null if
     * there is none. Known once the annotations have been read. The value is not checked.
     */
    public String getInsdcGffVersion() {
        return insdcGffVersion;
    }

    private String readLine() throws IOException {
        this.lineCount++;
        return bufferedReader.readLine();
    }

    private static String urlDecode(String s) {
        return URLDecoder.decode(s, StandardCharsets.UTF_8);
    }

    @Override
    public void close() throws IOException {
        bufferedReader.close();
        translationReader.close();
    }
}
