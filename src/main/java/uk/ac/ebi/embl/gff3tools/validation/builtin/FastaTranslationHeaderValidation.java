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
package uk.ac.ebi.embl.gff3tools.validation.builtin;

import static uk.ac.ebi.embl.gff3tools.validation.meta.ValidationType.FILE;

import java.util.List;
import java.util.Set;
import java.util.function.Predicate;
import lombok.extern.slf4j.Slf4j;
import uk.ac.ebi.embl.gff3tools.exception.ReadException;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3FileSummary;
import uk.ac.ebi.embl.gff3tools.gff3.TranslationKey;
import uk.ac.ebi.embl.gff3tools.gff3.reader.GFF3TranslationReader;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;
import uk.ac.ebi.embl.gff3tools.validation.meta.Gff3Validation;
import uk.ac.ebi.embl.gff3tools.validation.meta.InjectContext;
import uk.ac.ebi.embl.gff3tools.validation.meta.ValidationMethod;

/**
 * Reports {@code ##FASTA} records that belong to no annotation of the file, once the whole file has
 * been read: {@code ##FASTA} is not ordered by annotation, so only then is every accession known.
 *
 * <p>Every header lands in exactly one rule: no accession part → {@link #HEADER_INVALID}; an
 * accession the file never annotates → {@link #WITHOUT_ANNOTATION}; an annotated accession but no
 * feature with that ID → {@code FASTA_TRANSLATION_WITHOUT_FEATURE}. Only the headers are compared:
 * the proteins are never read.
 */
@Slf4j
@Gff3Validation(name = "FASTA_TRANSLATION_HEADER")
public class FastaTranslationHeaderValidation {

    public static final String WITHOUT_ANNOTATION = "FASTA_TRANSLATION_WITHOUT_ANNOTATION";
    public static final String HEADER_INVALID = "FASTA_TRANSLATION_HEADER_INVALID";

    /** How many headers an error names before it only counts the rest. */
    static final int HEADERS_NAMED = 10;

    @InjectContext
    private ValidationContext context;

    @ValidationMethod(
            rule = WITHOUT_ANNOTATION,
            description = "Report ##FASTA records whose sequence has no annotation in the file",
            type = FILE)
    public void validateAnnotationKnown(GFF3FileSummary file, int line) throws ValidationException {
        // Unreadable headers are HEADER_INVALID's; the rest match as the ##FASTA writer does.
        List<String> unclaimed = headersWhere(header ->
                TranslationKey.accessionOf(header) != null && !TranslationKey.belongsToAny(header, file.accessions()));
        if (!unclaimed.isEmpty()) {
            throw new ValidationException(
                    WITHOUT_ANNOTATION,
                    line,
                    "%d ##FASTA record(s) belong to no sequence annotated in the file: %s"
                            .formatted(unclaimed.size(), headerList(unclaimed)));
        }
    }

    @ValidationMethod(
            rule = HEADER_INVALID,
            description = "Report ##FASTA records whose header is not accession|featureId",
            type = FILE)
    public void validateHeaderReadable(GFF3FileSummary file, int line) throws ValidationException {
        List<String> unreadable = headersWhere(header -> TranslationKey.accessionOf(header) == null);
        if (!unreadable.isEmpty()) {
            throw new ValidationException(
                    HEADER_INVALID,
                    line,
                    "%d ##FASTA record header(s) are not in the form accession|featureId: %s"
                            .formatted(unreadable.size(), headerList(unreadable)));
        }
    }

    private List<String> headersWhere(Predicate<String> condition) {
        return fastaHeaders().stream().filter(condition).sorted().toList();
    }

    /**
     * Every {@code ##FASTA} header in the file, or none when there is no GFF3 reader or its
     * {@code ##FASTA} cannot be read. {@code FASTA_SECTION_UNREADABLE} reports an unreadable section.
     */
    private Set<String> fastaHeaders() {
        if (!context.contains(GFF3TranslationReader.class)) {
            return Set.of();
        }
        try {
            return context.get(GFF3TranslationReader.class)
                    .getTranslationOffsets()
                    .keySet();
        } catch (ReadException e) {
            log.debug("##FASTA translations could not be read: {}", e.getMessage());
            return Set.of();
        }
    }

    /** The first {@link #HEADERS_NAMED} headers, comma-separated, then a count of the rest. */
    private static String headerList(List<String> headers) {
        String named = String.join(", ", headers.subList(0, Math.min(HEADERS_NAMED, headers.size())));
        String more = headers.size() > HEADERS_NAMED ? " and %d more".formatted(headers.size() - HEADERS_NAMED) : "";
        return named + more;
    }
}
