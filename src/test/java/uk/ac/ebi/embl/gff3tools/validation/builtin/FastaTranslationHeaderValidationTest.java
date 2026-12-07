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

import static org.junit.jupiter.api.Assertions.*;
import static org.mockito.ArgumentMatchers.any;
import static org.mockito.ArgumentMatchers.anyLong;
import static org.mockito.Mockito.*;

import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.gff3tools.TestUtils;
import uk.ac.ebi.embl.gff3tools.exception.ReadException;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3FileSummary;
import uk.ac.ebi.embl.gff3tools.gff3.reader.GFF3TranslationReader;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;

class FastaTranslationHeaderValidationTest {

    private static final String WITHOUT_ANNOTATION = FastaTranslationHeaderValidation.WITHOUT_ANNOTATION;
    private static final String HEADER_INVALID = FastaTranslationHeaderValidation.HEADER_INVALID;
    private static final int LINE = 7;

    /** A file that annotated seq1 and seq2. */
    private static final GFF3FileSummary FILE = new GFF3FileSummary(Set.of("seq1", "seq2"));

    private FastaTranslationHeaderValidation validation;
    private GFF3TranslationReader reader;

    @BeforeEach
    void setUp() throws ReadException {
        validation = new FastaTranslationHeaderValidation();
        reader = mock(GFF3TranslationReader.class);
        when(reader.getTranslationOffsets()).thenReturn(Map.of());
        ValidationContext context = new ValidationContext();
        TestUtils.registerProvider(context, GFF3TranslationReader.class, reader);
        TestUtils.injectContext(validation, context);
    }

    // ---tests for FASTA_TRANSLATION_WITHOUT_ANNOTATION validation

    @Test
    void everyRecordsSequenceIsAnnotated_noError() throws Exception {
        fastaHeaders("seq1|cds1", "seq2|cds2");

        assertDoesNotThrow(() -> validation.validateAnnotationKnown(FILE, LINE));
    }

    @Test
    void recordForASequenceNotInTheFile_isReported() throws Exception {
        fastaHeaders("seq1|cds1", "seq9|cds1");

        ValidationException exception =
                assertThrows(ValidationException.class, () -> validation.validateAnnotationKnown(FILE, LINE));

        assertEquals(WITHOUT_ANNOTATION, exception.getValidationRule());
        assertEquals(LINE, exception.getLine());
        assertTrue(
                exception.getMessage().contains("1 ##FASTA record(s) belong to no sequence annotated in the file"),
                exception.getMessage());
        assertTrue(exception.getMessage().contains("seq9|cds1"), exception.getMessage());
        assertFalse(exception.getMessage().contains("seq1|cds1"), exception.getMessage());
    }

    @Test
    void annotatedSequenceWithUnknownFeature_isLeftToWithoutFeature() throws Exception {
        // FASTA_TRANSLATION_WITHOUT_FEATURE reports these, per annotation.
        fastaHeaders("seq1|cds99", "seq1|");

        assertDoesNotThrow(() -> validation.validateAnnotationKnown(FILE, LINE));
    }

    @Test
    void accessionIsMatchedExactly_notByPrefix() throws Exception {
        fastaHeaders("seq1.1|cds1");
        GFF3FileSummary file = new GFF3FileSummary(Set.of("seq1", "seq1.10"));

        ValidationException exception =
                assertThrows(ValidationException.class, () -> validation.validateAnnotationKnown(file, LINE));

        assertTrue(exception.getMessage().contains("seq1.1|cds1"), exception.getMessage());
    }

    @Test
    void unreadableHeader_isLeftToHeaderInvalid() throws Exception {
        fastaHeaders("nopipeheader", "|cds1");

        assertDoesNotThrow(() -> validation.validateAnnotationKnown(FILE, LINE));
    }

    @Test
    void fileWithNoAnnotation_reportsEveryReadableRecord() throws Exception {
        fastaHeaders("seq1|cds1", "seq2|cds2");

        ValidationException exception = assertThrows(
                ValidationException.class,
                () -> validation.validateAnnotationKnown(new GFF3FileSummary(Set.of()), LINE));

        assertTrue(exception.getMessage().contains("2 ##FASTA record(s)"), exception.getMessage());
    }

    @Test
    void manyUnclaimedRecords_namesTheFirstTenAndCountsTheRest() throws Exception {
        String[] headers = new String[12];
        for (int i = 0; i < headers.length; i++) {
            headers[i] = "seq9|cds%02d".formatted(i);
        }
        fastaHeaders(headers);

        ValidationException exception =
                assertThrows(ValidationException.class, () -> validation.validateAnnotationKnown(FILE, LINE));

        assertTrue(exception.getMessage().contains("12 ##FASTA record(s)"), exception.getMessage());
        assertTrue(exception.getMessage().contains("seq9|cds09"), exception.getMessage());
        assertFalse(exception.getMessage().contains("seq9|cds10"), exception.getMessage());
        assertTrue(exception.getMessage().endsWith(" and 2 more"), exception.getMessage());
    }

    @Test
    void withoutAnnotation_proteinsAreNeverRead() throws Exception {
        fastaHeaders("seq9|cds1");

        assertThrows(ValidationException.class, () -> validation.validateAnnotationKnown(FILE, LINE));

        verify(reader, never()).readTranslation(anyLong());
        verify(reader, never()).getTranslation(any(), any());
    }

    @Test
    void withoutAnnotation_noFastaRecords_noError() {
        assertDoesNotThrow(() -> validation.validateAnnotationKnown(FILE, LINE));
    }

    @Test
    void withoutAnnotation_noReaderInTheContext_noError() {
        FastaTranslationHeaderValidation noReader = new FastaTranslationHeaderValidation();
        TestUtils.injectContext(noReader, new ValidationContext());

        assertDoesNotThrow(() -> noReader.validateAnnotationKnown(FILE, LINE));
    }

    @Test
    void withoutAnnotation_unreadableFasta_noError() throws Exception {
        // FASTA_SECTION_UNREADABLE reports an unreadable ##FASTA.
        when(reader.getTranslationOffsets()).thenThrow(new ReadException("bad ##FASTA"));

        assertDoesNotThrow(() -> validation.validateAnnotationKnown(FILE, LINE));
    }

    // ---tests for FASTA_TRANSLATION_HEADER_INVALID validation

    @Test
    void everyHeaderIsAccessionAndFeatureId_noError() throws Exception {
        fastaHeaders("seq1|cds1", "seq9|cds1", "seq1|");

        assertDoesNotThrow(() -> validation.validateHeaderReadable(FILE, LINE));
    }

    @Test
    void headerWithoutSeparator_isReported() throws Exception {
        fastaHeaders("seq1|cds1", "nopipeheader");

        ValidationException exception =
                assertThrows(ValidationException.class, () -> validation.validateHeaderReadable(FILE, LINE));

        assertEquals(HEADER_INVALID, exception.getValidationRule());
        assertEquals(LINE, exception.getLine());
        assertTrue(
                exception.getMessage().contains("1 ##FASTA record header(s) are not in the form accession|featureId"),
                exception.getMessage());
        assertTrue(exception.getMessage().contains("nopipeheader"), exception.getMessage());
        assertFalse(exception.getMessage().contains("seq1|cds1"), exception.getMessage());
    }

    @Test
    void headerWithNothingBeforeTheSeparator_isReported() throws Exception {
        fastaHeaders("|cds1");

        ValidationException exception =
                assertThrows(ValidationException.class, () -> validation.validateHeaderReadable(FILE, LINE));

        assertTrue(exception.getMessage().contains("|cds1"), exception.getMessage());
    }

    @Test
    void unreadableHeaders_areReportedTogether() throws Exception {
        fastaHeaders("nopipeheader", "|cds1", "seq1|cds1");

        ValidationException exception =
                assertThrows(ValidationException.class, () -> validation.validateHeaderReadable(FILE, LINE));

        assertTrue(exception.getMessage().contains("2 ##FASTA record header(s)"), exception.getMessage());
    }

    @Test
    void headerInvalid_proteinsAreNeverRead() throws Exception {
        fastaHeaders("nopipeheader");

        assertThrows(ValidationException.class, () -> validation.validateHeaderReadable(FILE, LINE));

        verify(reader, never()).readTranslation(anyLong());
        verify(reader, never()).getTranslation(any(), any());
    }

    @Test
    void headerInvalid_noFastaRecords_noError() {
        assertDoesNotThrow(() -> validation.validateHeaderReadable(FILE, LINE));
    }

    @Test
    void headerInvalid_noReaderInTheContext_noError() {
        FastaTranslationHeaderValidation noReader = new FastaTranslationHeaderValidation();
        TestUtils.injectContext(noReader, new ValidationContext());

        assertDoesNotThrow(() -> noReader.validateHeaderReadable(FILE, LINE));
    }

    @Test
    void headerInvalid_unreadableFasta_noError() throws Exception {
        when(reader.getTranslationOffsets()).thenThrow(new ReadException("bad ##FASTA"));

        assertDoesNotThrow(() -> validation.validateHeaderReadable(FILE, LINE));
    }

    private void fastaHeaders(String... headers) throws ReadException {
        Map<String, Long> offsets = new LinkedHashMap<>();
        for (int i = 0; i < headers.length; i++) {
            offsets.put(headers[i], (long) i);
        }
        when(reader.getTranslationOffsets()).thenReturn(offsets);
    }
}
