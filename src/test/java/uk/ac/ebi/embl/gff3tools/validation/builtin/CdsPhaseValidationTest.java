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

import static org.junit.jupiter.api.Assertions.assertDoesNotThrow;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static uk.ac.ebi.embl.gff3tools.TestUtils.DEFAULT_ACCESSION;
import static uk.ac.ebi.embl.gff3tools.TestUtils.createCdsFeature;
import static uk.ac.ebi.embl.gff3tools.TestUtils.createGFF3Annotation;
import static uk.ac.ebi.embl.gff3tools.TestUtils.createGFF3Feature;

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import uk.ac.ebi.embl.gff3tools.TestUtils;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Annotation;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Attributes;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.utils.OntologyTerm;

class CdsPhaseValidationTest {

    private CdsPhaseValidation validation;

    @BeforeEach
    void setUp() {
        validation = new CdsPhaseValidation();
        TestUtils.injectContext(validation);
    }

    // ---tests for CDS_PHASE_INVALID validation

    @Nested
    class CdsPhaseInvalid {

        @ParameterizedTest
        @ValueSource(strings = {"0", "1", "2"})
        void phaseZeroToTwoIsValid(String phase) {
            GFF3Feature cds = createCdsFeature("cds1", 51, 150, "+", phase, null);

            assertDoesNotThrow(() -> validation.validatePhaseInvalid(cds, 1));
        }

        @ParameterizedTest
        @ValueSource(strings = {".", "", "3", "-1", "00", "abc"})
        void anyOtherPhaseIsReported(String phase) {
            GFF3Feature cds = createCdsFeature("cds1", 51, 150, "+", phase, null);

            assertThrows(ValidationException.class, () -> validation.validatePhaseInvalid(cds, 1));
        }

        @Test
        void messageNamesTheCdsItsLocationAndThePhase() {
            GFF3Feature cds = createCdsFeature("cds1", 51, 150, "+", "abc", null);

            ValidationException exception =
                    assertThrows(ValidationException.class, () -> validation.validatePhaseInvalid(cds, 1));
            assertTrue(
                    exception
                            .getMessage()
                            .contains(
                                    "The phase of CDS \"cds1\" at 51..150 is \"abc\", but a CDS row must have phase 0, 1 or 2."));
        }

        @Test
        void cdsRowWithoutAnIdIsChecked() {
            GFF3Feature cds = createCdsFeature(null, 51, 150, "+", ".", null);

            ValidationException exception =
                    assertThrows(ValidationException.class, () -> validation.validatePhaseInvalid(cds, 1));
            assertTrue(exception.getMessage().contains("The phase of CDS at 51..150 is \".\""));
        }

        @Test
        void cdsTypedBySoAccessionIsChecked() {
            GFF3Feature cds = createGFF3Feature("cds1", OntologyTerm.CDS.ID, DEFAULT_ACCESSION, 51, 150, "+", ".");

            assertThrows(ValidationException.class, () -> validation.validatePhaseInvalid(cds, 1));
        }

        @Test
        void otherFeatureTypesAreNotChecked() {
            GFF3Feature gene = createGFF3Feature("gene1", "gene", DEFAULT_ACCESSION, 51, 150, "+", ".");

            assertDoesNotThrow(() -> validation.validatePhaseInvalid(gene, 1));
        }
    }

    // ---tests for CDS_PHASE_CODON_START_MISMATCH validation

    @Nested
    class CdsPhaseCodonStartMismatch {

        @ParameterizedTest
        @CsvSource({"1, 0", "2, 1", "3, 2"})
        void phaseMatchingCodonStartIsValid(String codonStart, String phase) {
            GFF3Annotation annotation =
                    createGFF3Annotation(createCdsFeature("cds1", 1001, 1100, "+", phase, codonStart));

            assertDoesNotThrow(() -> validation.validateCodonStartMismatch(annotation, 1));
        }

        @ParameterizedTest
        @CsvSource({"1, 1", "1, 2", "2, 0", "2, 2", "3, 0", "3, 1"})
        void phaseNotMatchingCodonStartIsReported(String codonStart, String phase) {
            GFF3Annotation annotation =
                    createGFF3Annotation(createCdsFeature("cds1", 1001, 1100, "+", phase, codonStart));

            assertThrows(ValidationException.class, () -> validation.validateCodonStartMismatch(annotation, 1));
        }

        @Test
        void messageNamesBothValuesAndTheExpectedPhase() {
            GFF3Annotation annotation = createGFF3Annotation(
                    createCdsFeature("cds1", 1001, 1100, "+", "1", "1"),
                    createCdsFeature("cds1", 1201, 1300, "+", "0", "1"));

            ValidationException exception =
                    assertThrows(ValidationException.class, () -> validation.validateCodonStartMismatch(annotation, 1));
            assertTrue(exception
                    .getMessage()
                    .contains("The phase of the first coding part of CDS \"cds1\" at 1001..1100 is 1, but codon_start "
                            + "is 1, which needs phase 0. Correct either the phase or codon_start."));
        }

        @Test
        void minusStrandComparesTheRowWithTheHighestStart() {
            // The lowest row's phase would match; the 5'-most row on the minus strand is the highest.
            GFF3Annotation annotation = createGFF3Annotation(
                    createCdsFeature("cds1", 1001, 1100, "-", "0", "1"),
                    createCdsFeature("cds1", 1201, 1300, "-", "1", "1"));

            ValidationException exception =
                    assertThrows(ValidationException.class, () -> validation.validateCodonStartMismatch(annotation, 1));
            assertTrue(exception.getMessage().contains("CDS \"cds1\" at 1201..1300 is 1"));
        }

        @Test
        void transSplicedComparesTheFirstGivenRow() {
            // Sorted by start, 1001..1100 (phase 1) would be compared and fail.
            GFF3Feature first = createCdsFeature("cds1", 1201, 1300, "+", "0", "1");
            first.addAttribute(GFF3Attributes.TRANS_SPLICING, "true");
            GFF3Annotation annotation =
                    createGFF3Annotation(first, createCdsFeature("cds1", 1001, 1100, "+", "1", "1"));

            assertDoesNotThrow(() -> validation.validateCodonStartMismatch(annotation, 1));
        }

        @Test
        void laterRowsAreNotCompared() {
            GFF3Annotation annotation = createGFF3Annotation(
                    createCdsFeature("cds1", 1001, 1100, "+", "0", "1"),
                    createCdsFeature("cds1", 1201, 1300, "+", "2", "1"));

            assertDoesNotThrow(() -> validation.validateCodonStartMismatch(annotation, 1));
        }

        @Test
        void codonStartOnlyOnALaterRowIsUsed() {
            GFF3Annotation annotation = createGFF3Annotation(
                    createCdsFeature("cds1", 1001, 1100, "+", "0", null),
                    createCdsFeature("cds1", 1201, 1300, "+", "2", "2"));

            assertThrows(ValidationException.class, () -> validation.validateCodonStartMismatch(annotation, 1));
        }

        @Test
        void cdsWithoutCodonStartIsNotCompared() {
            GFF3Annotation annotation = createGFF3Annotation(createCdsFeature("cds1", 1001, 1100, "+", "2", null));

            assertDoesNotThrow(() -> validation.validateCodonStartMismatch(annotation, 1));
        }

        @Test
        void invalidPhaseIsLeftToCdsPhaseInvalid() {
            GFF3Annotation annotation = createGFF3Annotation(createCdsFeature("cds1", 1001, 1100, "+", ".", "2"));

            assertDoesNotThrow(() -> validation.validateCodonStartMismatch(annotation, 1));
        }

        @Test
        void codonStartOutsideOneToThreeIsNotCompared() {
            GFF3Annotation annotation = createGFF3Annotation(createCdsFeature("cds1", 1001, 1100, "+", "0", "4"));

            assertDoesNotThrow(() -> validation.validateCodonStartMismatch(annotation, 1));
        }

        @Test
        void rowsWithoutAnIdAreSkipped() {
            // Grouped one by one, the second row would be taken as a 5'-most row and fail.
            GFF3Annotation annotation = createGFF3Annotation(
                    createCdsFeature(null, 1001, 1100, "+", "0", "1"),
                    createCdsFeature(null, 1201, 1300, "+", "2", "1"));

            assertDoesNotThrow(() -> validation.validateCodonStartMismatch(annotation, 1));
        }

        @Test
        void everyMismatchInTheAnnotationIsReportedTogether() {
            GFF3Annotation annotation = createGFF3Annotation(
                    createCdsFeature("cds1", 1001, 1100, "+", "1", "1"),
                    createCdsFeature("cds2", 1401, 1500, "+", "0", "3"));

            ValidationException exception =
                    assertThrows(ValidationException.class, () -> validation.validateCodonStartMismatch(annotation, 1));
            assertTrue(exception.getMessage().contains("CDS \"cds1\""));
            assertTrue(exception.getMessage().contains("CDS \"cds2\""));
            assertEquals(1, exception.getMessage().split("CDS \"cds1\"", -1).length - 1);
        }
    }
}
