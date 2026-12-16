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

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.gff3tools.TestUtils;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.utils.OntologyTerm;

class CdsIdValidationTest {

    private CdsIdValidation validation;

    @BeforeEach
    void setUp() {
        validation = new CdsIdValidation();
    }

    // ---tests for CDS_ID_MISSING validation

    @Nested
    class Missing {

        private static final String MISSING_MESSAGE = "Violation of rule on line 7: CDS at ACC123:120..300 has no ID."
                + " Every CDS row has to have a non-blank ID attribute, and all the rows of a joined CDS should have the same ID attribute.";

        @Test
        void acceptsCdsWithId() {
            GFF3Feature cds = cds("cds1", "mrna1");

            assertDoesNotThrow(() -> validation.validateIdPresent(cds, 7));
        }

        @Test
        void rejectsCdsWithoutId() {
            GFF3Feature cds = cds(null, "mrna1");

            ValidationException exception =
                    assertThrows(ValidationException.class, () -> validation.validateIdPresent(cds, 7));

            assertEquals(MISSING_MESSAGE, exception.getMessage());
        }

        @Test
        void rejectsCdsWithoutIdOrParent() {
            GFF3Feature cds = cds(null, null);

            ValidationException exception =
                    assertThrows(ValidationException.class, () -> validation.validateIdPresent(cds, 7));

            assertEquals(MISSING_MESSAGE, exception.getMessage());
        }

        @Test
        void rejectsCdsWithBlankId() {
            // GFF3FileReader keeps "ID= " as a blank ID; rows with one would all be grouped as one CDS.
            GFF3Feature cds = cds(" ", "mrna1");

            ValidationException exception =
                    assertThrows(ValidationException.class, () -> validation.validateIdPresent(cds, 7));

            assertEquals(MISSING_MESSAGE, exception.getMessage());
        }

        @Test
        void rejectsCdsWithEmptyId() {
            GFF3Feature cds = cds("", "mrna1");

            assertThrows(ValidationException.class, () -> validation.validateIdPresent(cds, 7));
        }

        @Test
        void ignoresOtherFeatureTypesWithoutId() {
            GFF3Feature exon = TestUtils.createGFF3Feature(null, "mrna1", "exon", "ACC123", 120, 300);

            assertDoesNotThrow(() -> validation.validateIdPresent(exon, 7));
        }

        @Test
        void ignoresCdsSynonymWithoutId() {
            // Only the literal type CDS is checked, as TranslationFix and CdsTranslationValidation select.
            GFF3Feature codingSequence =
                    TestUtils.createGFF3Feature(null, "mrna1", "coding_sequence", "ACC123", 120, 300);

            assertDoesNotThrow(() -> validation.validateIdPresent(codingSequence, 7));
        }

        private GFF3Feature cds(String id, String parentId) {
            return TestUtils.createGFF3Feature(id, parentId, OntologyTerm.CDS.name(), "ACC123", 120, 300);
        }
    }
}
