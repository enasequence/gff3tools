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
package uk.ac.ebi.embl.gff3tools.validation.fix;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static uk.ac.ebi.embl.gff3tools.TestUtils.createCdsFeature;
import static uk.ac.ebi.embl.gff3tools.TestUtils.createGFF3Annotation;

import java.util.Optional;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import uk.ac.ebi.embl.gff3tools.TestUtils;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Attributes;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;

class CdsPhaseFixTest {

    private CdsPhaseFix fix;

    @BeforeEach
    void setUp() {
        fix = new CdsPhaseFix();
        TestUtils.injectContext(fix);
    }

    // ---tests for CDS_CODON_START_FROM_PHASE fix

    @Nested
    class CdsCodonStartFromPhase {

        @ParameterizedTest
        @CsvSource({"1, 2", "2, 3"})
        void phaseOneOrTwoGivesTheMatchingCodonStart(String phase, String codonStart) {
            GFF3Feature cds = createCdsFeature("cds1", 1001, 1100, "+", phase, null);

            fix.fixCodonStartFromPhase(createGFF3Annotation(cds), 1);

            assertEquals(Optional.of(codonStart), cds.getAttribute(GFF3Attributes.CODON_START));
        }

        @ParameterizedTest
        @ValueSource(strings = {"0", "."})
        void phaseZeroOrInvalidAddsNothing(String phase) {
            GFF3Feature cds = createCdsFeature("cds1", 1001, 1100, "+", phase, null);

            fix.fixCodonStartFromPhase(createGFF3Annotation(cds), 1);

            assertEquals(Optional.empty(), cds.getAttribute(GFF3Attributes.CODON_START));
        }

        @Test
        void everyRowOfTheCdsGetsIt() {
            // Example 3 of the design.
            GFF3Feature first = createCdsFeature("cds1", 1001, 1100, "+", "2", null);
            GFF3Feature second = createCdsFeature("cds1", 1201, 1300, "+", "1", null);

            fix.fixCodonStartFromPhase(createGFF3Annotation(first, second), 1);

            assertEquals(Optional.of("3"), first.getAttribute(GFF3Attributes.CODON_START));
            assertEquals(Optional.of("3"), second.getAttribute(GFF3Attributes.CODON_START));
        }

        @Test
        void minusStrandTakesThePhaseOfTheRowWithTheHighestStart() {
            GFF3Feature low = createCdsFeature("cds1", 1001, 1100, "-", "0", null);
            GFF3Feature high = createCdsFeature("cds1", 1201, 1300, "-", "1", null);

            fix.fixCodonStartFromPhase(createGFF3Annotation(low, high), 1);

            assertEquals(Optional.of("2"), low.getAttribute(GFF3Attributes.CODON_START));
            assertEquals(Optional.of("2"), high.getAttribute(GFF3Attributes.CODON_START));
        }

        @Test
        void transSplicedTakesThePhaseOfTheFirstGivenRow() {
            // Sorted by start, 1..100 (phase 0) would be taken and nothing added.
            GFF3Feature first = createCdsFeature("cds1", 201, 300, "+", "1", null);
            first.addAttribute(GFF3Attributes.TRANS_SPLICING, "true");
            GFF3Feature second = createCdsFeature("cds1", 1, 100, "+", "0", null);

            fix.fixCodonStartFromPhase(createGFF3Annotation(first, second), 1);

            assertEquals(Optional.of("2"), first.getAttribute(GFF3Attributes.CODON_START));
            assertEquals(Optional.of("2"), second.getAttribute(GFF3Attributes.CODON_START));
        }

        @Test
        void mixedStrandsWithoutTransSplicingTakeThePhaseOfTheLowestStart() {
            GFF3Feature high = createCdsFeature("cds1", 201, 300, "-", "0", null);
            GFF3Feature low = createCdsFeature("cds1", 1, 100, "+", "2", null);

            fix.fixCodonStartFromPhase(createGFF3Annotation(high, low), 1);

            assertEquals(Optional.of("3"), low.getAttribute(GFF3Attributes.CODON_START));
            assertEquals(Optional.of("3"), high.getAttribute(GFF3Attributes.CODON_START));
        }

        @Test
        void existingCodonStartOnAnyRowIsLeftAlone() {
            // Phase 2 disagrees with codon_start=1; CDS_PHASE_CODON_START_MISMATCH reports that.
            GFF3Feature first = createCdsFeature("cds1", 1001, 1100, "+", "2", null);
            GFF3Feature second = createCdsFeature("cds1", 1201, 1300, "+", "1", "1");

            fix.fixCodonStartFromPhase(createGFF3Annotation(first, second), 1);

            assertEquals(Optional.empty(), first.getAttribute(GFF3Attributes.CODON_START));
            assertEquals(Optional.of("1"), second.getAttribute(GFF3Attributes.CODON_START));
        }

        @Test
        void rowsWithoutAnIdAreSkipped() {
            GFF3Feature cds = createCdsFeature(null, 1001, 1100, "+", "2", null);

            fix.fixCodonStartFromPhase(createGFF3Annotation(cds), 1);

            assertEquals(Optional.empty(), cds.getAttribute(GFF3Attributes.CODON_START));
        }
    }
}
