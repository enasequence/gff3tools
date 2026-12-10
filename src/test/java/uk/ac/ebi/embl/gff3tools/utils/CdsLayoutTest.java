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
package uk.ac.ebi.embl.gff3tools.utils;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.util.Arrays;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.gff3tools.TestUtils;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Attributes;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;

class CdsLayoutTest {

    /** Example 2 of the TTENA-348 design: a nine-row CDS on the minus strand, listed by ascending start. */
    private static final long[][] MINUS_STRAND_ROWS = {
        {4172760, 4172828},
        {4173013, 4173023},
        {4173079, 4173084},
        {4173352, 4173402},
        {4173720, 4173751},
        {4173839, 4173921},
        {4174387, 4174487},
        {4174573, 4174599},
        {4174856, 4174883}
    };

    @Nested
    class ReadingOrder {

        @Test
        void plusStrandIsReadFromTheLowestStart() {
            CdsLayout layout = new CdsLayout(List.of(cds(201, 300, "+"), cds(1, 100, "+")));

            assertEquals(List.of(1L, 201L), starts(layout));
        }

        @Test
        void minusStrandIsReadFromTheHighestStart() {
            CdsLayout layout = new CdsLayout(minusStrandRows());

            assertEquals(
                    List.of(4174856L, 4174573L, 4174387L, 4173839L, 4173720L, 4173352L, 4173079L, 4173013L, 4172760L),
                    starts(layout));
        }

        @Test
        void transSplicedOnMixedStrandsKeepsTheGivenOrder() {
            GFF3Feature first = cds(500, 600, "+");
            first.addAttribute(GFF3Attributes.TRANS_SPLICING, "true");

            CdsLayout layout = new CdsLayout(List.of(first, cds(1, 100, "-")));

            assertEquals(List.of(500L, 1L), starts(layout));
        }

        @Test
        void transSplicedOnTheMinusStrandIsReadFromTheLastGivenRow() {
            GFF3Feature first = cds(1, 100, "-");
            first.addAttribute(GFF3Attributes.TRANS_SPLICING, "true");

            CdsLayout layout = new CdsLayout(List.of(first, cds(500, 600, "-")));

            assertEquals(List.of(500L, 1L), starts(layout));
        }

        @Test
        void mixedStrandsWithoutTransSplicingAreReadFromTheLowestStart() {
            CdsLayout layout = new CdsLayout(List.of(cds(201, 300, "-"), cds(1, 100, "+")));

            assertEquals(List.of(1L, 201L), starts(layout));
        }

        @Test
        void minusMixedWithUnstrandedIsReadFromTheLowestStart() {
            CdsLayout layout = new CdsLayout(List.of(cds(201, 300, "-"), cds(1, 100, ".")));

            assertEquals(List.of(1L, 201L), starts(layout));
        }

        @Test
        void noRowsGiveAnEmptyOrder() {
            assertEquals(List.of(), new CdsLayout(List.of()).readingOrder());
        }
    }

    @Nested
    class Phases {

        @Test
        void laterPlusStrandRowFollowsTheLengthOfTheRowBefore() {
            CdsLayout layout = new CdsLayout(List.of(cds(1, 100, "+"), cds(201, 300, "+")));

            assertEquals(List.of(0, 2), layout.phases(0));
        }

        @Test
        void minusStrandPhasesFollowTheRowsFromTheHighestStart() {
            CdsLayout layout = new CdsLayout(minusStrandRows());

            assertEquals(List.of(0, 2, 2, 0, 1, 2, 2, 2, 0), layout.phases(0));
        }

        @Test
        void firstPhaseOtherThanZeroCarriesThrough() {
            CdsLayout layout = new CdsLayout(List.of(cds(1, 100, "+"), cds(201, 300, "+")));

            assertEquals(List.of(2, 1), layout.phases(2));
        }

        @Test
        void phasesFollowTheReadingOrderNotTheGivenOrder() {
            // Read from 101..200 (100 bases), not from 1..11 (11 bases), which would give [0, 1].
            CdsLayout layout = new CdsLayout(List.of(cds(1, 11, "-"), cds(101, 200, "-")));

            assertEquals(List.of(0, 2), layout.phases(0));
        }

        @Test
        void firstPhaseOutsideZeroToTwoGivesNoPhases() {
            CdsLayout layout = new CdsLayout(List.of(cds(1, 100, "+")));

            assertEquals(List.of(), layout.phases(-1));
            assertEquals(List.of(), layout.phases(3));
        }

        @Test
        void noRowsGiveNoPhases() {
            assertEquals(List.of(), new CdsLayout(List.of()).phases(0));
        }

        @Test
        void phaseByRowGivesEachRowItsPhaseInReadingOrder() {
            // Given by ascending start, read from the highest start: 101..200 is 5'-most.
            GFF3Feature lower = cds(1, 11, "-");
            GFF3Feature higher = cds(101, 200, "-");

            Map<GFF3Feature, Integer> phaseByRow = new CdsLayout(List.of(lower, higher)).phaseByRow(0);

            assertEquals(0, phaseByRow.get(higher));
            assertEquals(2, phaseByRow.get(lower));
        }
    }

    private static GFF3Feature cds(long start, long end, String strand) {
        return TestUtils.createGFF3Feature("cds1", "CDS", "seq1", start, end, strand);
    }

    private static List<GFF3Feature> minusStrandRows() {
        return Arrays.stream(MINUS_STRAND_ROWS)
                .map(row -> cds(row[0], row[1], "-"))
                .toList();
    }

    private static List<Long> starts(CdsLayout layout) {
        return layout.readingOrder().stream().map(GFF3Feature::getStart).toList();
    }
}
