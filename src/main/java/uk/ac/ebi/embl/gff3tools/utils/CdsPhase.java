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

import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Attributes;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;

/**
 * The reading order of a CDS's rows, and the phase (GFF3 column 8) each row should have.
 *
 * <p>A row's phase is the number of bases to skip from its 5' end to reach the first base of the
 * next codon. Only the 5'-most row's phase is free (it is {@code codon_start - 1}); every later
 * row's phase follows from the phase and the lengths of the rows before it.
 *
 * <p>Shared by the CDS phase rules and by flat file to GFF3 conversion, so that the phases written
 * and the phases checked come from one computation.
 */
public final class CdsPhase {

    private CdsPhase() {}

    /**
     * The rows of one CDS in reading order, 5'-most first. This is the order {@code TranslationFix}
     * concatenates the sequence in.
     *
     * <ul>
     *   <li>Trans-spliced (any row has {@code trans_splicing}): as given, since only the submitter's
     *       order says how the pieces are joined.
     *   <li>All rows on the minus strand: highest start first.
     *   <li>All rows on the plus strand (or unstranded): lowest start first. On a circular sequence,
     *       coordinates past the origin are in virtual space and keep this order.
     *   <li>Rows on both strands without {@code trans_splicing}: lowest start first. Such a CDS can
     *       only be trans-spliced, so it is read as informally trans-spliced, the way
     *       {@code TranslationFix} reads it. {@code JOINED_LOCATION_ORDER} already requires its rows
     *       to be listed by start, so this is the submitter's order in every file that passes.
     * </ul>
     *
     * @param rows the rows of one CDS, in any order
     * @return the rows in reading order, or an empty list when there are none
     */
    public static List<GFF3Feature> readingOrder(List<GFF3Feature> rows) {
        if (rows == null || rows.isEmpty()) {
            return List.of();
        }

        // Rule: a trans-spliced CDS is read in the order its rows are given.
        if (rows.stream().anyMatch(row -> row.hasAttribute(GFF3Attributes.TRANS_SPLICING))) {
            return List.copyOf(rows);
        }

        // Rule: a CDS wholly on the minus strand is read from the highest start. Anything else, rows
        // on both strands without trans_splicing included, is read from the lowest start.
        boolean allMinus = rows.stream().allMatch(GFF3Feature::isComplement);
        Comparator<GFF3Feature> byStart = Comparator.comparingLong(GFF3Feature::getStart);
        List<GFF3Feature> ordered = new ArrayList<>(rows);
        ordered.sort(allMinus ? byStart.reversed() : byStart);
        return List.copyOf(ordered);
    }

    /**
     * The phase of every row of a CDS, in reading order.
     *
     * <p>A row with phase {@code p} and length {@code L} leaves {@code (L - p) mod 3} bases of a
     * codon unfinished, so the next row starts with the rest of that codon to skip:
     * {@code (p - L) mod 3}.
     *
     * @param firstPhase the phase of the 5'-most row, {@code 0}, {@code 1} or {@code 2}
     * @param rowLengths the length of each row, in reading order
     * @return one phase per row, the first being {@code firstPhase}, or an empty list when
     *     {@code firstPhase} is not 0, 1 or 2 or there are no rows
     */
    public static List<Integer> phases(int firstPhase, List<Long> rowLengths) {
        if (firstPhase < 0 || firstPhase > 2 || rowLengths == null || rowLengths.isEmpty()) {
            return List.of();
        }

        List<Integer> phases = new ArrayList<>(rowLengths.size());
        int phase = firstPhase;
        for (long length : rowLengths) {
            phases.add(phase);
            // Rule: the next row skips the bases that complete the codon this row leaves unfinished.
            phase = Math.floorMod(phase - length, 3);
        }
        return List.copyOf(phases);
    }
}
