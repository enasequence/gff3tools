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
import java.util.Collections;
import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Attributes;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;

/**
 * The segments of one CDS in the order they are translated, so that a position on the sequence can
 * be found again in the spliced coding sequence, and each segment's phase (GFF3 column 8) worked out.
 *
 * <p>The order is the one {@link uk.ac.ebi.embl.gff3tools.validation.fix.TranslationFix} builds: by
 * start position unless the CDS is trans-spliced, in which case the rows keep the order they were
 * written in. Each segment is read from its 5' end, so a CDS whose segments are all on the minus
 * strand is read from its last segment backwards, while a join on mixed strands reads each segment
 * in its own direction. A join on mixed strands without {@code trans_splicing} can only be
 * trans-spliced, so it is read as informally trans-spliced, lowest start first, the way
 * {@code TranslationFix} reads it; {@code JOINED_LOCATION_ORDER} already requires its rows to be
 * listed by start.
 *
 * <p>Positions are compared with segment coordinates as plain numbers: on a circular sequence both
 * are in the feature's own numbering, virtual coordinates past the end included.
 */
public final class CdsLayout {

    private final List<GFF3Feature> readingOrder;

    /** @param segments the rows of one CDS, in the order they were written */
    public CdsLayout(List<GFF3Feature> segments) {
        List<GFF3Feature> ordered = concatenationOrder(segments);

        boolean mixedStrands =
                ordered.stream().map(GFF3Feature::isComplement).distinct().count() > 1;
        if (!mixedStrands && !ordered.isEmpty() && ordered.get(0).isComplement()) {
            Collections.reverse(ordered);
        }
        this.readingOrder = List.copyOf(ordered);
    }

    /**
     * The rows of one CDS in the order they are joined: by start, unless any row has
     * {@code trans_splicing}, when the given order is kept. In virtual space this is also the order
     * across the origin. The reading order is this order reversed for a CDS with every row on the
     * minus strand.
     */
    public static List<GFF3Feature> concatenationOrder(List<GFF3Feature> rows) {
        List<GFF3Feature> ordered = new ArrayList<>(rows);
        boolean transSpliced = ordered.stream().anyMatch(s -> s.hasAttribute(GFF3Attributes.TRANS_SPLICING));
        if (!transSpliced) {
            ordered.sort(Comparator.comparingLong(GFF3Feature::getStart));
        }
        return ordered;
    }

    /** The segments in reading order, 5'-most first. */
    public List<GFF3Feature> readingOrder() {
        return readingOrder;
    }

    /** The length of the spliced coding sequence. */
    public long length() {
        return readingOrder.stream().mapToLong(GFF3Feature::getLength).sum();
    }

    /**
     * The phase each segment should have, in reading order, given the phase of the 5'-most segment.
     * The phase of a segment is the number of bases to skip from its 5' end to reach the first
     * complete codon, so it follows from the phase and length of the segment before it.
     *
     * @param firstPhase the phase of the 5'-most segment, 0, 1 or 2
     * @return one phase per segment, in the order of {@link #readingOrder()}; empty when there are no
     *     segments or {@code firstPhase} is not 0, 1 or 2
     */
    public List<Integer> phases(int firstPhase) {
        if (firstPhase < 0 || firstPhase > 2 || readingOrder.isEmpty()) {
            return List.of();
        }

        List<Integer> phases = new ArrayList<>(readingOrder.size());
        int phase = firstPhase;
        for (GFF3Feature segment : readingOrder) {
            phases.add(phase);
            // Rule: the next segment skips the bases that complete the codon this one leaves unfinished.
            phase = Math.floorMod(phase - segment.getLength(), 3);
        }
        return List.copyOf(phases);
    }

    /**
     * The phase each segment should have, looked up by segment, given the phase of the 5'-most one.
     * Empty when {@code firstPhase} is not 0, 1 or 2.
     */
    public Map<GFF3Feature, Integer> phaseByRow(int firstPhase) {
        List<Integer> phases = phases(firstPhase);
        // Identity, not equals: two rows with the same coordinates are still two rows.
        Map<GFF3Feature, Integer> phaseByRow = new IdentityHashMap<>();
        for (int i = 0; i < phases.size(); i++) {
            phaseByRow.put(readingOrder.get(i), phases.get(i));
        }
        return phaseByRow;
    }

    /**
     * Where the bases {@code start..end} sit in the spliced coding sequence, counted from 1 at its
     * 5' end. Empty where no single segment holds them all, which {@code TRANSL_EXCEPT_LOCATION}
     * reports. Where segments overlap, as with ribosomal slippage, the first segment in reading
     * order that holds them is taken.
     */
    public Optional<Span> locate(long start, long end) {
        long preceding = 0;
        for (GFF3Feature segment : readingOrder) {
            if (start >= segment.getStart() && end <= segment.getEnd()) {
                return Optional.of(
                        segment.isComplement()
                                ? new Span(
                                        preceding + segment.getEnd() - end + 1,
                                        preceding + segment.getEnd() - start + 1,
                                        segment.getStrand())
                                : new Span(
                                        preceding + start - segment.getStart() + 1,
                                        preceding + end - segment.getStart() + 1,
                                        segment.getStrand()));
            }
            preceding += segment.getLength();
        }
        return Optional.empty();
    }

    /** The sequence position of the CDS's 3'-most base. */
    public long threePrimeEnd() {
        GFF3Feature last = readingOrder.get(readingOrder.size() - 1);
        return last.isComplement() ? last.getStart() : last.getEnd();
    }

    /**
     * Positions in the spliced coding sequence: {@code first} is the 5'-most base, {@code last} the
     * 3'-most. {@code strand} is that of the segment holding them, which on a mixed-strand join can
     * differ from the CDS's other segments.
     */
    public record Span(long first, long last, String strand) {}
}
