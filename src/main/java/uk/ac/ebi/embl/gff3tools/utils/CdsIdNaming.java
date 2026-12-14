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

import java.util.Set;
import java.util.regex.Pattern;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;

/**
 * The {@code ID} given to a CDS row that has none, and the check that recognises it. Every
 * generated CDS {@code ID} is built here, so the format lives in one place.
 *
 * <p>The format follows the IDs that EMBL → GFF3 writes ({@code CDS_RHD}, {@code CDS_RHD_1}):
 * {@code CDS_<accession>_<start>_<end>}, separated by {@code _}, which the GFF3 writer and the
 * translation key leave unencoded. A clash gets {@code _1}, {@code _2}, ... like the EMBL → GFF3
 * counter. Its {@code .S} suffix is not taken over: every ID here ends in {@code _<end>}, and the
 * four parts can't be mistaken for a counter.
 */
public final class CdsIdNaming {

    private static final String PREFIX = "CDS_";
    private static final Pattern COLLISION_SUFFIX = Pattern.compile("_[1-9][0-9]*");

    private CdsIdNaming() {}

    /**
     * The {@code ID} for a CDS row without one: {@code CDS_<accession>_<start>_<end>}, the accession
     * as in column 1, with its version if it has one. E.g. {@code CDS_chr1_1200_1500}.
     */
    public static String fromLocation(GFF3Feature row) {
        return "%s%s_%d_%d".formatted(PREFIX, row.accession(), row.getStart(), row.getEnd());
    }

    /**
     * {@code id} if no other feature has it yet, else the first of {@code id_1}, {@code id_2}, ...
     * that is free.
     *
     * @param taken the IDs already in use
     */
    public static String firstFree(String id, Set<String> taken) {
        if (!taken.contains(id)) {
            return id;
        }
        int counter = 1;
        while (taken.contains(id + "_" + counter)) {
            counter++;
        }
        return id + "_" + counter;
    }

    /**
     * Whether the row's {@code ID} is the one {@link #fromLocation} gives for this row, with or
     * without a {@link #firstFree} suffix: that is, whether the row most likely came in without an
     * {@code ID}. False for a row with no {@code ID}.
     */
    public static boolean isGenerated(GFF3Feature row) {
        return row.getId()
                .map(id -> {
                    String base = fromLocation(row);
                    return id.equals(base)
                            || (id.startsWith(base)
                                    && COLLISION_SUFFIX
                                            .matcher(id.substring(base.length()))
                                            .matches());
                })
                .orElse(false);
    }
}
