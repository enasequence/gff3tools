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
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Set;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.gff3tools.TestUtils;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;

class CdsIdNamingTest {

    @Test
    void fromLocationNamesTheRowByAccessionStartAndEnd() {
        assertEquals("CDS_chr1_1200_1500", CdsIdNaming.fromLocation(cds(null, "chr1", 1200, 1500)));
        assertEquals("CDS_BN000065.1_1200_1500", CdsIdNaming.fromLocation(cds(null, "BN000065.1", 1200, 1500)));
    }

    @Test
    void firstFreeCountsFromOneOnAClash() {
        String id = "CDS_chr1_1200_1500";

        assertEquals(id, CdsIdNaming.firstFree(id, Set.of("cds1")));
        assertEquals(id + "_1", CdsIdNaming.firstFree(id, Set.of(id)));
        assertEquals(id + "_2", CdsIdNaming.firstFree(id, Set.of(id, id + "_1")));
    }

    @Test
    void isGeneratedOnlyForTheRowsOwnLocationId() {
        assertTrue(CdsIdNaming.isGenerated(cds("CDS_chr1_1200_1500", "chr1", 1200, 1500)));
        assertTrue(CdsIdNaming.isGenerated(cds("CDS_chr1_1200_1500_1", "chr1", 1200, 1500)));

        assertFalse(CdsIdNaming.isGenerated(cds(null, "chr1", 1200, 1500)));
        assertFalse(CdsIdNaming.isGenerated(cds("cds1", "chr1", 1200, 1500)));
        assertFalse(CdsIdNaming.isGenerated(cds("CDS_chr1_1_100", "chr1", 1200, 1500)));
        assertFalse(CdsIdNaming.isGenerated(cds("CDS_chr1_1200_1500_0", "chr1", 1200, 1500)));
        assertFalse(CdsIdNaming.isGenerated(cds("CDS_chr1_1200_1500_01", "chr1", 1200, 1500)));
    }

    private static GFF3Feature cds(String id, String seqId, long start, long end) {
        return TestUtils.createGFF3Feature(id, "CDS", seqId, start, end, "+");
    }
}
