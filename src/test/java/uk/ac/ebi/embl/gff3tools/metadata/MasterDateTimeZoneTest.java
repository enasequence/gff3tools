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
package uk.ac.ebi.embl.gff3tools.metadata;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.time.LocalDate;
import java.util.Date;
import java.util.TimeZone;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.flatfile.FlatFileDateUtils;

/** Dates are built at start-of-day in the JVM default zone; they must not shift in a zone east or west of UTC. */
class MasterDateTimeZoneTest {

    private TimeZone original;

    @BeforeEach
    void saveZone() {
        original = TimeZone.getDefault();
    }

    @AfterEach
    void restoreZone() {
        TimeZone.setDefault(original);
    }

    @Test
    void masterDatesDoNotShiftInEasternOrWesternZones() {
        for (String zone : new String[] {"Pacific/Kiritimati", "Pacific/Pago_Pago", "UTC"}) {
            TimeZone.setDefault(TimeZone.getTimeZone(zone));
            Date date = FlatFileDateUtils.getDate(LocalDate.of(1993, 1, 28));
            Entry entry = new Entry();
            entry.setFirstPublic(date);
            entry.setLastUpdated(date);
            MasterMetadata meta = MasterEntryJsonWriter.fromEntry(entry);
            assertEquals("28-JAN-1993", meta.getFirstPublic(), zone);
            assertEquals("28-JAN-1993", meta.getLastUpdated(), zone);
        }
    }
}
