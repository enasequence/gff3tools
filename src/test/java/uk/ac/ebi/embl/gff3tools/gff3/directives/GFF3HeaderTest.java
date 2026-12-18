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
package uk.ac.ebi.embl.gff3tools.gff3.directives;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNull;

import java.io.StringWriter;
import org.junit.jupiter.api.Test;

class GFF3HeaderTest {

    private static String write(GFF3Header header) throws Exception {
        StringWriter writer = new StringWriter();
        header.writeGFF3String(writer);
        return writer.toString();
    }

    @Test
    void withInsdcVersion_writesVersionThenInsdcLine() throws Exception {
        assertEquals(
                "##gff-version 3.1.26\n#!insdc-gff-version 0.5.1-ena\n", write(new GFF3Header("3.1.26", "0.5.1-ena")));
    }

    @Test
    void withoutInsdcVersion_writesOnlyVersionLine() throws Exception {
        assertEquals("##gff-version 3\n", write(new GFF3Header("3", null)));
    }

    @Test
    void oneArgumentConstructor_hasNoInsdcVersion() throws Exception {
        GFF3Header header = new GFF3Header("3");

        assertNull(header.insdcVersion());
        assertEquals("##gff-version 3\n", write(header));
    }

    @Test
    void validated_hasCurrentVersions() throws Exception {
        GFF3Header header = GFF3Header.validated();

        assertEquals(GFF3Header.DEFAULT_VERSION, header.version());
        assertEquals(GFF3Header.INSDC_GFF_VERSION, header.insdcVersion());
        assertEquals(
                "##gff-version " + GFF3Header.DEFAULT_VERSION + "\n#!insdc-gff-version " + GFF3Header.INSDC_GFF_VERSION
                        + "\n",
                write(header));
    }

    @Test
    void withCurrentInsdcVersion_keepsGff3Version_andAddsInsdcVersion() {
        assertEquals(new GFF3Header("3", GFF3Header.INSDC_GFF_VERSION), new GFF3Header("3").withCurrentInsdcVersion());
    }

    @Test
    void withCurrentInsdcVersion_replacesOtherInsdcVersion() {
        assertEquals(
                new GFF3Header("3", GFF3Header.INSDC_GFF_VERSION),
                new GFF3Header("3", "0.4.0").withCurrentInsdcVersion());
    }
}
