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

import static org.junit.jupiter.api.Assertions.*;

import java.util.regex.Matcher;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class GFF3DirectivesTest {

    @ParameterizedTest
    @ValueSource(
            strings = {
                "##gff-version 3",
                "##gff-version 3.1",
                "##gff-version 3.1.26",
                "##gff-version 4",
                "##gff-version 4.1",
                "##gff-version 9.9.9",
                "##gff-version 10",
                "##gff-version 10.0.0",
                "##gff-version 2"
            })
    void validVersions_match(String line) {
        assertTrue(GFF3Directives.VERSION_DIRECTIVE.matcher(line).matches(), line);
    }

    @ParameterizedTest
    @ValueSource(
            strings = {
                "##gff-version 3.1:.26", // ':' before the patch was accepted by the old "(:?" group
                "##gff-version 3.:1",
                "##gff-version 3.",
                "##gff-version 3.1.",
                "##gff-version 3.1.26.4",
                "##gff-version",
                "##gff-version ",
                "##gff-version 3.:1.26 ",
                "##gff-version 3.1.26 ", // trailing whitespace is stripped by the callers, not the regex
                "#gff-version 3",
                "##gff-version v3",
                "##gff-version 3.a",
                "##gff-version three"
            })
    void invalidVersions_doNotMatch(String line) {
        assertFalse(GFF3Directives.VERSION_DIRECTIVE.matcher(line).matches(), line);
    }

    @Test
    void versionParts_areCaptured() {
        Matcher m = GFF3Directives.VERSION_DIRECTIVE.matcher("##gff-version 3.1.26");

        assertTrue(m.matches());
        assertEquals("3.1.26", m.group("version"));
        assertEquals("3", m.group("major"));
        assertEquals("1", m.group("minor"));
        assertEquals("26", m.group("patch"));
    }

    @Test
    void majorOnly_hasNoMinorOrPatch() {
        Matcher m = GFF3Directives.VERSION_DIRECTIVE.matcher("##gff-version 3");

        assertTrue(m.matches());
        assertEquals("3", m.group("version"));
        assertNull(m.group("minor"));
        assertNull(m.group("patch"));
    }

    @Test
    void defaultVersionLine_matches() {
        assertTrue(GFF3Directives.VERSION_DIRECTIVE
                .matcher(GFF3Directives.VERSION_LINE.strip())
                .matches());
    }
}
