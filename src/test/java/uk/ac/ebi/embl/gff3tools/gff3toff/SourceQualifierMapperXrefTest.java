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
package uk.ac.ebi.embl.gff3tools.gff3toff;

import static org.junit.jupiter.api.Assertions.*;
import static org.mockito.Mockito.mock;

import java.io.StringWriter;
import java.util.List;
import java.util.Optional;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.XRef;
import uk.ac.ebi.embl.api.entry.feature.FeatureFactory;
import uk.ac.ebi.embl.api.entry.feature.SourceFeature;
import uk.ac.ebi.embl.api.entry.qualifier.Qualifier;
import uk.ac.ebi.embl.api.entry.sequence.Sequence;
import uk.ac.ebi.embl.flatfile.writer.WrapType;
import uk.ac.ebi.embl.flatfile.writer.embl.FTWriter;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3SequenceRegion;

class SourceQualifierMapperXrefTest {
    private final SourceQualifierMapper mapper = new SourceQualifierMapper();
    private final GFF3SequenceRegion region = new GFF3SequenceRegion("seq1", Optional.empty(), 1, 100);
    private final Sequence sequence = mock(Sequence.class);

    @Test
    void landmarkDeduplicatesAgainstSourceXrefsAndPreservesSecondaryAccessions() throws Exception {
        SourceFeature source = new FeatureFactory().createSourceFeature();
        source.setMasterLocation();
        source.addXRef(new XRef("ENA", "ABC123"));
        source.addXRef(new XRef("ENA", "WITH_SECONDARY", "SECONDARY"));
        GFF3Feature landmark = landmark(List.of("ENA:ABC123", "ENA:ABC123", "ENA:OTHER", "ENA:WITH_SECONDARY"));

        mapper.applyLandmark(landmark, region, sequence, source);
        mapper.applyLandmark(landmark, region, sequence, source);

        assertEquals(List.of("ENA:OTHER"), values(source));
        assertEquals(2, source.getXRefs().size());
        assertEquals(
                "SECONDARY",
                source.getXRefs().stream()
                        .filter(x -> "WITH_SECONDARY".equals(x.getPrimaryAccession())
                                && "SECONDARY".equals(x.getSecondaryAccession()))
                        .findFirst()
                        .orElseThrow()
                        .getSecondaryAccession());
        String output = render(source);
        assertEquals(1, occurrences(output, "/db_xref=\"ENA:ABC123\""), output);
        assertEquals(1, occurrences(output, "/db_xref=\"ENA:OTHER\""), output);
        // The writer drops the secondary accession, so a plain landmark value for an xref that
        // already carries one must not print the same line a second time.
        assertEquals(1, occurrences(output, "/db_xref=\"ENA:WITH_SECONDARY\""), output);
    }

    @Test
    void emptyLandmarkXrefsLeaveSourceXrefsUntouched() throws Exception {
        SourceFeature source = new FeatureFactory().createSourceFeature();
        source.setMasterLocation();
        source.addXRef(new XRef("ENA", "ABC123", "SECONDARY"));
        mapper.applyLandmark(landmark(List.of()), region, sequence, source);
        assertTrue(values(source).isEmpty());
        assertEquals(1, source.getXRefs().size());
        assertEquals("SECONDARY", source.getXRefs().get(0).getSecondaryAccession());
    }

    private static String render(SourceFeature source) throws Exception {
        Entry entry = new Entry();
        entry.addFeature(source);
        entry.setSequence(new uk.ac.ebi.embl.api.entry.sequence.SequenceFactory().createSequence());
        StringWriter output = new StringWriter();
        new FTWriter(entry, false, false, WrapType.EMBL_WRAP).write(output);
        return output.toString();
    }

    private static long occurrences(String output, String text) {
        return output.lines().filter(line -> line.contains(text)).count();
    }

    private static GFF3Feature landmark(List<String> xrefs) {
        GFF3Feature feature = new GFF3Feature(
                Optional.of("r"), Optional.empty(), "seq1", Optional.empty(), ".", "region", 1, 100, ".", "+", ".");
        feature.setAttributeList("Dbxref", xrefs);
        return feature;
    }

    private static List<String> values(SourceFeature source) {
        return source.getQualifiers("db_xref").stream().map(Qualifier::getValue).toList();
    }
}
