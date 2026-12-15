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

import com.fasterxml.jackson.databind.ObjectMapper;
import java.util.List;
import java.util.Optional;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.XRef;
import uk.ac.ebi.embl.api.entry.feature.FeatureFactory;
import uk.ac.ebi.embl.api.entry.sequence.SequenceFactory;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3SequenceRegion;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadata;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadataProvider;

class MasterSetLinksTest {
    @Test
    void emblSetDerivesRootWithoutContigMaterialization() {
        MasterMetadata m = metadata("sEt");
        m.setEmblSource(true);
        Entry entry = new Entry();
        assertEquals(List.of("CAXMYH010000000", "CAXMYH000000000"), links(m, entry));
        // The links must not switch on WGS contig materialization: the entry keeps the master's
        // own data class and gets no WGS keyword.
        assertEquals("sEt", entry.getDataClass());
        assertTrue(entry.getKeywords().stream().noneMatch(k -> "WGS".equalsIgnoreCase(k.getText())));
    }

    @Test
    void stdDoesNotEmitSetLinks() {
        assertEquals(List.of(), links(metadata("STD"), new Entry()));
    }

    @Test
    void wgsLinksAreUniqueWithExistingDrAndRunOrder() {
        MasterMetadata m = metadata("wGs");
        m.setContigDataclass("WGS");
        m.setWgsSet("CAXMYH01");
        m.setRunAccessions(List.of("ERR1", "ERR1"));
        Entry entry = new Entry();
        entry.addXRef(new XRef("ena", "CAXMYH010000000", "SET"));
        assertEquals(List.of("CAXMYH010000000", "CAXMYH000000000", "ERR1"), links(m, entry));
    }

    @Test
    void jsonSetAndConEmitLinks() throws Exception {
        MasterMetadata m = new ObjectMapper()
                .readValue("{\"dataClass\":\"SET\",\"accession\":\"CAXMYH010000000\"}", MasterMetadata.class);
        assertEquals(List.of("CAXMYH010000000", "CAXMYH000000000"), links(m, new Entry()));
        m.setDataClass("con");
        assertEquals(List.of("CAXMYH010000000", "CAXMYH000000000"), links(m, new Entry()));
    }

    @Test
    void wgsContigStillEmitsLinksWhenMasterDataClassIsMissing() {
        MasterMetadata m = metadata(null);
        m.setContigDataclass("WGS");
        m.setWgsSet("CAXMYH01");
        assertEquals(List.of("CAXMYH010000000", "CAXMYH000000000"), links(m, new Entry()));
    }

    @Test
    void unparseableAccessionOnlyEmitsMaster() {
        MasterMetadata m = metadata("SET");
        m.setAccession("invalid");
        assertEquals(List.of("invalid"), links(m, new Entry()));
    }

    @Test
    void ordinaryConAccessionDoesNotInventARootSet() {
        // CM000001 has no version part, so it is not a set accession and has no root set.
        MasterMetadata m = metadata("CON");
        m.setAccession("CM000001");
        assertEquals(List.of("CM000001"), links(m, new Entry()));
        m.setAccession("OZ077731");
        assertEquals(List.of("OZ077731"), links(m, new Entry()));
    }

    @Test
    void ordinarySetAccessionDoesNotInventARootSet() {
        MasterMetadata m = metadata("SET");
        m.setAccession("AB123456");
        assertEquals(List.of("AB123456"), links(m, new Entry()));
    }

    @Test
    void scaffoldShapedAccessionOnlyEmitsMaster() {
        // The accession matcher does not recognise the scaffold form, so nothing is derived.
        MasterMetadata m = metadata("SET");
        m.setAccession("CAXMYHS01000001");
        assertEquals(List.of("CAXMYHS01000001"), links(m, new Entry()));
    }

    @Test
    void longerSetPrefixKeepsTheAccessionWidth() {
        MasterMetadata m = metadata("SET");
        m.setAccession("ABCD01000000");
        assertEquals(List.of("ABCD01000000", "ABCD00000000"), links(m, new Entry()));
    }

    @Test
    void explicitWgsSetStillWinsForAnOrdinaryAccession() {
        MasterMetadata m = metadata("SET");
        m.setAccession("CM000001");
        m.setWgsSet("CAXMYH01");
        assertEquals(List.of("CM000001", "CAXMYH000000000"), links(m, new Entry()));
    }

    private static MasterMetadata metadata(String dataClass) {
        MasterMetadata m = new MasterMetadata();
        m.setDataClass(dataClass);
        m.setAccession("CAXMYH010000000");
        return m;
    }

    private static List<String> links(MasterMetadata m, Entry entry) {
        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(id -> Optional.of(m));
        new MasterMetadataMapper(provider, new SourceQualifierMapper())
                .apply(
                        new GFF3SequenceRegion("seq", Optional.empty(), 1, 100),
                        entry,
                        new SequenceFactory().createSequence(),
                        new FeatureFactory().createSourceFeature());
        return entry.getXRefs().stream().map(XRef::getPrimaryAccession).toList();
    }
}
