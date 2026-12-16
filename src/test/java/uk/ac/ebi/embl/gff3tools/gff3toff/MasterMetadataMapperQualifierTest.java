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

import java.util.List;
import java.util.Map;
import java.util.Optional;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.XRef;
import uk.ac.ebi.embl.api.entry.feature.FeatureFactory;
import uk.ac.ebi.embl.api.entry.feature.SourceFeature;
import uk.ac.ebi.embl.api.entry.sequence.SequenceFactory;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3SequenceRegion;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadata;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadataProvider;
import uk.ac.ebi.embl.gff3tools.metadata.SourceQualifierData;

class MasterMetadataMapperQualifierTest {
    @Test
    void explicitQualifiersDeduplicateAgainstExistingValuesAndXrefs() {
        MasterMetadata metadata = new MasterMetadata();
        metadata.setEmblSource(true);
        metadata.setSourceQualifiers(List.of(
                new SourceQualifierData("note", "existing"),
                new SourceQualifierData("note", "new"),
                new SourceQualifierData("note", "new"),
                new SourceQualifierData("environmental_sample", null),
                new SourceQualifierData("environmental_sample", null),
                new SourceQualifierData("db_xref", "BioSample:SAMEA1"),
                new SourceQualifierData("db_xref", "BioSample:SAMEA2"),
                new SourceQualifierData("db_xref", "BioSample:SAMEA2")));
        SourceFeature source = new FeatureFactory().createSourceFeature();
        source.addQualifier("note", "existing");
        source.addXRef(new XRef("BioSample", "SAMEA1"));

        apply(metadata, source);

        assertEquals(
                List.of("existing", "new"),
                source.getQualifiers("note").stream().map(q -> q.getValue()).toList());
        assertEquals(1, source.getQualifiers("environmental_sample").size());
        assertNull(source.getQualifiers("environmental_sample").get(0).getValue());
        assertEquals(
                List.of("SAMEA1", "SAMEA2"),
                source.getXRefs().stream().map(XRef::getPrimaryAccession).toList());
    }

    @Test
    void emptyExplicitListSuppressesSearchFieldsButNullFallsBack() {
        MasterMetadata metadata = new MasterMetadata();
        metadata.setEmblSource(true);
        metadata.setSearchFields(Map.of("note", "fallback"));
        metadata.setSourceQualifiers(List.of());
        SourceFeature explicit = new FeatureFactory().createSourceFeature();
        apply(metadata, explicit);
        assertTrue(explicit.getQualifiers("note").isEmpty());

        metadata.setSourceQualifiers(null);
        SourceFeature fallback = new FeatureFactory().createSourceFeature();
        apply(metadata, fallback);
        assertEquals("fallback", fallback.getQualifiers("note").get(0).getValue());
    }

    @Test
    void explicitWgsFieldsAreNotSubjectToSearchFieldSuppressionOrInference() {
        MasterMetadata metadata = new MasterMetadata();
        metadata.setEmblSource(true);
        metadata.setContigDataclass("WGS");
        metadata.setSourceQualifiers(List.of(
                new SourceQualifierData("geo_loc_name", "France"),
                new SourceQualifierData("collection_date", "2020"),
                new SourceQualifierData("metagenome_source", "soil")));
        metadata.setSearchFields(Map.of("note", "ignored"));
        SourceFeature source = new FeatureFactory().createSourceFeature();
        apply(metadata, source);
        assertEquals("France", source.getQualifiers("geo_loc_name").get(0).getValue());
        assertEquals("2020", source.getQualifiers("collection_date").get(0).getValue());
        assertEquals("soil", source.getQualifiers("metagenome_source").get(0).getValue());
        assertTrue(source.getQualifiers("environmental_sample").isEmpty());
        assertTrue(source.getQualifiers("note").isEmpty());
    }

    @Test
    void wgsJsonSearchFieldsAndEmblQualifiersPreserveCommonNameAndDates() {
        for (boolean embl : List.of(false, true)) {
            MasterMetadata metadata = new MasterMetadata();
            metadata.setContigDataclass("WGS");
            metadata.setCommonName("example");
            metadata.setEmblSource(embl);
            if (embl) {
                metadata.setSourceQualifiers(List.of(
                        new SourceQualifierData("note", "common name: example"),
                        new SourceQualifierData("geo_loc_name", "France"),
                        new SourceQualifierData("geo_loc_name", "France"),
                        new SourceQualifierData("collection_date", "2020"),
                        new SourceQualifierData("collection_date", "2020")));
            } else {
                metadata.setSearchFields(Map.of("geo_loc_name", "France", "collection_date", "2020"));
            }
            SourceFeature source = new FeatureFactory().createSourceFeature();
            apply(metadata, source);
            assertEquals(1, source.getQualifiers("note").size());
            assertEquals(
                    "common name: example", source.getQualifiers("note").get(0).getValue());
            assertEquals(1, source.getQualifiers("geo_loc_name").size());
            assertEquals("France", source.getQualifiers("geo_loc_name").get(0).getValue());
            assertEquals(1, source.getQualifiers("collection_date").size());
            assertEquals("2020", source.getQualifiers("collection_date").get(0).getValue());
        }
    }

    @Test
    void commonNameAndSearchNoteDeduplicateWithoutDroppingDistinctNotes() {
        for (String note : List.of("common name: example", "different")) {
            MasterMetadata metadata = new MasterMetadata();
            metadata.setCommonName("example");
            metadata.setSearchFields(Map.of("note", note));
            SourceFeature source = new FeatureFactory().createSourceFeature();
            apply(metadata, source);
            assertEquals(
                    note.equals("different") ? 2 : 1,
                    source.getQualifiers("note").size());
        }
    }

    @Test
    void explicitXrefDeduplicatesAgainstExistingXrefWithSecondaryAccession() {
        MasterMetadata metadata = new MasterMetadata();
        metadata.setEmblSource(true);
        metadata.setSourceQualifiers(List.of(new SourceQualifierData("db_xref", "ENA:WITH_SECONDARY")));
        SourceFeature source = new FeatureFactory().createSourceFeature();
        source.addXRef(new XRef("ENA", "WITH_SECONDARY", "SECONDARY"));
        apply(metadata, source);
        // The writer prints only database:accession, so adding the plain xref would repeat the line.
        assertEquals(1, source.getXRefs().size());
        assertEquals("SECONDARY", source.getXRefs().get(0).getSecondaryAccession());
        assertEquals(0, source.getQualifiers("db_xref").size());
    }

    @Test
    void explicitXrefDeduplicatesAgainstExistingQualifier() {
        MasterMetadata metadata = new MasterMetadata();
        metadata.setEmblSource(true);
        metadata.setSourceQualifiers(List.of(
                new SourceQualifierData("db_xref", "BioSample:SAMEA1"),
                new SourceQualifierData("db_xref", "BioSample:SAMEA2")));
        SourceFeature source = new FeatureFactory().createSourceFeature();
        source.addQualifier("db_xref", "BioSample:SAMEA1");
        apply(metadata, source);
        assertEquals(1, source.getQualifiers("db_xref").size());
        assertEquals(
                List.of("SAMEA2"),
                source.getXRefs().stream().map(XRef::getPrimaryAccession).toList());
    }

    @Test
    void explicitOrganelleDeduplicatesIgnoringCaseButPreservesDistinctValues() {
        MasterMetadata metadata = new MasterMetadata();
        metadata.setEmblSource(true);
        metadata.setChromosomeLocation("Mitochondrion");
        metadata.setSourceQualifiers(List.of(
                new SourceQualifierData("organelle", "Mitochondrion"),
                new SourceQualifierData("organelle", "plastid")));
        SourceFeature source = new FeatureFactory().createSourceFeature();
        apply(metadata, source);
        assertEquals(
                List.of("mitochondrion", "plastid"),
                source.getQualifiers("organelle").stream()
                        .map(q -> q.getValue())
                        .toList());
    }

    private static void apply(MasterMetadata metadata, SourceFeature source) {
        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(id -> Optional.of(metadata));
        new MasterMetadataMapper(provider, new SourceQualifierMapper())
                .apply(
                        new GFF3SequenceRegion("seq", Optional.empty(), 1, 100),
                        new Entry(),
                        new SequenceFactory().createSequence(),
                        source);
    }
}
