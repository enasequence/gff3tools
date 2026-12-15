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

import com.fasterxml.jackson.databind.ObjectMapper;
import java.io.StringWriter;
import java.util.Optional;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.feature.SourceFeature;
import uk.ac.ebi.embl.api.entry.sequence.Sequence;
import uk.ac.ebi.embl.flatfile.writer.embl.DRWriter;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3SequenceRegion;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadata;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadataProvider;

class MasterPublicationsContractTest {
    private final ObjectMapper objectMapper = new ObjectMapper();

    @Test
    void lineageIsStoredWithoutWriterTerminator() {
        for (String lineage : new String[] {"Eukaryota; Metazoa.", "Eukaryota; Metazoa"}) {
            MasterMetadata metadata = new MasterMetadata();
            metadata.setLineage(lineage);
            MasterMetadataProvider provider = new MasterMetadataProvider();
            provider.addSource(seqId -> Optional.of(metadata));
            var source = new uk.ac.ebi.embl.api.entry.feature.FeatureFactory().createSourceFeature();
            new MasterMetadataMapper(provider, new SourceQualifierMapper())
                    .apply(
                            new GFF3SequenceRegion("seq1", Optional.empty(), 1, 100),
                            new Entry(),
                            mock(Sequence.class),
                            source);
            assertEquals("Eukaryota; Metazoa", source.getTaxon().getLineage());
            assertEquals(lineage, metadata.getLineage());
        }
    }

    @Test
    void producerPublicationsPreserveDistinctIdsInDrOutput() throws Exception {
        MasterMetadata metadata = objectMapper.readValue(
                """
                {"publications":[
                  {"source":"BioSample","primaryId":"SAMEA123","secondaryId":null},
                  {"source":"ENA","primaryId":"ABC123","secondaryId":"SECONDARY456"},
                  {"source":"BioProject","primaryId":"PRJ123","secondaryId":null}
                ]}
                """,
                MasterMetadata.class);
        assertEquals("SAMEA123", metadata.getPublications().get(0).getId());
        assertEquals("ABC123", metadata.getPublications().get(1).getId());
        assertEquals("SECONDARY456", metadata.getPublications().get(1).getSecondaryId());

        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(seqId -> Optional.of(metadata));
        Entry entry = new Entry();
        new MasterMetadataMapper(provider, new SourceQualifierMapper())
                .apply(
                        new GFF3SequenceRegion("seq1", Optional.empty(), 1, 100),
                        entry,
                        mock(Sequence.class),
                        mock(SourceFeature.class));
        assertEquals(2, entry.getXRefs().size());
        assertEquals("SECONDARY456", entry.getXRefs().get(1).getSecondaryAccession());
        StringWriter output = new StringWriter();
        new DRWriter(entry).write(output);
        assertTrue(output.toString().contains("DR   BioSample; SAMEA123.\n"));
        assertTrue(output.toString().contains("DR   ENA; ABC123; SECONDARY456.\n"));
        assertFalse(output.toString().contains("BioProject"));
    }

    @Test
    void emblExtractionMapsCrossReferencesAndProjectWithoutDuplicates() throws Exception {
        Entry master = new Entry();
        master.addProjectAccession(new uk.ac.ebi.embl.api.entry.Text("PRJ-PR"));
        master.addXRef(new uk.ac.ebi.embl.api.entry.XRef("BioSample", "SAMEA123", "secondary"));
        master.addXRef(new uk.ac.ebi.embl.api.entry.XRef("BioProject", "PRJ-DR", "project-secondary"));
        master.addXRef(new uk.ac.ebi.embl.api.entry.XRef("ENA", "ABC123", "SET"));
        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(new uk.ac.ebi.embl.gff3tools.metadata.EmblEntryMetadataSource(master));
        Entry result = new Entry();
        new MasterMetadataMapper(provider, new SourceQualifierMapper())
                .apply(
                        new GFF3SequenceRegion("seq1", Optional.empty(), 1, 100),
                        result,
                        mock(Sequence.class),
                        mock(SourceFeature.class));
        assertEquals(2, result.getXRefs().size());
        assertEquals("secondary", result.getXRefs().get(0).getSecondaryAccession());
        assertEquals("PRJ-PR", result.getProjectAccessions().get(0).getText());
        StringWriter output = new StringWriter();
        new DRWriter(result).write(output);
        assertTrue(output.toString().contains("DR   BioSample; SAMEA123; secondary.\n"));
        assertFalse(output.toString().contains("BioProject"));
        assertFalse(output.toString().contains("DR   BioSample; SAMEA123.\n"));
        assertTrue(output.toString().contains("DR   ENA; ABC123; SET.\n"));
    }

    @Test
    void deduplicatesOnlyExactCrossReferenceTriples() throws Exception {
        // Xrefs differing only by secondary are kept.
        MasterMetadata metadata = objectMapper.readValue(
                """
                {"md5":"hash", "contigDataclass":"WGS", "accession":"ABC010000000",
                 "runAccessions":["ERR1", "ERR1"], "sample":"SAMEA1", "publications":[
                   {"source":"MD5","primaryId":"hash"},
                   {"source":"md5","primaryId":"hash"},
                   {"source":"ENA","primaryId":"ERR1"},
                   {"source":"ena","primaryId":"ERR1"},
                   {"source":"ENA","primaryId":"ABC010000000","secondaryId":"SET"},
                   {"source":"BioSample","primaryId":"SAMEA1"},
                   {"source":"biosample","primaryId":"SAMEA1"},
                   {"source":"BioSample","primaryId":"SAMEA1","secondaryId":"other"}
                 ]}
                """,
                MasterMetadata.class);
        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(id -> Optional.of(metadata));
        Entry entry = new Entry();
        new MasterMetadataMapper(provider, new SourceQualifierMapper())
                .apply(
                        new GFF3SequenceRegion("seq1", Optional.empty(), 1, 100),
                        entry,
                        mock(Sequence.class),
                        mock(SourceFeature.class));
        assertEquals(5, entry.getXRefs().size());
        assertEquals(
                2,
                entry.getXRefs().stream()
                        .filter(x -> "BioSample".equalsIgnoreCase(x.getDatabase()))
                        .count());
    }

    @Test
    void sampleDerivedBioSampleIsSuppressedByCaseVariantExplicitXref() throws Exception {
        MasterMetadata metadata = objectMapper.readValue(
                """
                {"sample":"SAMEA9", "publications":[
                   {"source":"BIOSAMPLE","primaryId":"SAMEA9","secondaryId":"alias"}
                 ]}
                """,
                MasterMetadata.class);
        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(id -> Optional.of(metadata));
        Entry entry = new Entry();
        new MasterMetadataMapper(provider, new SourceQualifierMapper())
                .apply(
                        new GFF3SequenceRegion("seq1", Optional.empty(), 1, 100),
                        entry,
                        mock(Sequence.class),
                        mock(SourceFeature.class));
        assertEquals(1, entry.getXRefs().size());
        assertEquals("alias", entry.getXRefs().get(0).getSecondaryAccession());
    }

    @Test
    void legacyIdPidAndUrlRemainSupported() throws Exception {
        MasterMetadata metadata = objectMapper.readValue(
                """
                {"publications":[
                  {"source":"BioSample","id":"SAMEA456","url":"https://example.org/sample"},
                  {"source":"ENA","pid":"ABC456"}
                ]}
                """,
                MasterMetadata.class);
        assertEquals("SAMEA456", metadata.getPublications().get(0).getId());
        assertEquals(
                "https://example.org/sample", metadata.getPublications().get(0).getUrl());
        assertEquals("ABC456", metadata.getPublications().get(1).getId());
        assertNull(metadata.getPublications().get(1).getSecondaryId());
    }

    @Test
    void identifierPrecedenceIsOrderIndependentAndSerializationStaysLegacy() throws Exception {
        for (String json : new String[] {
            "{\"id\":\"legacy\",\"pid\":\"pid-value\",\"primaryId\":\"producer\"}",
            "{\"primaryId\":\"producer\",\"pid\":\"pid-value\",\"id\":\"legacy\"}"
        }) {
            var xref = objectMapper.readValue(json, uk.ac.ebi.embl.gff3tools.metadata.CrossReference.class);
            assertEquals("legacy", xref.getId());
            var serialized = objectMapper.readTree(objectMapper.writeValueAsString(xref));
            assertEquals("legacy", serialized.get("id").asText());
            assertFalse(serialized.has("pid"));
            assertFalse(serialized.has("primaryId"));
        }
        var fallback = objectMapper.readValue(
                "{\"id\":null,\"primaryId\":\"producer\",\"pid\":\"pid-value\"}",
                uk.ac.ebi.embl.gff3tools.metadata.CrossReference.class);
        assertEquals("pid-value", fallback.getId());
        assertNull(objectMapper
                .readValue(
                        "{\"id\":null,\"pid\":null,\"primaryId\":null}",
                        uk.ac.ebi.embl.gff3tools.metadata.CrossReference.class)
                .getId());
    }

    @Test
    void blankIdentifiersAreTreatedAsAbsent() throws Exception {
        var cls = uk.ac.ebi.embl.gff3tools.metadata.CrossReference.class;
        assertEquals(
                "pid-value",
                objectMapper
                        .readValue("{\"id\":\"  \",\"pid\":\"pid-value\",\"primaryId\":\"producer\"}", cls)
                        .getId());
        assertEquals(
                "producer",
                objectMapper
                        .readValue("{\"id\":\"\",\"pid\":\" \",\"primaryId\":\"producer\"}", cls)
                        .getId());
        assertNull(objectMapper
                .readValue("{\"id\":\" \",\"pid\":\"\",\"primaryId\":\"\\t\"}", cls)
                .getId());
    }

    @Test
    void extractedMixedCaseOrganelleMapsWithoutDuplicate() {
        Entry master = new Entry();
        var source = new uk.ac.ebi.embl.api.entry.feature.FeatureFactory().createSourceFeature();
        source.addQualifier("organelle", "Mitochondrion");
        master.addFeature(source);
        var provider = new MasterMetadataProvider();
        provider.addSource(new uk.ac.ebi.embl.gff3tools.metadata.EmblEntryMetadataSource(master));
        var mapped = new uk.ac.ebi.embl.api.entry.feature.FeatureFactory().createSourceFeature();
        new MasterMetadataMapper(provider, new SourceQualifierMapper())
                .apply(
                        new GFF3SequenceRegion("seq1", Optional.empty(), 1, 100),
                        new Entry(),
                        new uk.ac.ebi.embl.api.entry.sequence.SequenceFactory().createSequence(),
                        mapped);
        assertEquals(
                java.util.List.of("mitochondrion"),
                mapped.getQualifiers("organelle").stream()
                        .map(q -> q.getValue())
                        .toList());
    }

    @Test
    void extractedSourceQualifiersReachMappedEntry() {
        Entry master = new Entry();
        var source = new uk.ac.ebi.embl.api.entry.feature.FeatureFactory().createSourceFeature();
        source.addQualifier("mol_type", "genomic DNA");
        source.addQualifier("linkage_group", "LG1");
        master.addFeature(source);
        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(new uk.ac.ebi.embl.gff3tools.metadata.EmblEntryMetadataSource(master));
        var resultSource = new uk.ac.ebi.embl.api.entry.feature.FeatureFactory().createSourceFeature();
        var sequence = new uk.ac.ebi.embl.api.entry.sequence.SequenceFactory().createSequence();
        new MasterMetadataMapper(provider, new SourceQualifierMapper())
                .apply(new GFF3SequenceRegion("seq1", Optional.empty(), 1, 100), new Entry(), sequence, resultSource);
        assertEquals("genomic DNA", sequence.getMoleculeType());
        assertEquals(
                "genomic DNA", resultSource.getQualifiers("mol_type").get(0).getValue());
        assertEquals("LG1", resultSource.getQualifiers("linkage_group").get(0).getValue());
    }
}
