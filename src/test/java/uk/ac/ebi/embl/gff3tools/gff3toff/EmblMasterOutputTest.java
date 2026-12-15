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
import static org.mockito.Mockito.*;

import com.fasterxml.jackson.databind.ObjectMapper;
import java.io.StringWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.flatfile.reader.ReaderOptions;
import uk.ac.ebi.embl.flatfile.reader.embl.EmblEntryReader;
import uk.ac.ebi.embl.flatfile.writer.WrapType;
import uk.ac.ebi.embl.flatfile.writer.embl.EmblEntryWriter;
import uk.ac.ebi.embl.flatfile.writer.embl.EmblReferenceWriter;
import uk.ac.ebi.embl.gff3tools.Gff3ProviderFactory;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Annotation;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3SequenceRegion;
import uk.ac.ebi.embl.gff3tools.gff3.reader.GFF3FileReader;
import uk.ac.ebi.embl.gff3tools.metadata.EntryReferenceMapper;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadata;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadataProvider;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;

class EmblMasterOutputTest {
    @TempDir
    Path tempDir;

    @Test
    void realSubmissionAndArticleAndExplicitQualifiersSurviveTwoMappings() throws Exception {
        // AB000001 is a real record containing both a submission and an article.
        String master = Files.readString(Path.of("src/test/resources/master_output/AB000001.1.embl"));
        String anchor = "FT                   /strain=\"AG-3\"";
        assertEquals(1, occurrences(master, anchor));
        master = master.replace(
                anchor,
                "FT                   /note=\"first\"\n"
                        + "FT                   /note=\"second\"\nFT                   /note=\"first\"\n"
                        + "FT                   /environmental_sample\n" + anchor);
        Path path = tempDir.resolve("master.embl");
        Files.writeString(path, master);
        MasterMetadataProvider provider = Gff3ProviderFactory.buildMetadataProvider(path);
        MasterMetadata metadata = provider.getGlobalMetadata().orElseThrow();
        String refsBefore = new ObjectMapper().writeValueAsString(metadata.getReferences());
        var qualifiersBefore = List.copyOf(metadata.getSourceQualifiers());
        assertTrue(qualifiersBefore.toString().contains("value=second"), qualifiersBefore.toString());
        ValidationContext context = new ValidationContext();
        context.register(MasterMetadataProvider.class, provider);
        GFF3FileReader reader = mock(GFF3FileReader.class);
        when(reader.getTranslationOffsetMap()).thenReturn(Map.of());
        GFF3Mapper mapper = new GFF3Mapper(reader, context);
        Entry first = mapper.mapGFF3ToEntry(annotation("seq1", 500));
        String before = render(first);
        Entry second = mapper.mapGFF3ToEntry(annotation("seq2", 600));
        String after = render(first);
        String other = render(second);
        assertEquals(before, after);
        assertEquals(2, occurrences(after, "RP   1-500"), after);
        assertEquals(2, occurrences(other, "RP   1-600"), other);
        assertFalse(other.contains("RP   1-500"));
        assertEquals(refsBefore, new ObjectMapper().writeValueAsString(metadata.getReferences()));
        assertEquals(qualifiersBefore, metadata.getSourceQualifiers());
        var secondLocations = second.getReferences().get(0).getLocations();
        second.getReferences().get(0).setLocations(null);
        assertEquals(after, render(first));
        assertEquals(refsBefore, new ObjectMapper().writeValueAsString(metadata.getReferences()));
        second.getReferences().get(0).setLocations(secondLocations);
        second.getPrimarySourceFeature().addQualifier("note", "second-entry-only");
        assertTrue(render(second).contains("second-entry-only"));
        assertEquals(after, render(first));
        for (String output : List.of(after, other)) {
            assertTrue(output.contains("RA   Kuninaga S.;"), output);
            assertTrue(output.contains("RL   Submitted (19-DEC-1996) to the INSDC."), output);
            assertTrue(output.contains("RX   DOI; 10.1007/s002940050272."), output);
            assertTrue(output.contains("RX   PUBMED; 9339350."), output);
            assertTrue(output.contains("RL   Curr. Genet. 32(3):237-243(1997)."), output);
            assertEquals(1, occurrences(output, "/note=\"first\""), output);
            assertEquals(1, occurrences(output, "/note=\"second\""), output);
            assertEquals(1, occurrences(output, "/environmental_sample"), output);
        }
    }

    @Test
    void realPatentSubmissionAndArticleReferencesRoundTrip() throws Exception {
        for (String fixture : List.of("A00001.1.embl", "AB000001.1.embl")) {
            ReaderOptions options = new ReaderOptions();
            options.setIgnoreSequence(true);
            try (var input = Files.newBufferedReader(Path.of("src/test/resources/master_output", fixture))) {
                EmblEntryReader reader =
                        new EmblEntryReader(input, EmblEntryReader.Format.EMBL_FORMAT, fixture, options);
                reader.read();
                Entry entry = reader.getEntry();
                assertFalse(entry.getReferences().isEmpty());
                for (var reference : entry.getReferences()) {
                    StringWriter original = new StringWriter();
                    new EmblReferenceWriter(entry, reference, WrapType.EMBL_WRAP).write(original);
                    StringWriter mapped = new StringWriter();
                    new EmblReferenceWriter(
                                    entry, ReferenceMapper.map(EntryReferenceMapper.map(reference)), WrapType.EMBL_WRAP)
                            .write(mapped);
                    assertEquals(original.toString(), mapped.toString(), fixture);
                }
            }
        }
    }

    @Test
    void thesisRoundTripUsesApprovedSingleFinalPeriod() throws Exception {
        ReaderOptions options = new ReaderOptions();
        options.setIgnoreSequence(true);
        try (var input = Files.newBufferedReader(Path.of("src/test/resources/master_output/HE820743.1.embl"))) {
            EmblEntryReader reader = new EmblEntryReader(input, EmblEntryReader.Format.EMBL_FORMAT, "fixture", options);
            reader.read();
            Entry entry = reader.getEntry();
            var thesis = entry.getReferences().get(1);
            StringWriter original = new StringWriter();
            new EmblReferenceWriter(entry, thesis, WrapType.EMBL_WRAP).write(original);
            StringWriter mapped = new StringWriter();
            new EmblReferenceWriter(entry, ReferenceMapper.map(EntryReferenceMapper.map(thesis)), WrapType.EMBL_WRAP)
                    .write(mapped);
            assertTrue(original.toString().contains("IPK Gatersleben.."), original.toString());
            assertEquals(original.toString().replace("IPK Gatersleben..", "IPK Gatersleben."), mapped.toString());
        }
    }

    @Test
    void jsonSearchFieldsRemainCompatible() throws Exception {
        ObjectMapper json = new ObjectMapper();
        MasterMetadata metadata = json.readValue("{\"searchFields\":{\"note\":\"json note\"}}", MasterMetadata.class);
        assertEquals("json note", metadata.getSearchFields().get("note"));
        assertFalse(metadata.isEmblSource());
        String serialized = json.writeValueAsString(metadata);
        assertFalse(serialized.contains("sourceQualifiers"));
        assertFalse(serialized.contains("emblSource"));
        assertEquals(
                "json note",
                json.readValue(serialized, MasterMetadata.class)
                        .getSearchFields()
                        .get("note"));
    }

    @Test
    void constructedSupportedPublicationsRoundTripRenderedReferences() throws Exception {
        var factory = new uk.ac.ebi.embl.api.entry.reference.ReferenceFactory();
        var book = factory.createBook();
        book.setTitle("A chapter");
        book.setBookTitle("The genome");
        book.setPublisher("Science Press");
        book.setYear(java.util.Date.from(java.time.Instant.parse("2020-01-01T00:00:00Z")));
        book.setFirstPage("12");
        book.setLastPage("20");
        book.addEditor(factory.createPerson("Editor", "A."));
        var electronic = factory.createElectronicReference();
        electronic.setText("https://example.org/genome");
        var unpublished = factory.createUnpublished();
        unpublished.setJournalBlock("Unpublished observations");
        for (var publication : List.of(book, electronic, unpublished)) {
            publication.setConsortium("Genome Consortium");
            var reference = factory.createReference(publication, 7);
            reference.setComment("reference comment");
            var entry = new uk.ac.ebi.embl.api.entry.EntryFactory().createEntry();
            var data = EntryReferenceMapper.map(reference);
            var mapped = ReferenceMapper.map(data);
            assertEquals(publication.getClass(), mapped.getPublication().getClass());
            StringWriter original = new StringWriter();
            StringWriter result = new StringWriter();
            new EmblReferenceWriter(entry, reference, WrapType.EMBL_WRAP).write(original);
            new EmblReferenceWriter(entry, mapped, WrapType.EMBL_WRAP).write(result);
            assertEquals(
                    original.toString(),
                    result.toString(),
                    publication.getClass().getSimpleName());
            assertTrue(result.toString().contains("Genome Consortium"), result.toString());
            assertTrue(result.toString().contains("reference comment"), result.toString());
        }
    }

    @Test
    void referenceMultipleRangesInitialsAndSecondaryIdentifierSurviveMapping() throws Exception {
        var factory = new uk.ac.ebi.embl.api.entry.reference.ReferenceFactory();
        var publication = factory.createUnpublished();
        publication.setTitle("Genome study");
        publication.addAuthor(factory.createPerson("Smith", "A.B."));
        publication.addXRef(new uk.ac.ebi.embl.api.entry.XRef("DOI", "10.1234/example", "secondary"));
        var data = EntryReferenceMapper.map(factory.createReference(publication, 3));
        data.setReferencePosition("1-100,200-300");
        var original = ReferenceMapper.map(data);
        var extracted = EntryReferenceMapper.map(original);
        assertEquals("1-100,200-300", extracted.getReferencePosition());
        assertEquals("secondary", extracted.getXrefs().get(0).getSecondaryId());
        var mapped = ReferenceMapper.map(extracted);
        assertEquals("secondary", mapped.getPublication().getXRefs().get(0).getSecondaryAccession());
        Entry entry = new uk.ac.ebi.embl.api.entry.EntryFactory().createEntry();
        StringWriter before = new StringWriter();
        StringWriter after = new StringWriter();
        new EmblReferenceWriter(entry, original, WrapType.EMBL_WRAP).write(before);
        new EmblReferenceWriter(entry, mapped, WrapType.EMBL_WRAP).write(after);
        assertEquals(before.toString(), after.toString());
        assertTrue(after.toString().contains("Smith A.B."), after.toString());
        assertTrue(after.toString().contains("1-100"), after.toString());
        assertTrue(after.toString().contains("200-300"), after.toString());
    }

    @Test
    void inMemoryExplicitQualifiersRespectMultiplicityAndDedicatedFields() throws Exception {
        Entry master = new uk.ac.ebi.embl.api.entry.EntryFactory().createEntry();
        var source = new uk.ac.ebi.embl.api.entry.feature.FeatureFactory().createSourceFeature();
        source.addQualifier("organism", "Test organism");
        source.addQualifier("db_xref", "taxon:12345");
        source.addQualifier("db_xref", "BioSample:SAMEA1");
        source.addQualifier("db_xref", "BioSample:SAMEA2");
        source.addQualifier("db_xref", "BioSample:SAMEA1");
        source.addQualifier("note", "first");
        source.addQualifier("note", "second");
        source.addQualifier("note", "first");
        source.addQualifier("chromosome", "1");
        source.addQualifier("organelle", "mitochondrion");
        source.addQualifier("mol_type", "genomic RNA");
        var qualifiers = new uk.ac.ebi.embl.api.entry.qualifier.QualifierFactory();
        source.addQualifier(qualifiers.createQualifier("environmental_sample"));
        source.addQualifier(qualifiers.createQualifier("environmental_sample"));
        source.addQualifier(qualifiers.createQualifier("metagenomic"));
        master.addFeature(source);
        var sequence = new uk.ac.ebi.embl.api.entry.sequence.SequenceFactory().createSequence();
        sequence.setMoleculeType("genomic DNA");
        master.setSequence(sequence);
        var provider = new MasterMetadataProvider();
        provider.addSource(new uk.ac.ebi.embl.gff3tools.metadata.EmblEntryMetadataSource(master));
        ValidationContext context = new ValidationContext();
        context.register(MasterMetadataProvider.class, provider);
        GFF3FileReader reader = mock(GFF3FileReader.class);
        when(reader.getTranslationOffsetMap()).thenReturn(Map.of());
        Entry mapped = new GFF3Mapper(reader, context).mapGFF3ToEntry(annotation("seq", 500));
        String output = render(mapped);
        for (String value : List.of(
                "/note=\"first\"",
                "/note=\"second\"",
                "/environmental_sample",
                "/metagenomic",
                "/chromosome=\"1\"",
                "/organelle=\"mitochondrion\"",
                "BioSample:SAMEA1",
                "BioSample:SAMEA2",
                "taxon:12345",
                "/mol_type=\"genomic DNA\"")) {
            assertEquals(1, occurrences(output, value), value + "\n" + output);
        }
        assertFalse(output.contains("genomic RNA"), output);
    }

    @Test
    void reverseMappingOrderAndInPlaceLocationMutationAreIsolated() throws Exception {
        Path path = Path.of("src/test/resources/master_output/AB000001.1.embl");
        MasterMetadataProvider provider = Gff3ProviderFactory.buildMetadataProvider(path);
        var metadata = provider.getGlobalMetadata().orElseThrow();
        String snapshot = new ObjectMapper().writeValueAsString(metadata.getReferences());
        ValidationContext context = new ValidationContext();
        context.register(MasterMetadataProvider.class, provider);
        GFF3FileReader reader = mock(GFF3FileReader.class);
        when(reader.getTranslationOffsetMap()).thenReturn(Map.of());
        GFF3Mapper mapper = new GFF3Mapper(reader, context);
        Entry first = mapper.mapGFF3ToEntry(annotation("long", 600));
        String before = render(first);
        Entry second = mapper.mapGFF3ToEntry(annotation("short", 500));
        assertEquals(2, occurrences(before, "RP   1-600"));
        assertEquals(2, occurrences(render(second), "RP   1-500"));
        var locations = second.getReferences().get(0).getLocations();
        assertTrue(locations.removeLocation(locations.getLocations().get(0)));
        assertEquals(before, render(first));
        assertEquals(snapshot, new ObjectMapper().writeValueAsString(metadata.getReferences()));
    }

    @Test
    void jsonStdReferencesUseSelectedIdLengthAndRemainIsolated() throws Exception {
        MasterMetadata metadata = new ObjectMapper()
                .readValue(
                        "{\"dataClass\":\"STD\",\"sequenceLength\":1234,\"references\":[{\"number\":1,\"title\":\"Study\"}]}",
                        MasterMetadata.class);
        String snapshot = new ObjectMapper().writeValueAsString(metadata.getReferences());
        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(id -> Optional.of(metadata));
        ValidationContext context = new ValidationContext();
        context.register(MasterMetadataProvider.class, provider);
        GFF3FileReader reader = mock(GFF3FileReader.class);
        when(reader.getTranslationOffsetMap()).thenReturn(Map.of());
        GFF3Mapper mapper = new GFF3Mapper(reader, context);
        Entry first = mapper.mapGFF3ToEntry(annotation("first", 500));
        String output = render(first);
        assertTrue(output.lines().anyMatch(line -> line.startsWith("ID   ") && line.contains("1234 BP")), output);
        assertTrue(output.contains("RP   1-1234"), output);
        assertFalse(output.contains("RP   1-500"), output);
        Entry second = mapper.mapGFF3ToEntry(annotation("second", 600));
        second.getReferences().get(0).setLocations(null);
        assertEquals(output, render(first));
        assertEquals(snapshot, new ObjectMapper().writeValueAsString(metadata.getReferences()));
    }

    @Test
    void sequenceLengthOverridesMetadataForMasterReferenceRanges() throws Exception {
        MasterMetadata metadata = new ObjectMapper()
                .readValue(
                        "{\"dataClass\":\"STD\",\"sequenceLength\":1234,\"references\":[{\"number\":1,\"title\":\"Study\"}]}",
                        MasterMetadata.class);
        String snapshot = new ObjectMapper().writeValueAsString(metadata.getReferences());
        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(id -> Optional.of(metadata));
        ValidationContext context = new ValidationContext();
        context.register(MasterMetadataProvider.class, provider);
        GFF3FileReader reader = mock(GFF3FileReader.class);
        when(reader.getTranslationOffsetMap()).thenReturn(Map.of());
        var lookup = mock(uk.ac.ebi.embl.gff3tools.sequence.SequenceLookup.class);
        when(lookup.getSequenceSlice("first", 1, 500)).thenReturn("a".repeat(500));
        when(lookup.getSequenceSlice("second", 1, 600)).thenReturn("a".repeat(600));
        GFF3Mapper mapper = new GFF3Mapper(reader, context, lookup);
        Entry first = mapper.mapGFF3ToEntry(annotation("first", 500));
        String output = render(first);
        assertTrue(output.lines().anyMatch(line -> line.startsWith("ID   ") && line.contains("500 BP")), output);
        assertTrue(output.contains("RP   1-500"), output);
        assertFalse(output.contains("RP   1-1234"), output);
        Entry second = mapper.mapGFF3ToEntry(annotation("second", 600));
        assertTrue(render(second).contains("RP   1-600"));
        second.getReferences().get(0).setLocations(null);
        assertEquals(output, render(first));
        assertEquals(snapshot, new ObjectMapper().writeValueAsString(metadata.getReferences()));
    }

    @Test
    void landmarkAndMasterXrefsRenderOnce() throws Exception {
        MasterMetadata metadata = new MasterMetadata();
        metadata.setEmblSource(true);
        metadata.setSourceQualifiers(List.of(
                new uk.ac.ebi.embl.gff3tools.metadata.SourceQualifierData("db_xref", "BioSample:SAMEA1"),
                new uk.ac.ebi.embl.gff3tools.metadata.SourceQualifierData("db_xref", "BioSample:SAMEA2")));
        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(id -> Optional.of(metadata));
        ValidationContext context = new ValidationContext();
        context.register(MasterMetadataProvider.class, provider);
        GFF3FileReader reader = mock(GFF3FileReader.class);
        when(reader.getTranslationOffsetMap()).thenReturn(Map.of());
        GFF3Annotation annotation = annotation("seq", 500);
        var landmark = new uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature(
                Optional.of("r"), Optional.empty(), "seq", Optional.empty(), ".", "region", 1, 500, ".", "+", ".");
        landmark.setAttributeList("Is_circular", List.of("true"));
        landmark.setAttributeList("Dbxref", List.of("BioSample:SAMEA1", "BioSample:SAMEA3"));
        annotation.addFeature(landmark);
        String output = render(new GFF3Mapper(reader, context).mapGFF3ToEntry(annotation));
        for (String value : List.of("SAMEA1", "SAMEA2", "SAMEA3")) {
            assertEquals(1, occurrences(output, "/db_xref=\"BioSample:" + value + "\""), output);
        }
    }

    private static GFF3Annotation annotation(String id, long length) {
        GFF3Annotation annotation = new GFF3Annotation();
        annotation.setSequenceRegion(new GFF3SequenceRegion(id, Optional.empty(), 1, length));
        return annotation;
    }

    private static String render(Entry entry) throws Exception {
        StringWriter writer = new StringWriter();
        new EmblEntryWriter(entry).write(writer);
        return writer.toString();
    }

    private static long occurrences(String output, String text) {
        return output.lines().filter(line -> line.contains(text)).count();
    }
}
