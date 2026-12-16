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

import com.fasterxml.jackson.databind.MapperFeature;
import com.fasterxml.jackson.databind.ObjectMapper;
import com.fasterxml.jackson.databind.json.JsonMapper;
import java.io.StringReader;
import java.io.StringWriter;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.XRef;
import uk.ac.ebi.embl.api.entry.feature.SourceFeature;
import uk.ac.ebi.embl.api.entry.qualifier.Qualifier;
import uk.ac.ebi.embl.api.entry.reference.Person;
import uk.ac.ebi.embl.api.entry.sequence.Sequence;
import uk.ac.ebi.embl.flatfile.writer.embl.EmblEntryWriter;
import uk.ac.ebi.embl.gff3tools.exception.ReadException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Annotation;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3SequenceRegion;
import uk.ac.ebi.embl.gff3tools.gff3.reader.GFF3FileReader;
import uk.ac.ebi.embl.gff3tools.metadata.AuthorData;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadata;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadataProvider;
import uk.ac.ebi.embl.gff3tools.metadata.ReferenceData;
import uk.ac.ebi.embl.gff3tools.metadata.SubmissionAccount;
import uk.ac.ebi.embl.gff3tools.metadata.SubmitterDetails;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;
import uk.ac.ebi.embl.gff3tools.validation.ValidationEngineBuilder;

class GFF3MapperTest {

    private GFF3FileReader mockReader() throws ReadException {
        GFF3FileReader reader = mock(GFF3FileReader.class);
        when(reader.getTranslationOffsetMap()).thenReturn(Map.of());
        return reader;
    }

    private GFF3Annotation createAnnotation(String accession, long start, long end) {
        GFF3SequenceRegion region = new GFF3SequenceRegion(accession, Optional.empty(), start, end);
        GFF3Annotation annotation = new GFF3Annotation();
        annotation.setSequenceRegion(region);
        return annotation;
    }

    private MasterMetadata createFullMetadata() {
        MasterMetadata m = new MasterMetadata();
        m.setDescription("Homo sapiens genome assembly");
        m.setMoleculeType("genomic DNA");
        m.setTopology("linear");
        return m;
    }

    private MasterMetadata createMetadataWithChromosome(String type, String location, String name) {
        MasterMetadata m = createFullMetadata();
        m.setChromosomeType(type);
        m.setChromosomeLocation(location);
        m.setChromosomeName(name);
        return m;
    }

    /**
     * Helper to create an MasterMetadataProvider from a per-seqId metadata map.
     */
    private MasterMetadataProvider providerFromMetadata(Map<String, MasterMetadata> metadataMap) {
        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(seqId -> Optional.ofNullable(metadataMap.get(seqId)));
        return provider;
    }

    /**
     * Wraps a MasterMetadataProvider in a ValidationContext for the GFF3Mapper constructor.
     */
    private ValidationContext contextWith(MasterMetadataProvider provider) {
        ValidationContext ctx = new ValidationContext();
        ctx.register(MasterMetadataProvider.class, provider);
        return ctx;
    }

    @Test
    void parentQualifiersAreResolvedIncrementallyIncludingJoinedSegments() throws Exception {
        GFF3Annotation annotation = createAnnotation("seq1", 1, 1000);
        GFF3Feature first = codingSegment("cds", 10, 20);
        first.setAttributeList("note", List.of("first"));
        annotation.addFeature(first);
        GFF3Feature unjoined = codingSegment("early", 30, 40);
        annotation.addFeature(unjoined);
        GFF3Feature parent = new GFF3Feature(
                Optional.of("mrna"), Optional.empty(), "seq1", Optional.empty(), ".", "mRNA", 1, 100, ".", "+", ".");
        parent.setAttributeList("ID", List.of("mrna"));
        parent.setAttributeList("gene", List.of("parentGene"));
        parent.setAttributeList("transcript_id", List.of("transcript"));
        annotation.addFeature(parent);
        GFF3Feature joined = codingSegment("cds", 50, 60);
        joined.setAttributeList("note", List.of("second"));
        annotation.addFeature(joined);

        GFF3FileReader reader = mockReader();
        Entry entry = new GFF3Mapper(reader, new ValidationContext()).mapGFF3ToEntry(annotation);
        assertEquals(
                List.of("source", "CDS", "CDS", "mRNA"),
                entry.getFeatures().stream().map(f -> f.getName()).toList());
        var cds = entry.getFeatures().get(1);
        assertEquals(2, cds.getLocations().getLocations().size());
        assertEquals(
                List.of("parentGene"),
                cds.getQualifiers("gene").stream().map(q -> q.getValue()).toList());
        assertEquals(
                "transcript",
                cds.getQualifiers("transcript_id").iterator().next().getValue());
        assertEquals(
                List.of("first"),
                cds.getQualifiers("note").stream().map(Qualifier::getValue).toList());
        assertTrue(entry.getFeatures().get(2).getQualifiers("gene").isEmpty());
        assertTrue(entry.getFeatures().get(2).getQualifiers("transcript_id").isEmpty());
    }

    @Test
    void mapperReuseClearsJoinedFeaturesAndParents() throws Exception {
        GFF3Mapper mapper = new GFF3Mapper(mockReader(), new ValidationContext());
        GFF3Annotation first = createAnnotation("seq1", 1, 1000);
        GFF3Feature parent = new GFF3Feature(
                Optional.of("mrna"), Optional.empty(), "seq1", Optional.empty(), ".", "mRNA", 1, 100, ".", "+", ".");
        parent.setAttributeList("gene", List.of("stale"));
        first.addFeature(parent);
        first.addFeature(codingSegment("cds", 10, 20));
        Entry previous = mapper.mapGFF3ToEntry(first);
        GFF3Annotation second = createAnnotation("seq1", 1, 1000);
        second.addFeature(codingSegment("cds", 30, 40));
        Entry current = mapper.mapGFF3ToEntry(second);
        assertEquals(2, current.getFeatures().size());
        assertTrue(current.getFeatures().get(1).getQualifiers("gene").isEmpty());
        assertEquals(
                1, previous.getFeatures().get(2).getLocations().getLocations().size());
    }

    private GFF3Feature codingSegment(String id, long start, long end) {
        GFF3Feature feature = new GFF3Feature(
                Optional.of(id), Optional.of("mrna"), "seq1", Optional.empty(), ".", "CDS", start, end, ".", "+", "0");
        feature.setAttributeList("ID", List.of(id));
        feature.setAttributeList("Parent", List.of("mrna"));
        return feature;
    }

    @Test
    void parsedVersionedLandmarkCopiesOnlySourceQualifiers() throws Exception {
        String input = "##gff-version 3\n##sequence-region OV277441.1 1 1000\n"
                + "OV277441.1\t.\tregion\t1\t1000\t.\t+\t.\tID=r;Is_circular=false;Note=ignored;note=retained;strain=S;country=true;geo_loc_name=UK;collection_date=2020;environmental_sample=true;Name=bad;product=bad\n";
        var engine = new ValidationEngineBuilder().build();
        try (GFF3FileReader reader = new GFF3FileReader(engine, new StringReader(input), Path.of("input.gff3"))) {
            reader.readHeader();
            GFF3Annotation annotation = reader.readAnnotation();
            assertEquals("OV277441", annotation.getFeatures().get(0).getSeqId());
            assertEquals(Optional.of(1), annotation.getFeatures().get(0).getSeqIdVersion());
            Entry entry = new GFF3Mapper(reader, new ValidationContext()).mapGFF3ToEntry(annotation);
            SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
            assertEquals("retained", source.getQualifiers("note").get(0).getValue());
            assertEquals("S", source.getQualifiers("strain").get(0).getValue());
            assertEquals("true", source.getQualifiers("country").get(0).getValue());
            assertEquals("UK", source.getQualifiers("geo_loc_name").get(0).getValue());
            assertEquals("2020", source.getQualifiers("collection_date").get(0).getValue());
            assertNull(source.getQualifiers("environmental_sample").get(0).getValue());
            assertTrue(source.getQualifiers("Name").isEmpty());
            assertTrue(source.getQualifiers("product").isEmpty());
            assertEquals(1, entry.getFeatures().size());
            StringWriter output = new StringWriter();
            new EmblEntryWriter(entry).write(output);
            assertTrue(output.toString().contains("/note=\"retained\""));
            assertTrue(output.toString().contains("/country=\"true\""));
            assertTrue(output.toString().contains("/environmental_sample"));
        }
    }

    @Test
    void landmarkFieldsAreSerializedAndDuplicatesAreRemoved() throws Exception {
        String input = "##gff-version 3\n##sequence-region seq1 1 1000\n"
                + "seq1\t.\tregion\t1\t1000\t.\t+\t.\tID=r;Is_circular=true;organism=Example organism;mol_type=genomic DNA;organelle=Chloroplast;note=one,one,two\n";
        try (GFF3FileReader reader = new GFF3FileReader(
                new ValidationEngineBuilder().build(), new StringReader(input), Path.of("input.gff3"))) {
            reader.readHeader();
            Entry entry = new GFF3Mapper(reader, new ValidationContext()).mapGFF3ToEntry(reader.readAnnotation());
            SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
            assertEquals(
                    List.of("one", "two"),
                    source.getQualifiers("note").stream()
                            .map(Qualifier::getValue)
                            .toList());
            assertEquals("chloroplast", source.getQualifiers("organelle").get(0).getValue());
            StringWriter output = new StringWriter();
            new EmblEntryWriter(entry).write(output);
            assertTrue(output.toString().contains("OS   Example organism"), output.toString());
            assertTrue(
                    output.toString()
                            .lines()
                            .anyMatch(line -> line.startsWith("ID   ") && line.contains("genomic DNA")),
                    output.toString());
        }
    }

    @Test
    void leadingZeroVersionIsPreservedInDirectiveAndFeature() throws Exception {
        String input = "##gff-version 3\n##sequence-region seq1.01 1 1000\n"
                + "seq1.01\t.\tregion\t1\t1000\t.\t+\t.\tID=r;Is_circular=true;note=kept\n";
        try (GFF3FileReader reader = new GFF3FileReader(
                new ValidationEngineBuilder().build(), new StringReader(input), Path.of("input.gff3"))) {
            reader.readHeader();
            GFF3Annotation annotation = reader.readAnnotation();
            assertEquals("seq1.01", annotation.getSequenceRegion().accessionId());
            assertEquals("seq1.01", annotation.getFeatures().get(0).getSeqId());
            Entry entry = new GFF3Mapper(reader, new ValidationContext()).mapGFF3ToEntry(annotation);
            assertEquals(
                    "kept",
                    ((SourceFeature) entry.getFeatures().get(0))
                            .getQualifiers("note")
                            .get(0)
                            .getValue());
        }
    }

    @Test
    void landmarkFlagsRequireTrue() throws Exception {
        for (String value : List.of("false", "invalid", "TRUE")) {
            String input = "##gff-version 3\n##sequence-region seq1 1 1000\n"
                    + "seq1\t.\tregion\t1\t1000\t.\t+\t.\tID=r;Is_circular=true;environmental_sample=" + value + "\n";
            try (GFF3FileReader reader = new GFF3FileReader(
                    new ValidationEngineBuilder().build(), new StringReader(input), Path.of("input.gff3"))) {
                reader.readHeader();
                Entry entry = new GFF3Mapper(reader, new ValidationContext()).mapGFF3ToEntry(reader.readAnnotation());
                SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
                assertTrue(source.getQualifiers("environmental_sample").isEmpty(), value);
                StringWriter output = new StringWriter();
                new EmblEntryWriter(entry).write(output);
                assertFalse(output.toString().contains("/environmental_sample"), value);
            }
        }
    }

    @Test
    void landmarkChromosomeTypeDoesNotConflictWithMetadataButOrganelleCanCoexist() throws Exception {
        MasterMetadata metadata = createMetadataWithChromosome("plasmid", "nucleus", "pX");
        GFF3Annotation annotation = createAnnotation("seq1", 1, 1000);
        GFF3Feature region = new GFF3Feature(
                Optional.of("r"), Optional.empty(), "seq1", Optional.empty(), ".", "region", 1, 1000, ".", "+", ".");
        region.setAttributeList("Is_circular", List.of("true"));
        region.setAttributeList("chromosome", List.of("1"));
        region.setAttributeList("organelle", List.of("mitochondrion"));
        annotation.addFeature(region);
        SourceFeature source = (SourceFeature)
                new GFF3Mapper(mockReader(), contextWith(providerFromMetadata(Map.of("seq1", metadata))))
                        .mapGFF3ToEntry(annotation)
                        .getFeatures()
                        .get(0);
        assertTrue(source.getQualifiers("chromosome").isEmpty());
        assertEquals("pX", source.getQualifiers("plasmid").get(0).getValue());
        assertEquals("mitochondrion", source.getQualifiers("organelle").get(0).getValue());
    }

    @Test
    void ambiguousLandmarkChromosomeTypesAreSkipped() throws Exception {
        GFF3Annotation annotation = createAnnotation("seq1", 1, 1000);
        GFF3Feature region = new GFF3Feature(
                Optional.of("r"), Optional.empty(), "seq1", Optional.empty(), ".", "region", 1, 1000, ".", "+", ".");
        region.setAttributeList("Is_circular", List.of("true"));
        region.setAttributeList("chromosome", List.of("1"));
        region.setAttributeList("plasmid", List.of("pX"));
        annotation.addFeature(region);
        SourceFeature source = (SourceFeature) new GFF3Mapper(mockReader(), new ValidationContext())
                .mapGFF3ToEntry(annotation)
                .getFeatures()
                .get(0);
        assertTrue(source.getQualifiers("chromosome").isEmpty());
        assertTrue(source.getQualifiers("plasmid").isEmpty());
    }

    @Test
    void oversizedVersionIsKeptVerbatimForDirectiveAndFeature() throws Exception {
        String accession = "OV277441.99999999999999999999";
        String input = "##gff-version 3\n##sequence-region " + accession + " 1 1000\n" + accession
                + "\t.\tregion\t1\t1000\t.\t+\t.\tID=r;Is_circular=true;country=UK\n";
        try (GFF3FileReader reader = new GFF3FileReader(
                new ValidationEngineBuilder().build(), new StringReader(input), Path.of("input.gff3"))) {
            reader.readHeader();
            GFF3Annotation annotation = reader.readAnnotation();
            assertEquals(accession, annotation.getFeatures().get(0).getSeqId());
            assertTrue(annotation.getFeatures().get(0).getSeqIdVersion().isEmpty());
            SourceFeature source = (SourceFeature) new GFF3Mapper(reader, new ValidationContext())
                    .mapGFF3ToEntry(annotation)
                    .getFeatures()
                    .get(0);
            assertEquals("UK", source.getQualifiers("country").get(0).getValue());
        }
    }

    @Test
    void landmarkSingletonsDoNotOverrideMetadata() throws Exception {
        for (String type : List.of("plasmid", "segment", "linkage_group")) {
            MasterMetadata metadata = createMetadataWithChromosome(type.replace('_', ' '), "mitochondrion", "metadata");
            GFF3Annotation annotation = createAnnotation("seq1", 1, 1000);
            GFF3Feature region = new GFF3Feature(
                    Optional.of("r"),
                    Optional.empty(),
                    "seq1",
                    Optional.empty(),
                    ".",
                    "region",
                    1,
                    1000,
                    ".",
                    "+",
                    ".");
            region.setAttributeList("Is_circular", List.of("true"));
            region.setAttributeList(type, List.of("conflict"));
            region.setAttributeList("organelle", List.of("chloroplast"));
            annotation.addFeature(region);
            SourceFeature source = (SourceFeature)
                    new GFF3Mapper(mockReader(), contextWith(providerFromMetadata(Map.of("seq1", metadata))))
                            .mapGFF3ToEntry(annotation)
                            .getFeatures()
                            .get(0);
            assertEquals(
                    List.of("metadata"),
                    source.getQualifiers(type).stream().map(Qualifier::getValue).toList());
            assertEquals(
                    List.of("mitochondrion"),
                    source.getQualifiers("organelle").stream()
                            .map(Qualifier::getValue)
                            .toList());
        }
    }

    @Test
    void circularLandmarkAttributesReachSource() throws Exception {
        MasterMetadata metadata = createFullMetadata();
        metadata.setTaxon("123");
        metadata.setCommonName("shared");
        GFF3Annotation annotation = createAnnotation("seq1", 1, 1000);
        GFF3Feature region = new GFF3Feature(
                Optional.of("r"), Optional.empty(), "seq1", Optional.empty(), ".", "region", 1, 1000, ".", "+", ".");
        region.setAttributeList("Is_circular", List.of("false"));
        region.setAttributeList("ID", List.of("r"));
        region.setAttributeList("Parent", List.of("p"));
        region.setAttributeList("note", List.of("common name: shared", "one, decoded", "one, decoded", "two"));
        region.setAttributeList("Dbxref", List.of("taxon:123", "taxon:456", "BioSample:ABC", "BioSample:ABC"));
        annotation.addFeature(region);
        Entry entry = new GFF3Mapper(mockReader(), contextWith(providerFromMetadata(Map.of("seq1", metadata))))
                .mapGFF3ToEntry(annotation);
        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        assertEquals(
                List.of("common name: shared", "one, decoded", "two"),
                source.getQualifiers("note").stream().map(Qualifier::getValue).toList());
        assertEquals(
                List.of("taxon:123", "BioSample:ABC"),
                source.getQualifiers("db_xref").stream()
                        .map(Qualifier::getValue)
                        .toList());
        assertTrue(source.getQualifiers("circular_RNA").isEmpty());
        assertTrue(source.getQualifiers("ID").isEmpty());
        assertTrue(source.getQualifiers("Parent").isEmpty());
        assertEquals(1, entry.getFeatures().size());
    }

    @Test
    void landmarkSingletonsRespectExistingMetadata() throws Exception {
        MasterMetadata metadata = createMetadataWithChromosome("chromosome", "nucleus", "1");
        metadata.setScientificName("Homo sapiens");
        GFF3Annotation annotation = createAnnotation("seq1", 1, 1000);
        GFF3Feature region = new GFF3Feature(
                Optional.of("r"), Optional.empty(), "seq1", Optional.empty(), ".", "region", 1, 1000, ".", "+", ".");
        region.setAttributeList("Is_circular", List.of("true"));
        region.setAttributeList("organism", List.of("Other organism"));
        region.setAttributeList("mol_type", List.of("genomic DNA", "other DNA"));
        region.setAttributeList("chromosome", List.of("1"));
        annotation.addFeature(region);
        Entry entry = new GFF3Mapper(mockReader(), contextWith(providerFromMetadata(Map.of("seq1", metadata))))
                .mapGFF3ToEntry(annotation);
        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        assertEquals(
                List.of("Homo sapiens"),
                source.getQualifiers("organism").stream()
                        .map(Qualifier::getValue)
                        .toList());
        assertEquals(
                List.of("genomic DNA"),
                source.getQualifiers("mol_type").stream()
                        .map(Qualifier::getValue)
                        .toList());
        assertEquals(
                List.of("1"),
                source.getQualifiers("chromosome").stream()
                        .map(Qualifier::getValue)
                        .toList());
    }

    @Test
    void landmarkSingletonsFillOnlyUnambiguousMissingValues() throws Exception {
        GFF3Annotation annotation = createAnnotation("seq1", 1, 1000);
        GFF3Feature first = new GFF3Feature(
                Optional.of("r1"), Optional.empty(), "seq1", Optional.empty(), ".", "region", 1, 1000, ".", "+", ".");
        first.setAttributeList("Is_circular", List.of("true"));
        first.setAttributeList("organism", List.of("species", "species"));
        first.setAttributeList("mol_type", List.of("DNA", "RNA"));
        first.setAttributeList("chromosome", List.of("1"));
        annotation.addFeature(first);
        GFF3Feature second = new GFF3Feature(
                Optional.of("r2"), Optional.empty(), "seq1", Optional.empty(), ".", "region", 1, 1000, ".", "+", ".");
        second.setAttributeList("Is_circular", List.of("true"));
        second.setAttributeList("organism", List.of("other"));
        second.setAttributeList("chromosome", List.of("2"));
        annotation.addFeature(second);
        SourceFeature source = (SourceFeature) new GFF3Mapper(mockReader(), new ValidationContext())
                .mapGFF3ToEntry(annotation)
                .getFeatures()
                .get(0);
        assertEquals(
                List.of("species"),
                source.getQualifiers("organism").stream()
                        .map(Qualifier::getValue)
                        .toList());
        assertTrue(source.getQualifiers("mol_type").isEmpty());
        assertEquals(
                List.of("1"),
                source.getQualifiers("chromosome").stream()
                        .map(Qualifier::getValue)
                        .toList());
    }

    @Test
    void partialLandmarkDoesNotContributeToSource() throws Exception {
        GFF3Annotation annotation = createAnnotation("seq1", 1, 1000);
        GFF3Feature region = new GFF3Feature(
                Optional.of("r"), Optional.empty(), "seq1", Optional.empty(), ".", "region", 2, 1000, ".", "+", ".");
        region.setAttributeList("Is_circular", List.of("true"));
        region.setAttributeList("note", List.of("not whole"));
        annotation.addFeature(region);
        Entry entry = new GFF3Mapper(mockReader(), new ValidationContext()).mapGFF3ToEntry(annotation);
        assertTrue(((SourceFeature) entry.getFeatures().get(0))
                .getQualifiers("note")
                .isEmpty());
    }

    @Test
    void appliesDescriptionFromHeader() throws Exception {
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", createFullMetadata()));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertNotNull(entry.getDescription());
        assertEquals("Homo sapiens genome assembly", entry.getDescription().getText());
    }

    @Test
    void appliesSequenceLengthForNonSetEntries() throws Exception {
        MasterMetadata meta = createFullMetadata();
        meta.setDataClass("STD");
        meta.setSequenceLength(1234L);
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals(1234L, entry.getIdLineSequenceLength());
        assertTrue(entry.isAnnotationOnlyCON());
    }

    @Test
    void appliesSequenceLengthForSetEntriesWithoutForcingAnnotationOnlyCon() throws Exception {
        MasterMetadata meta = createFullMetadata();
        meta.setDataClass("SET");
        meta.setSequenceLength(1234L);
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals(1234L, entry.getIdLineSequenceLength());
        assertFalse(entry.isAnnotationOnlyCON());
    }

    @Test
    void appliesMoleculeTypeToSequenceAndQualifier() throws Exception {
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", createFullMetadata()));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals("genomic DNA", entry.getSequence().getMoleculeType());

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> molTypeQuals = source.getQualifiers("mol_type");
        assertFalse(molTypeQuals.isEmpty());
        assertEquals("genomic DNA", molTypeQuals.get(0).getValue());
    }

    @Test
    void appliesLinearTopology() throws Exception {
        MasterMetadata h = createFullMetadata();
        h.setTopology("linear");
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals(Sequence.Topology.LINEAR, entry.getSequence().getTopology());
    }

    @Test
    void appliesCircularTopology() throws Exception {
        MasterMetadata h = createFullMetadata();
        h.setTopology("CIRCULAR");
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals(Sequence.Topology.CIRCULAR, entry.getSequence().getTopology());
    }

    @Test
    void unrecognisedTopologyIsSkipped() throws Exception {
        MasterMetadata h = createFullMetadata();
        h.setTopology("tangled");
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        // Should not throw
        Entry entry = assertDoesNotThrow(() -> mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000)));
        // Topology should remain at its default (null)
        assertNull(entry.getSequence().getTopology());
    }

    @Test
    void nullHeaderProviderSkipsGracefully() throws Exception {
        GFF3Mapper mapper = new GFF3Mapper(mockReader(), new ValidationContext());
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        // Should produce default entry with no description set
        assertNotNull(entry);
    }

    @Test
    void noHeaderForSeqIdSkipsGracefully() throws Exception {
        MasterMetadataProvider provider = new MasterMetadataProvider();
        // Empty provider - no sources
        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertNotNull(entry);
    }

    @Test
    void nullSequenceRegionSkipsHeaderApplication() throws Exception {
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", createFullMetadata()));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));

        // GFF3Annotation with a null sequenceRegion -- applyMasterMetadata() must return early
        GFF3Annotation annotation = new GFF3Annotation();
        assertNull(annotation.getSequenceRegion());

        Entry entry = assertDoesNotThrow(() -> mapper.mapGFF3ToEntry(annotation));
        assertNotNull(entry);
        // No header data should be applied when sequenceRegion is null;
        // Entry always initialises description to an empty Text object, so we guard
        // with assertNotNull (matching the style at line 63) and then check the text.
        assertNotNull(entry.getDescription());
        assertNull(entry.getDescription().getText());
    }

    @Test
    void nullFieldsInHeaderAreSkippedIndividually() throws Exception {
        MasterMetadata h = new MasterMetadata();
        h.setDescription(null);
        h.setMoleculeType("genomic DNA");
        h.setTopology(null);

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        // molecule_type should still be applied
        assertEquals("genomic DNA", entry.getSequence().getMoleculeType());
    }

    @Test
    void perSeqIdSourceTakesPrecedenceOverGlobal() throws Exception {
        MasterMetadata perSeq = createFullMetadata();
        perSeq.setDescription("From per-seqId source");
        MasterMetadata global = createFullMetadata();
        global.setDescription("From global source");

        MasterMetadataProvider provider = new MasterMetadataProvider();
        Map<String, MasterMetadata> perSeqMap = Map.of("seq1", perSeq);
        provider.addSource(seqId -> Optional.ofNullable(perSeqMap.get(seqId)));
        provider.addSource(seqId -> Optional.of(global));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));

        // seq1 matches per-seqId source first
        Entry entry1 = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));
        assertEquals("From per-seqId source", entry1.getDescription().getText());

        // seq2 falls through to the global source
        Entry entry2 = mapper.mapGFF3ToEntry(createAnnotation("seq2", 1, 500));
        assertEquals("From global source", entry2.getDescription().getText());
    }

    // -- Step 2.4: Chromosome Name Mapping Tests --

    @Test
    void appliesChromosomeNameAsStandaloneQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome(null, null, "chr1");

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> chromQuals = source.getQualifiers("chromosome");
        assertFalse(chromQuals.isEmpty(), "Expected /chromosome qualifier");
        assertEquals("chr1", chromQuals.get(0).getValue());
    }

    @Test
    void nullChromosomeFieldsAreSkipped() throws Exception {
        MasterMetadata h = createMetadataWithChromosome(null, null, null);

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        assertTrue(source.getQualifiers("chromosome").isEmpty());
        assertTrue(source.getQualifiers("plasmid").isEmpty());
        assertTrue(source.getQualifiers("segment").isEmpty());
        assertTrue(source.getQualifiers("linkage_group").isEmpty());
        assertTrue(source.getQualifiers("organelle").isEmpty());
    }

    // -- Step 2.5: Chromosome Type Mapping Tests --

    @Test
    void chromosomeTypeChromosomeAddsChromosomeQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome("Chromosome", null, "chr1");

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> quals = source.getQualifiers("chromosome");
        assertFalse(quals.isEmpty(), "Expected /chromosome qualifier");
        assertEquals("chr1", quals.get(0).getValue());
    }

    @Test
    void chromosomeTypePlasmidAddsPlasmidQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome("Plasmid", null, "pBR322");

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> quals = source.getQualifiers("plasmid");
        assertFalse(quals.isEmpty(), "Expected /plasmid qualifier");
        assertEquals("pBR322", quals.get(0).getValue());
    }

    @Test
    void chromosomeTypeSegmentAddsSegmentQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome("Segment", null, "L");

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> quals = source.getQualifiers("segment");
        assertFalse(quals.isEmpty(), "Expected /segment qualifier");
        assertEquals("L", quals.get(0).getValue());
    }

    @Test
    void chromosomeTypeLinkageGroupAddsLinkageGroupQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome("Linkage Group", null, "LG1");

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> quals = source.getQualifiers("linkage_group");
        assertFalse(quals.isEmpty(), "Expected /linkage_group qualifier");
        assertEquals("LG1", quals.get(0).getValue());
    }

    @Test
    void chromosomeTypeMonopartiteAddsNoQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome("Monopartite", null, "seg1");

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        // Monopartite produces no qualifier at all
        assertTrue(source.getQualifiers("chromosome").isEmpty());
        assertTrue(source.getQualifiers("plasmid").isEmpty());
        assertTrue(source.getQualifiers("segment").isEmpty());
        assertTrue(source.getQualifiers("linkage_group").isEmpty());
    }

    @Test
    void unrecognisedChromosomeTypeIsSkipped() throws Exception {
        MasterMetadata h = createMetadataWithChromosome("Unknown", null, "x");

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = assertDoesNotThrow(() -> mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000)));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        assertTrue(source.getQualifiers("chromosome").isEmpty());
        assertTrue(source.getQualifiers("plasmid").isEmpty());
        assertTrue(source.getQualifiers("segment").isEmpty());
        assertTrue(source.getQualifiers("linkage_group").isEmpty());
    }

    @Test
    void chromosomeTypeCaseInsensitive() throws Exception {
        MasterMetadata h = createMetadataWithChromosome("PLASMID", null, "pX");

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> quals = source.getQualifiers("plasmid");
        assertFalse(quals.isEmpty(), "Expected /plasmid qualifier for uppercase type");
        assertEquals("pX", quals.get(0).getValue());
    }

    @Test
    void chromosomeTypeWithoutNameAddsQualifierWithoutValue() throws Exception {
        MasterMetadata h = createMetadataWithChromosome("Plasmid", null, null);

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> quals = source.getQualifiers("plasmid");
        assertFalse(quals.isEmpty(), "Expected /plasmid qualifier even without name");
        assertNull(quals.get(0).getValue(), "Qualifier should have no value when name is null");
    }

    @Test
    void chromosomeTypeOverridesStandaloneChromosomeName() throws Exception {
        // When type is Plasmid and name is pX, should add /plasmid="pX" NOT /chromosome="pX"
        MasterMetadata h = createMetadataWithChromosome("Plasmid", null, "pX");

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        // Should have /plasmid, NOT /chromosome
        assertFalse(source.getQualifiers("plasmid").isEmpty(), "Expected /plasmid qualifier");
        assertTrue(source.getQualifiers("chromosome").isEmpty(), "Should NOT have /chromosome when type is Plasmid");
    }

    // -- Step 2.6: Chromosome Location Mapping Tests --

    @Test
    void chromosomeLocationMitochondrionAddsOrganelleQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome(null, "Mitochondrion", null);

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> quals = source.getQualifiers("organelle");
        assertFalse(quals.isEmpty(), "Expected /organelle qualifier");
        assertEquals("mitochondrion", quals.get(0).getValue());
    }

    @Test
    void chromosomeLocationChloroplastAddsOrganelleQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome(null, "Chloroplast", null);

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> quals = source.getQualifiers("organelle");
        assertFalse(quals.isEmpty(), "Expected /organelle qualifier");
        assertEquals("chloroplast", quals.get(0).getValue());
    }

    @Test
    void chromosomeLocationPlastidAddsOrganelleQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome(null, "Plastid", null);

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> quals = source.getQualifiers("organelle");
        assertFalse(quals.isEmpty(), "Expected /organelle qualifier");
        assertEquals("plastid", quals.get(0).getValue());
    }

    @Test
    void chromosomeLocationKinetoplastAddsOrganelleQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome(null, "Kinetoplast", null);

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> quals = source.getQualifiers("organelle");
        assertFalse(quals.isEmpty(), "Expected /organelle qualifier");
        assertEquals("kinetoplast", quals.get(0).getValue());
    }

    @Test
    void chromosomeLocationNucleusAddsNoQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome(null, "Nucleus", null);

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        assertTrue(source.getQualifiers("organelle").isEmpty(), "Nucleus should not produce /organelle qualifier");
    }

    @Test
    void chromosomeLocationCytoplasmAddsNoQualifier() throws Exception {
        MasterMetadata h = createMetadataWithChromosome(null, "Cytoplasm", null);

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        assertTrue(source.getQualifiers("organelle").isEmpty(), "Cytoplasm should not produce /organelle qualifier");
    }

    @Test
    void unrecognisedChromosomeLocationIsSkipped() throws Exception {
        // Values outside the INSDC /organelle vocabulary must not reach EMBL output --
        // gff3tools now owns validation of chromosome_location instead of deferring to it.
        MasterMetadata h = createMetadataWithChromosome(null, "Unknown", null);

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        assertTrue(
                source.getQualifiers("organelle").isEmpty(),
                "Unrecognised chromosome_location should not produce /organelle qualifier");
    }

    @Test
    void chromosomeLocationCaseInsensitive() throws Exception {
        MasterMetadata h = createMetadataWithChromosome(null, "MITOCHONDRION", null);

        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", h));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> quals = source.getQualifiers("organelle");
        assertFalse(quals.isEmpty(), "Expected /organelle qualifier for uppercase location");
        assertEquals("mitochondrion", quals.get(0).getValue());
    }

    // -- New MasterMetadata field mapping tests --

    @Test
    void appliesTitleAsDescriptionFallback() throws Exception {
        MasterMetadata meta = new MasterMetadata();
        meta.setTitle("Title as fallback");

        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(seqId -> Optional.of(meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals("Title as fallback", entry.getDescription().getText());
    }

    @Test
    void descriptionTakesPriorityOverTitle() throws Exception {
        MasterMetadata meta = new MasterMetadata();
        meta.setDescription("The description");
        meta.setTitle("The title");

        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(seqId -> Optional.of(meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals("The description", entry.getDescription().getText());
    }

    @Test
    void appliesDivisionAndDataClass() throws Exception {
        MasterMetadata meta = new MasterMetadata();
        meta.setDivision("VRT");
        meta.setDataClass("STD");

        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(seqId -> Optional.of(meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals("VRT", entry.getDivision());
        assertEquals("STD", entry.getDataClass());
    }

    @Test
    void appliesTaxonAndScientificName() throws Exception {
        MasterMetadata meta = new MasterMetadata();
        meta.setTaxon("9606");
        meta.setScientificName("Homo sapiens");
        meta.setCommonName("human");

        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(seqId -> Optional.of(meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        assertFalse(source.getQualifiers("db_xref").isEmpty());
        assertEquals("taxon:9606", source.getQualifiers("db_xref").get(0).getValue());
        assertFalse(source.getQualifiers("organism").isEmpty());
        assertEquals("Homo sapiens", source.getQualifiers("organism").get(0).getValue());
        assertFalse(source.getQualifiers("note").isEmpty());
        assertEquals("common name: human", source.getQualifiers("note").get(0).getValue());
    }

    @Test
    void appliesKeywordsAndComment() throws Exception {
        MasterMetadata meta = new MasterMetadata();
        meta.setKeywords(List.of("WGS", "genome"));
        meta.setComment("This is a test comment");

        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(seqId -> Optional.of(meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals(2, entry.getKeywords().size());
        assertEquals("WGS", entry.getKeywords().get(0).getText());
        assertEquals("genome", entry.getKeywords().get(1).getText());
        assertNotNull(entry.getComment());
        assertEquals("This is a test comment", entry.getComment().getText());
    }

    @Test
    void appliesProjectAccession() throws Exception {
        MasterMetadata meta = new MasterMetadata();
        meta.setProject("PRJEB12345");

        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(seqId -> Optional.of(meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals(1, entry.getProjectAccessions().size());
        assertEquals("PRJEB12345", entry.getProjectAccessions().get(0).getText());
    }

    @Test
    void firstMatchingSourceWinsEntirely() throws Exception {
        // Source 1: has description but no taxon
        MasterMetadata source1 = new MasterMetadata();
        source1.setDescription("From source 1");

        // Source 2: has description AND taxon — should not be reached
        MasterMetadata source2 = new MasterMetadata();
        source2.setDescription("From source 2");
        source2.setTaxon("9606");

        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(seqId -> Optional.of(source1));
        provider.addSource(seqId -> Optional.of(source2));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        // Description should come from source 1 (first match wins)
        assertEquals("From source 1", entry.getDescription().getText());
        // Taxon should NOT be set — source 2 is never consulted
        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        assertTrue(
                source.getQualifiers("db_xref").isEmpty(),
                "Source 2 should not contribute fields when source 1 matched");
    }

    // ── Regression tests for the four converter bugs surfaced by the manual-test harness ──

    /**
     * Regression: master.json `runAccessions` (note plural — matches the JSON key)
     * must produce one `DR ENA; <run>.` cross-reference per element. Previously the
     * field was named `runAccession` (singular), so Jackson silently dropped it and
     * no DR lines were ever emitted.
     */
    @Test
    void runAccessionsAreEmittedAsDrEnaXrefs() throws Exception {
        MasterMetadata meta = new MasterMetadata();
        meta.setRunAccessions(List.of("ERR10879942", "ERR10890754"));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        List<XRef> enaRuns = entry.getXRefs().stream()
                .filter(x -> "ENA".equals(x.getDatabase()))
                .toList();
        assertEquals(2, enaRuns.size());
        assertEquals("ERR10879942", enaRuns.get(0).getPrimaryAccession());
        assertEquals("ERR10890754", enaRuns.get(1).getPrimaryAccession());
    }

    /**
     * Regression: a long unwrapped comment in master.json must be word-wrapped to
     * ~75 cols before being handed to {@code Entry.setComment}. CCWriter would
     * otherwise emit one ~250-char `CC` line.
     */
    @Test
    void commentIsWrappedAtSeventyFiveColumns() throws Exception {
        String longComment = "The assembly icPycFuli2.1 is based on 59x PacBio data and Arima2 Hi-C "
                + "data generated by the Darwin Tree of Life Project. The assembly process included "
                + "initial PacBio assembly generation with Hifiasm, retained haplotig separation with "
                + "purge_dups, and Hi-C based scaffolding with YaHS.";
        MasterMetadata meta = new MasterMetadata();
        meta.setComment(longComment);
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        String wrapped = entry.getComment().getText();
        assertTrue(wrapped.contains("\n"), "comment should contain wrapped line breaks");
        for (String line : wrapped.split("\n")) {
            assertTrue(line.length() <= 75, "wrapped CC line must be ≤75 cols, got " + line.length() + ": " + line);
        }
    }

    /**
     * Regression: when both `chromosomeName` (top level) and `searchFields.chromosome`
     * carry the same value, the source feature must emit `/chromosome` exactly once.
     * Previously both code paths fired and the qualifier was duplicated.
     */
    @Test
    void chromosomeQualifierEmittedOnceWhenSetInBothFields() throws Exception {
        MasterMetadata meta = new MasterMetadata();
        meta.setChromosomeType("chromosome");
        meta.setChromosomeName("4");
        meta.setSearchFields(Map.of("chromosome", "4"));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> chromosomeQuals = source.getQualifiers("chromosome");
        assertEquals(1, chromosomeQuals.size(), "chromosome qualifier should appear exactly once");
        assertEquals("4", chromosomeQuals.get(0).getValue());
    }

    /**
     * Regression: when both `moleculeType` (top level) and `searchFields.mol_type`
     * carry a value, only the dedicated path should emit `/mol_type` so the
     * source feature contains the qualifier exactly once.
     */
    @Test
    void molTypeQualifierEmittedOnceWhenSetInBothFields() throws Exception {
        MasterMetadata meta = new MasterMetadata();
        meta.setMoleculeType("genomic DNA");
        meta.setSearchFields(Map.of("mol_type", "genomic DNA"));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> molTypeQuals = source.getQualifiers("mol_type");
        assertEquals(1, molTypeQuals.size(), "mol_type qualifier should appear exactly once");
        assertEquals("genomic DNA", molTypeQuals.get(0).getValue());
    }

    /**
     * Regression: when `taxon` (top level) emits a `db_xref="taxon:N"` qualifier and
     * `searchFields.db_xref` carries the same value, the source feature must emit it once.
     * Non-taxon db_xref values in searchFields should still pass through.
     */
    @Test
    void taxonDbXrefQualifierEmittedOnceWhenSetInBothFields() throws Exception {
        MasterMetadata meta = new MasterMetadata();
        meta.setTaxon("9606");
        meta.setSearchFields(Map.of("db_xref", "taxon:9606"));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<Qualifier> dbXrefQuals = source.getQualifiers("db_xref");
        assertEquals(1, dbXrefQuals.size(), "taxon db_xref qualifier should appear exactly once");
        assertEquals("taxon:9606", dbXrefQuals.get(0).getValue());
    }

    @Test
    void nonTaxonDbXrefInSearchFieldsIsPreserved() throws Exception {
        MasterMetadata meta = new MasterMetadata();
        meta.setTaxon("9606");
        meta.setSearchFields(Map.of("db_xref", "FLYBASE:FBgn0000001"));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        List<String> values = source.getQualifiers("db_xref").stream()
                .map(Qualifier::getValue)
                .toList();
        assertEquals(2, values.size());
        assertTrue(values.contains("taxon:9606"));
        assertTrue(values.contains("FLYBASE:FBgn0000001"));
    }

    /**
     * master.json now ships authors as a list of {firstName, middleName, surname}
     * objects. The converter must build a {@link Person} per entry, with the
     * combined firstName + middleName components reduced to compact EMBL initials
     * (e.g. firstName "Eleanor" + middleName "P." → "E.P."). The downstream
     * {@code RAWriter} renders `Person` as `surname + " " + firstName`, so the
     * EMBL `RA` line ends up as `Surname E.P.`.
     */
    @Test
    void structuredAuthorsAreEmittedWithCompactInitials() throws Exception {
        AuthorData a1 = new AuthorData();
        a1.setSurname("Ferreira");
        a1.setFirstName("B.");
        AuthorData a2 = new AuthorData();
        a2.setSurname("Salcher");
        a2.setFirstName("Eleanor");
        a2.setMiddleName("P.");
        AuthorData a3 = new AuthorData();
        a3.setSurname("Doe");
        a3.setFirstName("E P");
        SubmitterDetails submitterDetails = new SubmitterDetails();
        submitterDetails.setAuthors(List.of(a1, a2, a3));
        ReferenceData ref = new ReferenceData();
        ref.setReferenceNumber(1);
        ref.setSubmitterDetails(submitterDetails);

        MasterMetadata meta = new MasterMetadata();
        meta.setReferences(List.of(ref));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals(1, entry.getReferences().size());
        List<Person> authors = entry.getReferences().get(0).getPublication().getAuthors();
        assertEquals(3, authors.size());
        assertEquals("Ferreira", authors.get(0).getSurname());
        assertEquals("B.", authors.get(0).getFirstName());
        assertEquals("Salcher", authors.get(1).getSurname());
        assertEquals("E.P.", authors.get(1).getFirstName());
        assertEquals("Doe", authors.get(2).getSurname());
        assertEquals("E.P.", authors.get(2).getFirstName());
    }

    /**
     * {@code toInitials} must accept every name-component shape master.json may
     * emit and reduce it to compact "X.Y." initials with no internal separators.
     */
    @Test
    void nestedSubmitterDetailsAreMappedToSubmissionReference() throws Exception {
        AuthorData a1 = new AuthorData();
        a1.setSurname("Fernandes");
        a1.setFirstName("Clafy");
        AuthorData a2 = new AuthorData();
        a2.setSurname("Salcher");
        a2.setFirstName("Michaela");
        a2.setMiddleName("M.");

        SubmissionAccount submissionAccount = new SubmissionAccount();
        submissionAccount.setCenterName("BIOLOGY CENTRE CAS, INSTITUTE OF HYDROBIOLOGY");
        submissionAccount.setLaboratoryName(
                "Laboratory of Microbial Ecology and Evolution & Laboratory of Microbial Cultivation and Ecogenomics");
        submissionAccount.setAddress("Na Sadkach 7, Ceske Budejovice");
        submissionAccount.setCountry("Czech Republic");

        SubmitterDetails submitterDetails = new SubmitterDetails();
        submitterDetails.setSubmittedDate("2025-04-03T13:30:22.000+00:00");
        submitterDetails.setSubmissionAccount(submissionAccount);
        submitterDetails.setAuthors(List.of(a1, a2));

        ReferenceData ref = new ReferenceData();
        ref.setReferenceNumber(1);
        ref.setSubmitterDetails(submitterDetails);

        MasterMetadata meta = new MasterMetadata();
        meta.setReferences(List.of(ref));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        assertEquals(1, entry.getReferences().size());
        assertEquals(
                2, entry.getReferences().get(0).getPublication().getAuthors().size());
        List<Person> authors = entry.getReferences().get(0).getPublication().getAuthors();
        assertEquals("Fernandes", authors.get(0).getSurname());
        assertEquals("C.", authors.get(0).getFirstName());
        assertEquals("Salcher", authors.get(1).getSurname());
        assertEquals("M.M.", authors.get(1).getFirstName());

        StringWriter writer = new StringWriter();
        EmblEntryWriter entryWriter = new EmblEntryWriter(entry);
        entryWriter.setShowAcStartLine(false);
        entryWriter.write(writer);
        String embl = writer.toString();
        assertTrue(embl.contains("RL   Submitted (03-APR-2025) to the INSDC."));
        // Institution and address are joined into one block and wrapped on commas, so
        // the institution starts the first RL block-line and the country tails the last.
        assertTrue(embl.contains("RL   BIOLOGY CENTRE CAS, INSTITUTE OF HYDROBIOLOGY,"));
        assertTrue(embl.contains("Ceske Budejovice, Czech Republic"));
    }

    @Test
    void submittedDateIsNormalisedToUtc() throws Exception {
        // 2025-04-03T01:00:00+12:00 == 2025-04-02T13:00:00Z, so the EMBL date must be 02-APR-2025
        SubmitterDetails submitterDetails = new SubmitterDetails();
        submitterDetails.setSubmittedDate("2025-04-03T01:00:00+12:00");

        ReferenceData ref = new ReferenceData();
        ref.setReferenceNumber(1);
        ref.setSubmitterDetails(submitterDetails);

        MasterMetadata meta = new MasterMetadata();
        meta.setReferences(List.of(ref));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        StringWriter writer = new StringWriter();
        EmblEntryWriter entryWriter = new EmblEntryWriter(entry);
        entryWriter.setShowAcStartLine(false);
        entryWriter.write(writer);
        String embl = writer.toString();

        assertTrue(embl.contains("RL   Submitted (02-APR-2025) to the INSDC."));
    }

    @Test
    void invalidSubmittedDateFallsBackToUnpublishedReference() throws Exception {
        SubmitterDetails submitterDetails = new SubmitterDetails();
        submitterDetails.setSubmittedDate("2025-04");

        ReferenceData ref = new ReferenceData();
        ref.setReferenceNumber(1);
        ref.setSubmitterDetails(submitterDetails);

        MasterMetadata meta = new MasterMetadata();
        meta.setReferences(List.of(ref));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        StringWriter writer = new StringWriter();
        EmblEntryWriter entryWriter = new EmblEntryWriter(entry);
        entryWriter.setShowAcStartLine(false);
        entryWriter.write(writer);
        String embl = writer.toString();

        assertFalse(embl.contains("RL   Submitted (2025-04) to the INSDC."));
    }

    @Test
    void nullSubmittedDateFallsBackToUnpublishedReference() throws Exception {
        SubmitterDetails submitterDetails = new SubmitterDetails();
        // submittedDate left null intentionally

        ReferenceData ref = new ReferenceData();
        ref.setReferenceNumber(1);
        ref.setSubmitterDetails(submitterDetails);

        MasterMetadata meta = new MasterMetadata();
        meta.setReferences(List.of(ref));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        StringWriter writer = new StringWriter();
        EmblEntryWriter entryWriter = new EmblEntryWriter(entry);
        entryWriter.setShowAcStartLine(false);
        entryWriter.write(writer);
        String embl = writer.toString();

        assertFalse(embl.contains("RL   Submitted"));
        assertTrue(embl.contains("RL   Unpublished."));
    }

    @Test
    void toInitialsHandlesAllNameComponentShapes() {
        // null / blank
        assertEquals("", ReferenceMapper.toInitials(null));
        assertEquals("", ReferenceMapper.toInitials(""));
        assertEquals("", ReferenceMapper.toInitials("   "));
        // full name
        assertEquals("E.", ReferenceMapper.toInitials("Eleanor"));
        // single initial, with and without period
        assertEquals("E.", ReferenceMapper.toInitials("E."));
        assertEquals("E.", ReferenceMapper.toInitials("E"));
        // multiple initials, periods + spaces
        assertEquals("E.P.", ReferenceMapper.toInitials("E. P."));
        assertEquals("E.P.", ReferenceMapper.toInitials("E P"));
        // hyphenated initials keep their hyphen
        assertEquals("Y.-M.", ReferenceMapper.toInitials("Y.-M."));
        assertEquals("Z.-G.", ReferenceMapper.toInitials("Z.-G"));
        assertEquals("E.P.", ReferenceMapper.toInitials("E.P."));
        // doubled whitespace and lowercase
        assertEquals("E.P.", ReferenceMapper.toInitials("  e.   p.  "));
        // compound first name "Mary Anne"
        assertEquals("M.A.", ReferenceMapper.toInitials("Mary Anne"));
    }

    // ── WGS contig regression tests ──

    /**
     * Builds a master.json-shaped MasterMetadata for a WGS set master entry. Mirrors the
     * shape of fields the prod /webin/gff3/dev/master/{acc} endpoint returns for
     * `dataClass=SET, contigDataclass=WGS` masters.
     */
    private MasterMetadata createWgsSetMasterMetadata() {
        MasterMetadata m = new MasterMetadata();
        m.setAccession("CAXMYH010000000");
        m.setDataClass("SET");
        m.setContigDataclass("WGS");
        m.setWgsSet("CAXMYH01");
        m.setDivision("INV");
        m.setMoleculeType("genomic DNA");
        m.setTopology("linear");
        m.setSequenceLength(11435L); // SET-level contig count, NOT a per-contig length
        m.setRunAccessions(List.of("ERR12930749"));
        m.setSample("SAMEA115421145");
        return m;
    }

    @Test
    void wgsContigUsesContigDataclassNotSet() throws Exception {
        MasterMetadataProvider provider = providerFromMetadata(Map.of("CAXMYH010000001", createWgsSetMasterMetadata()));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("CAXMYH010000001", 1, 3118321));

        assertEquals("WGS", entry.getDataClass());
    }

    @Test
    void wgsContigUsesPerContigSequenceLengthFromSequenceRegion() throws Exception {
        MasterMetadataProvider provider = providerFromMetadata(Map.of("CAXMYH010000001", createWgsSetMasterMetadata()));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("CAXMYH010000001", 1, 3118321));

        // WGS contigs route the per-contig length through idLineSequenceLength + annotationOnlyCON
        // (the only path the IDWriter honours for non-SET, non-master entries with no byte buffer).
        // Crucially, the SET-level master.sequenceLength (11435) must NOT be used.
        assertEquals(3118321L, entry.getIdLineSequenceLength());
        assertTrue(entry.isAnnotationOnlyCON());
    }

    @Test
    void wgsContigEmitsPerContigLengthOnIdLine() throws Exception {
        // End-to-end: render the EMBL flat file and assert the ID line carries the per-contig
        // length (3118321 BP), not the SET master's contig count (11435 BP).
        MasterMetadataProvider provider = providerFromMetadata(Map.of("CAXMYH010000001", createWgsSetMasterMetadata()));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("CAXMYH010000001", 1, 3118321));

        StringWriter writer = new StringWriter();
        EmblEntryWriter entryWriter = new EmblEntryWriter(entry);
        entryWriter.setShowAcStartLine(false);
        entryWriter.write(writer);
        String embl = writer.toString();
        assertTrue(
                embl.contains("ID   CAXMYH010000001; SV 1; linear; genomic DNA; WGS; INV; 3118321 BP."),
                "Expected per-contig WGS ID line, got first line: " + embl.split("\n")[0]);
    }

    @Test
    void wgsContigEmitsWgsKeyword() throws Exception {
        MasterMetadataProvider provider = providerFromMetadata(Map.of("CAXMYH010000001", createWgsSetMasterMetadata()));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("CAXMYH010000001", 1, 3118321));

        List<String> keywords =
                entry.getKeywords().stream().map(text -> text.getText()).toList();
        assertTrue(keywords.contains("WGS"), "Expected WGS keyword for WGS contig entries");
    }

    @Test
    void wgsContigEmitsSetCrossReferences() throws Exception {
        MasterMetadataProvider provider = providerFromMetadata(Map.of("CAXMYH010000001", createWgsSetMasterMetadata()));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("CAXMYH010000001", 1, 3118321));

        List<XRef> setXRefs = entry.getXRefs().stream()
                .filter(x -> "ENA".equals(x.getDatabase()) && "SET".equals(x.getSecondaryAccession()))
                .toList();
        assertEquals(2, setXRefs.size(), "WGS contigs should emit two ENA SET cross-references");
        assertEquals("CAXMYH010000000", setXRefs.get(0).getPrimaryAccession());
        assertEquals("CAXMYH000000000", setXRefs.get(1).getPrimaryAccession());
    }

    @Test
    void wgsContigSubmissionReferenceIncludesRpLine() throws Exception {
        MasterMetadata meta = createWgsSetMasterMetadata();
        SubmitterDetails sd = new SubmitterDetails();
        sd.setSubmittedDate("2024-07-09T06:52:04.000+00:00");
        ReferenceData ref = new ReferenceData();
        ref.setReferenceNumber(1);
        ref.setSubmitterDetails(sd);
        meta.setReferences(List.of(ref));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("CAXMYH010000001", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("CAXMYH010000001", 1, 3118321));

        StringWriter writer = new StringWriter();
        EmblEntryWriter entryWriter = new EmblEntryWriter(entry);
        entryWriter.setShowAcStartLine(false);
        entryWriter.write(writer);
        String embl = writer.toString();

        assertTrue(embl.contains("RP   1-3118321"), "Expected RP line covering full contig length");
    }

    @Test
    void wgsContigPreservesCommonNameNote() throws Exception {
        MasterMetadata meta = createWgsSetMasterMetadata();
        meta.setCommonName("castor bean tick");
        meta.setScientificName("Ixodes ricinus");
        MasterMetadataProvider provider = providerFromMetadata(Map.of("CAXMYH010000001", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("CAXMYH010000001", 1, 3118321));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        boolean hasCommonNameNote = source.getQualifiers("note").stream()
                .map(Qualifier::getValue)
                .anyMatch(v -> v != null && v.startsWith("common name:"));
        assertTrue(hasCommonNameNote, "WGS contig source feature should carry a common-name /note");
    }

    @Test
    void wgsContigPreservesGeoLocAndCollectionDateSearchFields() throws Exception {
        MasterMetadata meta = createWgsSetMasterMetadata();
        meta.setSearchFields(Map.of(
                "geo_loc_name", "Tunisia",
                "collection_date", "2023-03-01",
                "isolation_source", "forest of Jouza"));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("CAXMYH010000001", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("CAXMYH010000001", 1, 3118321));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        assertFalse(source.getQualifiers("geo_loc_name").isEmpty(), "/geo_loc_name preserved for WGS contig");
        assertFalse(source.getQualifiers("collection_date").isEmpty(), "/collection_date preserved for WGS contig");
        // isolation_source must still pass through
        assertFalse(source.getQualifiers("isolation_source").isEmpty(), "/isolation_source preserved for WGS contig");
    }

    @Test
    void nonWgsContigPreservesGeoLocAndCollectionDateSearchFields() throws Exception {
        // No contigDataclass means this is NOT a WGS contig; the SET-level qualifiers must pass through.
        MasterMetadata meta = new MasterMetadata();
        meta.setSearchFields(Map.of("geo_loc_name", "Tunisia", "collection_date", "2023-03-01"));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("seq1", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("seq1", 1, 1000));

        SourceFeature source = (SourceFeature) entry.getFeatures().get(0);
        assertFalse(source.getQualifiers("geo_loc_name").isEmpty());
        assertFalse(source.getQualifiers("collection_date").isEmpty());
    }

    @Test
    void wgsRootSetAccessionDerivesFromWgsSetField() {
        // 8-char wgsSet "CAXMYH01" → 6-char letter prefix "CAXMYH" + nine zeros (15 chars)
        assertEquals("CAXMYH000000000", MasterMetadataMapper.wgsRootSetAccession("CAXMYH01"));
        // Lowercase letters are normalised
        assertEquals("CAXMYH000000000", MasterMetadataMapper.wgsRootSetAccession("caxmyh01"));
        // Legacy 4-letter prefix → 12-char root set accession (4 letters + 8 zeros)
        assertEquals("ABCD00000000", MasterMetadataMapper.wgsRootSetAccession("ABCD01"));
        // null and too-short prefixes return null
        assertNull(MasterMetadataMapper.wgsRootSetAccession(null));
        assertNull(MasterMetadataMapper.wgsRootSetAccession("ABC"));
    }

    @Test
    void wgsKeywordNotDuplicatedWhenAlreadyPresent() throws Exception {
        MasterMetadata meta = createWgsSetMasterMetadata();
        meta.setKeywords(List.of("WGS"));
        MasterMetadataProvider provider = providerFromMetadata(Map.of("CAXMYH010000001", meta));

        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation("CAXMYH010000001", 1, 3118321));

        long wgsCount = entry.getKeywords().stream()
                .map(text -> text.getText())
                .filter("WGS"::equalsIgnoreCase)
                .count();
        assertEquals(1, wgsCount, "WGS keyword should appear exactly once even when pre-populated");
    }

    // ---- ReferenceData v2: typed references (docs/2610141424_reference_data_v2.md) ----

    private static final ObjectMapper REF_MAPPER = JsonMapper.builder()
            .enable(MapperFeature.ACCEPT_CASE_INSENSITIVE_PROPERTIES)
            .build();

    private String embl(String referenceJson) throws Exception {
        return embl(new MasterMetadata(), "seq1", "[" + referenceJson + "]");
    }

    private String embl(MasterMetadata meta, String accession, String referencesJson) throws Exception {
        return embl(meta, accession, referencesJson, 5000);
    }

    private String embl(MasterMetadata meta, String accession, String referencesJson, int length) throws Exception {
        meta.setReferences(List.of(REF_MAPPER.readValue(referencesJson, ReferenceData[].class)));
        MasterMetadataProvider provider = providerFromMetadata(Map.of(accession, meta));
        GFF3Mapper mapper = new GFF3Mapper(mockReader(), contextWith(provider));
        Entry entry = mapper.mapGFF3ToEntry(createAnnotation(accession, 1, length));
        StringWriter writer = new StringWriter();
        EmblEntryWriter entryWriter = new EmblEntryWriter(entry);
        entryWriter.setShowAcStartLine(false);
        entryWriter.write(writer);
        return writer.toString();
    }

    @Test
    void v2ArticleIsMappedWithXrefsAndStructuredAuthors() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "ARTICLE", "title": "Complete nucleotide sequence",
                 "authors": [{"surname": "Sugita", "firstName": "C."}, {"surname": "Doe", "firstName": "Jane", "middleName": "Q."}],
                 "xrefs": [{"source": "DOI", "primaryId": "10.1007/s11120-006-9122-4"},
                           {"source": "PUBMED", "primaryId": "17211581"}],
                 "article": {"journal": "Photosyn. Res.", "volume": "93", "issue": "1-3",
                             "firstPage": "55", "lastPage": "67", "year": 2007, "accepted": false}}
                """);
        assertTrue(out.contains("RX   DOI; 10.1007/s11120-006-9122-4."), out);
        assertTrue(out.contains("RX   PUBMED; 17211581."), out);
        assertTrue(out.contains("RA   Sugita C., Doe J.Q.;"), out);
        assertTrue(out.contains("RL   Photosyn. Res. 93(1-3):55-67(2007)."), out);
    }

    @Test
    void v2AcceptedArticleRendersLikeAnyOtherArticle() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "ARTICLE", "title": "In press",
                 "article": {"journal": "Photosyn. Res.", "year": 2007, "accepted": true}}
                """);
        // no volume/issue/pages: this is what the sequencetools article writer emits
        assertTrue(out.contains("\nRL   Photosyn. Res.:(2007).\n"), out);
    }

    @Test
    void v2BookThesisPatentElectronicAreMapped() throws Exception {
        String book = embl(
                """
                {"referenceNumber": 1, "type": "BOOK", "title": "t",
                 "book": {"bookTitle": "PS2001 Proceedings", "publisher": "CSIRO Publishing",
                          "firstPage": "40", "lastPage": "49", "year": 2001,
                          "editors": [{"surname": "Roe", "firstName": "R."}]}}
                """);
        assertTrue(book.contains("RL   (in) Roe R. (Eds.);"), book);
        assertTrue(book.contains("PS2001 Proceedings:40-49;"), book);
        assertTrue(book.contains("CSIRO Publishing (2001)"), book);

        String thesis = embl(
                """
                {"referenceNumber": 1, "type": "THESIS", "thesis": {"institute": "IPK Gatersleben", "year": 2008}}
                """);
        assertTrue(thesis.contains("RL   Thesis (2008), IPK Gatersleben"), thesis);

        String patent = embl(
                """
                {"referenceNumber": 1, "type": "PATENT",
                 "patent": {"patentOffice": "US", "patentNumber": "1234567", "patentType": "A1",
                            "sequenceNumber": 1, "day": "2001-01-01", "applicants": ["ACME"]}}
                """);
        assertTrue(patent.contains("RL   Patent number US1234567-A1/1, 01-JAN-2001."), patent);

        String electronic = embl(
                """
                {"referenceNumber": 1, "type": "ELECTRONIC", "electronic": {"text": "https://example.org/x"}}
                """);
        assertTrue(electronic.contains("\nRL   (er) https://example.org/x\n"), electronic);
    }

    @Test
    void v2SubmissionUsesSubmissionBlock() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "SUBMISSION",
                 "authors": [{"surname": "Doe", "firstName": "J."}],
                 "submission": {"submittedDate": "2012-05-25", "submitterAddress": "Molecular Genetics, GERMANY."}}
                """);
        assertTrue(out.contains("RL   Submitted (25-MAY-2012) to the INSDC."), out);
        assertTrue(out.contains("Molecular Genetics, GERMANY."), out);
    }

    @Test
    void v2ConsortiumOnlySubmissionDoesNotFallBackToSubmitterContacts() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "SUBMISSION", "consortium": "Smith J., Doe A.B.",
                 "submission": {"submittedDate": "2024-03-05", "submitterAddress": "Dept X, UK"},
                 "submitterDetails": {"authors": [{"surname": "smith", "firstName": "John"}]}}
                """);
        assertTrue(out.contains("RG   Smith J., Doe A.B."), out);
        // the sequencetools writer prints an empty "RA   ;" when there are no persons
        assertTrue(out.contains("\nRA   ;\n"), out);
        assertFalse(out.contains("smith"), out);
    }

    @Test
    void unknownReferenceTypeFallsBackToUnpublished() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "HOLOGRAM", "title": "t",
                 "authors": [{"surname": "Doe", "firstName": "J."}]}
                """);
        assertTrue(out.contains("RL   Unpublished."), out);
    }

    @Test
    void typedReferenceWithoutItsBlockFallsBackToUnpublished() throws Exception {
        String out =
                embl("""
                {"referenceNumber": 1, "type": "ARTICLE", "title": "t"}
                """);
        assertTrue(out.contains("RL   Unpublished."), out);
    }

    @Test
    void referenceWithoutTypeKeepsV1Behaviour() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1,
                 "submitterDetails": {"submittedDate": "2025-04-03T13:30:22.000+00:00",
                                      "authors": [{"surname": "Doe", "firstName": "J."}]}}
                """);
        assertTrue(out.contains("RL   Submitted (03-APR-2025) to the INSDC."), out);
        assertTrue(out.contains("RA   Doe J.;"), out);
    }

    @Test
    void v1FreeTextAuthorsStringIsToleratedAndSubmitterDetailsAuthorsUsed() throws Exception {
        // v1 master JSON carried "authors" as a plain string; it must neither fail
        // deserialization nor shadow submitterDetails.authors
        String out = embl(
                """
                {"referenceNumber": 1, "authors": "Doe J.", "address": "Somewhere",
                 "submitterDetails": {"submittedDate": "2025-04-03T13:30:22.000+00:00",
                                      "authors": [{"surname": "Roe", "firstName": "R."}]}}
                """);
        assertTrue(out.contains("RA   Roe R.;"), out);
    }

    @Test
    void v1ReferenceIgnoresStructuredTopLevelAuthors() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "authors": [{"surname": "Doe", "firstName": "J."}],
                 "submitterDetails": {"submittedDate": "2025-04-03T13:30:22.000+00:00",
                                      "authors": [{"surname": "Roe", "firstName": "R."}]}}
                """);
        assertTrue(out.contains("\nRA   Roe R.;\n"), out);
        assertFalse(out.contains("Doe"), out);
    }

    @Test
    void typedReferenceWithoutAuthorsDoesNotUseSubmitterDetailsAuthors() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "SUBMISSION",
                 "submission": {"submittedDate": "2024-03-05", "submitterAddress": "Dept X, UK"},
                 "submitterDetails": {"authors": [{"surname": "Roe", "firstName": "R."}]}}
                """);
        assertTrue(out.contains("\nRA   ;\n"), out);
        assertFalse(out.contains("Roe"), out);
    }

    @Test
    void referenceTypeIsTrimmedAndCaseInsensitive() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": " article ",
                 "article": {"journal": "J. Test", "year": 2007}}
                """);
        assertTrue(out.contains("\nRL   J. Test:(2007).\n"), out);
    }

    // ---- required fields per type, submission date fallback, RP ----

    @Test
    void articleWithoutJournalFallsBackToUnpublished() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "ARTICLE", "title": "t",
                 "article": {"volume": "93", "firstPage": "55", "lastPage": "67", "year": 2007}}
                """);
        assertTrue(out.contains("RL   Unpublished."), out);
    }

    @Test
    void bookMissingEditorTitlePublisherOrYearFallsBackToUnpublished() throws Exception {
        String editors = "\"editors\": [{\"surname\": \"Roe\", \"firstName\": \"R.\"}]";
        for (String block : List.of(
                "{\"publisher\": \"CSIRO\", \"year\": 2001, " + editors + "}",
                "{\"bookTitle\": \"PS2001\", \"year\": 2001, " + editors + "}",
                "{\"bookTitle\": \"  \", \"publisher\": \"CSIRO\", \"year\": 2001, " + editors + "}",
                "{\"bookTitle\": \"PS2001\", \"publisher\": \"CSIRO\", " + editors + "}",
                "{\"bookTitle\": \"PS2001\", \"publisher\": \"CSIRO\", \"year\": 2001}",
                "{\"bookTitle\": \"PS2001\", \"publisher\": \"CSIRO\", \"year\": 2001, \"editors\": []}",
                "{\"bookTitle\": \"PS2001\", \"publisher\": \"CSIRO\", \"year\": 2001, "
                        + "\"editors\": [{\"surname\": \" \", \"firstName\": \"\"}]}")) {
            String out = embl("{\"referenceNumber\": 1, \"type\": \"BOOK\", \"book\": " + block + "}");
            assertTrue(out.contains("RL   Unpublished."), block + "\n" + out);
        }
        // pages are optional for a book
        String ok = embl(
                """
                {"referenceNumber": 1, "type": "BOOK",
                 "book": {"bookTitle": "PS2001", "publisher": "CSIRO", "year": 2001,
                          "editors": [{"surname": "Roe", "firstName": "R."}]}}
                """);
        assertTrue(ok.contains("\nRL   (in) Roe R. (Eds.);\nRL   PS2001:0-0;\nRL   CSIRO (2001)\n"), ok);
    }

    @Test
    void thesisWithoutInstituteOrYearFallsBackToUnpublished() throws Exception {
        for (String block : List.of("{\"year\": 2008}", "{\"institute\": \"IPK Gatersleben\"}")) {
            String out = embl("{\"referenceNumber\": 1, \"type\": \"THESIS\", \"thesis\": " + block + "}");
            assertTrue(out.contains("RL   Unpublished."), block + "\n" + out);
        }
    }

    @Test
    void articleWithOutOfRangeYearFallsBackToUnpublished() throws Exception {
        for (String year : List.of("0", "99999", "2000000000")) {
            String out = embl("{\"referenceNumber\": 1, \"type\": \"ARTICLE\", "
                    + "\"article\": {\"journal\": \"J. Test\", \"year\": " + year + "}}");
            assertTrue(out.contains("RL   Unpublished."), year + "\n" + out);
        }
    }

    @Test
    void articleWithoutYearFallsBackToUnpublished() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "ARTICLE",
                 "article": {"journal": "Photosyn. Res.", "volume": "93", "firstPage": "55", "lastPage": "67"}}
                """);
        assertTrue(out.contains("RL   Unpublished."), out);
    }

    @Test
    void patentWithInvalidOfficeOrMissingFieldsFallsBackToUnpublished() throws Exception {
        for (String block : List.of(
                "{\"patentOffice\": \"USA\", \"patentNumber\": \"1\", \"patentType\": \"A\", \"sequenceNumber\": 1, \"day\": \"2001-01-01\"}",
                "{\"patentOffice\": \"US\", \"patentType\": \"A\", \"sequenceNumber\": 1, \"day\": \"2001-01-01\"}",
                "{\"patentOffice\": \"US\", \"patentNumber\": \"1\", \"sequenceNumber\": 1, \"day\": \"2001-01-01\"}",
                "{\"patentOffice\": \"US\", \"patentNumber\": \"1\", \"patentType\": \"A\", \"day\": \"2001-01-01\"}",
                "{\"patentOffice\": \"US\", \"patentNumber\": \"1\", \"patentType\": \"A\", \"sequenceNumber\": 1}",
                "{\"patentOffice\": \"US\", \"patentNumber\": \"1\", \"patentType\": \"A\", \"sequenceNumber\": 1, \"day\": \"not-a-date\"}",
                "{\"patentOffice\": \"US\", \"patentNumber\": \"12-345\", \"patentType\": \"A\", \"sequenceNumber\": 1, \"day\": \"2001-01-01\"}")) {
            String out = embl("{\"referenceNumber\": 1, \"type\": \"PATENT\", \"patent\": " + block + "}");
            assertTrue(out.contains("RL   Unpublished."), block + "\n" + out);
        }
    }

    @Test
    void patentNumberAndTypeAreTrimmed() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "PATENT",
                 "patent": {"patentOffice": "US", "patentNumber": "1234567 ", "patentType": " A1",
                            "sequenceNumber": 1, "day": "2001-01-01"}}
                """);
        assertTrue(out.contains("\nRL   Patent number US1234567-A1/1, 01-JAN-2001.\n"), out);
    }

    @Test
    void electronicWithoutTextFallsBackToUnpublished() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "ELECTRONIC", "electronic": {"text": "  "}}
                """);
        assertTrue(out.contains("RL   Unpublished."), out);
    }

    @Test
    void submissionWithoutDateFallsBackToSubmitterDetails() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "SUBMISSION",
                 "submission": {"submitterAddress": "Somewhere"},
                 "submitterDetails": {"submittedDate": "2025-04-03T13:30:22.000+00:00",
                                      "submissionAccount": {"centerName": "EBI", "country": "UK"}}}
                """);
        // only the date falls back; the block's address still wins over the account's
        assertTrue(out.contains("\nRL   Submitted (03-APR-2025) to the INSDC.\nRL   Somewhere\n"), out);
    }

    @Test
    void submissionWithInvalidDateFallsBackToSubmitterDetailsDate() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "SUBMISSION",
                 "submission": {"submittedDate": "not-a-date", "submitterAddress": "Somewhere"},
                 "submitterDetails": {"submittedDate": "2025-04-03T13:30:22.000+00:00"}}
                """);
        assertTrue(out.contains("\nRL   Submitted (03-APR-2025) to the INSDC.\nRL   Somewhere\n"), out);
    }

    @Test
    void submissionWithoutAddressFallsBackToSubmitterAccountAddress() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "SUBMISSION",
                 "submission": {"submittedDate": "2012-05-25", "submitterAddress": " "},
                 "submitterDetails": {"submittedDate": "2025-04-03T13:30:22.000+00:00",
                                      "submissionAccount": {"centerName": "EBI", "country": "UK"}}}
                """);
        assertTrue(out.contains("\nRL   Submitted (25-MAY-2012) to the INSDC.\nRL   EBI, UK\n"), out);
    }

    @Test
    void submissionWithoutBlockOrSubmitterDetailsFallsBackToUnpublished() throws Exception {
        String out = embl("""
                {"referenceNumber": 1, "type": "SUBMISSION"}
                """);
        assertTrue(out.contains("RL   Unpublished."), out);
    }

    @Test
    void submitterAddressFollowsLegacyBrokerRule() throws Exception {
        String account = "\"centerName\": \"Center\", \"laboratoryName\": \"Lab\", "
                + "\"address\": \"1 Road\", \"country\": \"UK\"";
        String nonBroker = embl("{\"referenceNumber\": 1, \"submitterDetails\": {\"submittedDate\": \"2012-05-25\", "
                + "\"submissionAccount\": {" + account + ", \"brokerName\": \" \"}}}");
        assertTrue(nonBroker.contains("\nRL   Center, Lab, 1 Road, UK\n"), nonBroker);

        String broker = embl("{\"referenceNumber\": 1, \"submitterDetails\": {\"submittedDate\": \"2012-05-25\", "
                + "\"submissionAccount\": {" + account + ", \"brokerName\": \"Broker Ltd\"}}}");
        assertTrue(broker.contains("\nRL   Broker Ltd, 1 Road, UK\n"), broker);
    }

    @Test
    void submissionWithoutAnyDateFallsBackToUnpublished() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "SUBMISSION", "submission": {"submitterAddress": "Somewhere"}}
                """);
        assertTrue(out.contains("RL   Unpublished."), out);
    }

    @Test
    void v1MasterReferenceSpansOutputEntry() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "referencePosition": "1-500",
                 "submitterDetails": {"submittedDate": "2004-12-10"}}
                """);
        assertTrue(out.contains("RP   1-5000"), out);
        assertTrue(out.contains("RL   Submitted (10-DEC-2004) to the INSDC."), out);
    }

    @Test
    void unknownOutputLengthDoesNotCreateInvalidReferenceRange() throws Exception {
        for (String reference : List.of(
                "{\"referenceNumber\":1,\"submitterDetails\":{\"submittedDate\":\"2004-12-10\"}}",
                "{\"referenceNumber\":1,\"type\":\"UNPUBLISHED\"}")) {
            String out = embl(new MasterMetadata(), "seq1", "[" + reference + "]", 0);
            assertFalse(out.contains("RP   1-0"), out);
        }
    }

    @Test
    void wgsContigLengthOverridesV2ReferencePosition() throws Exception {
        String out = embl(
                createWgsSetMasterMetadata(),
                "CAXMYH010000001",
                """
                [{"referenceNumber": 1, "type": "SUBMISSION", "referencePosition": "1-100",
                  "submission": {"submittedDate": "2004-12-10", "submitterAddress": "Somewhere"}}]
                """);
        assertTrue(out.contains("\nRP   1-5000\n"), out);
        assertFalse(out.contains("RP   1-100"), out);
    }

    @Test
    void referencesAreNumberedInOrder() throws Exception {
        String out = embl(
                new MasterMetadata(),
                "seq1",
                """
                [{"referenceNumber": 1, "type": "SUBMISSION", "submission": {"submittedDate": "2004-12-10"}},
                 {"referenceNumber": 2, "type": "ARTICLE", "article": {"journal": "J. Test", "year": 2007}},
                 {"referenceNumber": 3, "type": "BOOK",
                  "book": {"bookTitle": "PS2001", "publisher": "CSIRO", "year": 2001,
                           "editors": [{"surname": "Roe", "firstName": "R."}]}}]
                """);
        int rn1 = out.indexOf("RN   [1]");
        int submitted = out.indexOf("RL   Submitted (10-DEC-2004)");
        int rn2 = out.indexOf("RN   [2]");
        int article = out.indexOf("RL   J. Test:(2007).");
        int rn3 = out.indexOf("RN   [3]");
        int book = out.indexOf("RL   (in) Roe R. (Eds.);");
        assertTrue(0 <= rn1 && rn1 < submitted && submitted < rn2 && rn2 < article && article < rn3 && rn3 < book, out);
    }

    @Test
    void xrefSourcesAreNormalisedAndBlankIdsSkipped() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "ARTICLE",
                 "xrefs": [{"source": " doi ", "primaryId": " 10.1/x "},
                           {"source": "PUBMED", "primaryId": "  "},
                           {"source": " ", "primaryId": "123"},
                           {"source": "agricola", "primaryId": "IND1"},
                           {"source": "EMBL", "primaryId": "AB000001"}],
                 "article": {"journal": "J. Test", "year": 2007}}
                """);
        assertTrue(out.contains("RX   DOI; 10.1/x."), out);
        assertTrue(out.contains("RX   AGRICOLA; IND1."), out);
        // unknown sources are rendered (with a WARN)
        assertTrue(out.contains("RX   EMBL; AB000001."), out);
        assertFalse(out.contains("PUBMED"), out);
        assertTrue(out.lines().filter(l -> l.startsWith("RX")).noneMatch(l -> l.contains("123")), out);
    }

    @Test
    void patentOfficeIsUpperCasedAndBlankApplicantsSkipped() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "PATENT",
                 "patent": {"patentOffice": " us ", "patentNumber": "1234567", "patentType": "A1",
                            "sequenceNumber": 1, "day": "2001-01-01", "applicants": ["ACME", " ", null, "Globex"]}}
                """);
        assertTrue(out.contains("\nRL   Patent number US1234567-A1/1, 01-JAN-2001.\nRL   ACME;\nRL   Globex.\n"), out);
    }

    @Test
    void authorsArrayOfStringsSkipsNonObjectElements() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "UNPUBLISHED",
                 "authors": ["Doe J.", {"surname": "Roe", "firstName": "R."}, 42, null]}
                """);
        assertTrue(out.contains("RA   Roe R.;"), out);
        assertFalse(out.contains("Doe"), out);
    }

    @Test
    void v2MasterReferencePositionIsOverridden() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "SUBMISSION", "referencePosition": "1-2696255",
                 "submission": {"submittedDate": "2004-12-10", "submitterAddress": "Somewhere"}}
                """);
        assertTrue(out.contains("RP   1-5000"), out);
    }

    @Test
    void multiRangeMasterReferencePositionIsOverridden() throws Exception {
        String out = embl(
                """
                {"referenceNumber": 1, "type": "ARTICLE", "referencePosition": "1-100,200-300",
                 "article": {"journal": "J. Test", "year": 2007}}
                """);
        assertTrue(out.contains("RP   1-5000"), out);
    }

    @Test
    void unparseableMasterReferencePositionStillSpansEntry() throws Exception {
        for (String position : List.of("abc", "1-", "0-5", "10-5", "1-5;7-9", "1-99999999999999999999")) {
            String out = embl(
                    "{\"referenceNumber\": 1, \"type\": \"UNPUBLISHED\", \"referencePosition\": \"" + position + "\"}");
            assertTrue(out.contains("RP   1-5000"), position + "\n" + out);
            assertTrue(out.contains("RL   Unpublished."), position + "\n" + out);
        }
    }
}
