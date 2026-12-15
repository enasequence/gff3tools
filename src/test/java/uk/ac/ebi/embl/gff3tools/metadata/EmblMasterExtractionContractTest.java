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

import static org.junit.jupiter.api.Assertions.*;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.StringReader;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.TimeZone;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.XRef;
import uk.ac.ebi.embl.api.entry.feature.FeatureFactory;
import uk.ac.ebi.embl.flatfile.reader.ReaderOptions;
import uk.ac.ebi.embl.flatfile.reader.embl.EmblEntryReader;

/** EMBL master extraction, read through the real {@link EmblEntryReader} as {@code Gff3ProviderFactory} configures it. */
class EmblMasterExtractionContractTest {

    static final Path MASTER_EMBL = Path.of("src/test/resources/fftogff3_rules/reduced/master.embl");

    static String masterText() throws IOException {
        return Files.readString(MASTER_EMBL);
    }

    /** master.embl with extra DR lines inserted after the existing BioSample DR. */
    static String masterWithExtraDrLines(String... drLines) throws IOException {
        String anchor = "DR   BioSample; SAMEA4599121.\n";
        String text = masterText();
        assertTrue(text.contains(anchor), "fixture changed: BioSample DR anchor not found");
        return text.replace(anchor, anchor + String.join("\n", drLines) + "\n");
    }

    static Entry readMaster(String text) throws IOException {
        ReaderOptions options = new ReaderOptions();
        options.setIgnoreSequence(true);
        EmblEntryReader reader = new EmblEntryReader(
                new BufferedReader(new StringReader(text)), EmblEntryReader.Format.EMBL_FORMAT, "test", options);
        reader.read();
        assertTrue(reader.isEntry(), "reader did not produce an entry");
        return reader.getEntry();
    }

    @Test
    void realSetMasterDoesNotPropagateContigCountOrInventWgsSemantics() throws Exception {
        Entry master = readMaster(masterText());
        // Relied on: the reader yields length 63 (a contig count) and no contigDataclass/wgsSet.
        assertEquals("SET", master.getDataClass());
        assertEquals(63L, master.getIdLineSequenceLength());
        assertNull(master.getContigDataclass());

        MasterMetadata metadata = new EmblEntryMetadataSource(master).getMetadata();
        assertNull(metadata.getSequenceLength(), "SET contig count must not become a sequence length");
        assertNull(metadata.getContigDataclass());
        assertNull(metadata.getWgsSet());
        assertEquals("SET", metadata.getDataClass());
        assertEquals("CAXMMS010000000", metadata.getAccession());
        assertEquals("PRJEB77003", metadata.getProject());
        assertEquals("genomic DNA", metadata.getMoleculeType());
        assertEquals("54126", metadata.getTaxon());
        assertEquals("SAMEA4599121", metadata.getSample());
    }

    @Test
    void realMasterDtLinesAndReleasesAreExtracted() throws Exception {
        MasterMetadata metadata = new EmblEntryMetadataSource(readMaster(masterText())).getMetadata();
        assertEquals("2024-06-29", metadata.getFirstPublic());
        assertEquals(144, metadata.getFirstPublicRelease());
        assertEquals("2024-06-30", metadata.getLastUpdated());
        assertEquals(144, metadata.getLastUpdatedRelease());
    }

    @Test
    void dtDatesDoNotShiftUnderNonUtcDefaultZones() throws Exception {
        String text = masterText();
        TimeZone original = TimeZone.getDefault();
        try {
            for (String zone :
                    List.of("Pacific/Kiritimati", "Pacific/Auckland", "Asia/Kolkata", "America/Los_Angeles")) {
                TimeZone.setDefault(TimeZone.getTimeZone(zone));
                MasterMetadata metadata = new EmblEntryMetadataSource(readMaster(text)).getMetadata();
                assertEquals("2024-06-29", metadata.getFirstPublic(), zone);
                assertEquals("2024-06-30", metadata.getLastUpdated(), zone);
            }
        } finally {
            TimeZone.setDefault(original);
        }
    }

    @Test
    void onlyAllowlistedMasterDrLinesAreExtracted() throws Exception {
        Entry master = readMaster(masterWithExtraDrLines(
                "DR   MD5; 0123456789abcdef0123456789abcdef.",
                "DR   ENA-CON; OZ077731.",
                "DR   EuropePMC; PMC1234567; 12345678.",
                "DR   ENA; OZ077731.",
                "DR   ENA; ERR1234567.",
                "DR   ENA; CAXMMS000000000; SET.",
                "DR   BioProject; PRJEB77003."));
        // Guard: the reader did parse these DRs, so the assertions below aren't vacuous.
        List<String> read = master.getXRefs().stream().map(XRef::getDatabase).toList();
        assertTrue(read.containsAll(List.of("MD5", "ENA-CON", "EuropePMC")), read.toString());

        List<String> extracted = new EmblEntryMetadataSource(master)
                .getMetadata().getPublications().stream()
                        .map(p -> p.getSource() + ":" + p.getId() + ":" + p.getSecondaryId())
                        .toList();
        assertEquals(
                List.of(
                        "BioSample:SAMEA4599121:null",
                        "ENA:ERR1234567:null",
                        "ENA:CAXMMS000000000:SET",
                        "BioProject:PRJEB77003:null"),
                extracted);
    }

    @Test
    void allowlistComparesDatabaseCaseInsensitively() {
        assertTrue(EmblEntryMetadataSource.isGlobalXRef(new XRef("biosample", "SAMEA1")));
        assertTrue(EmblEntryMetadataSource.isGlobalXRef(new XRef("ena", "SRR1")));
        assertTrue(EmblEntryMetadataSource.isGlobalXRef(new XRef("ENA", "ABC010000000", "set")));
        assertFalse(EmblEntryMetadataSource.isGlobalXRef(new XRef("md5", "abc")));
        assertFalse(EmblEntryMetadataSource.isGlobalXRef(new XRef("ENA", "OZ077731")));
        assertFalse(EmblEntryMetadataSource.isGlobalXRef(new XRef("BioSample", " ")));
    }

    @Test
    void ambiguousSourceQualifiersAreDroppedFromDedicatedFields() throws Exception {
        String source = "FT                   /db_xref=\"taxon:54126\"\n";
        Entry master = readMaster(masterText()
                .replace(
                        source,
                        source
                                + "FT                   /chromosome=\"1\"\n"
                                + "FT                   /chromosome=\"2\"\n"
                                + "FT                   /organelle=\"mitochondrion\"\n"
                                + "FT                   /organelle=\"plastid\"\n"
                                + "FT                   /mol_type=\"genomic RNA\"\n"
                                + "FT                   /isolate=\"iso-1\"\n"
                                + "FT                   /isolate=\"iso-2\"\n"));
        MasterMetadata metadata = new EmblEntryMetadataSource(master).getMetadata();
        assertNull(metadata.getChromosomeType());
        assertNull(metadata.getChromosomeName());
        assertNull(metadata.getChromosomeLocation());
        // ID-line molecule type wins over the (now repeated) /mol_type qualifier.
        assertEquals("genomic DNA", metadata.getMoleculeType());
        // Generic search fields keep only the first valued occurrence.
        assertEquals("iso-1", metadata.getSearchFields().get("isolate"));
    }

    @Test
    void extractsSafeSourceFieldsAndProjectFallback() {
        Entry entry = new Entry();
        entry.addXRef(new XRef("BioProject", "PRJ123"));
        var source = new FeatureFactory().createSourceFeature();
        source.addQualifier("plasmid", "p1");
        source.addQualifier("organelle", "mitochondrion");
        source.addQualifier("db_xref", "taxon:123");
        source.addQualifier("db_xref", "BioSample:SAMEA1");
        entry.addFeature(source);
        MasterMetadata metadata = new EmblEntryMetadataSource(entry).getMetadata();
        assertEquals("PRJ123", metadata.getProject());
        assertEquals("plasmid", metadata.getChromosomeType());
        assertEquals("p1", metadata.getChromosomeName());
        assertEquals("mitochondrion", metadata.getChromosomeLocation());
        assertEquals("BioSample:SAMEA1", metadata.getSearchFields().get("db_xref"));
    }

    @Test
    void sequenceMoleculeTypeTakesPrecedenceOverSource() {
        Entry entry = new Entry();
        var sequence = new uk.ac.ebi.embl.api.entry.sequence.SequenceFactory().createSequence();
        sequence.setMoleculeType("DNA");
        entry.setSequence(sequence);
        var source = new FeatureFactory().createSourceFeature();
        source.addQualifier("mol_type", "genomic DNA");
        entry.addFeature(source);
        assertEquals("DNA", new EmblEntryMetadataSource(entry).getMetadata().getMoleculeType());
    }
}
