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
package uk.ac.ebi.embl.gff3tools;

import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import java.util.stream.Collectors;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.flatfile.reader.ReaderOptions;
import uk.ac.ebi.embl.flatfile.reader.embl.EmblEntryReader;
import uk.ac.ebi.embl.gff3tools.exception.ReadException;
import uk.ac.ebi.embl.gff3tools.fftogff3.*;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3File;
import uk.ac.ebi.embl.gff3tools.metadata.EmblEntryMetadataSource;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadataProvider;
import uk.ac.ebi.embl.gff3tools.validation.*;

class FFToGFF3ConverterTest {

    @Test
    void testWriteGFF3() throws Exception {

        Map<String, Path> testFiles = TestUtils.getTestFiles("fftogff3_rules", ".embl");

        for (String filePrefix : testFiles.keySet()) {

            ValidationEngineBuilder builder = new ValidationEngineBuilder();

            try (BufferedReader testFileReader = TestUtils.getResourceReaderWithPath(
                    testFiles.get(filePrefix).toString())) {

                // We need new ValidationEngine each time as we cache data in our tests.
                ValidationEngine engine = builder.build();
                GFF3FileFactory factory = new GFF3FileFactory(engine);

                ReaderOptions readerOptions = new ReaderOptions();
                readerOptions.setIgnoreSequence(true);
                EmblEntryReader entryReader =
                        new EmblEntryReader(testFileReader, EmblEntryReader.Format.EMBL_FORMAT, "", readerOptions);
                Writer gff3Writer = new StringWriter();
                GFF3File gff3 = factory.from(entryReader, null);
                gff3.writeGFF3String(gff3Writer);

                String expected;
                String expectedFilePath = testFiles.get(filePrefix).toString().replace(".embl", ".gff3");
                try (BufferedReader gff3TestFileReader = TestUtils.getResourceReaderWithPath(expectedFilePath)) {
                    expected = new BufferedReader(gff3TestFileReader).lines().collect(Collectors.joining("\n"));
                }

                assertEquals(expected.trim(), gff3Writer.toString().trim(), "Error on test case: " + filePrefix);
                gff3Writer.close();
            } catch (Exception e) {
                fail("Error on test case: " + filePrefix + " - " + e.getMessage());
            }
        }
    }

    @Test
    void testWriteGFF3UsingReducedFlatfile() throws IOException {

        Path scaffoldPath = TestUtils.getResourceFile("./fftogff3_rules/reduced/scaffold-reduced.embl")
                .toPath();
        // Test contig file is synthetic taken from CAXMMS010000001 and CAVNYM020000001
        Path contigPath = TestUtils.getResourceFile("./fftogff3_rules/reduced/contig-reduced.embl")
                .toPath();
        Path expectedScaffoldPath = TestUtils.getResourceFile("./fftogff3_rules/reduced/scaffold-reduced-expected.gff3")
                .toPath();
        Path expectedContigPath = TestUtils.getResourceFile("./fftogff3_rules/reduced/contig-reduced-expected.gff3")
                .toPath();
        Path masterPath = TestUtils.getResourceFile("./fftogff3_rules/reduced/master.embl")
                .toPath();

        testConvert(scaffoldPath, expectedScaffoldPath, masterPath);
        testConvert(contigPath, expectedContigPath, masterPath);
    }

    @Test
    void masterOutputIsWrittenFromTheFirstEntry(@TempDir Path tempDir) throws Exception {
        Path masterOut = tempDir.resolve("master.json");
        Path input = TestUtils.getResourceFile("master_output/A00001.1.embl").toPath();

        convertWithMasterOutput(input, masterOut);

        assertTrue(Files.exists(masterOut));
        assertTrue(Files.readString(masterOut).contains("\"accession\" : \"A00001\""));
    }

    @Test
    void masterOutputDescribesOnlyTheFirstOfSeveralEntries(@TempDir Path tempDir) throws Exception {
        Path input = tempDir.resolve("two.embl");
        Files.writeString(
                input,
                Files.readString(TestUtils.getResourceFile("master_output/A00001.1.embl")
                                .toPath())
                        + Files.readString(TestUtils.getResourceFile("master_output/HE820743.1.embl")
                                .toPath()));
        Path masterOut = tempDir.resolve("master.json");

        convertWithMasterOutput(input, masterOut);

        String json = Files.readString(masterOut);
        assertTrue(json.contains("A00001"), json);
        assertFalse(json.contains("HE820743"), json);
    }

    @Test
    void masterOutputFailsWhenInputHasNoEntry(@TempDir Path tempDir) throws Exception {
        Path input = tempDir.resolve("empty.embl");
        Files.writeString(input, "");
        Path masterOut = tempDir.resolve("master.json");

        assertThrows(ReadException.class, () -> convertWithMasterOutput(input, masterOut));
        assertFalse(Files.exists(masterOut));
    }

    @Test
    void noMasterOutputIsWrittenWhenNotRequested(@TempDir Path tempDir) throws Exception {
        Path input = TestUtils.getResourceFile("master_output/A00001.1.embl").toPath();
        try (BufferedReader reader = Files.newBufferedReader(input);
                BufferedWriter writer = new BufferedWriter(new StringWriter())) {
            new FFToGff3Converter(new ValidationEngineBuilder().build()).convert(reader, writer);
        }
        try (var files = Files.list(tempDir)) {
            assertEquals(0, files.count());
        }
    }

    private void convertWithMasterOutput(Path input, Path masterOut) throws Exception {
        try (BufferedReader reader = Files.newBufferedReader(input);
                BufferedWriter writer = new BufferedWriter(new StringWriter())) {
            new FFToGff3Converter(new ValidationEngineBuilder().build(), masterOut).convert(reader, writer);
        }
    }

    private void testConvert(Path inputFile, Path expectedFile, Path masterFile) {
        ValidationEngineBuilder engineBuilder = new ValidationEngineBuilder();
        MasterMetadataProvider metadataProvider = buildMetadataProvider(masterFile);
        if (metadataProvider != null) {
            engineBuilder.withProvider(metadataProvider);
        }
        ValidationEngine engine = engineBuilder.build();
        FFToGff3Converter converter = new FFToGff3Converter(engine);
        try (BufferedReader testFileReader = Files.newBufferedReader(inputFile);
                BufferedReader expectedFileReader = Files.newBufferedReader(expectedFile);
                StringWriter stringWriter = new StringWriter();
                BufferedWriter bufferedWriter = new BufferedWriter(stringWriter); ) {

            converter.convert(testFileReader, bufferedWriter);
            bufferedWriter.flush();

            String expected = expectedFileReader.lines().collect(Collectors.joining("\n"));
            assertEquals(expected.trim(), stringWriter.toString().trim(), "Error on test case: ");

        } catch (Exception e) {
            fail("Error on test case: " + inputFile + " - " + e.getMessage());
        }
    }

    private static MasterMetadataProvider buildMetadataProvider(Path masterFile) {
        if (masterFile == null) return null;
        ReaderOptions readerOptions = new ReaderOptions();
        readerOptions.setIgnoreSequence(true);
        try (BufferedReader reader = Files.newBufferedReader(masterFile)) {
            EmblEntryReader entryReader =
                    new EmblEntryReader(reader, EmblEntryReader.Format.EMBL_FORMAT, "master_reader", readerOptions);
            Entry masterEntry = null;
            while (entryReader.read() != null && entryReader.isEntry()) {
                masterEntry = entryReader.getEntry();
            }
            if (masterEntry == null) return null;
            MasterMetadataProvider provider = new MasterMetadataProvider();
            provider.addSource(new EmblEntryMetadataSource(masterEntry));
            return provider;
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }
}
