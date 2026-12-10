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

import ch.qos.logback.classic.Level;
import ch.qos.logback.classic.spi.ILoggingEvent;
import ch.qos.logback.core.read.ListAppender;
import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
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
import uk.ac.ebi.embl.gff3tools.exception.AggregatedValidationException;
import uk.ac.ebi.embl.gff3tools.exception.ReadException;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.exception.WriteException;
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
    void masterOutputIsWrittenFromTheEntry(@TempDir Path tempDir) throws Exception {
        Path masterOut = tempDir.resolve("master.json");
        Path input = TestUtils.getResourceFile("master_output/A00001.1.embl").toPath();

        convertWithMasterOutput(input, masterOut);

        assertEquals(
                "A00001",
                new ObjectMapper().readTree(masterOut.toFile()).get("accession").asText());
    }

    @Test
    void masterOutputDescribesOnlyTheFirstOfSeveralEntries(@TempDir Path tempDir) throws Exception {
        Path input = tempDir.resolve("three.embl");
        Files.writeString(
                input,
                Files.readString(TestUtils.getResourceFile("master_output/A00001.1.embl")
                                .toPath())
                        + "\n"
                        + Files.readString(TestUtils.getResourceFile("master_output/HE820743.1.embl")
                                .toPath())
                        + "\n"
                        + Files.readString(TestUtils.getResourceFile("master_output/AB000001.1.embl")
                                .toPath()));
        Path masterOut = tempDir.resolve("master.json");
        ListAppender<ILoggingEvent> logs = captureConverterLogs();

        String gff3;
        try {
            gff3 = convertWithMasterOutput(input, masterOut);
        } finally {
            converterLogger().detachAppender(logs);
        }

        // both entries were converted...
        assertTrue(gff3.contains("A00001"), gff3);
        assertTrue(gff3.contains("HE820743"), gff3);
        assertTrue(gff3.contains("AB000001"), gff3);
        // ...but the master describes only the first, and with two extra entries the user is told only once
        JsonNode master = new ObjectMapper().readTree(masterOut.toFile());
        assertEquals("A00001", master.get("accession").asText());
        assertEquals(
                1,
                logs.list.stream()
                        .filter(e -> e.getLevel() == Level.WARN)
                        .filter(e -> e.getFormattedMessage().contains("more than one entry"))
                        .count());
    }

    @Test
    void masterOutputFailsWithNoEntryMessageWhenInputHasNoEntry(@TempDir Path tempDir) throws Exception {
        Path input = tempDir.resolve("empty.embl");
        Files.writeString(input, "");
        Path masterOut = tempDir.resolve("master.json");

        // the same input converts cleanly when no master is requested, so the failure comes from the master step
        assertDoesNotThrow(() -> convert(input, null));

        ReadException e = assertThrows(ReadException.class, () -> convertWithMasterOutput(input, masterOut));
        assertEquals("No entry found in the input; cannot write the master entry", e.getMessage());
        assertFalse(Files.exists(masterOut));
    }

    @Test
    void masterOutputWriteFailureIsReportedAsWriteException(@TempDir Path tempDir) {
        Path input = TestUtils.getResourceFile("master_output/A00001.1.embl").toPath();
        Path unwritable = tempDir.resolve("missing-dir").resolve("master.json");

        assertThrows(WriteException.class, () -> convertWithMasterOutput(input, unwritable));
    }

    @Test
    void noMasterOutputIsWrittenWhenConversionFails(@TempDir Path tempDir) throws Exception {
        Path input = TestUtils.getResourceFile("master_output/A00001.1.embl").toPath();
        Path masterOut = tempDir.resolve("master.json");
        ValidationEngine engine = new ValidationEngineBuilder().build();
        ValidationEngine failing = org.mockito.Mockito.spy(engine);
        org.mockito.Mockito.doThrow(new AggregatedValidationException(
                        java.util.List.of(new ValidationException("A", "collected error"))))
                .when(failing)
                .throwIfErrorsCollected();

        try (BufferedReader reader = Files.newBufferedReader(input);
                BufferedWriter writer = new BufferedWriter(new StringWriter())) {
            assertThrows(
                    ValidationException.class, () -> new FFToGff3Converter(failing, masterOut).convert(reader, writer));
        }

        assertFalse(Files.exists(masterOut));
    }

    private static ch.qos.logback.classic.Logger converterLogger() {
        return (ch.qos.logback.classic.Logger) org.slf4j.LoggerFactory.getLogger(FFToGff3Converter.class);
    }

    private ListAppender<ILoggingEvent> captureConverterLogs() {
        ListAppender<ILoggingEvent> appender = new ListAppender<>();
        appender.start();
        converterLogger().addAppender(appender);
        return appender;
    }

    private String convertWithMasterOutput(Path input, Path masterOut) throws Exception {
        return convert(input, masterOut);
    }

    private String convert(Path input, Path masterOut) throws Exception {
        StringWriter out = new StringWriter();
        try (BufferedReader reader = Files.newBufferedReader(input);
                BufferedWriter writer = new BufferedWriter(out)) {
            new FFToGff3Converter(new ValidationEngineBuilder().build(), masterOut).convert(reader, writer);
        }
        return out.toString();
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
