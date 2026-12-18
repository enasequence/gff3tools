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
package uk.ac.ebi.embl.gff3tools.cli;

import static org.junit.jupiter.api.Assertions.*;
import static uk.ac.ebi.embl.gff3tools.TestUtils.WRONG_CDS_TRANSLATION;
import static uk.ac.ebi.embl.gff3tools.TestUtils.writeCdsGff3;
import static uk.ac.ebi.embl.gff3tools.TestUtils.writeCdsSequenceFasta;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.io.PrintWriter;
import java.io.StringWriter;
import java.lang.reflect.Field;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.MethodSource;
import picocli.CommandLine;
import uk.ac.ebi.embl.gff3tools.TestUtils;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3Header;
import uk.ac.ebi.embl.gff3tools.metrics.Gff3ToolsVersion;
import uk.ac.ebi.embl.gff3tools.validation.ValidationConfig;
import uk.ac.ebi.embl.gff3tools.validation.ValidationEngine;
import uk.ac.ebi.embl.gff3tools.validation.builtin.AttributesValueValidation;
import uk.ac.ebi.embl.gff3tools.validation.fix.EcNumberValueFix;
import uk.ac.ebi.embl.gff3tools.validation.fix.ProteinIdRemoval;
import uk.ac.ebi.embl.gff3tools.validation.meta.ValidatorDescriptor;

public class ValidationCommandTest {

    @TempDir
    Path tempDir;

    private ValidationCommand validationCommand;

    private static final String GAPPY_FASTA =
            ">seq1 | {\"description\":\"test\", \"molecule_type\":\"genomic DNA\", \"topology\":\"linear\"}\n"
                    + "ATGCATGCNNNNNNNNNNATGCATGCTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT\n";

    @BeforeEach
    public void setUp() {
        validationCommand = new ValidationCommand();
    }

    @Test
    public void testSuccessfulValidation() throws IOException {
        // Simulate a successful validation scenario
        Path tempFile = Files.createTempFile("testFile", ".gff3");
        Files.writeString(tempFile, "# comment\n##gff-version 3\n"); // Add valid GFF3 content here

        String[] args = new String[] {"%s".formatted(tempFile.toString())};

        CommandLine commandLine =
                new CommandLine(validationCommand).registerConverter(CliRulesOption.class, new RuleConverter());
        assertDoesNotThrow(() -> commandLine.parseArgs(args));

        assertDoesNotThrow(() -> validationCommand.run());

        // Clean up
        Files.deleteIfExists(tempFile);
    }

    @Test
    public void testHandleParsingErrors() throws IOException {
        // Create a file with parsing errors
        Path tempFile = Files.createTempFile("invalidTestFile", ".gff3");
        Files.writeString(tempFile, "invalid content\n"); // Invalid GFF3 content

        String[] args = new String[] {"%s".formatted(tempFile.toString())};
        CommandLine commandLine =
                new CommandLine(validationCommand).registerConverter(CliRulesOption.class, new RuleConverter());
        assertDoesNotThrow(() -> commandLine.parseArgs(args));

        assertThrows(RuntimeException.class, () -> validationCommand.run());

        // Clean up
        Files.deleteIfExists(tempFile);
    }

    @Test
    public void testNonExistingFile() {
        CommandLine commandLine =
                new CommandLine(validationCommand).registerConverter(CliRulesOption.class, new RuleConverter());
        assertDoesNotThrow(() -> commandLine.parseArgs(new String[] {"non_existent_file.gff3 "}));
        assertThrows(RuntimeException.class, () -> validationCommand.run());
    }

    @Test
    void validationWithSequence_succeeds() throws Exception {
        Path fasta = tempDir.resolve("sequence.fasta");
        Files.writeString(
                fasta,
                ">seq1 | {\"description\":\"test\", \"molecule_type\":\"dna\", \"topology\":\"linear\"}\n"
                        + "ATGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTAATTTTTTT\n");

        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 100
                seq1\t.\tCDS\t1\t93\t.\t+\t0\tID=cds1
                """);

        int exitCode = executeValidation("validation", "--sequence", fasta.toString(), gff3.toString());
        assertEquals(0, exitCode, "Validation with --sequence should succeed");
    }

    @Test
    void validationWithSequence_noSequence_stillSucceeds() throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 93
                seq1\t.\tCDS\t1\t93\t.\t+\t0\tID=cds1
                """);

        // Without --sequence, validation should still work (translation is skipped)
        int exitCode = executeValidation("validation", gff3.toString());
        assertEquals(0, exitCode, "Validation without --sequence should succeed");
    }

    @Test
    void validation_rrnaAndCdsOverlapOnOppositeStrands_succeeds() {
        // RRNA_FEATURE_OVERLAP only reports features on the same strand: here the rRNA is on - and the CDS on +.
        File gff3 = TestUtils.getResourceFile("cli-examples/rrna_overlap/rrna_cds_opposite_strand.gff3");

        int exitCode = executeValidation("validation", gff3.getPath());

        assertEquals(0, exitCode, "An rRNA and a CDS overlapping on opposite strands should pass validation");
    }

    @Test
    void metricsOptionWritesFeatureCounts() throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 200
                seq1\t.\tCDS\t1\t93\t.\t+\t0\tID=cds1
                seq1\t.\tCDS\t100\t193\t.\t+\t0\tID=cds2
                ##sequence-region seq2 1 100
                seq2\t.\tCDS\t1\t93\t.\t+\t0\tID=cds3
                """);
        Path metricsFile = tempDir.resolve("metrics.json");

        int exitCode = executeValidation("validation", "--metrics", metricsFile.toString(), gff3.toString());

        assertEquals(0, exitCode, "Validation should succeed");
        assertEquals(
                """
                {
                  "gff3Spec" : "3",
                  "gff3toolsVersion" : "%s",
                  "totalFeatures" : 3,
                  "annotations" : [ {
                    "accession" : "seq1",
                    "sequenceBases" : 200,
                    "totalFeatures" : 2,
                    "features" : [ {
                      "name" : "CDS",
                      "count" : 2,
                      "bases" : 187
                    } ]
                  }, {
                    "accession" : "seq2",
                    "sequenceBases" : 100,
                    "totalFeatures" : 1,
                    "features" : [ {
                      "name" : "CDS",
                      "count" : 1,
                      "bases" : 93
                    } ]
                  } ]
                }"""
                        .formatted(Gff3ToolsVersion.VERSION),
                Files.readString(metricsFile));
    }

    @Test
    void metricsOptionWritesReportWhenValidationFails() throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(gff3, "invalid content\n");
        Path metricsFile = tempDir.resolve("metrics.json");

        int exitCode = executeValidation("validation", "--metrics", metricsFile.toString(), gff3.toString());

        assertNotEquals(0, exitCode, "Validation should fail");
        assertTrue(Files.exists(metricsFile), "Metrics report should be written even on failure");
        assertTrue(Files.readString(metricsFile).contains("\"totalFeatures\" : 0"), "no features were read");
    }

    @Test
    void metricsOptionWritesReportWhenValidationFailsOnParseableInput() throws Exception {
        // A dangling Parent reference is a validation failure (DANGLING_PARENT, exit 20) on GFF3
        // that still parses and yields real features, unlike unparseable input: it proves
        // collection survives a failing run rather than just a collector that was never fed.
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 100
                seq1\t.\tCDS\t1\t93\t.\t+\t0\tID=cds1;Parent=missing_gene
                """);
        Path metricsFile = tempDir.resolve("metrics.json");

        int exitCode = executeValidation("validation", "--metrics", metricsFile.toString(), gff3.toString());

        assertEquals(20, exitCode, "DANGLING_PARENT should fail validation");
        assertTrue(Files.exists(metricsFile), "Metrics report should be written even on failure");
        assertEquals(
                """
                {
                  "gff3Spec" : "3",
                  "gff3toolsVersion" : "%s",
                  "totalFeatures" : 1,
                  "annotations" : [ {
                    "accession" : "seq1",
                    "sequenceBases" : 100,
                    "totalFeatures" : 1,
                    "features" : [ {
                      "name" : "CDS",
                      "count" : 1,
                      "bases" : 93
                    } ]
                  } ]
                }"""
                        .formatted(Gff3ToolsVersion.VERSION),
                Files.readString(metricsFile));
    }

    @Test
    void metricsStderrDefaultsToText() throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 200
                seq1\t.\tCDS\t1\t93\t.\t+\t0\tID=cds1
                seq1\t.\tCDS\t100\t193\t.\t+\t0\tID=cds2
                ##sequence-region seq2 1 100
                seq2\t.\tCDS\t1\t93\t.\t+\t0\tID=cds3
                """);

        PrintStream originalErr = System.err;
        ByteArrayOutputStream captured = new ByteArrayOutputStream();
        System.setErr(new PrintStream(captured, true, StandardCharsets.UTF_8));
        try {
            int exitCode = executeValidation("validation", "--metrics", "-", gff3.toString());
            assertEquals(0, exitCode, "Validation should succeed");
            String stderr = captured.toString(StandardCharsets.UTF_8);
            assertTrue(stderr.contains("seq1: 2 features on 200 bases (CDS 2, 187 bases)"), stderr);
            assertTrue(stderr.contains("seq2: 1 features on 100 bases (CDS 1, 93 bases)"), stderr);
            assertTrue(stderr.contains("total: 3 features"), stderr);
            assertFalse(stderr.contains("totalFeatures"), "stderr should be text, not JSON: " + stderr);
        } finally {
            System.setErr(originalErr);
        }
    }

    @Test
    void metricsStderrExplicitJson() throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 93
                seq1\t.\tCDS\t1\t93\t.\t+\t0\tID=cds1
                """);

        PrintStream originalErr = System.err;
        ByteArrayOutputStream captured = new ByteArrayOutputStream();
        System.setErr(new PrintStream(captured, true, StandardCharsets.UTF_8));
        try {
            int exitCode =
                    executeValidation("validation", "--metrics", "-", "--metrics-format", "json", gff3.toString());
            assertEquals(0, exitCode, "Validation should succeed");
            String stderr = captured.toString(StandardCharsets.UTF_8);
            assertTrue(stderr.contains("\"totalFeatures\" : 1"), stderr);
        } finally {
            System.setErr(originalErr);
        }
    }

    @Test
    void metricsFileExplicitTextFormat() throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 93
                seq1\t.\tCDS\t1\t93\t.\t+\t0\tID=cds1
                """);
        Path metricsFile = tempDir.resolve("metrics.txt");

        int exitCode = executeValidation(
                "validation", "--metrics", metricsFile.toString(), "--metrics-format", "text", gff3.toString());

        assertEquals(0, exitCode, "Validation should succeed");
        assertEquals(
                """
                seq1: 1 features on 93 bases (CDS 1, 93 bases)
                total: 1 features
                """,
                Files.readString(metricsFile));
    }

    @Test
    void validation_outputToFile_writesFixedGff3() throws Exception {
        // gene lacking gene_synonym/gene on the mRNA/rRNA triggers CdsRnaLocusFix to propagate it
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3.1.26
                ##sequence-region BN000065.1 1 315242
                BN000065.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;
                BN000065.1\t.\tmRNA\t133806\t191728\t.\t+\t.\tParent=gene_RHD;
                BN000065.1\t.\trRNA\t133970\t145841\t.\t+\t.\tParent=gene_RHD;number=1;
                """);
        Path outputFile = tempDir.resolve("output.gff3");

        int exitCode = executeValidation("validation", gff3.toString(), outputFile.toString());

        assertEquals(0, exitCode, "Validation with output should succeed");
        assertTrue(Files.exists(outputFile), "Output file should be created");
        String content = Files.readString(outputFile);
        String rrnaLine =
                content.lines().filter(l -> l.contains("rRNA")).findFirst().orElse("");
        assertTrue(rrnaLine.contains("gene=RHD"), "Fix should have propagated gene=RHD onto the rRNA: " + rrnaLine);
    }

    @Test
    void validation_outputToStdout_writesFixedGff3() throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3.1.26
                ##sequence-region BN000065.1 1 315242
                BN000065.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;
                BN000065.1\t.\tmRNA\t133806\t191728\t.\t+\t.\tParent=gene_RHD;
                BN000065.1\t.\trRNA\t133970\t145841\t.\t+\t.\tParent=gene_RHD;number=1;
                """);

        PrintStream originalOut = System.out;
        ByteArrayOutputStream capturedOut = new ByteArrayOutputStream();
        int exitCode;
        try {
            System.setOut(new PrintStream(capturedOut));
            exitCode = executeValidation("validation", gff3.toString(), "-");
        } finally {
            System.setOut(originalOut);
        }

        assertEquals(0, exitCode, "Validation with '-' output should succeed");
        String content = capturedOut.toString(StandardCharsets.UTF_8);
        assertTrue(content.contains("##gff-version 3.1.26"), "Fixed gff3 should be written to stdout: " + content);
        String rrnaLine =
                content.lines().filter(l -> l.contains("rRNA")).findFirst().orElse("");
        assertTrue(rrnaLine.contains("gene=RHD"), "Fix should have propagated gene=RHD onto the rRNA: " + rrnaLine);
    }

    @ParameterizedTest
    @MethodSource("submittedInsdcLines")
    void validation_output_hasOneCurrentInsdcLine_andKeepsSubmittedVersion(String submittedInsdcLines)
            throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                "##gff-version 3\n"
                        + submittedInsdcLines
                        + "##sequence-region BN000065.1 1 315242\n"
                        + "BN000065.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;\n");
        Path outputFile = tempDir.resolve("output.gff3");

        int exitCode = executeValidation("validation", gff3.toString(), outputFile.toString());

        assertEquals(0, exitCode);
        String content = Files.readString(outputFile);
        assertEquals(
                List.of("##gff-version 3", "#!insdc-gff-version " + GFF3Header.INSDC_GFF_VERSION),
                content.lines().limit(2).toList());
        assertEquals(
                1,
                content.lines().filter(l -> l.startsWith("#!insdc-gff-version")).count(),
                content);
    }

    /** Submitted INSDC lines for the replace-or-add rule (TTENA-353): none, an older value, two lines. */
    static List<String> submittedInsdcLines() {
        return List.of("", "#!insdc-gff-version 0.4.0\n", "#!insdc-gff-version 0.4.0\n#!insdc-gff-version 1.0.0\n");
    }

    @Test
    void validation_reportOnlyDefault_noOutputArgument_noFileWritten() throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(gff3, "##gff-version 3\n");

        int exitCode = executeValidation("validation", gff3.toString());

        assertEquals(0, exitCode, "Report-only validation should succeed");
        // Nothing to write to and nothing written: the directory holds only the input file.
        try (var entries = Files.list(gff3.getParent())) {
            assertEquals(1, entries.count(), "No output file should be created in report-only mode");
        }
    }

    @Test
    void validation_headerOnlyFile_withOutput_doesNotThrow() throws Exception {
        // Regression test: GFF3FileReader.read() replays a final null annotation at EOF when the
        // file has no annotations at all; the output path must not NPE on that.
        Path gff3 = tempDir.resolve("header_only.gff3");
        Files.writeString(gff3, "##gff-version 3\n");
        Path outputFile = tempDir.resolve("output.gff3");

        int exitCode = executeValidation("validation", gff3.toString(), outputFile.toString());

        assertEquals(0, exitCode, "Header-only file with output should not throw");
        assertTrue(Files.exists(outputFile), "Output file should be created");
        assertEquals(
                "##gff-version 3\n#!insdc-gff-version " + GFF3Header.INSDC_GFF_VERSION + "\n",
                Files.readString(outputFile));
    }

    @Test
    void validation_gzippedInput_succeeds() throws Exception {
        Path gff3Gz = tempDir.resolve("input.gff3.gz");
        try (GZIPOutputStream out = new GZIPOutputStream(Files.newOutputStream(gff3Gz))) {
            out.write("##gff-version 3\n".getBytes(StandardCharsets.UTF_8));
        }
        Path outputFile = tempDir.resolve("output.gff3");

        int exitCode = executeValidation("validation", gff3Gz.toString(), outputFile.toString());

        assertEquals(0, exitCode, "Gzipped input should be transparently decompressed");
        assertEquals(
                "##gff-version 3\n#!insdc-gff-version " + GFF3Header.INSDC_GFF_VERSION + "\n",
                Files.readString(outputFile));
    }

    @Test
    void validation_stdinInput_withOutput_warnsAndOmitsFastaSection() throws Exception {
        String gff3WithFasta = "##gff-version 3.1.26\n"
                + "##sequence-region BN000065.1 1 315242\n"
                + "BN000065.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;\n"
                + "##FASTA\n"
                + ">BN000065.1|CDS_RHD\n"
                + "MSSKYPRSVRRCLPLWALTLEAALILLFYFFTHYDASLEDQKGLVASYQVGQDLTVMAAI\n";
        Path outputFile = tempDir.resolve("output.gff3");

        InputStream originalIn = System.in;
        PrintStream originalErr = System.err;
        ByteArrayOutputStream errContent = new ByteArrayOutputStream();
        int exitCode;
        try {
            System.setIn(new ByteArrayInputStream(gff3WithFasta.getBytes(StandardCharsets.UTF_8)));
            System.setErr(new PrintStream(errContent));
            // An explicit "" for the input positional forces the stdin path, matching how an
            // absent argument is also treated (see AbstractCommand#isStdioSentinel).
            exitCode = executeValidation("validation", "", outputFile.toString());
        } finally {
            System.setIn(originalIn);
            System.setErr(originalErr);
        }

        assertEquals(0, exitCode, "Validation reading from stdin with output should succeed");
        String warnings = errContent.toString(StandardCharsets.UTF_8);
        assertTrue(
                warnings.contains("Reading from stdin") && warnings.contains("FASTA"),
                "Expected a warning about the FASTA section being omitted for stdin input: " + warnings);
        String content = Files.readString(outputFile);
        assertFalse(content.contains("##FASTA"), "FASTA section cannot be re-read from stdin: " + content);
        assertTrue(content.contains("ID=gene_RHD"), "Annotation content should still be written: " + content);
    }

    @Test
    void validation_gzippedInputWithFastaSection_preservesFastaSection() throws Exception {
        String gff3WithFasta = "##gff-version 3.1.26\n"
                + "##sequence-region BN000065.1 1 315242\n"
                + "BN000065.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;\n"
                + "##FASTA\n"
                + ">BN000065.1|gene_RHD\n"
                + "MSSKYPRSVRRCLPLWALTLEAALILLFYFFTHYDASLEDQKGLVASYQVGQDLTVMAAI\n";
        Path gff3Gz = tempDir.resolve("input.gff3.gz");
        try (GZIPOutputStream out = new GZIPOutputStream(Files.newOutputStream(gff3Gz))) {
            out.write(gff3WithFasta.getBytes(StandardCharsets.UTF_8));
        }
        Path outputFile = tempDir.resolve("output.gff3");

        int exitCode = executeValidation("validation", gff3Gz.toString(), outputFile.toString());

        assertEquals(0, exitCode, "Validation of gzipped input with output should succeed");
        String content = Files.readString(outputFile);
        assertTrue(
                content.contains("##FASTA")
                        && content.contains(">BN000065.1|gene_RHD")
                        && content.contains("MSSKYPRSVRRCLPLWALTLEAALILLFYFFTHYDASLEDQKGLVASYQVGQDLTVMAAI"),
                "The FASTA/translation section must round-trip from gzipped input, not be lost: " + content);
    }

    @Test
    void validation_gapGeneration_firesOnlyWhenOutputRequested_andRespectsMinGapLength() throws Exception {
        Path fasta = tempDir.resolve("sequence.fasta");
        Files.writeString(fasta, GAPPY_FASTA);

        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 100
                seq1\t.\tgene\t1\t8\t.\t+\t.\tID=gene1
                """);
        Path outputFile = tempDir.resolve("output.gff3");

        int exitCode =
                executeValidation("validation", "--sequence", fasta.toString(), gff3.toString(), outputFile.toString());

        assertEquals(0, exitCode, "Validation with output and a gap-worthy sequence should succeed");
        String content = Files.readString(outputFile);
        assertTrue(
                content.lines().anyMatch(l -> l.contains("\tgap\t9\t18\t")),
                "A gap feature covering the 10-base N run should have been generated: " + content);
    }

    @Test
    void validation_gapType_reachesGeneratedGapFeature() throws Exception {
        Path fasta = tempDir.resolve("sequence.fasta");
        Files.writeString(fasta, GAPPY_FASTA);

        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 100
                seq1\t.\tgene\t1\t8\t.\t+\t.\tID=gene1
                """);
        Path outputFile = tempDir.resolve("output.gff3");

        int exitCode = executeValidation(
                "validation",
                "--sequence",
                fasta.toString(),
                "--gap-type",
                "telomere",
                gff3.toString(),
                outputFile.toString());

        assertEquals(0, exitCode, "Validation with --gap-type should succeed");
        String content = Files.readString(outputFile);
        String gapLine = content.lines()
                .filter(l -> l.contains("\tgap\t9\t18\t"))
                .findFirst()
                .orElse("");
        assertTrue(gapLine.contains("gap_type=telomere"), "--gap-type should reach the generated gap: " + gapLine);
    }

    @Test
    void validation_withSequence_writesComputedTranslationToFastaSection() throws Exception {
        Path fasta = tempDir.resolve("cds.fasta");
        Files.writeString(
                fasta,
                ">seq1 | {\"description\":\"test\", \"molecule_type\":\"dna\", \"topology\":\"linear\"}\n"
                        + "ATGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTAATTTTTTT\n");

        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 100
                seq1\t.\tCDS\t1\t93\t.\t+\t0\tID=cds1
                """);
        Path outputFile = tempDir.resolve("output.gff3");

        int exitCode =
                executeValidation("validation", "--sequence", fasta.toString(), gff3.toString(), outputFile.toString());

        assertEquals(0, exitCode, "Validation with output and --sequence should succeed");
        String content = Files.readString(outputFile);
        assertTrue(
                content.contains("##FASTA")
                        && content.contains(">seq1|cds1")
                        && content.contains("MFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"),
                "The CDS translation computed by TranslationFix must be written to the output's "
                        + "##FASTA section, not silently discarded: " + content);
    }

    private int executeValidation(String... args) {
        StringWriter err = new StringWriter();
        StringWriter out = new StringWriter();
        CommandLine command = new CommandLine(new Main())
                .registerConverter(CliRulesOption.class, new RuleConverter())
                .setExecutionExceptionHandler(new ExecutionExceptionHandler());
        command.setErr(new PrintWriter(err));
        command.setOut(new PrintWriter(out));
        return command.execute(args);
    }

    @SuppressWarnings("unchecked")
    private static <T> T getPrivateField(Object target, String fieldName) throws Exception {
        Field field = target.getClass().getDeclaredField(fieldName);
        field.setAccessible(true);
        return (T) field.get(target);
    }

    @Test
    void fixesOverride_structuralOverrideWinsOverCliFixesOption() throws Exception {
        // Simulates "--fixes GAP_GENERATION:ON": the command's own structural override
        // (this command discards the fixed annotation, see run()) must still win.
        validationCommand.fixes = new CliFixesOption(Map.of("GAP_GENERATION", true));

        try (ValidationEngine engine =
                validationCommand.initValidationEngine(Map.of(), Map.of("GAP_GENERATION", false))) {
            ValidationConfig config = getPrivateField(engine, "validationConfig");
            assertFalse(
                    config.getFix("GAP_GENERATION", true),
                    "Command's structural fixOverrides must win over a CLI --fixes toggle");
        }
    }

    @Test
    void fixesOverride_cliValueAppliedWhenNoStructuralOverride() throws Exception {
        // Simulates "--fixes LOCUS_TAG_TO_UPPERCASE:OFF" with no command-level override for it.
        validationCommand.fixes = new CliFixesOption(Map.of("LOCUS_TAG_TO_UPPERCASE", false));

        try (ValidationEngine engine = validationCommand.initValidationEngine(Map.of(), Map.of())) {
            ValidationConfig config = getPrivateField(engine, "validationConfig");
            assertFalse(config.getFix("LOCUS_TAG_TO_UPPERCASE", true), "CLI --fixes toggle should apply");
        }
    }

    @Test
    void fixesOverride_cannotReenableClassDisabledFix() throws Exception {
        // PROTEIN_ID_REMOVE is @Gff3Fix(enabled = false): a class-disabled fix is filtered out
        // entirely at registration. --fixes is method-level only (mirroring --rules), so
        // "--fixes PROTEIN_ID_REMOVE:ON" cannot revive it.
        validationCommand.fixes = new CliFixesOption(Map.of("PROTEIN_ID_REMOVE", true));

        try (ValidationEngine engine = validationCommand.initValidationEngine(Map.of(), Map.of())) {
            Object registry = getPrivateField(engine, "validationRegistry");
            List<ValidatorDescriptor> fixes = (List<ValidatorDescriptor>)
                    registry.getClass().getMethod("getFixs").invoke(registry);
            assertTrue(
                    fixes.stream().noneMatch(d -> d.clazz().equals(ProteinIdRemoval.class)),
                    "ProteinIdRemoval is class-disabled by default and --fixes ON must not register it");
        }
    }

    @Test
    void fixesOverride_doesNotDisableSameNamedValidation() throws Exception {
        // ATTRIBUTES_VALUE is both a fix class name (AttributeValueFix) and a validation class name
        // (AttributesValueValidation). "--fixes ATTRIBUTES_VALUE:OFF" must not reach
        // overrideClassRules and disable the unrelated validation class.
        validationCommand.fixes = new CliFixesOption(Map.of("ATTRIBUTES_VALUE", false));

        try (ValidationEngine engine = validationCommand.initValidationEngine(Map.of(), Map.of())) {
            Object registry = getPrivateField(engine, "validationRegistry");
            List<ValidatorDescriptor> validations = (List<ValidatorDescriptor>)
                    registry.getClass().getMethod("getValidations").invoke(registry);
            assertTrue(
                    validations.stream().anyMatch(d -> d.clazz().equals(AttributesValueValidation.class)),
                    "AttributesValueValidation must remain registered; --fixes must not bleed into the validation namespace");
        }
    }

    @Test
    void fixesOverride_doesNotDisableSiblingFixMethodInSameClass() throws Exception {
        // EcNumberValueFix (class name EC_NUMBER) declares two @FixMethod rules: EC_NUMBER and
        // PRODUCT_WITH_EC_NUMBER. "--fixes EC_NUMBER:OFF" must only toggle the EC_NUMBER method
        // (via method-level fixOverrides), not disable the whole class and take
        // PRODUCT_WITH_EC_NUMBER down with it.
        validationCommand.fixes = new CliFixesOption(Map.of("EC_NUMBER", false));

        try (ValidationEngine engine = validationCommand.initValidationEngine(Map.of(), Map.of())) {
            Object registry = getPrivateField(engine, "validationRegistry");
            List<ValidatorDescriptor> fixes = (List<ValidatorDescriptor>)
                    registry.getClass().getMethod("getFixs").invoke(registry);
            assertTrue(
                    fixes.stream().anyMatch(d -> d.clazz().equals(EcNumberValueFix.class)),
                    "EcNumberValueFix must remain registered; --fixes EC_NUMBER:OFF must not disable the whole class");

            ValidationConfig config = getPrivateField(engine, "validationConfig");
            assertFalse(
                    config.getFix("EC_NUMBER", true),
                    "EC_NUMBER method itself should still be toggled off via method-level fixOverrides");
            assertTrue(
                    config.getFix("PRODUCT_WITH_EC_NUMBER", true),
                    "Sibling method PRODUCT_WITH_EC_NUMBER must not be affected by the EC_NUMBER class-name collision");
        }
    }

    // ---tests for submitted ##FASTA translations, end to end

    @Test
    void validation_withOutput_writesEachSubmittedFastaProtein() throws Exception {
        // No --sequence, so nothing is generated: the output holds the submitted proteins.
        // cds1 has a ##FASTA record and a different translation attribute; the ##FASTA protein is
        // written and the attribute only gives a warning. cds2 has only a ##FASTA record, which
        // GFF3FileReader records into TranslationState like any other, so it is written too.
        // cds3 has only a translation attribute; REMOVE_TRANSLATION_ATTRIBUTE records it and removes
        // it from the feature, so it is written as a ##FASTA record.
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 100
                ##sequence-region seq2 1 100
                ##sequence-region seq3 1 100
                seq1\t.\tCDS\t1\t93\t.\t+\t0\tID=cds1;translation=MFAKE
                seq2\t.\tCDS\t1\t93\t.\t+\t0\tID=cds2
                seq3\t.\tCDS\t1\t93\t.\t+\t0\tID=cds3;translation=MATTR
                ##FASTA
                >seq1|cds1
                MOLD
                >seq2|cds2
                MREAL
                """);
        Path outputFile = tempDir.resolve("output.gff3");

        int exitCode = executeValidation("validation", gff3.toString(), outputFile.toString());

        assertEquals(0, exitCode, "Validation with output should succeed");
        String content = Files.readString(outputFile);
        assertTrue(
                content.contains(">seq1|cds1") && content.contains("MOLD") && !content.contains("MFAKE"),
                "cds1's ##FASTA translation must win over its inline translation attribute: " + content);
        assertTrue(
                content.contains(">seq2|cds2") && content.contains("MREAL"),
                "cds2's ##FASTA translation must be written although it has no attribute: " + content);
        assertTrue(
                content.contains(">seq3|cds3") && content.contains("MATTR"),
                "cds3's translation attribute must be written as a ##FASTA record: " + content);
        assertTrue(
                content.lines().filter(line -> line.contains("\t")).noneMatch(line -> line.contains("translation=")),
                "no feature line keeps its translation attribute: " + content);
    }

    @Test
    void validation_wrongFastaWithSequence_failsReportOnlyAndWithOutput() throws Exception {
        Path fasta = writeCdsSequenceFasta(tempDir);
        Path gff3 = writeCdsGff3(tempDir, "", ">seq1|cds1\n" + WRONG_CDS_TRANSLATION + "\n");
        Path outputFile = tempDir.resolve("output.gff3");

        assertEquals(20, executeValidation("validation", "--sequence", fasta.toString(), gff3.toString()));
        assertEquals(
                20,
                executeValidation(
                        "validation", "--sequence", fasta.toString(), gff3.toString(), outputFile.toString()));
    }

    @Test
    void validation_unreadableFasta_failsValidation() throws Exception {
        Path fasta = writeCdsSequenceFasta(tempDir);
        Path gff3 = writeCdsGff3(tempDir, "", ">seq1|cds1\nMF1F\n");
        Path outputFile = tempDir.resolve("output.gff3");

        assertEquals(
                20,
                executeValidation("validation", "--sequence", fasta.toString(), gff3.toString()),
                "FASTA_SECTION_UNREADABLE reports it on a report-only run");
        assertEquals(
                20,
                executeValidation("validation", "--sequence", fasta.toString(), gff3.toString(), outputFile.toString()),
                "FASTA_SECTION_UNREADABLE reports it before the output is written");
        assertFalse(Files.exists(outputFile), "no output is written for a failed validation");
    }

    @Test
    void validation_unreadableFastaWithRuleNotAnError_failsTheRead() throws Exception {
        Path fasta = writeCdsSequenceFasta(tempDir);
        Path gff3 = writeCdsGff3(tempDir, "", ">seq1|cds1\nMF1F\n");
        Path outputFile = tempDir.resolve("output.gff3");

        for (String severity : List.of("OFF", "WARN")) {
            String rules = "FASTA_SECTION_UNREADABLE:" + severity;
            assertEquals(
                    10,
                    executeValidation("validation", "--rules", rules, "--sequence", fasta.toString(), gff3.toString()),
                    rules + " must not let an unreadable ##FASTA pass a report-only run");
            assertEquals(
                    10,
                    executeValidation(
                            "validation",
                            "--rules",
                            rules,
                            "--sequence",
                            fasta.toString(),
                            gff3.toString(),
                            outputFile.toString()),
                    rules + " must not let an unreadable ##FASTA pass a run with output");
            assertFalse(Files.exists(outputFile), rules + ": no output is written for a failed read");
        }
    }

    @Test
    void validation_fastaWithoutDirective_failsOrWarnsAndKeepsTheCds() throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                """
                ##gff-version 3
                ##sequence-region seq1 1 100
                ##sequence-region seq2 1 100
                seq1\t.\tCDS\t1\t93\t.\t+\t0\tID=cds1
                seq2\t.\tCDS\t1\t93\t.\t+\t0\tID=cds2
                >seq1|cds1
                MKFGP
                >seq2|cds2
                MSEQ
                """);
        Path outputFile = tempDir.resolve("output.gff3");

        assertEquals(
                20,
                executeValidation("validation", gff3.toString(), outputFile.toString()),
                "a missing ##FASTA line fails validation");
        assertFalse(Files.exists(outputFile), "no output is written for a failed validation");

        assertEquals(
                0,
                executeValidation(
                        "validation",
                        "--rules",
                        "GFF3_FASTA_DIRECTIVE_MISSING:WARN",
                        gff3.toString(),
                        outputFile.toString()),
                "at WARN the file passes");
        String content = Files.readString(outputFile);
        // seq2 is the annotation still being read when the first '>' line is reached.
        assertEquals(
                List.of("seq1", "seq2"),
                content.lines()
                        .filter(line -> line.contains("\tCDS\t"))
                        .map(line -> line.split("\t")[0])
                        .toList(),
                "both annotations are read, the last one too: " + content);
        assertTrue(
                content.contains("##FASTA\n>seq1|cds1\nMKFGP\n>seq2|cds2\nMSEQ"),
                "their proteins are written after a ##FASTA line: " + content);
    }

    // ---tests for warnings from end-of-file validations

    @Test
    void validation_bothRulesWarn_warningsAreCountedInTheSummary() throws Exception {
        Path gff3 = writeCdsGff3(tempDir, "", ">seq1|cds1\nMKV\n>seq9|cds1\nMKV\n>nopipeheader\nMKV\n");

        PrintStream originalErr = System.err;
        PrintStream originalOut = System.out;
        ByteArrayOutputStream captured = new ByteArrayOutputStream();
        System.setErr(new PrintStream(captured, true, StandardCharsets.UTF_8));
        // "-" writes the GFF3 to stdout and the summary to stderr.
        System.setOut(new PrintStream(new ByteArrayOutputStream(), true, StandardCharsets.UTF_8));
        try {
            int exitCode = executeValidation(
                    "validation",
                    "--rules",
                    "FASTA_TRANSLATION_WITHOUT_ANNOTATION:WARN,FASTA_TRANSLATION_HEADER_INVALID:WARN",
                    gff3.toString(),
                    "-");

            assertEquals(0, exitCode);
            String stderr = captured.toString(StandardCharsets.UTF_8);
            assertTrue(stderr.contains("The file passed validations with 2 warnings"), stderr);
        } finally {
            System.setErr(originalErr);
            System.setOut(originalOut);
        }
    }
}
