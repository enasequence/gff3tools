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
import static uk.ac.ebi.embl.gff3tools.TestUtils.fastaRecordsOf;
import static uk.ac.ebi.embl.gff3tools.TestUtils.writeCdsGff3;

import java.io.PrintWriter;
import java.io.StringWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.MethodSource;
import picocli.CommandLine;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3Header;

class TranslationCommandTest {

    @TempDir
    Path tempDir;

    /**
     * Creates a FASTA file with JSON headers for sequence lookup.
     * The sequence contains a CDS region at positions 1-93
     * which translates to a 30 amino acid protein (ATG=M, TTT=F, TAA=stop).
     */
    private Path createFastaFile(String seqId) throws Exception {
        Path fasta = tempDir.resolve("sequence.fasta");
        Files.writeString(
                fasta,
                ">%s | {\"description\":\"test\", \"molecule_type\":\"dna\", \"topology\":\"linear\"}\n"
                                .formatted(seqId)
                        + "ATGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTAATTTTTTT\n");
        return fasta;
    }

    /**
     * Creates a plain sequence file (raw nucleotide, no header).
     */
    private Path createPlainSequenceFile(String filename) throws Exception {
        Path seq = tempDir.resolve(filename);
        Files.writeString(
                seq,
                "ATGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTAATTTTTTT\n");
        return seq;
    }

    /**
     * Creates a minimal GFF3 file with CDS features for the given seqIds.
     * Each seqId gets one CDS at positions 1-93 on the + strand.
     */
    private Path createGff3File(String... seqIds) throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        StringBuilder sb = new StringBuilder("##gff-version 3\n");
        for (String seqId : seqIds) {
            sb.append("##sequence-region %s 1 100\n".formatted(seqId));
        }
        int cdsNum = 1;
        for (String seqId : seqIds) {
            sb.append("%s\t.\tCDS\t1\t93\t.\t+\t0\tID=cds%d\n".formatted(seqId, cdsNum++));
        }
        Files.writeString(gff3, sb.toString());
        return gff3;
    }

    private int executeTranslate(String... args) {
        StringWriter err = new StringWriter();
        StringWriter out = new StringWriter();
        CommandLine command = new CommandLine(new Main())
                .registerConverter(CliRulesOption.class, new RuleConverter())
                .setExecutionExceptionHandler(new ExecutionExceptionHandler());
        command.setErr(new PrintWriter(err));
        command.setOut(new PrintWriter(out));
        return command.execute(args);
    }

    // --- gff3-fasta mode tests ---

    @Test
    void gff3FastaMode_createsOutputWithFastaSection() throws Exception {
        Path fasta = createFastaFile("seq1");
        Path gff3 = createGff3File("seq1");
        Path output = tempDir.resolve("output.gff3");

        int exitCode = executeTranslate(
                "translate",
                "--sequence",
                fasta.toString(),
                "--translation-mode",
                "gff3-fasta",
                "-o",
                output.toString(),
                gff3.toString());

        assertEquals(0, exitCode, "Expected success exit code");
        assertTrue(Files.exists(output), "Output file should be created");

        String content = Files.readString(output);
        assertTrue(content.contains("##gff-version"), "Output should contain GFF3 header");
        assertTrue(content.contains("##FASTA"), "Output should contain ##FASTA section");
        // Translation attributes should be stripped from features
        assertFalse(
                content.contains("translation="), "Features should not have translation attribute in gff3-fasta mode");
    }

    @ParameterizedTest
    @MethodSource("submittedInsdcLines")
    void gff3FastaMode_hasOneCurrentInsdcLine_andKeepsSubmittedVersion(String submittedInsdcLines) throws Exception {
        Path fasta = createFastaFile("seq1");
        Path gff3 = createGff3File("seq1");
        Files.writeString(
                gff3,
                Files.readString(gff3).replaceFirst("##gff-version 3\n", "##gff-version 3\n" + submittedInsdcLines));
        Path output = tempDir.resolve("output.gff3");

        int exitCode = executeTranslate(
                "translate",
                "--sequence",
                fasta.toString(),
                "--translation-mode",
                "gff3-fasta",
                "-o",
                output.toString(),
                gff3.toString());

        assertEquals(0, exitCode);
        String content = Files.readString(output);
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
    void gff3FastaMode_isDefault() throws Exception {
        Path fasta = createFastaFile("seq1");
        Path gff3 = createGff3File("seq1");
        Path output = tempDir.resolve("output.gff3");

        // No --translation-mode specified
        int exitCode =
                executeTranslate("translate", "--sequence", fasta.toString(), "-o", output.toString(), gff3.toString());

        assertEquals(0, exitCode, "Expected success exit code");
        assertTrue(Files.exists(output), "Output file should be created");

        String content = Files.readString(output);
        assertTrue(content.contains("##FASTA"), "Default mode should be gff3-fasta");
    }

    @Test
    void gff3FastaMode_defaultOutputPath() throws Exception {
        Path fasta = createFastaFile("seq1");
        Path gff3 = createGff3File("seq1");
        // No -o specified, should default to <stem>.translated.gff3
        Path expectedOutput = tempDir.resolve("input.translated.gff3");

        int exitCode = executeTranslate("translate", "--sequence", fasta.toString(), gff3.toString());

        assertEquals(0, exitCode, "Expected success exit code");
        assertTrue(Files.exists(expectedOutput), "Default output file should be created at " + expectedOutput);
    }

    // --- fasta mode tests ---

    @Test
    void fastaMode_createsTranslationFasta() throws Exception {
        Path fasta = createFastaFile("seq1");
        Path gff3 = createGff3File("seq1");
        Path output = tempDir.resolve("translations.fasta");

        int exitCode = executeTranslate(
                "translate",
                "--sequence",
                fasta.toString(),
                "--translation-mode",
                "fasta",
                "-o",
                output.toString(),
                gff3.toString());

        assertEquals(0, exitCode, "Expected success exit code");
        assertTrue(Files.exists(output), "Translation FASTA output should be created");

        String content = Files.readString(output);
        // Should contain FASTA-formatted translation
        assertTrue(content.contains(">"), "Output should contain FASTA header");
        assertFalse(content.contains("##gff-version"), "FASTA output should not contain GFF3 directives");
    }

    @Test
    void fastaMode_defaultOutputPath() throws Exception {
        Path fasta = createFastaFile("seq1");
        Path gff3 = createGff3File("seq1");
        Path expectedOutput = tempDir.resolve("input.translation.fasta");

        int exitCode = executeTranslate(
                "translate", "--sequence", fasta.toString(), "--translation-mode", "fasta", gff3.toString());

        assertEquals(0, exitCode, "Expected success exit code");
        assertTrue(Files.exists(expectedOutput), "Default fasta output file should be created at " + expectedOutput);
    }

    // --- attribute mode tests ---

    @Test
    void attributeMode_doesNotCreateOutputFile() throws Exception {
        Path fasta = createFastaFile("seq1");
        Path gff3 = createGff3File("seq1");

        int exitCode = executeTranslate(
                "translate", "--sequence", fasta.toString(), "--translation-mode", "attribute", gff3.toString());

        assertEquals(0, exitCode, "Expected success exit code");
        // No output file should be created for attribute mode
        assertFalse(Files.exists(tempDir.resolve("input.translated.gff3")));
        assertFalse(Files.exists(tempDir.resolve("input.translation.fasta")));
    }

    // --- format detection tests ---

    @Test
    void formatDetection_fastaExtension() throws Exception {
        Path fasta = createFastaFile("seq1");
        Path gff3 = createGff3File("seq1");
        Path output = tempDir.resolve("output.gff3");

        // .fasta extension should be auto-detected
        int exitCode =
                executeTranslate("translate", "--sequence", fasta.toString(), "-o", output.toString(), gff3.toString());

        assertEquals(0, exitCode, "Expected success exit code");
        assertTrue(Files.exists(output));
    }

    @Test
    void formatDetection_faExtension() throws Exception {
        // Create a .fa file (alias for FASTA)
        Path fa = tempDir.resolve("sequence.fa");
        Files.writeString(
                fa,
                ">seq1 | {\"description\":\"test\", \"molecule_type\":\"dna\", \"topology\":\"linear\"}\n"
                        + "ATGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTAATTTTTTT\n");
        Path gff3 = createGff3File("seq1");
        Path output = tempDir.resolve("output.gff3");

        int exitCode =
                executeTranslate("translate", "--sequence", fa.toString(), "-o", output.toString(), gff3.toString());

        assertEquals(0, exitCode, "Expected success exit code for .fa extension");
    }

    @Test
    void formatDetection_plainSequence() throws Exception {
        Path seq = createPlainSequenceFile("sequence.seq");
        Path gff3 = createGff3File("seq1");
        Path output = tempDir.resolve("output.gff3");

        // .seq extension should be detected as plain
        int exitCode =
                executeTranslate("translate", "--sequence", seq.toString(), "-o", output.toString(), gff3.toString());

        assertEquals(0, exitCode, "Expected success exit code for plain sequence");
        assertTrue(Files.exists(output));
    }

    @Test
    void formatDetection_explicitOverride() throws Exception {
        // Create a file with non-standard extension but explicit format
        Path seq = tempDir.resolve("sequence.dat");
        Files.writeString(
                seq,
                "ATGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTAATTTTTTT\n");
        Path gff3 = createGff3File("seq1");
        Path output = tempDir.resolve("output.gff3");

        int exitCode = executeTranslate(
                "translate",
                "--sequence",
                seq.toString(),
                "--sequence-format",
                "plain",
                "-o",
                output.toString(),
                gff3.toString());

        assertEquals(0, exitCode, "Expected success with explicit format override");
    }

    @Test
    void formatDetection_unknownExtension_fails() throws Exception {
        Path unknown = tempDir.resolve("sequence.xyz");
        Files.writeString(unknown, "ATGAAATAA\n");
        Path gff3 = createGff3File("seq1");

        int exitCode = executeTranslate("translate", "--sequence", unknown.toString(), gff3.toString());

        assertNotEquals(0, exitCode, "Should fail for unrecognized extension");
    }

    // --- multiple sequence sources ---

    @Test
    void multipleSequences_multiplePlainWithKeys() throws Exception {
        Path seq1 = createPlainSequenceFile("chr1.seq");
        Path seq2 = createPlainSequenceFile("chr2.seq");
        Path gff3 = createGff3File("chr1", "chr2");
        Path output = tempDir.resolve("output.gff3");

        int exitCode = executeTranslate(
                "translate",
                "--sequence",
                "chr1:" + seq1,
                "--sequence",
                "chr2:" + seq2,
                "-o",
                output.toString(),
                gff3.toString());

        assertEquals(0, exitCode, "Expected success with multiple keyed plain sequences");
        assertTrue(Files.exists(output));

        String content = Files.readString(output);
        assertTrue(content.contains("##FASTA"), "Output should contain ##FASTA section");
    }

    @Test
    void multipleSequences_fastaAndPlainMixed() throws Exception {
        // Create a FASTA with seq1
        Path fasta = createFastaFile("seq1");
        // Create a plain sequence for seq2
        Path seq2 = createPlainSequenceFile("seq2.seq");
        Path gff3 = createGff3File("seq1", "seq2");
        Path output = tempDir.resolve("output.gff3");

        int exitCode = executeTranslate(
                "translate",
                "--sequence",
                fasta.toString(),
                "--sequence",
                "seq2:" + seq2,
                "-o",
                output.toString(),
                gff3.toString());

        assertEquals(0, exitCode, "Expected success with mixed FASTA + plain sequence");
        assertTrue(Files.exists(output));

        String content = Files.readString(output);
        assertTrue(content.contains("##FASTA"), "Output should contain ##FASTA section");
    }

    @Test
    void multipleSequences_keyedPlain_noMatch_fails() throws Exception {
        // Plain sequence keyed to "chr1" but GFF3 references "chrX"
        Path seq = createPlainSequenceFile("chr1.seq");
        Path gff3 = createGff3File("chrX");

        int exitCode = executeTranslate(
                "translate", "--sequence", "chr1:" + seq, "--translation-mode", "attribute", gff3.toString());

        // Translation should fail because no source matches "chrX"
        assertNotEquals(0, exitCode, "Should fail when keyed sequence doesn't match GFF3 seqId");
    }

    @Test
    void multipleSequences_plainWithoutKey_matchesAnySeqId() throws Exception {
        // Plain sequence without key should match any seqId (backward compatible)
        Path seq = createPlainSequenceFile("sequence.seq");
        Path gff3 = createGff3File("anySeqId");
        Path output = tempDir.resolve("output.gff3");

        int exitCode =
                executeTranslate("translate", "--sequence", seq.toString(), "-o", output.toString(), gff3.toString());

        assertEquals(0, exitCode, "Plain sequence without key should match any seqId");
        assertTrue(Files.exists(output));
    }

    // --- error cases ---

    @Test
    void missingSequenceOption_fails() throws Exception {
        Path gff3 = createGff3File("seq1");

        int exitCode = executeTranslate("translate", gff3.toString());

        assertNotEquals(0, exitCode, "Should fail when --sequence is not provided");
    }

    @Test
    void nonExistentSequenceFile_fails() throws Exception {
        Path gff3 = createGff3File("seq1");

        int exitCode = executeTranslate("translate", "--sequence", "/tmp/nonexistent.fasta", gff3.toString());

        assertNotEquals(0, exitCode, "Should fail for non-existent sequence file");
    }

    // ---tests for submitted ##FASTA translations

    @Test
    void submittedFastaWrong_failsTheComparisonAndWritesNothing() throws Exception {
        Path fasta = createFastaFile("seq1");
        Path gff3 = writeCdsGff3(tempDir, "", ">seq1|cds1\n" + WRONG_CDS_TRANSLATION + "\n");
        Path output = tempDir.resolve("output.gff3");

        int exitCode =
                executeTranslate("translate", "--sequence", fasta.toString(), "-o", output.toString(), gff3.toString());

        assertEquals(CLIExitCode.VALIDATION_ERROR.asInt(), exitCode, "TRANSLATION_COMPARISON fails");
        assertFalse(Files.exists(output));
    }

    @Test
    void exceptionCds_keepsTheSubmittedTranslation_inGff3AndFastaModes() throws Exception {
        Path fasta = createFastaFile("seq1");
        Path gff3 =
                writeCdsGff3(tempDir, ";exception=ribosomal slippage", ">seq1|cds1\n" + WRONG_CDS_TRANSLATION + "\n");
        Path gff3Output = tempDir.resolve("output.gff3");
        Path fastaOutput = tempDir.resolve("output.fasta");

        int gff3ExitCode = executeTranslate(
                "translate", "--sequence", fasta.toString(), "-o", gff3Output.toString(), gff3.toString());
        int fastaExitCode = executeTranslate(
                "translate",
                "--sequence",
                fasta.toString(),
                "--translation-mode",
                "fasta",
                "-o",
                fastaOutput.toString(),
                gff3.toString());

        assertEquals(0, gff3ExitCode);
        assertEquals(Map.of("seq1|cds1", WRONG_CDS_TRANSLATION), fastaRecordsOf(Files.readString(gff3Output)));
        assertEquals(0, fastaExitCode);
        assertEquals(
                ">seq1|cds1\n" + WRONG_CDS_TRANSLATION,
                Files.readString(fastaOutput).trim());
    }
}
