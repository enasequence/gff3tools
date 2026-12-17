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
import static org.junit.jupiter.api.Assumptions.assumeFalse;
import static org.junit.jupiter.api.Assumptions.assumeTrue;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.io.PrintWriter;
import java.io.StringWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.PosixFilePermissions;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import picocli.CommandLine;
import uk.ac.ebi.embl.gff3tools.exception.WriteException;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3Directives;

/** The exit codes {@code merge} returns, run through picocli the way {@link Main} runs it. */
class MergeCommandTest {

    @TempDir
    Path tempDir;

    private Path first;
    private Path second;
    private Path output;

    @BeforeEach
    void setUp() throws IOException {
        first = gff3("first.gff3", "##gff-version 3\nseq1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n");
        second = gff3("second.gff3", "##gff-version 3\nseq2\t.\tgene\t1\t10\t.\t+\t.\tID=g2\n");
        output = tempDir.resolve("merged.gff3");
    }

    @Test
    void validInputs_mergeAndExitSuccess() throws IOException {
        int exitCode = merge("-o", output.toString(), first.toString(), second.toString());

        assertEquals(0, exitCode);
        String merged = Files.readString(output);
        assertTrue(merged.contains("ID=g1"), merged);
        assertTrue(merged.contains("ID=g2"), merged);
    }

    @Test
    void inputDir_mergesInFileNameOrder() throws IOException {
        Path dir = Files.createDirectory(tempDir.resolve("inputs"));
        // created out of order, so the merge order comes from the sort, not from the directory listing
        for (String name : new String[] {"ERA3", "ERA1", "ERA2"}) {
            Files.writeString(
                    dir.resolve(name + ".gff3"), "##gff-version 3\nseq\t.\tgene\t1\t10\t.\t+\t.\tID=" + name + ";\n");
        }

        int exitCode = merge("-o", output.toString(), "-d", dir.toString());

        assertEquals(0, exitCode);
        assertEquals(java.util.List.of("ERA1", "ERA2", "ERA3"), featureIdsInOrder(Files.readString(output)));
    }

    @Test
    void explicitFiles_mergeInTheGivenOrder() throws IOException {
        int exitCode = merge("-o", output.toString(), second.toString(), first.toString());

        assertEquals(0, exitCode);
        String merged = Files.readString(output);
        assertTrue(merged.indexOf("ID=g2") < merged.indexOf("ID=g1"), merged);
    }

    @Test
    void gzippedInputs_mergeToTheSameOutputAsPlainInputs() throws IOException {
        String a = "##gff-version 3\nseq1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n##FASTA\n>seq1|g1\nMKV\n";
        String b = "##gff-version 3\nseq2\t.\tgene\t1\t10\t.\t+\t.\tID=g2\n##FASTA\n>seq2|g2\nMTE\n";
        Path plainOut = tempDir.resolve("plain.gff3");
        Path mixedOut = tempDir.resolve("mixed.gff3");

        int plainExit = merge(
                "-o",
                plainOut.toString(),
                gff3("a.gff3", a).toString(),
                gff3("b.gff3", b).toString());
        int mixedExit = merge(
                "-o",
                mixedOut.toString(),
                gzip("a.gff3.gz", a).toString(),
                gff3("b2.gff3", b).toString());

        assertEquals(0, plainExit);
        assertEquals(0, mixedExit);
        assertEquals(Files.readString(plainOut), Files.readString(mixedOut));
    }

    @Test
    void inputDir_includesGzippedFiles_inFileNameOrder() throws IOException {
        Path dir = Files.createDirectory(tempDir.resolve("inputs"));
        Files.writeString(dir.resolve("ERA3.gff3"), "##gff-version 3\nseq\t.\tgene\t1\t10\t.\t+\t.\tID=ERA3;\n");
        Files.writeString(dir.resolve("ERA1.gff3"), "##gff-version 3\nseq\t.\tgene\t1\t10\t.\t+\t.\tID=ERA1;\n");
        Files.copy(
                gzip("ERA2.gff3.gz", "##gff-version 3\nseq\t.\tgene\t1\t10\t.\t+\t.\tID=ERA2;\n"),
                dir.resolve("ERA2.gff3.gz"));
        Files.writeString(dir.resolve("notes.txt.gz"), "not a gff3 file");

        int exitCode = merge("-o", output.toString(), "-d", dir.toString());

        assertEquals(0, exitCode);
        assertEquals(java.util.List.of("ERA1", "ERA2", "ERA3"), featureIdsInOrder(Files.readString(output)));
    }

    @Test
    void truncatedGzipInput_exitsWithReadError() throws IOException {
        byte[] whole = Files.readAllBytes(
                gzip("whole.gff3.gz", "##gff-version 3\n" + "seq1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n".repeat(2000)));
        Path truncated = tempDir.resolve("truncated.gff3.gz");
        Files.write(truncated, java.util.Arrays.copyOf(whole, whole.length / 2));

        int exitCode = merge("-o", output.toString(), first.toString(), truncated.toString());

        assertEquals(CLIExitCode.READ_ERROR.asInt(), exitCode);
        assertFalse(Files.exists(output));
    }

    @Test
    void truncatedGzipHeader_exitsWithReadError() throws IOException {
        Path truncated = Files.write(tempDir.resolve("truncated.gff3.gz"), new byte[] {0x1f, (byte) 0x8b});

        int exitCode = merge("-o", output.toString(), first.toString(), truncated.toString());

        assertEquals(CLIExitCode.READ_ERROR.asInt(), exitCode);
        assertFalse(Files.exists(output));
    }

    @Test
    void inputWithoutVersionHeader_exitsWithReadError() throws IOException {
        Path noHeader = gff3("no-header.gff3", "seq3\t.\tgene\t1\t10\t.\t+\t.\tID=g3\n");

        int exitCode = merge("-o", output.toString(), first.toString(), noHeader.toString());

        assertEquals(CLIExitCode.READ_ERROR.asInt(), exitCode);
        assertFalse(Files.exists(output), "no output is written for a bad input");
    }

    @ParameterizedTest
    @ValueSource(strings = {"##gff-version 9.9.9", "##gff-version 2", "##gff-version v3", "##gff-version"})
    void inputWithAnyGffVersionValue_isMerged_underOurOwnHeader(String versionLine) throws IOException {
        Path other = gff3("other.gff3", versionLine + "\nseq3\t.\tgene\t1\t10\t.\t+\t.\tID=g3\n");

        int exitCode = merge("-o", output.toString(), first.toString(), other.toString());

        assertEquals(0, exitCode);
        String merged = Files.readString(output);
        assertTrue(merged.startsWith(GFF3Directives.VERSION_LINE), merged);
        assertFalse(merged.contains(versionLine + "\n"), "the input's own version line is dropped: " + merged);
        assertTrue(merged.contains("ID=g1"), merged);
        assertTrue(merged.contains("ID=g3"), merged);
    }

    @Test
    void unreadableInput_exitsWithReadError() throws IOException {
        Files.setPosixFilePermissions(second, PosixFilePermissions.fromString("---------"));
        try {
            assumeFalse(Files.isReadable(second), "the file is still readable (e.g. running as root)");

            int exitCode = merge("-o", output.toString(), first.toString(), second.toString());

            assertEquals(CLIExitCode.READ_ERROR.asInt(), exitCode);
        } finally {
            Files.setPosixFilePermissions(second, PosixFilePermissions.fromString("rw-r--r--"));
        }
    }

    @Test
    void missingInput_exitsWithNonExistentFile() {
        Path missing = tempDir.resolve("missing.gff3");

        int exitCode = merge("-o", output.toString(), first.toString(), missing.toString());

        assertEquals(CLIExitCode.NON_EXISTENT_FILE.asInt(), exitCode);
    }

    @Test
    void inputIsADirectory_exitsWithUsageError() throws IOException {
        Path directory = Files.createDirectory(tempDir.resolve("dir.gff3"));

        int exitCode = merge("-o", output.toString(), first.toString(), directory.toString());

        assertEquals(CLIExitCode.USAGE.asInt(), exitCode);
    }

    @Test
    void outputDirectoryMissing_exitsWithWriteError() {
        Path unwritable = tempDir.resolve("no-such-dir").resolve("merged.gff3");

        int exitCode = merge("-o", unwritable.toString(), first.toString(), second.toString());

        assertEquals(CLIExitCode.WRITE_ERROR.asInt(), exitCode);
    }

    @Test
    void outputFile_getsTheSamePermissionsAsAnyNewFile() throws IOException {
        assumeTrue(Files.getFileStore(tempDir).supportsFileAttributeView("posix"), "POSIX permissions only");
        // a file created the normal way gets 666 minus the umask, whatever the umask is
        Path reference = Files.createFile(tempDir.resolve("reference.txt"));

        int exitCode = merge("-o", output.toString(), first.toString(), second.toString());

        assertEquals(0, exitCode);
        assertEquals(
                PosixFilePermissions.toString(Files.getPosixFilePermissions(reference)),
                PosixFilePermissions.toString(Files.getPosixFilePermissions(output)),
                "output must follow the umask, not Files.createTempFile's rw-------");
    }

    @Test
    void tempFile_isAHiddenTmpFileNextToTheOutput() {
        Path temp = MergeCommand.createTempFile(output);

        assertEquals(output.toAbsolutePath().getParent(), temp.getParent(), "same directory, so the move is a rename");
        assertTrue(temp.getFileName().toString().startsWith(".merged.gff3."), temp.toString());
        assertTrue(temp.getFileName().toString().endsWith(".tmp"), "never picked up by --input-dir (*.gff3)");
        assertNotEquals(temp, MergeCommand.createTempFile(output), "each run gets its own name");
    }

    @Test
    void tempFile_forARelativeOutput_isInTheCurrentDirectory() {
        Path temp = MergeCommand.createTempFile(Path.of("merged.gff3"));

        assertEquals(Path.of("").toAbsolutePath(), temp.getParent());
    }

    @Test
    void noTempFileIsLeftNextToTheOutput_afterSuccessOrFailure() throws IOException {
        Path outDir = Files.createDirectory(tempDir.resolve("out"));
        Path out = outDir.resolve("merged.gff3");
        Path noHeader = gff3("no-header.gff3", "seq3\t.\tgene\t1\t10\t.\t+\t.\tID=g3\n");

        assertEquals(0, merge("-o", out.toString(), first.toString(), second.toString()));
        assertEquals(
                CLIExitCode.READ_ERROR.asInt(), merge("-o", out.toString(), first.toString(), noHeader.toString()));

        try (var files = Files.list(outDir)) {
            assertEquals(java.util.List.of(out), files.toList(), "only the output, no .tmp left behind");
        }
    }

    @Test
    void failedMerge_keepsThePreviousOutput() throws IOException {
        Files.writeString(output, "previous output\n");
        Path noHeader = gff3("no-header.gff3", "seq3\t.\tgene\t1\t10\t.\t+\t.\tID=g3\n");

        int exitCode = merge("-o", output.toString(), first.toString(), noHeader.toString());

        assertEquals(CLIExitCode.READ_ERROR.asInt(), exitCode);
        assertEquals("previous output\n", Files.readString(output));
    }

    // --- input format: only .gff3 and .gff3.gz files, checked before anything is read ---

    @Test
    void zipInput_exitsWithUsageError_beforeItIsRead() throws IOException {
        // valid GFF3 content: the .zip name alone is rejected, so nothing is opened or written
        Path zip = gff3("ERZ1.zip", "##gff-version 3\nseq1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n");

        int exitCode = merge("-o", output.toString(), zip.toString(), first.toString());

        assertEquals(CLIExitCode.USAGE.asInt(), exitCode);
        assertFalse(Files.exists(output));
    }

    @Test
    void singleZipInput_exitsWithTheFormatError_notTheSingleInputError() throws IOException {
        Path zip = gff3("ERZ1.zip", "PK\u0003\u0004 not a gff3 file");

        assertEquals(CLIExitCode.USAGE.asInt(), merge("-o", output.toString(), zip.toString()));
        assertFalse(Files.exists(output));
    }

    @Test
    void inputWithoutAGff3Extension_exitsWithUsageError() throws IOException {
        Path txt = gff3("annotations.txt", "##gff-version 3\nseq1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n");
        Path noExtension = gff3("annotations", "##gff-version 3\nseq1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n");

        assertEquals(CLIExitCode.USAGE.asInt(), merge("-o", output.toString(), txt.toString(), first.toString()));
        assertEquals(
                CLIExitCode.USAGE.asInt(), merge("-o", output.toString(), noExtension.toString(), first.toString()));
        assertFalse(Files.exists(output));
    }

    // --- output format: only a .gff3 or .txt file, or - (stdout), checked before any input is read ---

    @Test
    void outputNotGff3OrTxt_exitsWithUsageError() {
        for (String name : new String[] {"merged.zip", "merged.gff3.gz", "merged.txt.gz", "merged.tsv", "merged"}) {
            Path badOutput = tempDir.resolve(name);

            assertEquals(
                    CLIExitCode.USAGE.asInt(),
                    merge("-o", badOutput.toString(), first.toString(), second.toString()),
                    name);
            assertFalse(Files.exists(badOutput), name);
        }
    }

    @Test
    void txtOutput_isWrittenAsGff3() throws IOException {
        Path txtOutput = tempDir.resolve("merged.txt");

        assertEquals(0, merge("-o", txtOutput.toString(), first.toString(), second.toString()));
        String merged = Files.readString(txtOutput);
        assertTrue(merged.contains("ID=g1"), merged);
        assertTrue(merged.contains("ID=g2"), merged);
    }

    @Test
    void badOutput_isReportedBeforeAMissingInput() {
        Path missing = tempDir.resolve("missing.gff3");

        int exitCode = merge("-o", tempDir.resolve("merged.zip").toString(), missing.toString(), first.toString());

        assertEquals(CLIExitCode.USAGE.asInt(), exitCode);
    }

    @Test
    void dashOutput_writesToStdout() {
        PrintStream originalOut = System.out;
        ByteArrayOutputStream captured = new ByteArrayOutputStream();
        System.setOut(new PrintStream(captured, true, StandardCharsets.UTF_8));
        int exitCode;
        try {
            exitCode = merge("-o", "-", first.toString(), second.toString());
        } finally {
            System.setOut(originalOut);
        }

        assertEquals(0, exitCode);
        String merged = captured.toString(StandardCharsets.UTF_8);
        assertTrue(merged.contains("ID=g1"), merged);
        assertTrue(merged.contains("ID=g2"), merged);
    }

    @Test
    void dashOutput_whenStdoutFails_exitsWithWriteError() {
        // A PrintStream swallows IOExceptions (e.g. disk full, closed pipe) and only sets its error flag.
        OutputStream failing = new OutputStream() {
            @Override
            public void write(int b) throws IOException {
                throw new IOException("No space left on device");
            }
        };
        PrintStream originalOut = System.out;
        System.setOut(new PrintStream(failing, true, StandardCharsets.UTF_8));
        int exitCode;
        try {
            exitCode = merge("-o", "-", first.toString(), second.toString());
        } finally {
            System.setOut(originalOut);
        }

        assertEquals(CLIExitCode.WRITE_ERROR.asInt(), exitCode);
    }

    @Test
    void dashOutput_whenStdoutFails_reportsThatTheOutputIsIncomplete() {
        OutputStream failing = new OutputStream() {
            @Override
            public void write(int b) throws IOException {
                throw new IOException("No space left on device");
            }
        };
        MergeCommand command = new MergeCommand();
        command.outputPath = Path.of("-");
        command.inputPaths = List.of(first, second);

        PrintStream originalOut = System.out;
        System.setOut(new PrintStream(failing, true, StandardCharsets.UTF_8));
        RuntimeException thrown;
        try {
            thrown = assertThrows(RuntimeException.class, command::run);
        } finally {
            System.setOut(originalOut);
        }

        WriteException cause = assertInstanceOf(WriteException.class, thrown.getCause());
        assertEquals(MergeCommand.STDOUT_WRITE_FAILED, cause.getMessage());
    }

    // --- number of GFF3 files: merging needs at least two ---

    @Test
    void singleInput_exitsWithUsageError() {
        int exitCode = merge("-o", output.toString(), first.toString());

        assertEquals(CLIExitCode.USAGE.asInt(), exitCode);
        assertFalse(Files.exists(output));
    }

    @Test
    void singleGzippedInput_exitsWithUsageError() throws IOException {
        int exitCode =
                merge("-o", output.toString(), gzip("only.gff3.gz", doc("G1")).toString());

        assertEquals(CLIExitCode.USAGE.asInt(), exitCode);
        assertFalse(Files.exists(output));
    }

    @Test
    void inputDirWithOneFile_exitsWithUsageError() throws IOException {
        Path dir = Files.createDirectory(tempDir.resolve("one"));
        Files.copy(first, dir.resolve("only.gff3"));

        int exitCode = merge("-o", output.toString(), "-d", dir.toString());

        assertEquals(CLIExitCode.USAGE.asInt(), exitCode);
        assertFalse(Files.exists(output));
    }

    @Test
    void inputDirWithNoGff3Files_exitsWithUsageError() throws IOException {
        Path dir = Files.createDirectory(tempDir.resolve("empty"));
        Files.writeString(dir.resolve("notes.txt"), "not a gff3 file");

        int exitCode = merge("-o", output.toString(), "-d", dir.toString());

        assertEquals(CLIExitCode.USAGE.asInt(), exitCode);
        assertFalse(Files.exists(output));
    }

    @Test
    void inputDirAndFiles_exitsWithUsageError() {
        int exitCode = merge("-o", output.toString(), "-d", tempDir.toString(), first.toString(), second.toString());

        assertEquals(CLIExitCode.USAGE.asInt(), exitCode);
    }

    @Test
    void inputDirMissing_exitsWithUsageError() {
        int exitCode =
                merge("-o", output.toString(), "-d", tempDir.resolve("nope").toString());

        assertEquals(CLIExitCode.USAGE.asInt(), exitCode);
    }

    private static java.util.List<String> featureIdsInOrder(String gff3) {
        return gff3.lines()
                .filter(line -> line.contains("ID="))
                .map(line -> line.substring(line.indexOf("ID=") + 3).replace(";", ""))
                .toList();
    }

    private Path gff3(String name, String content) throws IOException {
        Path path = tempDir.resolve(name);
        Files.writeString(path, content);
        return path;
    }

    /** A GFF3 file with one feature {@code ID=<id>} and one FASTA record {@code ><id>}. */
    private static String doc(String id) {
        return "##gff-version 3\nseq\t.\tgene\t1\t10\t.\t+\t.\tID=" + id + ";\n##FASTA\n>" + id + "\nMKV\n";
    }

    private Path gzip(String name, String content) throws IOException {
        Path path = tempDir.resolve(name);
        try (java.io.OutputStream out = new java.util.zip.GZIPOutputStream(Files.newOutputStream(path))) {
            out.write(content.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        return path;
    }

    private static int merge(String... args) {
        String[] command = new String[args.length + 1];
        command[0] = "merge";
        System.arraycopy(args, 0, command, 1, args.length);

        CommandLine commandLine = new CommandLine(new Main())
                .registerConverter(CliRulesOption.class, new RuleConverter())
                .registerConverter(CliFixesOption.class, new FixesConverter())
                .setExecutionExceptionHandler(new ExecutionExceptionHandler());
        commandLine.setErr(new PrintWriter(new StringWriter()));
        commandLine.setOut(new PrintWriter(new StringWriter()));
        return commandLine.execute(command);
    }
}
