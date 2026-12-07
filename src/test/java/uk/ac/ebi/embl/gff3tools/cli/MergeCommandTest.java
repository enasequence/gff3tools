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

import java.io.IOException;
import java.io.PrintWriter;
import java.io.StringWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.PosixFilePermissions;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import picocli.CommandLine;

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
    void inputWithoutVersionHeader_exitsWithReadError() throws IOException {
        Path noHeader = gff3("no-header.gff3", "seq3\t.\tgene\t1\t10\t.\t+\t.\tID=g3\n");

        int exitCode = merge("-o", output.toString(), first.toString(), noHeader.toString());

        assertEquals(CLIExitCode.READ_ERROR.asInt(), exitCode);
        assertFalse(Files.exists(output), "no output is written for a bad input");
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

    @Test
    void singleInput_exitsWithUsageError() {
        int exitCode = merge("-o", output.toString(), first.toString());

        assertEquals(CLIExitCode.USAGE.asInt(), exitCode);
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
