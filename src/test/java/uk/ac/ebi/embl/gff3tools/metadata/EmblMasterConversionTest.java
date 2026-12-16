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

import java.io.PrintWriter;
import java.io.StringWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.TimeZone;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import picocli.CommandLine;
import uk.ac.ebi.embl.gff3tools.cli.Main;

/** GFF3 -> EMBL conversions with a real {@code master.embl}, parsed as the CLI does. */
class EmblMasterConversionTest {

    private static final String GFF3 =
            """
            ##gff-version 3
            ##sequence-region seq1 1 100
            seq1\t.\tgene\t1\t50\t.\t+\t.\tID=gene1
            """;

    @TempDir
    Path tempDir;

    private String convert(Path master, String... extraArgs) throws Exception {
        Path gff3 = tempDir.resolve("in.gff3");
        Files.writeString(gff3, GFF3);
        Path out = tempDir.resolve("out-" + System.nanoTime() + ".embl");
        List<String> args = new ArrayList<>(List.of("conversion", "-m", master.toString()));
        args.addAll(List.of(extraArgs));
        args.add(gff3.toString());
        args.add(out.toString());
        CommandLine command = new CommandLine(new Main());
        StringWriter err = new StringWriter();
        command.setErr(new PrintWriter(err));
        int exitCode = command.execute(args.toArray(String[]::new));
        assertEquals(0, exitCode, "conversion failed: " + err);
        return Files.readString(out);
    }

    private static String idLine(String embl) {
        return embl.lines().filter(l -> l.startsWith("ID   ")).findFirst().orElseThrow();
    }

    @Test
    void idLineLengthComesFromSequenceRegionNotSetMasterContigCount() throws Exception {
        // master.embl ID line: "CAXMMS010000000; SV 01; linear; genomic DNA; SET; INV; 63 SQ."
        String embl = convert(EmblMasterExtractionContractTest.MASTER_EMBL);
        String id = idLine(embl);
        assertTrue(id.endsWith("; 100 BP."), id);
        assertFalse(id.contains("63"), id);
    }

    @Test
    void idLineLengthWithAttachedSequenceMatchesSequenceRegion() throws Exception {
        Path fasta = tempDir.resolve("seq.fasta");
        Files.writeString(
                fasta,
                ">seq1 | {\"description\":\"test\", \"molecule_type\":\"genomic DNA\", \"topology\":\"linear\"}\n"
                        + "ACGT".repeat(25) + "\n");
        String id = idLine(convert(EmblMasterExtractionContractTest.MASTER_EMBL, "--sequence", fasta.toString()));
        assertTrue(id.endsWith("; 100 BP."), id);
    }

    @Test
    void dtLinesRoundTripUnderPositiveOffsetDefaultZone() throws Exception {
        TimeZone original = TimeZone.getDefault();
        try {
            TimeZone.setDefault(TimeZone.getTimeZone("Pacific/Kiritimati")); // UTC+14
            String embl = convert(EmblMasterExtractionContractTest.MASTER_EMBL);
            assertTrue(embl.contains("DT   29-JUN-2024 (Rel. 144, Created)\n"), embl);
            assertTrue(embl.contains("DT   30-JUN-2024 (Rel. 144, Last updated, Version 1)\n"), embl);
        } finally {
            TimeZone.setDefault(original);
        }
    }

    @Test
    void sequenceSpecificMasterDrLinesAreNotPropagated() throws Exception {
        Path master = tempDir.resolve("master.embl");
        Files.writeString(
                master,
                EmblMasterExtractionContractTest.masterWithExtraDrLines(
                        "DR   MD5; 0123456789abcdef0123456789abcdef.",
                        "DR   ENA-CON; OZ077731.",
                        "DR   ENA; ERR1234567."));
        String embl = convert(master);
        List<String> dr = embl.lines().filter(l -> l.startsWith("DR   ")).toList();
        assertEquals(
                List.of(
                        "DR   ENA; CAXMMS010000000; SET.",
                        "DR   ENA; CAXMMS000000000; SET.",
                        "DR   BioSample; SAMEA4599121.",
                        "DR   ENA; ERR1234567."),
                dr);
    }

    @Test
    void idLineLengthFallsBackToSequenceRegionForEveryMasterDataClass() throws Exception {
        for (String dataClass : List.of("WGS", "STD", "CON")) {
            Path master = tempDir.resolve("master-" + dataClass + ".embl");
            Files.writeString(
                    master,
                    Files.readString(EmblMasterExtractionContractTest.MASTER_EMBL)
                            .replace("; SET;", "; " + dataClass + ";"));
            String id = idLine(convert(master));
            assertTrue(id.endsWith("; 100 BP."), dataClass + ": " + id);
        }
    }
}
