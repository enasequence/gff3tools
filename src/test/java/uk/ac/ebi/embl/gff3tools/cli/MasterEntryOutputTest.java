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

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import java.io.PrintWriter;
import java.io.StringWriter;
import java.net.URISyntaxException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import picocli.CommandLine;

/**
 * {@code --output-master-entry}: EMBL to GFF3 conversion writing a master entry JSON as a
 * by-product. The fixtures are public INSDC records as served by ENA (A00001: EP patent;
 * HE820743: submission plus thesis).
 */
class MasterEntryOutputTest {

    private static final ObjectMapper MAPPER = new ObjectMapper();

    @TempDir
    Path tempDir;

    private int run(String... args) {
        CommandLine command = new CommandLine(new Main())
                .registerConverter(CliRulesOption.class, new RuleConverter())
                .setExecutionExceptionHandler(new ExecutionExceptionHandler());
        command.setErr(new PrintWriter(new StringWriter()));
        command.setOut(new PrintWriter(new StringWriter()));
        return command.execute(args);
    }

    private JsonNode generate(String fixture) throws Exception {
        Path master = tempDir.resolve(fixture + ".master.json");
        int exitCode = run(
                "conversion",
                "-f",
                "embl",
                "-t",
                "gff3",
                "--output-master-entry",
                master.toString(),
                resource("master_output/" + fixture + ".embl").toString(),
                tempDir.resolve(fixture + ".gff3").toString());
        assertEquals(0, exitCode, "conversion failed");
        return MAPPER.readTree(master.toFile());
    }

    @Test
    void setContigCountIsNotASequenceLength() throws Exception {
        JsonNode master = generate("CBIHLC010000000");
        assertEquals(2, master.get("version").asInt());
        assertEquals(1, master.get("sequenceVersion").asInt());
        assertFalse(master.has("sequenceLength"));
    }

    @Test
    void entryVersionAndSequenceVersionAreKeptApart() throws Exception {
        // ID line "SV 1", DT line "Version 4"
        JsonNode master = generate("A00001.1");
        assertEquals(4, master.get("version").asInt());
        assertEquals(1, master.get("sequenceVersion").asInt());
    }

    @Test
    void sequenceVersionDrivesTheIdLineWhenTheMasterIsReadBack() throws Exception {
        Path master = tempDir.resolve("master.json");
        Files.writeString(master, "{\"accession\":\"A00001\",\"version\":4,\"sequenceVersion\":2}");
        // no version in the sequence-region, so the master decides the ID line
        Path gff3 = tempDir.resolve("in.gff3");
        Files.writeString(gff3, "##gff-version 3.1.26\n##sequence-region A00001 1 10\n");
        Path embl = tempDir.resolve("out.embl");

        assertEquals(
                0,
                run(
                        "conversion",
                        "-f",
                        "gff3",
                        "-t",
                        "embl",
                        "-m",
                        master.toString(),
                        gff3.toString(),
                        embl.toString()));

        String text = Files.readString(embl);
        assertTrue(text.contains("ID   A00001; SV 2;"), text);
        // no DT lines: the synthetic master has no first-public or last-updated dates
        assertFalse(text.contains("DT   "), text);
    }

    @Test
    void patentRecordGivesPatentReferenceAndEntryFields() throws Exception {
        JsonNode master = generate("A00001.1");

        assertEquals("A00001", master.get("accession").asText());
        assertEquals("PAT", master.get("dataClass").asText());
        assertEquals("VRL", master.get("division").asText());
        // the ID-line count is not a per-entry length, so it is never written
        assertFalse(master.has("sequenceLength"));
        assertEquals("10641", master.get("taxon").asText());
        assertEquals("28-JAN-1993", master.get("firstPublic").asText());
        assertEquals(34, master.get("firstPublicRelease").asInt());
        // MD5 describes this entry only, so it is not a master field
        assertFalse(master.has("md5"));
        assertFalse(master.has("runAccessions"));
        // KW "." is empty, and empty collections are left out entirely
        assertFalse(master.has("keywords"));

        JsonNode reference = master.get("references").get(0);
        assertEquals("PATENT", reference.get("type").asText());
        assertEquals("1-335", reference.get("referencePosition").asText());
        assertEquals("Baulcombe", reference.get("authors").get(0).get("surname").asText());
        assertEquals("D.C.", reference.get("authors").get(0).get("firstName").asText());
        JsonNode patent = reference.get("patent");
        assertEquals("EP", patent.get("patentOffice").asText());
        assertEquals("0242016", patent.get("patentNumber").asText());
        assertEquals("A1", patent.get("patentType").asText());
        assertEquals(1, patent.get("sequenceNumber").asInt());
        assertEquals("1987-10-21", patent.get("day").asText());
        assertEquals(
                "AGRICULTURAL GENETICS COMPANY LIMITED",
                patent.get("applicants").get(0).asText());
    }

    @Test
    void submissionAndThesisReferences() throws Exception {
        JsonNode references = generate("HE820743.1").get("references");

        JsonNode submission = references.get(0);
        assertEquals("SUBMISSION", submission.get("type").asText());
        assertEquals(
                "2012-05-25", submission.get("submission").get("submittedDate").asText());
        assertTrue(submission
                .get("submission")
                .get("submitterAddress")
                .asText()
                .startsWith("Molecular Genetics / Seed Development, IPK"));

        JsonNode thesis = references.get(1);
        assertEquals("THESIS", thesis.get("type").asText());
        // the trailing full stop of the RL line is not part of the institute
        assertEquals("IPK Gatersleben", thesis.get("thesis").get("institute").asText());
        assertEquals(2008, thesis.get("thesis").get("year").asInt());
    }

    @Test
    void generatedMasterRoundTripsToTheSameReferenceLines() throws Exception {
        Path master = tempDir.resolve("master.json");
        Path gff3 = tempDir.resolve("HE820743.1.gff3");
        assertEquals(
                0,
                run(
                        "conversion",
                        "-f",
                        "embl",
                        "-t",
                        "gff3",
                        "--output-master-entry",
                        master.toString(),
                        resource("master_output/HE820743.1.embl").toString(),
                        gff3.toString()));

        Path embl = tempDir.resolve("roundtrip.embl");
        assertEquals(
                0,
                run(
                        "conversion",
                        "-f",
                        "gff3",
                        "-t",
                        "embl",
                        "-m",
                        master.toString(),
                        gff3.toString(),
                        embl.toString()));

        String roundTrip = Files.readString(embl).replace("\r\n", "\n");
        assertTrue(roundTrip.contains("RL   Thesis (2008), IPK Gatersleben.\n"), roundTrip);
        assertTrue(roundTrip.contains("RL   Submitted (25-MAY-2012) to the INSDC.\n"), roundTrip);
    }

    @Test
    void drSecondaryIdsSurviveTheMasterFile() throws Exception {
        // DDBJ record with secondary DR ids (EuropePMC's PubMed id, RFAM's id class)
        JsonNode publications = generate("AB000001.1").get("publications");
        JsonNode europepmc = publications.get(0);
        assertEquals("EuropePMC", europepmc.get("source").asText());
        assertEquals("PMC5172426", europepmc.get("primaryId").asText());
        assertFalse(europepmc.has("id"));
        assertEquals("15629058", europepmc.get("secondaryId").asText());
        // RFAM is a per-entry database link, not literature: it is no longer carried (and is logged)
        assertEquals(1, publications.size());

        Path master = tempDir.resolve("AB000001.1.master.json");
        Path gff3 = tempDir.resolve("AB000001.1.gff3");
        assertEquals(
                0,
                run(
                        "conversion",
                        "-f",
                        "embl",
                        "-t",
                        "gff3",
                        "--output-master-entry",
                        master.toString(),
                        resource("master_output/AB000001.1.embl").toString(),
                        gff3.toString()));
        Path embl = tempDir.resolve("roundtrip.embl");
        assertEquals(
                0,
                run(
                        "conversion",
                        "-f",
                        "gff3",
                        "-t",
                        "embl",
                        "-m",
                        master.toString(),
                        gff3.toString(),
                        embl.toString()));
        String roundTrip = Files.readString(embl).replace("\r\n", "\n");
        assertTrue(roundTrip.contains("DR   EuropePMC; PMC5172426; 15629058.\n"), roundTrip);
        assertFalse(roundTrip.contains("RFAM"), roundTrip);
    }

    @Test
    void perEntryEnaAndDatabaseLinksAreNotCarried() throws Exception {
        Path embl = tempDir.resolve("per-entry.embl");
        String text = Files.readString(resource("master_output/A00001.1.embl")).replace("\r\n", "\n");
        Files.writeString(
                embl,
                text.replace(
                        "DR   MD5; b42f821113c5f1d4fa7ea2b935e74216.\n",
                        "DR   ENA-CON; OZ077731.\n"
                                + "DR   ENA-WGS; OZ077732.\n"
                                + "DR   SomeDb; X123.\n"
                                + "DR   EuropePMC; PMC1234567; 12345678.\n"));
        Path master = tempDir.resolve("per-entry.master.json");
        assertEquals(
                0,
                run(
                        "conversion",
                        "-f",
                        "embl",
                        "-t",
                        "gff3",
                        "-om",
                        master.toString(),
                        embl.toString(),
                        tempDir.resolve("per-entry.gff3").toString()));
        String publications =
                MAPPER.readTree(master.toFile()).get("publications").toString();
        assertTrue(publications.contains("PMC1234567"), publications);
        assertFalse(publications.contains("OZ07773"), publications);
        assertFalse(publications.contains("SomeDb"), publications);
    }

    private int convertWithMasterOutput(Path masterOut, String... extra) throws Exception {
        Path embl = tempDir.resolve("in-" + extra.length + ".embl");
        if (!Files.exists(embl)) {
            Files.copy(resource("master_output/A00001.1.embl"), embl);
        }
        List<String> args = new ArrayList<>(List.of("conversion", "-f", "embl", "-t", "gff3"));
        args.addAll(List.of(extra));
        args.addAll(List.of(
                "-om",
                masterOut.toString(),
                embl.toString(),
                tempDir.resolve("o.gff3").toString()));
        return run(args.toArray(new String[0]));
    }

    @Test
    void masterOutputMustBeAFileNotADirectoryOrStdout() throws Exception {
        Path dir = Files.createDirectory(tempDir.resolve("a-dir"));
        assertEquals(CLIExitCode.USAGE.asInt(), convertWithMasterOutput(dir));
        assertEquals(CLIExitCode.USAGE.asInt(), convertWithMasterOutput(Path.of("-")));
        assertFalse(Files.exists(tempDir.resolve("o.gff3")));
    }

    @Test
    void masterOutputMustNotBeASequenceOrFastaHeaderInput() throws Exception {
        Path fasta = tempDir.resolve("seq.fasta");
        Files.writeString(fasta, ">A00001\nACGT\n");
        Path header = tempDir.resolve("header.json");
        Files.writeString(header, "{}");

        assertEquals(CLIExitCode.USAGE.asInt(), convertWithMasterOutput(fasta, "--sequence", fasta.toString()));
        assertEquals(CLIExitCode.USAGE.asInt(), convertWithMasterOutput(fasta, "--sequence", "A00001:" + fasta));
        assertEquals(CLIExitCode.USAGE.asInt(), convertWithMasterOutput(header, "--fasta-header", header.toString()));
        assertEquals(">A00001\nACGT\n", Files.readString(fasta));
        assertEquals("{}", Files.readString(header));
    }

    @Test
    void globalCrossReferencesKeepTheirSecondaryIdsAndPerEntryOnesAreDropped() throws Exception {
        Path embl = tempDir.resolve("xrefs.embl");
        String text = Files.readString(resource("master_output/A00001.1.embl")).replace("\r\n", "\n");
        Files.writeString(
                embl,
                text.replace(
                        "DR   MD5; b42f821113c5f1d4fa7ea2b935e74216.\n",
                        "DR   MD5; b42f821113c5f1d4fa7ea2b935e74216.\n"
                                + "DR   BioSample; SAMEA123456.\n"
                                + "DR   ENA; ERR000001.\n"
                                + "DR   ENA; CBIHLC010000000; SET.\n"
                                + "DR   ENA; CBIHLC010000001; CON.\n"));
        Path master = tempDir.resolve("xrefs.master.json");
        assertEquals(
                0,
                run(
                        "conversion",
                        "-f",
                        "embl",
                        "-t",
                        "gff3",
                        "-om",
                        master.toString(),
                        embl.toString(),
                        tempDir.resolve("xrefs.gff3").toString()));
        JsonNode json = MAPPER.readTree(master.toFile());

        assertEquals("SAMEA123456", json.get("sample").asText());
        assertFalse(json.has("md5"));
        String publications = json.get("publications").toString();
        assertTrue(publications.contains("\"source\":\"BioSample\""), publications);
        assertTrue(
                publications.contains("\"primaryId\":\"CBIHLC010000000\",\"source\":\"ENA\",\"secondaryId\":\"SET\""),
                publications);
        assertTrue(publications.contains("ERR000001"), publications);
        assertFalse(publications.contains("CBIHLC010000001"), publications);
        assertFalse(publications.contains("b42f8211"), publications);
    }

    @Test
    void masterOutputMustNotClobberTheGff3OutputOrTheMasterInput() throws Exception {
        Path embl = tempDir.resolve("in.embl");
        Files.copy(resource("master_output/A00001.1.embl"), embl);
        Path gff3 = tempDir.resolve("out.gff3");

        assertEquals(
                CLIExitCode.USAGE.asInt(),
                run(
                        "conversion",
                        "-f",
                        "embl",
                        "-t",
                        "gff3",
                        "-om",
                        gff3.toString(),
                        embl.toString(),
                        gff3.toString()));
        assertFalse(Files.exists(gff3));

        Path masterIn = tempDir.resolve("master.json");
        Files.writeString(masterIn, "{\"accession\":\"A00001\"}");
        assertEquals(
                CLIExitCode.USAGE.asInt(),
                run(
                        "conversion",
                        "-f",
                        "embl",
                        "-t",
                        "gff3",
                        "-m",
                        masterIn.toString(),
                        "-om",
                        tempDir.resolve(".").resolve("master.json").toString(),
                        embl.toString(),
                        gff3.toString()));
        assertEquals("{\"accession\":\"A00001\"}", Files.readString(masterIn));
        assertFalse(Files.exists(gff3));
    }

    @Test
    void noMasterIsLeftBehindWhenTheInputHasNoEntry() throws Exception {
        Path embl = tempDir.resolve("empty.embl");
        Files.writeString(embl, "");
        Path master = tempDir.resolve("master.json");
        Path gff3 = tempDir.resolve("out.gff3");

        int exitCode = run(
                "conversion", "-f", "embl", "-t", "gff3", "-om", master.toString(), embl.toString(), gff3.toString());

        assertTrue(exitCode != 0);
        assertFalse(Files.exists(master));
        assertFalse(Files.exists(gff3));
    }

    @Test
    void optionIsRejectedOutsideEmblToGff3() throws Exception {
        Path master = tempDir.resolve("master.json");
        Path gff3 = tempDir.resolve("in.gff3");
        Files.writeString(gff3, "##gff-version 3\n");

        int exitCode = run(
                "conversion",
                "-f",
                "gff3",
                "-t",
                "embl",
                "--output-master-entry",
                master.toString(),
                gff3.toString(),
                tempDir.resolve("out.embl").toString());

        assertEquals(CLIExitCode.USAGE.asInt(), exitCode);
        assertFalse(Files.exists(master));
    }

    private static Path resource(String name) throws URISyntaxException {
        return Paths.get(
                MasterEntryOutputTest.class.getClassLoader().getResource(name).toURI());
    }
}
