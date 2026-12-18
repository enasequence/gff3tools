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
package uk.ac.ebi.embl.gff3tools.gff3;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.junit.jupiter.api.Assertions.fail;

import java.io.*;
import java.nio.charset.Charset;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicReference;
import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import uk.ac.ebi.embl.gff3tools.TestUtils;
import uk.ac.ebi.embl.gff3tools.exception.*;
import uk.ac.ebi.embl.gff3tools.fftogff3.GFF3FileFactory;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3Header;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3Species;
import uk.ac.ebi.embl.gff3tools.gff3.reader.GFF3FileReader;
import uk.ac.ebi.embl.gff3tools.gff3.reader.GFF3TranslationReader;
import uk.ac.ebi.embl.gff3tools.validation.*;
import uk.ac.ebi.embl.gff3tools.validation.meta.*;
import uk.ac.ebi.embl.gff3tools.validation.meta.Gff3Validation;
import uk.ac.ebi.embl.gff3tools.validation.meta.Validation;
import uk.ac.ebi.embl.gff3tools.validation.meta.ValidationMethod;
import uk.ac.ebi.embl.gff3tools.validation.meta.ValidationType;
import uk.ac.ebi.embl.gff3tools.validation.provider.TranslationState;

public class GFF3FileReaderTest {

    ValidationEngine getValidationEngine() {
        ValidationEngineBuilder builder = getValidationEngineBuilder();
        return builder.build();
    }

    /**
     * Returns a validation engine configured with fail-fast mode enabled.
     * Use this for tests that expect exceptions to be thrown immediately on error.
     */
    ValidationEngine getValidationEngineFailFast() {
        return getValidationEngineBuilder().failFast(true).build();
    }

    ValidationEngineBuilder getValidationEngineBuilder() {
        ValidationEngineBuilder builder = new ValidationEngineBuilder();

        return builder;
    }

    @Test
    void canParseAllExamples() throws Exception {
        Map<String, Path> testFiles = TestUtils.getTestFiles("fftogff3_rules", ".gff3");

        for (String filePrefix : testFiles.keySet()) {
            File file = new File(testFiles.get(filePrefix).toUri());

            ValidationEngine validationEngine = getValidationEngine();

            try (FileReader filerReader = new FileReader(file);
                    BufferedReader reader = new BufferedReader(filerReader);
                    GFF3FileReader gff3Reader = new GFF3FileReader(validationEngine, reader, file.toPath())) {
                gff3Reader.readHeader();
                while (true) {
                    if (gff3Reader.readAnnotation() == null) break;
                }
            } catch (Exception e) {
                fail(String.format("Error parsing file: %s", filePrefix), e);
            }
        }
    }

    @Test
    void readAnnotationSetsEachFeaturesSourceLine() throws Exception {
        String gff3Content = "##gff-version 3\n"
                + "##sequence-region seq1 1 200\n"
                + "seq1\tsource\tgene\t1\t100\t.\t+\t.\tID=feat1\n"
                + "seq1\tsource\tCDS\t50\t80\t.\t+\t.\tID=cds1\n";

        ValidationEngine validationEngine = getValidationEngine();
        try (GFF3FileReader gff3Reader =
                new GFF3FileReader(validationEngine, new StringReader(gff3Content), Path.of("input.gff3"))) {
            gff3Reader.readHeader();
            GFF3Annotation annotation = gff3Reader.readAnnotation();

            Assertions.assertNotNull(annotation);
            // Line 1 is "##gff-version 3", line 2 is "##sequence-region seq1 1 200", so the gene
            // feature is on line 3 and the CDS feature is on line 4.
            assertEquals(3, annotation.getFeatures().get(0).getLine());
            assertEquals(4, annotation.getFeatures().get(1).getLine());
        }
    }

    @Test
    void readAnnotation_featurelessRegionBeforeFasta_isReturned() throws Exception {
        String gff3Content = "##gff-version 3\n"
                + "##sequence-region ACC2.1 1 40\n"
                + "##sequence-region ACC1.1 1 24\n"
                + "ACC1.1\tENA\tgene\t1\t12\t.\t+\t.\tID=gene1\n"
                + "##FASTA\n"
                + ">ACC1.1|CDS_1\n"
                + "MKP\n";

        List<String> annotations = new ArrayList<>();
        try (GFF3FileReader gff3Reader = new GFF3FileReader(
                getValidationEngineFailFast(), new StringReader(gff3Content), Path.of("input.gff3"))) {
            gff3Reader.readHeader();
            GFF3Annotation annotation;
            while ((annotation = gff3Reader.readAnnotation()) != null) {
                annotations.add(annotation.getAccession() + ":"
                        + annotation.getFeatures().size());
            }
            // the reader stays at the end once everything has been returned
            Assertions.assertNull(gff3Reader.readAnnotation());
        }

        // before the fix the first translation header ended the file and ACC2.1 was never returned
        assertEquals(List.of("ACC1.1:1", "ACC2.1:0"), annotations);
    }

    @Test
    void read_featurelessRegionsBeforeFasta_comeAfterAnnotatedOnes() throws Exception {
        String gff3Content = "##gff-version 3\n"
                + "##sequence-region ACC4.1 1 40\n"
                + "##sequence-region ACC1.1 1 24\n"
                + "##sequence-region ACC2.1 1 40\n"
                + "##sequence-region ACC3.1 1 24\n"
                + "ACC1.1\tENA\tgene\t1\t12\t.\t+\t.\tID=gene1\n"
                + "###\n"
                + "ACC3.1\tENA\tgene\t1\t12\t.\t+\t.\tID=gene3\n"
                + "###\n"
                + "##FASTA\n"
                + ">ACC1.1|CDS_1\n"
                + "MKP\n"
                + ">ACC3.1|CDS_3\n"
                + "MKP\n";

        // read() is what the GFF3 to flatfile conversion uses
        List<String> annotations = new ArrayList<>();
        try (GFF3FileReader gff3Reader = new GFF3FileReader(
                getValidationEngineFailFast(), new StringReader(gff3Content), Path.of("input.gff3"))) {
            gff3Reader.readHeader();
            gff3Reader.read(annotation -> annotations.add(
                    annotation.getAccession() + ":" + annotation.getFeatures().size()));
        }

        // annotated ones in file order, then the featureless ones sorted by accession
        assertEquals(List.of("ACC1.1:1", "ACC3.1:1", "ACC2.1:0", "ACC4.1:0"), annotations);
    }

    private static final String INSDC_TEST_REGIONS = "##sequence-region ACC1.1 1 24\n"
            + "ACC1.1\tENA\tgene\t1\t12\t.\t+\t.\tID=gene1\n"
            + "##sequence-region ACC2.1 1 40\n"
            + "ACC2.1\tENA\tgene\t1\t20\t.\t+\t.\tID=gene2\n";

    /** Reads {@code gff3Content} with a fail-fast engine and returns the reader's INSDC version. */
    private String readInsdcGffVersion(String gff3Content, List<String> annotations) throws Exception {
        try (GFF3FileReader gff3Reader = new GFF3FileReader(
                getValidationEngineFailFast(), new StringReader(gff3Content), Path.of("input.gff3"))) {
            GFF3Header header = gff3Reader.readHeader();
            assertEquals("3", header.version());
            gff3Reader.read(annotation -> annotations.add(
                    annotation.getAccession() + ":" + annotation.getFeatures().size()));
            return gff3Reader.getInsdcGffVersion();
        }
    }

    @Test
    void insdcGffVersion_onLineTwo_isRecorded_andAnnotationsAreReadAsWithout() throws Exception {
        List<String> withLine = new ArrayList<>();
        List<String> withoutLine = new ArrayList<>();

        String version =
                readInsdcGffVersion("##gff-version 3\n#!insdc-gff-version 0.5.1-ena\n" + INSDC_TEST_REGIONS, withLine);
        readInsdcGffVersion("##gff-version 3\n" + INSDC_TEST_REGIONS, withoutLine);

        assertEquals("0.5.1-ena", version);
        assertEquals(List.of("ACC1.1:1", "ACC2.1:1"), withLine);
        assertEquals(withoutLine, withLine);
    }

    @Test
    void insdcGffVersion_belowSequenceRegions_isRecorded() throws Exception {
        // the shape VERIFY in webin-gff3-stages leaves: regions inserted right after line 1
        String version = readInsdcGffVersion(
                "##gff-version 3\n"
                        + "##sequence-region ACC3.1 1 30\n"
                        + "#!insdc-gff-version 0.5.1-ena\n"
                        + INSDC_TEST_REGIONS,
                new ArrayList<>());

        assertEquals("0.5.1-ena", version);
    }

    @Test
    void insdcGffVersion_missing_isNull() throws Exception {
        assertNull(readInsdcGffVersion("##gff-version 3\n" + INSDC_TEST_REGIONS, new ArrayList<>()));
    }

    @Test
    void insdcGffVersion_twoLines_firstWins() throws Exception {
        String version = readInsdcGffVersion(
                "##gff-version 3\n#!insdc-gff-version 0.5.1-ena\n#!insdc-gff-version 1.0.0\n" + INSDC_TEST_REGIONS,
                new ArrayList<>());

        assertEquals("0.5.1-ena", version);
    }

    @Test
    void insdcGffVersion_anyValue_isRecordedUnchecked() throws Exception {
        String version = readInsdcGffVersion(
                "##gff-version 3\n#!insdc-gff-version not-a-version\n" + INSDC_TEST_REGIONS, new ArrayList<>());

        assertEquals("not-a-version", version);
    }

    @Test
    void insdcGffVersion_afterFirstFeature_isIgnored() throws Exception {
        List<String> annotations = new ArrayList<>();

        String version = readInsdcGffVersion(
                "##gff-version 3\n"
                        + "##sequence-region ACC1.1 1 24\n"
                        + "ACC1.1\tENA\tgene\t1\t12\t.\t+\t.\tID=gene1\n"
                        + "#!insdc-gff-version 0.5.1-ena\n"
                        + "##sequence-region ACC2.1 1 40\n"
                        + "ACC2.1\tENA\tgene\t1\t20\t.\t+\t.\tID=gene2\n",
                annotations);

        assertNull(version);
        assertEquals(List.of("ACC1.1:1", "ACC2.1:1"), annotations);
    }

    @Test
    void readAnnotation_featurelessRegionBeforeFasta_translationsStillReadable(@TempDir Path tempDir) throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                "##gff-version 3\n"
                        + "##sequence-region ACC2.1 1 40\n"
                        + "##sequence-region ACC1.1 1 24\n"
                        // a gene, not a CDS: the CDS rules would reject this short sequence, and
                        // translations are read by file offset whatever the features are
                        + "ACC1.1\tENA\tgene\t1\t12\t.\t+\t.\tID=gene1\n"
                        + "##FASTA\n"
                        + ">ACC1.1|gene1\n"
                        + "MKP\n");

        try (GFF3FileReader gff3Reader = new GFF3FileReader(getValidationEngineFailFast(), gff3)) {
            gff3Reader.readHeader();
            while (gff3Reader.readAnnotation() != null) {
                // read every annotation, including the featureless ACC2.1
            }

            Map<String, Long> translations = gff3Reader.getTranslationOffsetMap();
            assertEquals(Set.of("ACC1.1|gene1"), translations.keySet());
            assertEquals("MKP", gff3Reader.getTranslation(translations.get("ACC1.1|gene1")));
        }
    }

    @Test
    void testMissingHeader() throws Exception {
        File testFile = TestUtils.getResourceFile("validation_errors/empty_file.gff3");
        ValidationEngine validationEngine = getValidationEngineFailFast();

        try (FileReader filerReader = new FileReader(testFile);
                BufferedReader reader = new BufferedReader(filerReader);
                GFF3FileReader gff3Reader = new GFF3FileReader(validationEngine, reader, testFile.toPath())) {
            gff3Reader.readHeader();
        } catch (InvalidGFF3HeaderException e) {
            Assertions.assertTrue(e.getMessage().contains("GFF3 header not found"));
            assertEquals(1, e.getLine());
            return;
        }
        fail(String.format("Expected exception when parsing file: %s", testFile.getPath()));
    }

    @Test
    void testAttributesFromAndToString() throws Exception {

        test("ID=ID_TEST;qualifier1=test_1;qualifier2=test_2;");
        test("ID=ID_TEST;qualifier1=test_1,test_2,test_3;");
        test("ID=ID_TEST;qualifier1=test_1,test_3;qualifier2=test_2;");
        test("ID=ID_TEST;qualifier1=test_1,test_3;");
        test("ID=ID_TEST;qualifier1=%00%09%25%3B%2C;");
    }

    @Test
    void testInvalidRecord() throws Exception {
        File testFile = TestUtils.getResourceFile("validation_errors/invalid_record.gff3");
        ValidationEngine validationEngine = getValidationEngineFailFast();

        try (FileReader filerReader = new FileReader(testFile);
                BufferedReader reader = new BufferedReader(filerReader);
                GFF3FileReader gff3Reader = new GFF3FileReader(validationEngine, reader, testFile.toPath())) {
            gff3Reader.readHeader(); // Read header first
            while (true) {
                if (gff3Reader.readAnnotation() == null) {
                    fail(String.format("Expected exception when parsing file: %s", testFile.getPath()));
                }
            }
        } catch (InvalidGFF3RecordException e) {
            Assertions.assertTrue(e.getMessage().contains("Invalid gff3 record"));
            assertEquals(10, e.getLine()); // Line 3 is the invalid record
            return;
        }
    }

    @Test
    void testUndefinedSeqIdException() throws Exception {
        File testFile = TestUtils.getResourceFile("validation_errors/undefined_seq_id.gff3");
        ValidationEngine validationEngine = getValidationEngineFailFast();

        try (FileReader filerReader = new FileReader(testFile);
                BufferedReader reader = new BufferedReader(filerReader);
                GFF3FileReader gff3Reader = new GFF3FileReader(validationEngine, reader, testFile.toPath())) {
            gff3Reader.readHeader();
            gff3Reader.readAnnotation();
        } catch (UndefinedSeqIdException e) {
            Assertions.assertTrue(e.getMessage().contains("GFF3_UNDEFINED_SEQID"));
            assertEquals(2, e.getLine());
            return;
        }
        fail(String.format("Expected exception when parsing file: %s", testFile.getPath()));
    }

    @Test
    void testUndefinedSeqIdNoExceptionWhenRuleOff() throws Exception {
        File testFile = TestUtils.getResourceFile("validation_errors/undefined_seq_id.gff3");
        Map<String, RuleSeverity> ruleSeverityMap = new HashMap<>();
        ruleSeverityMap.put("GFF3_UNDEFINED_SEQID", RuleSeverity.OFF);
        ValidationEngine validationEngine = getValidationEngineBuilder()
                .overrideMethodRules(ruleSeverityMap)
                .build();

        try (FileReader filerReader = new FileReader(testFile);
                BufferedReader reader = new BufferedReader(filerReader);
                GFF3FileReader gff3Reader = new GFF3FileReader(validationEngine, reader, testFile.toPath())) {
            gff3Reader.readHeader();
            GFF3Annotation annotation = gff3Reader.readAnnotation();
            Assertions.assertNotNull(annotation);
            assertEquals(2, annotation.getFeatures().size());
            annotation = gff3Reader.readAnnotation();
            Assertions.assertNotNull(annotation);
            assertEquals(3, annotation.getFeatures().size());
            annotation = gff3Reader.readAnnotation();
            Assertions.assertNull(annotation);
        }
    }

    @Test
    void testInvalidRecordNoExceptionWhenRuleOff() throws Exception {
        File testFile = TestUtils.getResourceFile("validation_errors/invalid_record.gff3");
        Map<String, RuleSeverity> ruleSeverityMap = new HashMap<>();
        ruleSeverityMap.put("GFF3_INVALID_RECORD", RuleSeverity.OFF);
        ValidationEngine validationEngine = getValidationEngineBuilder()
                .overrideMethodRules(ruleSeverityMap)
                .build();

        try (FileReader filerReader = new FileReader(testFile);
                BufferedReader reader = new BufferedReader(filerReader);
                GFF3FileReader gff3Reader = new GFF3FileReader(validationEngine, reader, testFile.toPath())) {
            gff3Reader.readHeader();
            GFF3Annotation annotation = null;
            while (true) {
                GFF3Annotation currentAnnotation = gff3Reader.readAnnotation();
                if (currentAnnotation == null) break;
                if (annotation == null) {
                    annotation = currentAnnotation;
                } else {
                    annotation.getFeatures().addAll(currentAnnotation.getFeatures());
                }
            }
            Assertions.assertNotNull(annotation);
            // The invalid record is skipped, so we expect 5 features instead of 6 if it
            // were valid
            assertEquals(5, annotation.getFeatures().size());
        }
    }

    @Test
    void testDirectiveResolution() throws Exception {
        String gff3Content = "##gff-version 3.2.1\n"
                + "##sequence-region seq1 1 200\n"
                + "seq1\tsource\tgene\t1\t100\t.\t+\t.\tID=feat1\n"
                + "###\n"
                + "seq1\tsource\tgene\t100\t200\t.\t+\t.\tID=feat2\n";

        ValidationEngine validationEngine = getValidationEngine();
        Files.writeString(Path.of("input.gff3"), gff3Content, Charset.defaultCharset());

        try (GFF3FileReader gff3Reader =
                new GFF3FileReader(validationEngine, new StringReader(gff3Content), Path.of("input.gff3"))) {
            gff3Reader.readHeader();

            GFF3Annotation annotation1 = gff3Reader.readAnnotation();
            Assertions.assertNotNull(annotation1);
            assertEquals(1, annotation1.getFeatures().size());
            assertEquals("seq1", annotation1.getFeatures().get(0).accession());
            assertEquals("feat1", annotation1.getFeatures().get(0).getId().get());

            GFF3Annotation annotation2 = gff3Reader.readAnnotation();
            Assertions.assertNotNull(annotation2);
            assertEquals(1, annotation2.getFeatures().size());
            assertEquals("seq1", annotation2.getFeatures().get(0).accession());
            assertEquals("feat2", annotation2.getFeatures().get(0).getId().get());

            GFF3Annotation annotation3 = gff3Reader.readAnnotation();
            Assertions.assertNull(annotation3);
            Files.deleteIfExists(Path.of("input.gff3"));
        }
    }

    /** Reads every annotation {@link GFF3FileReader#readAnnotation()} returns, without merging. */
    private List<GFF3Annotation> readAllAnnotations(String gff3Content) throws Exception {
        List<GFF3Annotation> annotations = new ArrayList<>();
        Files.writeString(Path.of("input.gff3"), gff3Content, Charset.defaultCharset());
        try (GFF3FileReader gff3Reader =
                new GFF3FileReader(getValidationEngine(), new StringReader(gff3Content), Path.of("input.gff3"))) {
            gff3Reader.readHeader();
            GFF3Annotation annotation;
            while ((annotation = gff3Reader.readAnnotation()) != null) {
                annotations.add(annotation);
            }
        } finally {
            Files.deleteIfExists(Path.of("input.gff3"));
        }
        return annotations;
    }

    @Test
    void testResolutionDirectiveAfterLastFeatureDoesNotRepeatAccessionAsEmptyAnnotation() throws Exception {
        String gff3Content = "##gff-version 3\n"
                + "##sequence-region ID1 1 12\n"
                + "##sequence-region ID2 1 8\n"
                + "ID1\tENA\tCDS\t1\t12\t.\t+\t0\tID=cds1\n"
                + "###\n"
                + "ID2\tENA\tCDS\t1\t8\t.\t+\t0\tID=cds2\n"
                + "###\n";

        List<GFF3Annotation> annotations = readAllAnnotations(gff3Content);

        assertEquals(
                List.of("ID1", "ID2"),
                annotations.stream().map(GFF3Annotation::getAccession).toList());
        assertTrue(annotations.stream().allMatch(GFF3Annotation::hasFeatures));
    }

    @Test
    void testResolutionDirectiveEndingSingleAccessionDoesNotRepeatIt() throws Exception {
        String gff3Content = "##gff-version 3\n"
                + "##sequence-region seq1 1 200\n"
                + "seq1\tsource\tgene\t1\t100\t.\t+\t.\tID=gene1\n"
                + "###\n"
                + "###\n";

        List<GFF3Annotation> annotations = readAllAnnotations(gff3Content);

        assertEquals(1, annotations.size());
        assertEquals("seq1", annotations.get(0).getAccession());
        assertEquals(1, annotations.get(0).getFeatures().size());
    }

    @Test
    void testResolutionDirectiveStillEmitsSequenceRegionWithoutFeatures() throws Exception {
        // Only accessions that were actually returned are recorded: a region no feature references
        // is still emitted once, as an empty annotation.
        String gff3Content = "##gff-version 3\n"
                + "##sequence-region seq1 1 200\n"
                + "##sequence-region seq2 1 200\n"
                + "seq1\tsource\tgene\t1\t100\t.\t+\t.\tID=gene1\n"
                + "###\n";

        List<GFF3Annotation> annotations = readAllAnnotations(gff3Content);

        assertEquals(
                List.of("seq1", "seq2"),
                annotations.stream().map(GFF3Annotation::getAccession).toList());
        assertTrue(annotations.get(0).hasFeatures());
        assertFalse(annotations.get(1).hasFeatures());
    }

    @Test
    void testSequenceRegionAfterFeatures() throws Exception {
        String gff3Content = "##gff-version 3.2.1\n"
                + "##sequence-region seq1 1 200\n"
                + "seq1\tsource\tgene\t1\t100\t.\t+\t.\tID=feata1\n"
                + "##sequence-region seq2 1 200\n"
                + "seq2\tsource\tgene\t1\t100\t.\t+\t.\tID=featb1\n"
                + "seq1\tsource\tgene\t100\t200\t.\t+\t.\tID=feata2\n"
                + "seq2\tsource\tgene\t1\t100\t.\t+\t.\tID=featb2\n";

        ValidationEngine validationEngine = getValidationEngineFailFast();
        Files.writeString(Path.of("input.gff3"), gff3Content, Charset.defaultCharset());
        try (GFF3FileReader gff3Reader =
                new GFF3FileReader(validationEngine, new StringReader(gff3Content), Path.of("input.gff3"))) {
            gff3Reader.readHeader();
            gff3Reader.readAnnotation(); // Read first annotation
            gff3Reader.readAnnotation(); // This should trigger an exception
            fail("Expected DuplicateSeqIdException to be thrown.");
            Files.deleteIfExists(Path.of("input.gff3"));
        } catch (ValidationException e) {
            Assertions.assertTrue(
                    e.getMessage()
                            .contains(
                                    "Violation of rule GFF3_DUPLICATE_SEQID on line 6: The seq id \"seq1\" was used previously"));
            assertEquals(6, e.getLine()); // Line 5 is where the duplicate sequence-region is
        }
    }

    @Test
    void testReadSpecies_noSpecies() throws Exception {
        // GFF3 with species
        String withSpecies1 = "##gff-version 3\n" + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000065.1 1 315242\n"
                + "BN000065.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;\n\n";
        String withSpecies2 = "##gff-version 3\n" + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000066.1 1 315242\n"
                + "BN000066.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;\n\n";
        assertEquals(
                List.of(withSpecies1, withSpecies2), readAndWriteOneDocumentPerAnnotation(withSpecies1 + withSpecies2));

        // GFF3 with out species
        String withoutSpecies = "##gff-version 3\n" + "##sequence-region BN000065.1 1 315242\n"
                + "BN000065.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;\n\n";
        assertEquals(List.of(withoutSpecies), readAndWriteOneDocumentPerAnnotation(withoutSpecies));

        // GFF3 header on each annotation
        String noFeatures1 = "##gff-version 3\n" + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000065.1 1 315242\n\n";
        String noFeatures2 = "##gff-version 3\n" + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000066.1 1 315242\n\n";
        assertEquals(
                List.of(noFeatures1, noFeatures2), readAndWriteOneDocumentPerAnnotation(noFeatures1 + noFeatures2));

        String input = noFeatures1 + noFeatures2;
        String output = testReadWithHeaderOnce(input);
        String inputWithoutRepeatingVersionAndSequence = input.replaceAll("##gff-version 3\\n", "");
        inputWithoutRepeatingVersionAndSequence = inputWithoutRepeatingVersionAndSequence.replaceAll(
                "##species http://example.org\\?name=Homo sapiens\n", "");
        inputWithoutRepeatingVersionAndSequence = "##gff-version 3\n##species http://example.org?name=Homo sapiens\n"
                + inputWithoutRepeatingVersionAndSequence;
        assertEquals(inputWithoutRepeatingVersionAndSequence, output);

        File testFile = TestUtils.getResourceFile("reader/version-in-all-annotation.gff3");
        File expecttedFile = TestUtils.getResourceFile("reader/version-in-all-annotation-expected.gff3");
        String expectedOutput = Files.readString(expecttedFile.toPath());
        input = Files.readString(testFile.toPath());

        output = testReadWithHeaderOnce(input);
        assertEquals(expectedOutput, output);
    }

    @Test
    void testReadTranslation() throws Exception {
        String input = "##gff-version 3\n"
                + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000065.1 1 315242\n"
                + "BN000065.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;\n"
                + "BN000065.1\t.\tCDS\t1\t315242\t.\t+\t.\tID=CDS_RHD;gene=RHD;\n"
                + "##gff-version 3\n"
                + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000066.1 1 315242\n"
                + "BN000066.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;\n"
                + "BN000066.1\t.\tCDS\t1\t315242\t.\t+\t.\tID=CDS_RHX;gene=RHD;\n"
                + "##FASTA\n"
                + ">BN000065.1|CDS_RHX\n"
                + "MSSKYPRSVRRCLPLWALTLEAALILLFYFFTHYDASLE\n\n"
                + ">BN000066.1|CDS_RHD\n"
                + "MSSKYPRSVRRCLPLWALTLEAALILLFYFFTHYDASLEMSSKYPRSVRRCLPLWALTLE\n"
                + "AALILLFYFFTHYDASLE\n\n";

        String expectedDocument1 = "##gff-version 3\n" + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000065.1 1 315242\n"
                + "BN000065.1\t.\tCDS\t1\t315242\t.\t+\t.\tID=CDS_RHD;gene=RHD;\n\n"
                + "##FASTA\n"
                + ">BN000065.1|CDS_RHX\n"
                + "MSSKYPRSVRRCLPLWALTLEAALILLFYFFTHYDASLE\n\n";

        String expectedDocument2 = "##gff-version 3\n" + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000066.1 1 315242\n"
                + "BN000066.1\t.\tCDS\t1\t315242\t.\t+\t.\tID=CDS_RHX;gene=RHD;\n\n"
                + "##FASTA\n"
                + ">BN000066.1|CDS_RHD\n"
                + "MSSKYPRSVRRCLPLWALTLEAALILLFYFFTHYDASLEMSSKYPRSVRRCLPLWALTLE\n"
                + "AALILLFYFFTHYDASLE\n\n";

        assertEquals(List.of(expectedDocument1, expectedDocument2), readAndWriteOneDocumentPerAnnotation(input));
    }

    @Test
    void testReadTranslationAndWriteTranslationInEnd() throws Exception {
        String input = "##gff-version 3\n"
                + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000065.1 1 315242\n"
                + "BN000065.1\t.\tCDS\t1\t315242\t.\t+\t.\tID=CDS_RHD;gene=RHD;\n\n"
                + "##sequence-region BN000066.1 1 315242\n"
                + "BN000066.1\t.\tCDS\t1\t315242\t.\t+\t.\tID=CDS_RHX;gene=RHD;\n\n"
                + "##FASTA\n"
                + ">BN000065.1|CDS_RHX\n"
                + "MSSKYPRSVRRCLPLWALTLEAALILLFYFFTHYDASLE\n"
                + ">BN000066.1|CDS_RHD\n"
                + "MSSKYPRSVRRCLPLWALTLEAALILLFYFFTHYDASLEMSSKYPRSVRRCLPLWALTLE\n"
                + "AALILLFYFFTHYDASLE\n\n";

        String output = testReadWithHeaderAndFastaInEnd(input);
        assertEquals(input, output);
    }

    @Test
    void testReadGff3() throws Exception {
        String input = "##gff-version 3\n"
                + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000065.1 1 315242\n"
                + "BN000065.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;\n"
                + "BN000065.1\t.\tCDS\t1\t315242\t.\t+\t.\tID=CDS_RHD;gene=RHD;\n"
                + "##gff-version 3\n"
                + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000066.1 1 315242\n"
                + "BN000066.1\t.\tgene\t1\t315242\t.\t+\t.\tID=gene_RHD;gene=RHD;\n"
                + "BN000066.1\t.\tCDS\t1\t315242\t.\t+\t.\tID=CDS_RHX;gene=RHD;\n";

        String expected = "##gff-version 3.1.26\n" + "##species http://example.org?name=Homo sapiens\n"
                + "##sequence-region BN000065.1 1 315242\n"
                + "BN000065.1\t.\tCDS\t1\t315242\t.\t+\t.\tID=CDS_RHD;gene=RHD;\n"
                + "\n"
                + "##sequence-region BN000066.1 1 315242\n"
                + "BN000066.1\t.\tCDS\t1\t315242\t.\t+\t.\tID=CDS_RHX;gene=RHD;\n"
                + "\n";

        String output = testReadWithGff3FactoryOnce(input);
        assertEquals(expected, output);
    }

    private String testReadWithHeaderOnce(String input)
            throws IOException, ValidationException, ReadException, WriteException {
        StringWriter writer = new StringWriter();
        Files.writeString(Path.of("input.gff3"), input, Charset.defaultCharset());
        try (GFF3FileReader reader =
                new GFF3FileReader(getValidationEngine(), new StringReader(input), Path.of("input.gff3"))) {
            GFF3Header gff3Header = reader.readHeader();

            AtomicBoolean first = new AtomicBoolean(true);

            reader.read(annotation -> {
                if (first.getAndSet(false)) {
                    // first annotation → write header + species only once
                    GFF3Species gff3Species = reader.getSpecies();
                    GFF3File gff3File = GFF3File.builder()
                            .header(gff3Header)
                            .species(gff3Species)
                            .annotations(Collections.singletonList(annotation))
                            .gff3Reader(reader)
                            .build();
                    gff3File.writeGFF3String(writer);
                } else {
                    // subsequent annotations → only write features
                    GFF3File gff3File = GFF3File.builder()
                            .annotations(Collections.singletonList(annotation))
                            .gff3Reader(reader)
                            .build();
                    gff3File.writeGFF3String(writer);
                }
            });
            Files.deleteIfExists(Path.of("input.gff3"));
        }
        return writer.toString();
    }

    private String testReadWithGff3FactoryOnce(String input)
            throws IOException, ValidationException, ReadException, WriteException {
        StringWriter writer = new StringWriter();
        Files.writeString(Path.of("input.gff3"), input, Charset.defaultCharset());
        try (GFF3FileReader reader =
                new GFF3FileReader(getValidationEngine(), new StringReader(input), Path.of("input.gff3"))) {
            GFF3Header gff3Header = reader.readHeader();

            List<GFF3Annotation> annotations = new ArrayList<>();
            reader.read(annotation -> {
                // first annotation → write header + species only once
                annotations.add(annotation);
            });

            GFF3File gff3File = GFF3FileFactory.fromAnnotationAndReader(annotations, reader, false, Optional.empty());
            gff3File.writeGFF3String(writer);
            Files.deleteIfExists(Path.of("input.gff3"));
        }
        return writer.toString();
    }

    /**
     * Writes each annotation as a document of its own and returns those documents, in the order the
     * reader produced them.
     *
     * <p>Each document gets its own writer: joining them into one output would not be valid
     * GFF3, however well formed each is on its own. {@link #testReadWithHeaderAndFastaInEnd}
     * covers the other shape, one document holding every annotation.
     */
    private List<String> readAndWriteOneDocumentPerAnnotation(String input)
            throws IOException, ValidationException, ReadException, WriteException {
        List<String> documents = new ArrayList<>();
        Files.deleteIfExists(Path.of("input.gff3"));
        Files.writeString(Path.of("input.gff3"), input, Charset.defaultCharset());
        try (GFF3FileReader reader =
                new GFF3FileReader(getValidationEngine(), new StringReader(input), Path.of("input.gff3"))) {
            GFF3Header gff3Header = reader.readHeader();
            reader.read(annotation -> {
                StringWriter writer = new StringWriter();
                GFF3File.builder()
                        .header(gff3Header)
                        .species(reader.getSpecies())
                        .annotations(Collections.singletonList(annotation))
                        .gff3Reader(reader)
                        .writeAnnotationFasta(true)
                        .build()
                        .writeGFF3String(writer);
                documents.add(writer.toString());
            });
            Files.deleteIfExists(Path.of("input.gff3"));
        }

        for (String document : documents) {
            assertIsSingleAnnotationDocument(document);
        }
        return documents;
    }

    /** Asserts that {@code document} is a valid GFF3 document holding exactly one annotation. */
    private void assertIsSingleAnnotationDocument(String document)
            throws IOException, ValidationException, ReadException, WriteException {
        int fastaCount = document.split("##FASTA", -1).length - 1;
        Assertions.assertTrue(fastaCount <= 1, "a GFF3 document must not contain two FASTA sections:\n" + document);

        int marker = document.indexOf("##FASTA");
        if (marker >= 0) {
            Assertions.assertTrue(
                    !document.substring(marker).contains("\t"),
                    "no feature line may follow the FASTA section:\n" + document);
        }

        Path roundTrip = Path.of("roundtrip.gff3");
        Files.writeString(roundTrip, document, Charset.defaultCharset());
        List<GFF3Annotation> readBack = new ArrayList<>();
        try (GFF3FileReader reader = new GFF3FileReader(getValidationEngine(), new StringReader(document), roundTrip)) {
            reader.readHeader();
            reader.read(readBack::add);
        } finally {
            Files.deleteIfExists(roundTrip);
        }
        assertEquals(1, readBack.size(), "a single-annotation document must read back as one annotation");
    }

    private String testReadWithHeaderAndFastaInEnd(String input)
            throws IOException, ValidationException, ReadException, WriteException {
        StringWriter writer = new StringWriter();
        Files.deleteIfExists(Path.of("input.gff3"));
        Files.writeString(Path.of("input.gff3"), input, Charset.defaultCharset());
        try (GFF3FileReader reader =
                new GFF3FileReader(getValidationEngine(), new StringReader(input), Path.of("input.gff3"))) {
            GFF3Header gff3Header = reader.readHeader();
            List<GFF3Annotation> annotations = new ArrayList<>();
            AtomicReference<GFF3Species> gff3Species = new AtomicReference<>();

            reader.read(annotation -> {
                gff3Species.set(reader.getSpecies());
                annotations.add(annotation);
            });

            GFF3File gff3File1 = GFF3File.builder()
                    .header(gff3Header)
                    .species(gff3Species.get())
                    .annotations(annotations)
                    .gff3Reader(reader)
                    .writeAnnotationFasta(true)
                    .build();

            gff3File1.writeGFF3String(writer);

            Files.deleteIfExists(Path.of("input.gff3"));
        }
        return writer.toString();
    }

    private void test(String attributeLine) throws Exception {
        ValidationEngine validationEngine = getValidationEngine();
        Files.writeString(Path.of("input.gff3"), attributeLine, Charset.defaultCharset());
        try (GFF3FileReader gff3Reader =
                new GFF3FileReader(validationEngine, new StringReader(attributeLine), Path.of("input.gff3"))) {
            Map<String, List<String>> attrMap = gff3Reader.attributesFromString(attributeLine);

            assertEquals(attributeLine, getAttributeString(attrMap));
            Files.deleteIfExists(Path.of("input.gff3"));
        }
    }

    @Test
    void testPathConstructorReadsAnnotation() throws Exception {
        Path testFile = TestUtils.getResourceFile("fftogff3_rules/reduced/contig-reduced-expected.gff3")
                .toPath();
        ValidationEngine validationEngine = getValidationEngine();

        try (GFF3FileReader gff3Reader = new GFF3FileReader(validationEngine, testFile)) {
            GFF3Header header = gff3Reader.readHeader();
            Assertions.assertNotNull(header);

            GFF3Annotation annotation = gff3Reader.readAnnotation();
            Assertions.assertNotNull(annotation);
            Assertions.assertFalse(annotation.getFeatures().isEmpty());
            gff3Reader.getTranslationOffsetMap().forEach((key, value) -> {
                Assertions.assertNotNull(key);
                Assertions.assertNotNull(value);
            });
        }
    }

    // ---tests for ##FASTA translations reaching TranslationState while the file is read

    @Test
    void translationReader_isInContextBeforeAnyFeatureIsRead(@TempDir Path tempDir) throws Exception {
        Path gff3 = writeGff3(tempDir, "input.gff3", "seq1\t.\tCDS\t1\t18\t.\t+\t0\tID=cds1\n", ">seq1|cds1\nMKFGP\n");
        ValidationEngine engine = getValidationEngine();

        try (GFF3FileReader gff3Reader = new GFF3FileReader(engine, gff3)) {
            // Nothing read yet, not even the header: the stream is nowhere near ##FASTA.
            assertTrue(engine.getContext().contains(GFF3TranslationReader.class));
            assertEquals(
                    Optional.of("MKFGP"),
                    engine.getContext().get(GFF3TranslationReader.class).getTranslation("seq1", "cds1"));
        }
    }

    @Test
    void cdsAboveFasta_recordsTheFastaProteinAsOldTranslation(@TempDir Path tempDir) throws Exception {
        Path gff3 =
                writeGff3(tempDir, "input.gff3", "seq1\t.\tCDS\t1\t18\t.\t+\t0\tID=cds1\n", ">seq1|cds1\nMKF\ngp\n");
        ValidationEngine engine = getValidationEngine();

        TranslationState state = readAll(engine, gff3);

        // Read as FastaReader serves it: lines joined, upper-cased.
        assertEquals(
                "MKFGP", state.get(TranslationState.buildKey("seq1", "cds1")).oldTranslation());
    }

    @Test
    void fastaRecordsInAnyOrder_eachCdsGetsItsOwnProtein(@TempDir Path tempDir) throws Exception {
        Path gff3 = writeGff3(
                tempDir,
                "input.gff3",
                "seq1\t.\tCDS\t1\t18\t.\t+\t0\tID=cds1\n" + "##sequence-region seq2 1 30\n"
                        + "seq2\t.\tCDS\t1\t18\t.\t+\t0\tID=cds2\n",
                ">seq2|cds2\nMSEQ\n>seq1|cds1\nMFIRST\n");
        ValidationEngine engine = getValidationEngine();

        TranslationState state = readAll(engine, gff3);

        assertEquals(
                "MFIRST", state.get(TranslationState.buildKey("seq1", "cds1")).oldTranslation());
        assertEquals(
                "MSEQ", state.get(TranslationState.buildKey("seq2", "cds2")).oldTranslation());
    }

    @Test
    void featureIdWithReservedCharacter_matchesItsEncodedHeader(@TempDir Path tempDir) throws Exception {
        // The ID is cds;1, written encoded in column 9 and in the header, as our own output writes it.
        Path gff3 = writeGff3(
                tempDir, "input.gff3", "seq1\t.\tCDS\t1\t18\t.\t+\t0\tID=cds%3B1\n", ">seq1|cds%3B1\nMKFGP\n");
        ValidationEngine engine = getValidationEngine();

        TranslationState state = readAll(engine, gff3);

        assertEquals(
                "MKFGP", state.get(TranslationState.buildKey("seq1", "cds;1")).oldTranslation());
    }

    // ---tests for reading the translation section: GFF3_FASTA_DIRECTIVE_MISSING validation

    @Test
    void fastaRecordsWithoutDirective_reportedOnTheFirstHeaderLine(@TempDir Path tempDir) throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                "##gff-version 3\n"
                        + "##sequence-region seq1 1 30\n"
                        + "seq1\t.\tCDS\t1\t18\t.\t+\t0\tID=cds1\n"
                        + ">seq1|cds1\n"
                        + "MKFGP\n");

        FastaDirectiveMissingException e = Assertions.assertThrows(
                FastaDirectiveMissingException.class, () -> readAnnotations(getValidationEngineFailFast(), gff3));

        assertEquals(4, e.getLine());
    }

    @Test
    void fastaRecordsWithoutDirective_everyAnnotationIsStillRead(@TempDir Path tempDir) throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                "##gff-version 3\n"
                        + "##sequence-region seq1 1 30\n"
                        + "##sequence-region seq2 1 30\n"
                        + "seq1\t.\tCDS\t1\t18\t.\t+\t0\tID=cds1\n"
                        + ">seq1|cds1\n"
                        + "MKFGP\n");
        ValidationEngine engine = getValidationEngine();

        List<GFF3Annotation> annotations = readAnnotations(engine, gff3);

        // The annotation in progress and the featureless region are not dropped at the first '>'.
        assertEquals(
                List.of("seq1:1", "seq2:0"),
                annotations.stream()
                        .map(a -> a.getAccession() + ":" + a.getFeatures().size())
                        .toList());
        assertEquals(
                "MKFGP",
                engine.getContext()
                        .get(TranslationState.class)
                        .get(TranslationState.buildKey("seq1", "cds1"))
                        .oldTranslation());
        assertEquals(1, errorsOf(engine, "GFF3_FASTA_DIRECTIVE_MISSING").size());
    }

    @Test
    void fastaRecordsWithoutDirective_afterBlankCrlfLines_reportedOnTheHeaderLine(@TempDir Path tempDir)
            throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                "##gff-version 3\r\n"
                        + "##sequence-region seq1 1 30\r\n"
                        + "seq1\t.\tCDS\t1\t18\t.\t+\t0\tID=cds1\r\n"
                        + "\r\n"
                        + " \t \r\n"
                        + "\r\n"
                        + ">seq1|cds1\r\n"
                        + "MKFGP\r\n");
        ValidationEngine engine = getValidationEngine();

        List<GFF3Annotation> annotations = readAnnotations(engine, gff3);

        assertEquals(1, annotations.size());
        assertEquals(1, annotations.get(0).getFeatures().size());
        List<ValidationException> errors = errorsOf(engine, "GFF3_FASTA_DIRECTIVE_MISSING");
        assertEquals(1, errors.size());
        // The blank lines are skipped but still counted.
        assertEquals(7, errors.get(0).getLine());
    }

    @Test
    void fastaRecordsWithoutDirective_ruleOff_notReported(@TempDir Path tempDir) throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                "##gff-version 3\n"
                        + "##sequence-region seq1 1 30\n"
                        + "seq1\t.\tCDS\t1\t18\t.\t+\t0\tID=cds1\n"
                        + ">seq1|cds1\n"
                        + "MKFGP\n");
        ValidationEngine engine = getValidationEngineBuilder()
                .overrideMethodRules(Map.of("GFF3_FASTA_DIRECTIVE_MISSING", RuleSeverity.OFF))
                .build();

        List<GFF3Annotation> annotations = readAnnotations(engine, gff3);

        assertEquals(1, annotations.size());
        assertEquals(1, annotations.get(0).getFeatures().size());
        assertTrue(errorsOf(engine, "GFF3_FASTA_DIRECTIVE_MISSING").isEmpty());
    }

    @Test
    void fastaRecordsAfterDirective_notReported(@TempDir Path tempDir) throws Exception {
        Path gff3 = writeGff3(tempDir, "input.gff3", "seq1\t.\tCDS\t1\t18\t.\t+\t0\tID=cds1\n", ">seq1|cds1\nMKFGP\n");
        ValidationEngine engine = getValidationEngine();

        readAnnotations(engine, gff3);

        assertTrue(errorsOf(engine, "GFF3_FASTA_DIRECTIVE_MISSING").isEmpty());
    }

    @Test
    void noFastaRecordsAndNoDirective_notReported(@TempDir Path tempDir) throws Exception {
        Path gff3 = tempDir.resolve("input.gff3");
        Files.writeString(
                gff3,
                "##gff-version 3\n" + "##sequence-region seq1 1 30\n" + "seq1\t.\tCDS\t1\t18\t.\t+\t0\tID=cds1\n");
        ValidationEngine engine = getValidationEngine();

        List<GFF3Annotation> annotations = readAnnotations(engine, gff3);

        assertEquals(1, annotations.size());
        assertTrue(errorsOf(engine, "GFF3_FASTA_DIRECTIVE_MISSING").isEmpty());
    }

    // ---tests for end-of-file (FILE) validations

    @Test
    void fileSummary_isValidatedOnceAfterTheLastAnnotationIsHandled(@TempDir Path tempDir) throws Exception {
        Path gff3 = writeGff3(
                tempDir,
                "input.gff3",
                "seq1\t.\tCDS\t1\t18\t.\t+\t0\tID=cds1\n" + "##sequence-region seq2 1 30\n"
                        + "seq2\t.\tCDS\t1\t18\t.\t+\t0\tID=cds2\n",
                ">seq1|cds1\nMKF\n");
        FileEventRecorder recorder = new FileEventRecorder();

        readAllThroughHandler(recorder, gff3);

        // read() hands an annotation over only once the next one is read, so seq2 is validated
        // before seq1 is handled. The file is validated after both are handled.
        assertEquals(
                List.of("validated seq1", "validated seq2", "handled seq1", "handled seq2", "file [seq1, seq2]"),
                recorder.events);
    }

    /**
     * Records annotation and file validations in the order the engine runs them. Nested, so the
     * classpath scan never picks it up.
     */
    @Gff3Validation(name = "FILE_EVENT_RECORDER")
    public static class FileEventRecorder implements Validation {
        final List<String> events = new ArrayList<>();

        @ValidationMethod(rule = "RECORD_ANNOTATION", type = ValidationType.ANNOTATION)
        public void onAnnotation(GFF3Annotation annotation, int line) {
            events.add("validated " + annotation.getAccession());
        }

        @ValidationMethod(rule = "RECORD_FILE", type = ValidationType.FILE)
        public void onFile(GFF3FileSummary file, int line) {
            events.add("file " + new TreeSet<>(file.accessions()));
        }
    }

    /** Reads the whole file through {@code read()} with only the recorder registered. */
    private static void readAllThroughHandler(FileEventRecorder recorder, Path gff3) throws Exception {
        ValidationEngine engine = new ValidationEngineBuilder()
                .disableAutodetectValidationsAndFixes()
                .withValidator(recorder)
                .build();
        try (GFF3FileReader gff3Reader = new GFF3FileReader(engine, gff3)) {
            gff3Reader.readHeader();
            gff3Reader.read(annotation -> recorder.events.add("handled " + annotation.getAccession()));
        }
    }

    private String getAttributeString(Map<String, List<String>> attributes) throws WriteException, IOException {
        try (StringWriter gff3Writer = new StringWriter()) {
            GFF3Annotation annotation = new GFF3Annotation();
            GFF3Feature gff3Feature = TestUtils.createGFF3Feature("ID", "Parent", attributes);
            annotation.addFeature(gff3Feature);
            annotation.writeGFF3String(gff3Writer);

            // retutn only attributes
            return gff3Writer.toString().split("\t")[8].trim();
        }
    }

    /** A GFF3 file with one {@code seq1} region, the given feature lines and a ##FASTA section. */
    private static Path writeGff3(Path dir, String name, String featureLines, String fastaSection) throws IOException {
        Path gff3 = dir.resolve(name);
        Files.writeString(
                gff3, "##gff-version 3\n##sequence-region seq1 1 30\n" + featureLines + "##FASTA\n" + fastaSection);
        return gff3;
    }

    /** Reads the whole file through the engine and returns the engine's TranslationState. */
    private static TranslationState readAll(ValidationEngine engine, Path gff3) throws Exception {
        try (GFF3FileReader gff3Reader = new GFF3FileReader(engine, gff3)) {
            gff3Reader.readHeader();
            while (gff3Reader.readAnnotation() != null) {
                // every feature and annotation goes through the engine
            }
        }
        return engine.getContext().get(TranslationState.class);
    }

    /** Reads the whole file through the engine and returns every annotation, unmerged. */
    private static List<GFF3Annotation> readAnnotations(ValidationEngine engine, Path gff3) throws Exception {
        List<GFF3Annotation> annotations = new ArrayList<>();
        try (GFF3FileReader gff3Reader = new GFF3FileReader(engine, gff3)) {
            gff3Reader.readHeader();
            GFF3Annotation annotation;
            while ((annotation = gff3Reader.readAnnotation()) != null) {
                annotations.add(annotation);
            }
        }
        return annotations;
    }

    /** The errors the engine collected for one rule. */
    private static List<ValidationException> errorsOf(ValidationEngine engine, String rule) {
        return engine.getCollectedErrors().stream()
                .filter(error -> rule.equals(error.getValidationRule()))
                .toList();
    }
}
