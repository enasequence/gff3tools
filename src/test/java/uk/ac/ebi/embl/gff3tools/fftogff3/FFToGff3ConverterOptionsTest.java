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
package uk.ac.ebi.embl.gff3tools.fftogff3;

import static org.junit.jupiter.api.Assertions.*;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.StringWriter;
import java.util.List;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.gff3tools.TestUtils;
import uk.ac.ebi.embl.gff3tools.metrics.Gff3Metrics;
import uk.ac.ebi.embl.gff3tools.metrics.Gff3Metrics.AnnotationMetrics;
import uk.ac.ebi.embl.gff3tools.metrics.Gff3Metrics.FeatureCount;
import uk.ac.ebi.embl.gff3tools.metrics.MetricsCollector;
import uk.ac.ebi.embl.gff3tools.validation.ValidationEngine;
import uk.ac.ebi.embl.gff3tools.validation.ValidationEngineBuilder;

class FFToGff3ConverterOptionsTest {

    private static final String EMPTY_AND_ANNOTATED = "fftogff3_options/empty_and_annotated_entries.embl";

    @Test
    void byDefaultKeepsEmptyEntriesAndCollectsNoMetrics() throws Exception {
        try (ValidationEngine engine = new ValidationEngineBuilder().build()) {
            FFToGff3Converter converter = new FFToGff3Converter(engine);

            String gff3 = convert(converter, EMPTY_AND_ANNOTATED);

            assertTrue(gff3.contains("##sequence-region CACUVO010000001.1 1 59081"));
            assertTrue(gff3.contains("##sequence-region CACUVO010000002.1 1 266666"));
            assertTrue(gff3.contains("##sequence-region CACUVO010000003.1 1 266666"));
            assertEquals(List.of(), converter.getSkippedEmptyAnnotations());
            assertTrue(converter.getMetrics().isEmpty());
        }
    }

    @Test
    void skipEmptyAnnotationsLeavesOutEntriesWithOnlyASource() throws Exception {
        try (ValidationEngine engine = new ValidationEngineBuilder().build()) {
            FFToGff3Converter converter = new FFToGff3Converter(engine).skipEmptyAnnotations();

            String gff3 = convert(converter, EMPTY_AND_ANNOTATED);

            assertEquals(
                    String.join(
                            "\n",
                            "##gff-version 3.1.26",
                            "##sequence-region CACUVO010000002.1 1 266666",
                            "CACUVO010000002.1\t.\tgene\t666\t888\t.\t+\t.\tID=gene_another;gene=another;",
                            "CACUVO010000002.1\t.\tgene\t800\t900\t.\t+\t.\tID=gene_overlapping;gene=overlapping;"),
                    gff3.trim());
            assertEquals(List.of("CACUVO010000001.1", "CACUVO010000003.1"), converter.getSkippedEmptyAnnotations());
        }
    }

    @Test
    void skipEmptyAnnotationsKeepsACircularEntryWithOnlyASource() throws Exception {
        try (ValidationEngine engine = new ValidationEngineBuilder().build()) {
            FFToGff3Converter converter = new FFToGff3Converter(engine).skipEmptyAnnotations();

            String gff3 = convert(converter, "fftogff3_rules/circular_missing_landmark.embl");

            assertTrue(gff3.contains("BN000065.1\t.\tregion\t1\t315242\t.\t+\t.\tID=BN000065.1;Is_circular=true;"));
            assertEquals(List.of(), converter.getSkippedEmptyAnnotations());
        }
    }

    @Test
    void collectMetricsCountsOnlyTheAnnotationsWritten() throws Exception {
        try (ValidationEngine engine = new ValidationEngineBuilder().build()) {
            FFToGff3Converter converter =
                    new FFToGff3Converter(engine).skipEmptyAnnotations().collectMetrics();

            convert(converter, EMPTY_AND_ANNOTATED);

            Gff3Metrics metrics = converter.getMetrics().orElseThrow();
            assertEquals("3.1.26", metrics.gff3Spec(), "the version written into the output");
            assertEquals(2, metrics.totalFeatures());
            // The two genes overlap on 800..888, so their bases are the union 666..900.
            assertEquals(
                    List.of(new AnnotationMetrics(
                            "CACUVO010000002.1", 266666, 2, List.of(new FeatureCount("gene", 2, 235)))),
                    metrics.annotations());
        }
    }

    @Test
    void collectMetricsWithoutSkippingListsEmptyEntriesWithNoFeatures() throws Exception {
        try (ValidationEngine engine = new ValidationEngineBuilder().build()) {
            FFToGff3Converter converter = new FFToGff3Converter(engine).collectMetrics();

            convert(converter, EMPTY_AND_ANNOTATED);

            List<AnnotationMetrics> annotations =
                    converter.getMetrics().orElseThrow().annotations();
            assertEquals(
                    List.of("CACUVO010000001.1", "CACUVO010000002.1", "CACUVO010000003.1"),
                    annotations.stream().map(AnnotationMetrics::accession).toList());
            assertEquals(0, annotations.get(0).totalFeatures());
        }
    }

    @Test
    void engineCollectorStillSeesEveryEntry() throws Exception {
        try (ValidationEngine engine = new ValidationEngineBuilder().build()) {
            MetricsCollector engineMetrics = new MetricsCollector();
            engine.setMetrics(engineMetrics);
            FFToGff3Converter converter =
                    new FFToGff3Converter(engine).skipEmptyAnnotations().collectMetrics();

            convert(converter, EMPTY_AND_ANNOTATED);

            assertEquals(3, engineMetrics.snapshot().annotations().size());
            assertEquals(1, converter.getMetrics().orElseThrow().annotations().size());
        }
    }

    private static String convert(FFToGff3Converter converter, String resource) throws Exception {
        StringWriter out = new StringWriter();
        try (BufferedReader input = TestUtils.getResourceReader(resource);
                BufferedWriter writer = new BufferedWriter(out)) {
            converter.convert(input, writer);
        }
        return out.toString();
    }
}
