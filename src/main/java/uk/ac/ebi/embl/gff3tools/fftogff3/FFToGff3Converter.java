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

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.util.List;
import java.util.Optional;
import uk.ac.ebi.embl.flatfile.reader.ReaderOptions;
import uk.ac.ebi.embl.flatfile.reader.embl.EmblEntryReader;
import uk.ac.ebi.embl.gff3tools.Converter;
import uk.ac.ebi.embl.gff3tools.exception.*;
import uk.ac.ebi.embl.gff3tools.gff3.*;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadata;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadataProvider;
import uk.ac.ebi.embl.gff3tools.metrics.Gff3Metrics;
import uk.ac.ebi.embl.gff3tools.metrics.MetricsCollector;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;
import uk.ac.ebi.embl.gff3tools.validation.ValidationEngine;

/**
 * Converts an EMBL flat file to GFF3, one annotation per entry.
 *
 * <p>Two options are available to library callers only; the CLI leaves both off:
 * <ul>
 *   <li>{@link #skipEmptyAnnotations()} leaves out entries without features;
 *   <li>{@link #collectMetrics()} counts the features of the annotations written, read back with
 *       {@link #getMetrics()}.
 * </ul>
 */
public class FFToGff3Converter implements Converter {

    private final ValidationEngine validationEngine;
    private boolean skipEmptyAnnotations;
    private MetricsCollector metrics;
    private List<String> skippedEmptyAnnotations = List.of();

    public FFToGff3Converter(ValidationEngine validationEngine) {
        this.validationEngine = validationEngine;
    }

    /**
     * Leaves out of the output every entry that has no features once converted and validated, such
     * as an entry with only a source feature. A circular entry always keeps its generated {@code
     * region} landmark, so it is never left out. The accessions left out are available from {@link
     * #getSkippedEmptyAnnotations()} after {@link #convert}.
     *
     * @return this converter
     */
    public FFToGff3Converter skipEmptyAnnotations() {
        this.skipEmptyAnnotations = true;
        return this;
    }

    /**
     * Collects metrics for the annotations this converter writes: with {@link
     * #skipEmptyAnnotations()}, skipped entries are not counted. Read them with {@link
     * #getMetrics()} after {@link #convert}. This is separate from any collector attached to the
     * validation engine, which still sees every entry.
     *
     * @return this converter
     */
    public FFToGff3Converter collectMetrics() {
        if (metrics == null) {
            metrics = new MetricsCollector();
        }
        return this;
    }

    /**
     * The metrics of the annotations written so far, or empty unless {@link #collectMetrics()} was
     * called. The GFF3 spec is the version written into the output.
     */
    public Optional<Gff3Metrics> getMetrics() {
        return Optional.ofNullable(metrics).map(MetricsCollector::snapshot);
    }

    /**
     * The accessions of the entries the last {@link #convert} left out for having no features, in
     * input order; always empty unless {@link #skipEmptyAnnotations()} was called.
     */
    public List<String> getSkippedEmptyAnnotations() {
        return skippedEmptyAnnotations;
    }

    public void convert(BufferedReader reader, BufferedWriter writer)
            throws ReadException, WriteException, ValidationException {

        EmblEntryReader entryReader =
                new EmblEntryReader(reader, EmblEntryReader.Format.EMBL_FORMAT, "embl_reader", getReaderOptions());

        GFF3FileFactory fftogff3 = new GFF3FileFactory(validationEngine, skipEmptyAnnotations, metrics);
        GFF3File file = fftogff3.from(entryReader, resolveMasterMetadata());
        skippedEmptyAnnotations = fftogff3.getSkippedEmptyAnnotations();
        file.writeGFF3String(writer);

        // Check for collected errors at end of processing
        validationEngine.throwIfErrorsCollected();
    }

    private MasterMetadata resolveMasterMetadata() {
        ValidationContext context = validationEngine.getContext();
        if (!context.contains(MasterMetadataProvider.class)) {
            return null;
        }
        return context.get(MasterMetadataProvider.class).getGlobalMetadata().orElse(null);
    }

    private ReaderOptions getReaderOptions() {
        ReaderOptions readerOptions = new ReaderOptions();
        readerOptions.setIgnoreSequence(true);
        return readerOptions;
    }
}
