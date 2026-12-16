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
import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.Optional;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicReference;
import java.util.function.Consumer;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.flatfile.reader.ReaderOptions;
import uk.ac.ebi.embl.flatfile.reader.embl.EmblEntryReader;
import uk.ac.ebi.embl.gff3tools.Converter;
import uk.ac.ebi.embl.gff3tools.exception.*;
import uk.ac.ebi.embl.gff3tools.gff3.*;
import uk.ac.ebi.embl.gff3tools.metadata.MasterEntryJsonWriter;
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

    private static final Logger LOGGER = LoggerFactory.getLogger(FFToGff3Converter.class);

    private final ValidationEngine validationEngine;
    private final Path masterOutputPath;
    private final Consumer<MasterMetadata> masterSink;
    private boolean skipEmptyAnnotations;
    private MetricsCollector metrics;
    private List<String> skippedEmptyAnnotations = List.of();

    public FFToGff3Converter(ValidationEngine validationEngine) {
        this(validationEngine, (Path) null);
    }

    /**
     * @param masterOutputPath when not null, a master-entry JSON describing the (first) flat file
     *     entry is written there as a by-product, once the conversion has completed without errors
     */
    public FFToGff3Converter(ValidationEngine validationEngine, Path masterOutputPath) {
        this.validationEngine = validationEngine;
        this.masterOutputPath = masterOutputPath;
        this.masterSink = null;
    }

    /**
     * As {@link #FFToGff3Converter(ValidationEngine, Path)}, but the master record is handed to
     * {@code masterSink} instead of being written, so the caller can persist it once its own output
     * is safely in place. The sink is called only after the conversion completed without errors;
     * an input with no entry fails with a {@link ReadException} as it does when writing.
     */
    public FFToGff3Converter(ValidationEngine validationEngine, Consumer<MasterMetadata> masterSink) {
        this.validationEngine = validationEngine;
        this.masterOutputPath = null;
        this.masterSink = masterSink;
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
        AtomicReference<MasterMetadata> firstEntryMaster = new AtomicReference<>();
        GFF3File file = fftogff3.from(entryReader, resolveMasterMetadata(), firstEntryObserver(firstEntryMaster));
        skippedEmptyAnnotations = fftogff3.getSkippedEmptyAnnotations();
        file.writeGFF3String(writer);

        // Check for collected errors at end of processing
        validationEngine.throwIfErrorsCollected();

        writeMasterEntry(firstEntryMaster.get());
    }

    /**
     * Observer that builds the master record from the first entry only (a master describes one
     * record). It runs before conversion, which may modify the entry.
     */
    private Consumer<Entry> firstEntryObserver(AtomicReference<MasterMetadata> firstEntryMaster) {
        if (masterOutputPath == null && masterSink == null) {
            return entry -> {};
        }
        AtomicBoolean warned = new AtomicBoolean();
        return entry -> {
            if (firstEntryMaster.get() == null) {
                firstEntryMaster.set(MasterEntryJsonWriter.fromEntry(entry));
            } else if (warned.compareAndSet(false, true)) {
                LOGGER.warn("Input has more than one entry; the master entry JSON describes only the first");
            }
        };
    }

    private void writeMasterEntry(MasterMetadata master) throws ReadException, WriteException {
        if (masterOutputPath == null && masterSink == null) {
            return;
        }
        if (master == null) {
            throw new ReadException("No entry found in the input; cannot write the master entry");
        }
        if (masterSink != null) {
            masterSink.accept(master);
            return;
        }
        try {
            MasterEntryJsonWriter.write(master, masterOutputPath);
        } catch (IOException e) {
            throw new WriteException(e);
        }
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
