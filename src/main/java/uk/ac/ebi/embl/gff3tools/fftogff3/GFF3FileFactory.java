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

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Optional;
import java.util.function.Consumer;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.flatfile.reader.embl.EmblEntryReader;
import uk.ac.ebi.embl.gff3tools.exception.ReadException;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Annotation;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3File;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3Header;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3Species;
import uk.ac.ebi.embl.gff3tools.gff3.reader.GFF3FileReader;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadata;
import uk.ac.ebi.embl.gff3tools.validation.ValidationEngine;
import uk.ac.ebi.embl.gff3tools.validation.provider.TranslationState;

/**
 * Builds {@link GFF3File} documents from the two sources gff3tools converts: EMBL flat files
 * ({@link #from}) and already-parsed GFF3 annotations ({@link #fromAnnotationAndReader}).
 */
public class GFF3FileFactory {

    private final ValidationEngine engine;

    /**
     * @param engine the validation engine whose context supplies translations and parsing
     *     warnings; used by {@link #from} only
     */
    public GFF3FileFactory(ValidationEngine engine) {
        this.engine = engine;
    }

    /**
     * Converts an EMBL flat file into a GFF3 document, one annotation per entry.
     *
     * <p>Translations come from the engine's {@link TranslationState}: each entry's
     * {@code /translation}, or the generated one when sequences are given.
     *
     * <p>The {@code ##gff-version} directive is always {@link #HEADER_VERSION}, whatever the
     * source says, and {@code ##species} comes from the first entry that yields one — a
     * mixed-organism flat file loses the rest without a diagnostic.
     *
     * @param entryReader reader over the flat file; consumed to exhaustion
     * @param masterMetadata metadata whose scientific name or taxon takes precedence when deriving
     *     {@code ##species}; may be null, in which case the first entry's source feature is used
     * @return a document containing every entry as an annotation, with its translations
     * @throws ValidationException if an entry fails validation
     * @throws ReadException if the flat file cannot be read
     */
    public GFF3File from(EmblEntryReader entryReader, MasterMetadata masterMetadata)
            throws ValidationException, ReadException {
        return from(entryReader, masterMetadata, entry -> {});
    }

    /**
     * As {@link #from(EmblEntryReader, MasterMetadata)}, and hands each entry to {@code entryObserver}
     * as it is read, before the entry is converted (conversion may modify it).
     */
    public GFF3File from(EmblEntryReader entryReader, MasterMetadata masterMetadata, Consumer<Entry> entryObserver)
            throws ValidationException, ReadException {
        GFF3Header header = GFF3Header.validated();
        GFF3Species species = null;
        List<GFF3Annotation> annotations = new ArrayList<>();
        GFF3DirectivesFactory directivesFactory = new GFF3DirectivesFactory();
        GFF3AnnotationFactory annotationFactory = new GFF3AnnotationFactory(engine, directivesFactory);
        try {
            while (entryReader.read() != null && entryReader.isEntry()) {
                Entry entry = entryReader.getEntry();
                entryObserver.accept(entry);
                if (species == null) {
                    species = directivesFactory.createSpecies(entry, masterMetadata);
                }
                GFF3Annotation annotation = annotationFactory.from(entry);
                annotations.add(annotation);
                // The entry validated and handled, so its sequence can be released.
                engine.releaseSequence(annotation.getAccession());
            }
        } catch (IOException e) {
            throw new ReadException(e);
        }

        TranslationState translationState = engine.getContext().contains(TranslationState.class)
                ? engine.getContext().get(TranslationState.class)
                : null;

        return GFF3File.builder()
                .header(header)
                .species(species)
                .annotations(annotations)
                .translationState(translationState)
                .writeAnnotationFasta(true)
                .parsingWarnings(engine.getParsingWarnings())
                .build();
    }

    /**
     * Creates a GFF3 document from already-parsed annotations and the reader they came from.
     *
     * <p>Pass a subset of the reader's annotations to get a document with just those and their
     * translations. That is how one submission is split into several documents.
     *
     * <p>Translations, limited to the accessions of {@code annotations}, come from the first source
     * that has any:
     * <ol>
     *   <li>the {@link TranslationState} in the reader's validation context, when there is one;
     *   <li>otherwise the source GFF3's {@code ##FASTA} (e.g. a read-only engine);
     *   <li>{@code existingTranslationFilePathFallback}.
     * </ol>
     *
     * <p>The header carries the source's {@code #!insdc-gff-version} as it is, unchecked, or none
     * when the source has none: splitting a document doesn't validate it, so it doesn't change the
     * INSDC version either. To write a document that was validated, pass the header to
     * {@link #fromAnnotationAndReader(GFF3Header, List, GFF3FileReader, boolean, Optional)}.
     *
     * @param annotations the annotations the document contains; may be a subset of the reader's
     * @param gff3FileReader the reader those annotations came from, after it has read them;
     *     supplies {@code ##species}, {@code #!insdc-gff-version}, the validation context, parsing
     *     warnings and the source {@code ##FASTA}
     * @param appendTranslationFasta whether to write translations at all; {@code false} gives a
     *     features-only document
     * @param existingTranslationFilePathFallback a translation FASTA, used only when the sources
     *     above give nothing; {@link Optional#empty()} for none
     * @return a document holding the given annotations, and their translations when requested
     */
    public static GFF3File fromAnnotationAndReader(
            List<GFF3Annotation> annotations,
            GFF3FileReader gff3FileReader,
            boolean appendTranslationFasta,
            Optional<Path> existingTranslationFilePathFallback) {
        return fromAnnotationAndReader(
                new GFF3Header(GFF3Header.DEFAULT_VERSION, gff3FileReader.getInsdcGffVersion()),
                annotations,
                gff3FileReader,
                appendTranslationFasta,
                existingTranslationFilePathFallback);
    }

    /**
     * As {@link #fromAnnotationAndReader(List, GFF3FileReader, boolean, Optional)}, with the given
     * header instead of one carrying the source's {@code #!insdc-gff-version}. For a document that
     * was validated, pass {@link GFF3Header#validated()}: the source's INSDC version, if any, is
     * replaced by the current one.
     *
     * @param header the document's {@code ##gff-version} and {@code #!insdc-gff-version} lines
     */
    public static GFF3File fromAnnotationAndReader(
            GFF3Header header,
            List<GFF3Annotation> annotations,
            GFF3FileReader gff3FileReader,
            boolean appendTranslationFasta,
            Optional<Path> existingTranslationFilePathFallback) {

        TranslationState translationState =
                gff3FileReader.getValidationEngine().getContext().contains(TranslationState.class)
                        ? gff3FileReader.getValidationEngine().getContext().get(TranslationState.class)
                        : null;

        return GFF3File.builder()
                .header(header)
                .species(gff3FileReader.gff3Species)
                .annotations(annotations)
                .gff3Reader(gff3FileReader)
                .fastaFilePath(
                        existingTranslationFilePathFallback.isPresent()
                                ? existingTranslationFilePathFallback.get()
                                : null)
                .writeAnnotationFasta(appendTranslationFasta)
                .parsingWarnings(gff3FileReader.getValidationEngine().getParsingWarnings())
                .translationState(translationState)
                .build();
    }
}
