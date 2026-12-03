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
package uk.ac.ebi.embl.gff3tools.validation.fix;

import static uk.ac.ebi.embl.gff3tools.validation.meta.ValidationType.ANNOTATION;
import static uk.ac.ebi.embl.gff3tools.validation.meta.ValidationType.FEATURE;

import java.util.*;
import java.util.stream.Collectors;
import lombok.extern.slf4j.Slf4j;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Annotation;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Attributes;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.sequence.SequenceLookup;
import uk.ac.ebi.embl.gff3tools.translation.TranslationResult;
import uk.ac.ebi.embl.gff3tools.translation.Translator;
import uk.ac.ebi.embl.gff3tools.utils.CoordinateShiftUtils;
import uk.ac.ebi.embl.gff3tools.utils.OntologyTerm;
import uk.ac.ebi.embl.gff3tools.utils.PseudoLookup;
import uk.ac.ebi.embl.gff3tools.utils.TopologyUtils;
import uk.ac.ebi.embl.gff3tools.utils.ValidationUtils;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;
import uk.ac.ebi.embl.gff3tools.validation.meta.FixMethod;
import uk.ac.ebi.embl.gff3tools.validation.meta.Gff3Fix;
import uk.ac.ebi.embl.gff3tools.validation.meta.InjectContext;
import uk.ac.ebi.embl.gff3tools.validation.meta.ValidationPriority;
import uk.ac.ebi.embl.gff3tools.validation.provider.ConversionDirectionProvider;
import uk.ac.ebi.embl.gff3tools.validation.provider.TranslationState;

/**
 * Fix that generates protein translations from CDS features using a {@link SequenceLookup}.
 *
 * <p>Runs at {@link ValidationPriority#LOW} so that structural fixes
 * (locus tag, pseudogene, attribute corrections) are applied first.
 *
 * <p>Operates at the ANNOTATION level so that multi-segment CDS features (joins)
 * are translated as a single concatenated sequence rather than individually.
 */
@Slf4j
@Gff3Fix(name = "TRANSLATION", description = "Generate protein translations from CDS features")
public class TranslationFix {

    @InjectContext
    private ValidationContext context;

    private final Map<String, Long> sequenceLengthCache = new HashMap<>();

    /**
     * Runs at NORMAL, after {@code TRANSLATION_ATTRIBUTE_FASTA_MISMATCH} (HIGH), so that rule sees the
     * attribute before it is removed here.
     */
    @FixMethod(
            rule = "REMOVE_TRANSLATION_ATTRIBUTE",
            description =
                    "Record the translation attribute into TranslationState when no old translation is recorded yet, and remove it from the feature",
            type = FEATURE)
    public void fixFeature(GFF3Feature feature, int line) {
        if (!feature.hasAttribute(GFF3Attributes.TRANSLATION)) {
            return;
        }

        // GFF3FileReader has already recorded the ##FASTA protein, if there is one. Otherwise the
        // attribute is the submitted translation, and is recorded here.
        String translation = feature.getAttribute(GFF3Attributes.TRANSLATION).orElse(null);
        if (translation != null && !translation.isEmpty() && context.contains(TranslationState.class)) {
            String key = TranslationState.buildKey(
                    feature.accession(), feature.getId().orElse(null));
            if (key != null) {
                TranslationState state = context.get(TranslationState.class);
                TranslationState.TranslationEntry entry = state.get(key);
                if (entry == null
                        || entry.oldTranslation() == null
                        || entry.oldTranslation().isEmpty()) {
                    state.record(key, translation, null);
                }
            }
        }

        log.debug("Removing translation attribute from feature at line {}", line);
        feature.removeAttributeList(GFF3Attributes.TRANSLATION);
    }

    @FixMethod(
            rule = "TRANSLATION",
            description = "Translate CDS features and set the translation attribute",
            type = ANNOTATION,
            priority = ValidationPriority.LOW)
    public void fixAnnotation(GFF3Annotation annotation, int line) throws ValidationException {
        if (!context.contains(SequenceLookup.class)) {
            return;
        }
        SequenceLookup sequenceLookup = context.get(SequenceLookup.class);
        if (sequenceLookup == null) {
            return;
        }

        // Group CDS features by ID (features with the same ID form a join)
        Map<String, List<GFF3Feature>> cdsGroups = ValidationUtils.groupFeaturesById(
                annotation, f -> OntologyTerm.CDS.name().equals(f.getName()));

        Long circularSequenceLength = TopologyUtils.isCircularSequence(annotation.getAccession(), context)
                ? ValidationUtils.resolveSequenceLength(
                        annotation.getSequenceRegion(), annotation.getAccession(), sequenceLengthCache, context)
                : null;

        PseudoLookup pseudoLookup = PseudoLookup.of(annotation, context);
        for (List<GFF3Feature> segments : cdsGroups.values()) {
            translateCdsGroup(segments, sequenceLookup, line, circularSequenceLength, pseudoLookup);
        }
    }

    private void translateCdsGroup(
            List<GFF3Feature> features,
            SequenceLookup sequenceLookup,
            int line,
            Long circularSequenceLength,
            PseudoLookup pseudoLookup)
            throws ValidationException {

        boolean isTransSpliced = features.stream().anyMatch(s -> s.hasAttribute(GFF3Attributes.TRANS_SPLICING));

        List<GFF3Feature> sortedFeatures = new ArrayList<>(features);
        // Sort features by genomic start position when they are not trans-spliced (in virtual
        // space this is also the reading order across the origin).
        if (!isTransSpliced) {
            sortedFeatures.sort(Comparator.comparingLong(GFF3Feature::getStart));
        }

        GFF3Feature representative = sortedFeatures.get(0);
        String oldTranslation = lookupOldTranslation(representative);

        // Skip CDS features with exception attribute (e.g. ribosomal slippage).
        // Check ALL sortedFeatures — any segment carrying the exception applies to the whole join.
        boolean hasException = sortedFeatures.stream()
                .anyMatch(s -> s.getAttribute(GFF3Attributes.EXCEPTION).isPresent());
        if (hasException) {
            // record the old translation as new translation in case of exception
            recordTranslationState(representative, line, oldTranslation, oldTranslation);
            return;
        }

        // Detect mixed-strand segments (trans-spliced feature not flagged with trans_splicing attr).
        long distinctStrands = sortedFeatures.stream()
                .map(GFF3Feature::isComplement)
                .distinct()
                .count();
        boolean hasMixedStrands = distinctStrands > 1;

        try {
            // For mixed-strand (trans-spliced) joins [example: OZ261802
            // join(complement(73411..73524),153918..154146,154688..154713)]
            // Reverse complement each minus-strand segment individually
            // before concatenating — matching sequencetools SegmentFactory per-segment strand logic.
            // For uniform-strand joins, concatenate raw and let the Translator apply overall RC.
            StringBuilder concatenated = new StringBuilder();
            for (GFF3Feature segment : sortedFeatures) {
                // Virtual coordinates (past the end of a circular sequence) continue from base 1.
                String slice = CoordinateShiftUtils.readBases(
                        sequenceLookup,
                        segment.accession(),
                        CoordinateShiftUtils.unwrapOriginSpan(
                                segment.getStart(), segment.getEnd(), circularSequenceLength));
                if (hasMixedStrands && segment.isComplement()) {
                    slice = new String(Translator.reverseComplement(slice.getBytes()));
                }
                concatenated.append(slice);
            }

            Translator translator = new Translator(sortedFeatures);
            if (pseudoLookup.isPseudo(features)) {
                // The Translator only checks the first segment's own attributes. A CDS is also
                // pseudo when a later segment or an ancestor is, and must not be translated.
                translator.setNonTranslating(true);
            }
            if (hasMixedStrands) {
                // Sequence is already strand-corrected per segment; prevent the Translator
                // from applying an additional full-sequence RC.
                translator.setIsComplement(false);
            }
            translator.enableAllFixes();
            TranslationResult result =
                    translator.translate(concatenated.toString().getBytes());

            if (!result.isValid()) {
                throw new ValidationException(
                        "TRANSLATION", line, "Translation failed for CDS: " + result.getErrorMessages());
            }

            String translation = result.getConceptualTranslation();
            if (!translation.isEmpty()) {
                log.debug("Recording translation for CDS feature group at line {}", line);
                recordTranslationState(representative, line, oldTranslation, translation);
            }

            propagateJoinAttributes(sortedFeatures, result, pseudoLookup, line);
        } catch (ValidationException e) {
            throw e;
        } catch (Exception e) {
            throw new ValidationException(
                    "TRANSLATION",
                    line,
                    "Failed to translate CDS feature on sequence '%s': %s"
                            .formatted(representative.getSeqId(), e.getMessage()));
        }
    }

    /**
     * Applies translation-derived partiality and pseudo attributes across multi-segment CDS join segments.
     * 5'/3' partial are assigned to the strand-correct segment (first/last depends on strand),
     * and pseudo is set on all segments. An existing 3' partial is removed when the translation
     * ends in a valid stop codon. These are fixed during FF -> GFF3 and GFF3 -> FF conversion;
     * during validation a {@link ValidationException} is thrown instead.
     */
    private void propagateJoinAttributes(
            List<GFF3Feature> segments, TranslationResult result, PseudoLookup pseudoLookup, int line)
            throws ValidationException {
        if (segments.isEmpty()) {
            return;
        }

        GFF3Feature first = segments.get(0);
        GFF3Feature last = segments.get(segments.size() - 1);

        boolean applyFixes = isFlatfileGff3Conversion();

        // Rule: Fix 5' partiality during FF <-> GFF3 conversion; during validation report it as an error.
        if (result.isFixedFivePrimePartial()) {
            GFF3Feature fivePrimeTarget = first.isComplement() ? last : first;
            if (!fivePrimeTarget.isFivePrimePartial()) {
                if (applyFixes) {
                    fivePrimeTarget.setFivePrimePartial();
                } else {
                    throw new ValidationException(
                            "TRANSLATION",
                            line,
                            "CDS feature at location %d-%d should be 5' partial"
                                    .formatted(fivePrimeTarget.getStart(), fivePrimeTarget.getEnd()));
                }
            }
        }

        if (result.isFixedThreePrimePartial()) {
            applyThreePrimePartial(first, last, applyFixes, line);
        }

        if (result.isRemovedThreePrimePartial()) {
            removeThreePrimePartial(first, last, applyFixes, line);
        }

        // Only propagate pseudo when translation newly determines the CDS is pseudo.
        // We intentionally do not copy an existing pseudo from the first segment to
        // the rest of the group, because such segments should not be treated as one join.
        // Rule: Fix pseudo (internal stop codons) during FF <-> GFF3 conversion; during validation report it as an
        // error.
        if (result.isFixedPseudo()) {
            if (applyFixes) {
                for (GFF3Feature segment : segments) {
                    segment.removeAttributeList(GFF3Attributes.PSEUDO);
                    segment.addAttribute(GFF3Attributes.PSEUDO, "true");
                }
                // The shared lookup was built before this CDS became pseudo; the rules after this fix
                // must see it as pseudo.
                pseudoLookup.markPseudo(segments);
            } else {
                String locations = segments.stream()
                        .map(segment -> segment.getStart() + "-" + segment.getEnd())
                        .collect(Collectors.joining(", "));
                throw new ValidationException(
                        "TRANSLATION",
                        line,
                        "CDS feature at locations %s should be pseudo as its translation contains internal stop codons"
                                .formatted(locations));
            }
        }
    }

    // No stop codon at the 3' end -> make the CDS 3' partial during FF <-> GFF3 conversion;
    // during validation report it as an error.
    private void applyThreePrimePartial(GFF3Feature first, GFF3Feature last, boolean applyFixes, int line)
            throws ValidationException {
        GFF3Feature target = first.isComplement() ? first : last;
        if (target.isThreePrimePartial()) {
            return;
        }
        if (!applyFixes) {
            throw new ValidationException(
                    "TRANSLATION",
                    line,
                    "CDS feature at location %d-%d should be 3' partial".formatted(target.getStart(), target.getEnd()));
        }
        target.setThreePrimePartial();
    }

    // Valid stop codon at a 3' partial end -> remove 3' partial during FF <-> GFF3 conversion;
    // during validation report it as an error. The Translator derives join partiality from either boundary
    // segment, so it is cleared from both.
    private void removeThreePrimePartial(GFF3Feature first, GFF3Feature last, boolean applyFixes, int line)
            throws ValidationException {
        for (GFF3Feature target : List.of(first, last)) {
            if (!target.isThreePrimePartial()) {
                continue;
            }
            if (!applyFixes) {
                throw new ValidationException(
                        "TRANSLATION",
                        line,
                        "CDS feature at location %d-%d should not be 3' partial"
                                .formatted(target.getStart(), target.getEnd()));
            }
            target.removeThreePrimePartial();
        }
    }

    /** Partiality and pseudo are auto-fixed during FF <-> GFF3 conversion; validation reports them as errors. */
    private boolean isFlatfileGff3Conversion() {
        return context.contains(ConversionDirectionProvider.class)
                && context.get(ConversionDirectionProvider.class).isFlatfileGff3Conversion();
    }

    private String lookupOldTranslation(GFF3Feature feature) {
        if (!context.contains(TranslationState.class)) {
            return null;
        }
        String key =
                TranslationState.buildKey(feature.accession(), feature.getId().orElse(null));
        if (key == null) {
            log.debug(
                    "Could not build translation key for feature {} — skipping lookup",
                    feature.getId().orElse("unknown"));
            return null;
        }
        TranslationState.TranslationEntry entry =
                context.get(TranslationState.class).get(key);
        return entry != null ? entry.oldTranslation() : null;
    }

    private void recordTranslationState(GFF3Feature feature, int line, String oldTranslation, String newTranslation) {
        if (!context.contains(TranslationState.class)) {
            return;
        }
        String key =
                TranslationState.buildKey(feature.accession(), feature.getId().orElse(null));
        if (key == null) {
            return;
        }
        TranslationState state = context.get(TranslationState.class);
        state.record(key, oldTranslation, newTranslation);
    }
}
