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
package uk.ac.ebi.embl.gff3tools.validation.builtin;

import static uk.ac.ebi.embl.gff3tools.validation.meta.ValidationType.ANNOTATION;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import lombok.extern.slf4j.Slf4j;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Annotation;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.sequence.SequenceLookup;
import uk.ac.ebi.embl.gff3tools.utils.OntologyTerm;
import uk.ac.ebi.embl.gff3tools.utils.PseudoLookup;
import uk.ac.ebi.embl.gff3tools.utils.ValidationUtils;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;
import uk.ac.ebi.embl.gff3tools.validation.meta.Gff3Validation;
import uk.ac.ebi.embl.gff3tools.validation.meta.InjectContext;
import uk.ac.ebi.embl.gff3tools.validation.meta.RuleSeverity;
import uk.ac.ebi.embl.gff3tools.validation.meta.ValidationMethod;
import uk.ac.ebi.embl.gff3tools.validation.meta.ValidationPriority;
import uk.ac.ebi.embl.gff3tools.validation.provider.TranslationState;

/**
 * Validates that the newly computed translation of each CDS matches its submitted translation.
 *
 * <p>The submitted translation is the old translation in {@link TranslationState}: the CDS's
 * {@code ##FASTA} protein, recorded by {@code GFF3FileReader} as the feature is read, or else its
 * {@code translation} attribute, recorded by {@code REMOVE_TRANSLATION_ATTRIBUTE}.
 *
 * <p>Runs at {@link ValidationPriority#LOW} — the same tier as {@code TranslationFix}'s
 * {@code TRANSLATION}. Within a tier, fixes run before validations, so by the time this validator
 * executes, the new translations are recorded too.
 *
 * <p>If no old translation existed, this validation is a no-op.
 */
@Slf4j
@Gff3Validation(name = "TRANSLATION_COMPARISON")
public class TranslationComparisonValidation {

    @InjectContext
    private ValidationContext context;

    @ValidationMethod(
            rule = "TRANSLATION_COMPARISON",
            description =
                    "Compare the submitted translation (##FASTA, else the translation attribute) with the newly computed translation",
            type = ANNOTATION,
            severity = RuleSeverity.ERROR,
            priority = ValidationPriority.LOW)
    public void validateTranslation(GFF3Annotation annotation, int line) throws ValidationException {
        if (!context.contains(TranslationState.class)) {
            return;
        }
        TranslationState state = context.get(TranslationState.class);

        // Group CDS features by ID, using the same fallback key as TranslationFix so that
        // groups match 1:1. This relies on no fix modifying feature coordinates before these
        // LOW-priority rules execute.
        Map<String, List<GFF3Feature>> cdsGroups = ValidationUtils.groupFeaturesById(
                annotation, f -> OntologyTerm.CDS.name().equals(f.getName()));

        List<String> mismatches = new ArrayList<>();
        PseudoLookup pseudoLookup = PseudoLookup.of(annotation, context);

        for (Map.Entry<String, List<GFF3Feature>> entry : cdsGroups.entrySet()) {
            // A pseudo CDS is never translated, so there is nothing to compare. Any translation
            // it carries is reported by CDS_TRANSLATION_ABSENCE instead.
            if (pseudoLookup.isPseudo(entry.getValue())) {
                continue;
            }
            // Sort by start position to match TranslationFix's representative selection
            GFF3Feature representative = ValidationUtils.representativeOfFeatureGroup(entry.getValue());
            String key = TranslationState.buildKey(
                    representative.accession(), representative.getId().orElse(null));
            if (key == null) {
                continue;
            }
            TranslationState.TranslationEntry translationEntry = state.get(key);
            if (translationEntry == null || translationEntry.oldTranslation() == null) {
                continue;
            }
            if (translationEntry.newTranslation() == null) {
                if (context.contains(SequenceLookup.class) && context.get(SequenceLookup.class) != null) {
                    mismatches.add(("\nNo new translation for: %s CDS: %d-%d")
                            .formatted(representative.accession(), representative.getStart(), representative.getEnd()));
                }
                continue;
            }

            if (translationEntry.oldTranslation().equals(translationEntry.newTranslation())) {
                log.info("Successfully compared translation for: {}", key);
            } else {
                mismatches.add(
                        ("\nTranslation comparison failed for accession: %s CDS location %d-%d: \nExisting translation: %s \nComputed translation: %s")
                                .formatted(
                                        representative.accession(),
                                        representative.getStart(),
                                        representative.getEnd(),
                                        translationEntry.oldTranslation(),
                                        translationEntry.newTranslation()));
            }
        }

        if (!mismatches.isEmpty()) {
            throw new ValidationException(
                    "TRANSLATION_COMPARISON", line, "Translation mismatch(es): " + String.join("", mismatches));
        }
    }
}
