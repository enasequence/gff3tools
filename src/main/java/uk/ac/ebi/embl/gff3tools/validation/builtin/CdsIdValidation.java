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

import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.utils.OntologyTerm;
import uk.ac.ebi.embl.gff3tools.validation.meta.Gff3Validation;
import uk.ac.ebi.embl.gff3tools.validation.meta.Validation;
import uk.ac.ebi.embl.gff3tools.validation.meta.ValidationMethod;
import uk.ac.ebi.embl.gff3tools.validation.meta.ValidationPriority;
import uk.ac.ebi.embl.gff3tools.validation.meta.ValidationType;

/**
 * The {@code ID} of a CDS's rows.
 *
 * <ul>
 *   <li>{@code CDS_ID_MISSING}: every CDS row has an {@code ID}. The rows of a joined CDS are tied
 *       together only by sharing one, and a CDS's translation is keyed by it.
 * </ul>
 *
 * <p>CDS rows are those whose type is exactly {@code CDS}, the rows {@code TranslationFix} and
 * {@code CdsTranslationValidation} select. A blank {@code ID} counts as missing.
 */
@Gff3Validation(name = "CDS_ID", description = "Every CDS row has an ID")
public class CdsIdValidation implements Validation {

    public static final String MISSING_RULE = "CDS_ID_MISSING";

    private static final String MISSING_MESSAGE =
            "CDS at %s:%d..%d has no ID. Every CDS row has to have a non-blank ID attribute, and all the rows of a joined CDS should have the same ID attribute.";

    @ValidationMethod(
            rule = MISSING_RULE,
            description = "Every CDS row has an ID",
            type = ValidationType.FEATURE,
            priority = ValidationPriority.CRITICAL)
    public void validateIdPresent(GFF3Feature feature, int line) throws ValidationException {
        if (!OntologyTerm.CDS.name().equals(feature.getName())) {
            return;
        }
        // Rule: a CDS row must have a non-blank ID.
        if (feature.getId().filter(id -> !id.isBlank()).isEmpty()) {
            throw new ValidationException(
                    line, MISSING_MESSAGE.formatted(feature.accession(), feature.getStart(), feature.getEnd()));
        }
    }
}
