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

import java.util.Collection;
import java.util.List;
import java.util.Map;
import lombok.extern.slf4j.Slf4j;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Annotation;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Attributes;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.utils.CdsLayout;
import uk.ac.ebi.embl.gff3tools.utils.OntologyClient;
import uk.ac.ebi.embl.gff3tools.utils.OntologyTerm;
import uk.ac.ebi.embl.gff3tools.utils.ValidationUtils;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;
import uk.ac.ebi.embl.gff3tools.validation.meta.Fix;
import uk.ac.ebi.embl.gff3tools.validation.meta.FixMethod;
import uk.ac.ebi.embl.gff3tools.validation.meta.Gff3Fix;
import uk.ac.ebi.embl.gff3tools.validation.meta.InjectContext;
import uk.ac.ebi.embl.gff3tools.validation.meta.ValidationPriority;

/**
 * The phase (GFF3 column 8) of a CDS's rows. All phase fixes live here, in the order they run; the
 * phase validations live in {@code CdsPhaseValidation}.
 *
 * <ul>
 *   <li>{@code CDS_CODON_START_FROM_PHASE}: a CDS without {@code codon_start} whose 5'-most row has
 *       phase 1 or 2 gets {@code codon_start} 2 or 3, which translation and GFF3 → EMBL read the frame
 *       from. Phase 0 adds nothing: frame 1 is already the default.
 * </ul>
 *
 * <p>The 5'-most row is the first in the reading order {@link CdsLayout} gives, the order the CDS is
 * translated in.
 */
@Slf4j
@Gff3Fix(name = "CDS_PHASE", description = "Derives a CDS's codon_start from the phase of its 5'-most row")
public class CdsPhaseFix implements Fix {

    private static final String CODON_START_FROM_PHASE_RULE = "CDS_CODON_START_FROM_PHASE";

    private static final Map<String, String> CODON_START_BY_PHASE = Map.of("1", "2", "2", "3");

    @InjectContext
    private ValidationContext context;

    @FixMethod(
            rule = CODON_START_FROM_PHASE_RULE,
            description = "A CDS without codon_start whose 5'-most row has phase 1 or 2 gets codon_start 2 or 3",
            type = ANNOTATION,
            priority = ValidationPriority.HIGH)
    public void fixCodonStartFromPhase(GFF3Annotation annotation, int line) {
        // Rows without an ID are skipped: each would be grouped on its own and taken as a 5'-most row.
        Collection<List<GFF3Feature>> cdsGroups = ValidationUtils.groupFeaturesById(
                        annotation, feature -> isCds(feature) && feature.getId().isPresent())
                .values();
        for (List<GFF3Feature> rows : cdsGroups) {
            if (rows.stream().anyMatch(row -> row.hasAttribute(GFF3Attributes.CODON_START))) {
                continue;
            }

            // Rule: phase 1 or 2 on the 5'-most row means codon_start 2 or 3. Phase 0 is frame 1, the
            // default, and any other value is CDS_PHASE_INVALID's to report.
            GFF3Feature fivePrimeMost = new CdsLayout(rows).readingOrder().get(0);
            String codonStart = CODON_START_BY_PHASE.get(fivePrimeMost.getPhase());
            if (codonStart == null) {
                continue;
            }

            // Every row gets it, as the readers of codon_start do not all look at the same row.
            rows.forEach(row -> row.addAttribute(GFF3Attributes.CODON_START, codonStart));
            log.info(
                    "Adding {}={} to CDS {} from the phase {} of its row at [{}:{}]",
                    GFF3Attributes.CODON_START,
                    codonStart,
                    fivePrimeMost.getId().orElseThrow(),
                    fivePrimeMost.getPhase(),
                    fivePrimeMost.getStart(),
                    fivePrimeMost.getEnd());
        }
    }

    private boolean isCds(GFF3Feature feature) {
        return context.get(OntologyClient.class).isSoTerm(feature.getName(), OntologyTerm.CDS.ID);
    }
}
