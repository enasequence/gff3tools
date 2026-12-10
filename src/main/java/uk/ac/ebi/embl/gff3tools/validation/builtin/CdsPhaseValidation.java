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
import static uk.ac.ebi.embl.gff3tools.validation.meta.ValidationType.FEATURE;

import java.util.*;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Annotation;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Attributes;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.utils.CdsLayout;
import uk.ac.ebi.embl.gff3tools.utils.OntologyClient;
import uk.ac.ebi.embl.gff3tools.utils.OntologyTerm;
import uk.ac.ebi.embl.gff3tools.utils.ValidationUtils;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;
import uk.ac.ebi.embl.gff3tools.validation.meta.*;

/**
 * The phase (GFF3 column 8) of a CDS's rows: the number of bases to skip from a row's 5' end to reach
 * the first complete codon. All phase validations live here, in the order they run; the phase fixes
 * live in {@code CdsPhaseFix}.
 *
 * <ul>
 *   <li>{@code CDS_PHASE_INVALID}: every CDS row has phase 0, 1 or 2, as the GFF3 specification
 *       requires.
 *   <li>{@code CDS_PHASE_CODON_START_MISMATCH}: the phase of the 5'-most row and {@code codon_start}
 *       state the same reading frame ({@code phase = codon_start - 1}), so they must agree.
 *   <li>{@code CDS_PHASE_INCONSISTENT}: each later row's phase follows from the 5'-most row's phase
 *       and the lengths of the rows before it.
 * </ul>
 *
 * <p>The 5'-most row is the first in the reading order {@link CdsLayout} gives, the order the CDS is
 * translated in. From a flat file, a {@code /phase} qualifier becomes column 8 and
 * {@code /codon_start} the {@code codon_start} attribute, so both rules cover flat file input too.
 */
@Gff3Validation(name = "CDS_PHASE", description = "The phase of each CDS row is valid and agrees with codon_start")
public class CdsPhaseValidation implements Validation {

    private static final String PHASE_INVALID_RULE = "CDS_PHASE_INVALID";
    private static final String CODON_START_MISMATCH_RULE = "CDS_PHASE_CODON_START_MISMATCH";
    private static final String INCONSISTENT_RULE = "CDS_PHASE_INCONSISTENT";

    private static final Set<String> VALID_PHASES = Set.of("0", "1", "2");
    private static final Set<String> VALID_CODON_START = Set.of("1", "2", "3");

    private static final String PHASE_INVALID_MESSAGE =
            "The phase of CDS%s at %s is \"%s\", but a CDS row must have phase 0, 1 or 2.";

    private static final String CODON_START_MISMATCH_MESSAGE =
            "The phase of the first coding part of CDS \"%s\" at %s is %d, but codon_start is %d, which needs "
                    + "phase %d. Correct either the phase or codon_start.";

    private static final String INCONSISTENT_MESSAGE =
            "The phase of CDS \"%s\" at %s is %d, but it must be %d to continue the reading frame of the parts "
                    + "before it.";

    @InjectContext
    private ValidationContext context;

    @ValidationMethod(rule = PHASE_INVALID_RULE, description = "Every CDS row has phase 0, 1 or 2", type = FEATURE)
    public void validatePhaseInvalid(GFF3Feature feature, int line) throws ValidationException {
        if (!isCds(feature) || VALID_PHASES.contains(feature.getPhase())) {
            return;
        }

        // Rule: a CDS row's phase must be 0, 1 or 2.
        String name = feature.getId().map(id -> " \"" + id + "\"").orElse("");
        throw new ValidationException(
                line,
                PHASE_INVALID_MESSAGE.formatted(name, ValidationUtils.getLocationString(feature), feature.getPhase()));
    }

    @ValidationMethod(
            rule = CODON_START_MISMATCH_RULE,
            description = "The phase of a CDS's 5'-most row agrees with its codon_start",
            type = ANNOTATION)
    public void validateCodonStartMismatch(GFF3Annotation annotation, int line) throws ValidationException {
        List<String> violations = new ArrayList<>();

        // Rows without an ID are skipped: each would be grouped on its own and taken as a 5'-most row.
        Collection<List<GFF3Feature>> cdsGroups = ValidationUtils.groupFeaturesById(
                        annotation, feature -> isCds(feature) && feature.getId().isPresent())
                .values();
        for (List<GFF3Feature> rows : cdsGroups) {
            List<GFF3Feature> readingOrder = new CdsLayout(rows).readingOrder();
            GFF3Feature fivePrimeMost = readingOrder.get(0);

            Optional<Integer> phase = parsePhase(fivePrimeMost);
            Optional<Integer> codonStart = findCodonStartOnCdsGroup(readingOrder);
            if (phase.isEmpty() || codonStart.isEmpty()) {
                continue;
            }

            // Rule: the 5'-most row's phase is codon_start - 1.
            int expectedPhase = codonStart.get() - 1;
            if (phase.get() != expectedPhase) {
                violations.add(CODON_START_MISMATCH_MESSAGE.formatted(
                        fivePrimeMost.getId().orElseThrow(),
                        ValidationUtils.getLocationString(fivePrimeMost),
                        phase.get(),
                        codonStart.get(),
                        expectedPhase));
            }
        }

        if (!violations.isEmpty()) {
            throw new ValidationException(line, String.join("\n", violations));
        }
    }

    @ValidationMethod(
            rule = INCONSISTENT_RULE,
            description =
                    "The phase of each CDS row after the 5'-most one follows from the phase and lengths of the rows before it",
            type = ANNOTATION)
    public void validateInconsistent(GFF3Annotation annotation, int line) throws ValidationException {
        List<String> violations = new ArrayList<>();

        // Rows without an ID are skipped, as in CDS_PHASE_CODON_START_MISMATCH.
        Collection<List<GFF3Feature>> cdsGroups = ValidationUtils.groupFeaturesById(
                        annotation, feature -> isCds(feature) && feature.getId().isPresent())
                .values();
        for (List<GFF3Feature> rows : cdsGroups) {
            if (rows.size() < 2) {
                continue;
            }
            CdsLayout layout = new CdsLayout(rows);
            List<GFF3Feature> readingOrder = layout.readingOrder();
            Optional<Integer> firstPhase = parsePhase(readingOrder.get(0));
            if (firstPhase.isEmpty()) {
                continue;
            }

            // Rule: every expected phase follows from the 5'-most row, so one wrong row is reported once
            // and the rows after it are still checked against the right value.
            List<Integer> expected = layout.phases(firstPhase.get());
            for (int i = 1; i < readingOrder.size(); i++) {
                GFF3Feature row = readingOrder.get(i);
                Optional<Integer> phase = parsePhase(row);
                if (phase.isPresent() && !phase.get().equals(expected.get(i))) {
                    violations.add(INCONSISTENT_MESSAGE.formatted(
                            row.getId().orElseThrow(),
                            ValidationUtils.getLocationString(row),
                            phase.get(),
                            expected.get(i)));
                }
            }
        }

        if (!violations.isEmpty()) {
            throw new ValidationException(line, String.join("\n", violations));
        }
    }

    /** The row's phase where it is 0, 1 or 2; anything else is {@code CDS_PHASE_INVALID}'s to report. */
    private Optional<Integer> parsePhase(GFF3Feature row) {
        return VALID_PHASES.contains(row.getPhase()) ? Optional.of(Integer.parseInt(row.getPhase())) : Optional.empty();
    }

    /**
     * The codon_start of the 5'-most row, else of the first row in reading order that has one, where
     * it is 1, 2 or 3. Any other value is left alone here.
     */
    private Optional<Integer> findCodonStartOnCdsGroup(List<GFF3Feature> cdsGroupInReadingOrder) {
        return cdsGroupInReadingOrder.stream()
                .map(row -> row.getAttribute(GFF3Attributes.CODON_START))
                .flatMap(Optional::stream)
                .findFirst()
                .map(String::trim)
                .filter(VALID_CODON_START::contains)
                .map(Integer::parseInt);
    }

    private boolean isCds(GFF3Feature feature) {
        return context.get(OntologyClient.class).isSoTerm(feature.getName(), OntologyTerm.CDS.ID);
    }
}
