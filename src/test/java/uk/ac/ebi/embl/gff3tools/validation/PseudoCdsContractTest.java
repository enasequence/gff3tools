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
package uk.ac.ebi.embl.gff3tools.validation;

import static org.junit.jupiter.api.Assertions.*;
import static uk.ac.ebi.embl.gff3tools.TestUtils.reportsOf;

import java.util.Map;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.gff3tools.TestUtils;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Attributes;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.validation.provider.CompositeSequenceProvider;
import uk.ac.ebi.embl.gff3tools.validation.provider.TranslationState;

/** Characterizes rule reports, not unrelated errors from these deliberately minimal annotations. */
class PseudoCdsContractTest {
    private static final String KEY = TranslationState.buildKey("seq1", "cds1");
    private static final String ABSENCE = "CDS_TRANSLATION_ABSENCE";
    private static final String PRESENCE = "CDS_TRANSLATION_PRESENCE";
    private static final String DUPLICATE = "DUPLICATE_FEATURE";

    private static GFF3Feature cds(String id, long start, long end) {
        GFF3Feature feature = TestUtils.createGFF3Feature(id, "CDS", "seq1", start, end, "+");
        feature.addAttribute(GFF3Attributes.TRANSL_TABLE, "11");
        return feature;
    }

    private static ValidationEngine run(String sequence, String submitted, GFF3Feature... features)
            throws ValidationException {
        ValidationEngineBuilder builder = new ValidationEngineBuilder().failFast(false);
        if (sequence != null) {
            CompositeSequenceProvider provider = new CompositeSequenceProvider();
            provider.addSource(TestUtils.inMemorySequenceSource(Map.of("seq1", sequence)));
            builder.withProvider(provider);
        }
        ValidationEngine engine = builder.build();
        if (submitted != null) {
            engine.getContext().get(TranslationState.class).record(KEY, submitted, null);
        }
        for (GFF3Feature feature : features) engine.validate(feature, 2);
        engine.validate(TestUtils.createGFF3Annotation("seq1", 1, 30, features), 3);
        return engine;
    }

    private static int errors(ValidationEngine engine, String rule) {
        return reportsOf(engine.getCollectedErrors(), rule).size();
    }

    @Test
    void pseudoWithoutTranslationPassesEvenWithProteinId() throws Exception {
        GFF3Feature feature = cds("cds1", 1, 18);
        feature.addAttribute(GFF3Attributes.PSEUDO, "true");
        feature.addAttribute(GFF3Attributes.PROTEIN_ID, "protein1");
        ValidationEngine engine = run("ATGAAATTTGGGCCCTAAGGGGGGGGGGGG", null, feature);
        assertEquals(0, errors(engine, ABSENCE));
        assertEquals(0, errors(engine, PRESENCE));
        assertTrue(feature.hasAttribute(GFF3Attributes.PROTEIN_ID));
    }

    @Test
    void pseudoInlineTranslationFailsAfterFeatureFixRemovesAttribute() throws Exception {
        GFF3Feature feature = cds("cds1", 1, 18);
        feature.addAttribute(GFF3Attributes.PSEUDO, "true");
        feature.addAttribute(GFF3Attributes.TRANSLATION, "MKFGP");
        ValidationEngine engine = run(null, null, feature);
        assertFalse(feature.hasAttribute(GFF3Attributes.TRANSLATION));
        assertEquals(1, errors(engine, ABSENCE));
    }

    @Test
    void pseudoFastaTranslationFailsEvenWithoutSequenceLookup() throws Exception {
        GFF3Feature feature = cds("cds1", 1, 18);
        feature.addAttribute(GFF3Attributes.PSEUDO, "true");
        assertEquals(1, errors(run(null, "MKFGP", feature), ABSENCE));
    }

    @Test
    void pseudoOnLaterJoinSegmentExemptsWholeJoinAndRejectsSubmittedTranslation() throws Exception {
        GFF3Feature first = cds("cds1", 1, 9);
        GFF3Feature second = cds("cds1", 13, 21);
        second.addAttribute(GFF3Attributes.PSEUDO, "true");
        ValidationEngine engine = run("ATGAAATTTCCCGGGCCCTAAGGGGGGGGG", "MKFGP", first, second);
        assertEquals(1, errors(engine, ABSENCE));
        assertEquals(0, errors(engine, PRESENCE));
    }

    @Test
    void normalJoinedCdsStillGeneratesTranslation() throws Exception {
        ValidationEngine engine = run("ATGAAATTTCCCGGGCCCTAAGGGGGGGGG", null, cds("cds1", 1, 9), cds("cds1", 13, 21));
        assertEquals(
                "MKFGP",
                engine.getContext().get(TranslationState.class).get(KEY).newTranslation());
        assertEquals(0, errors(engine, ABSENCE));
        assertEquals(0, errors(engine, PRESENCE));
    }

    @Test
    void proteinIdDuplicateWithDistinctIdAttributesFailsWithOrWithoutPseudo() throws Exception {
        for (boolean pseudo : new boolean[] {false, true}) {
            GFF3Feature first = cds("cds1", 1, 9);
            if (pseudo) first.addAttribute(GFF3Attributes.PSEUDO, "true");
            first.addAttribute(GFF3Attributes.ATTRIBUTE_ID, "cds1");
            first.addAttribute(GFF3Attributes.PROTEIN_ID, "protein1");
            GFF3Feature second = cds("cds2", 13, 21);
            second.addAttribute(GFF3Attributes.ATTRIBUTE_ID, "cds2");
            second.addAttribute(GFF3Attributes.PROTEIN_ID, "protein1");
            assertEquals(1, errors(run(null, null, first, second), DUPLICATE), "pseudo=" + pseudo);
        }
    }

    @Test
    void proteinIdDuplicateWithoutIdAttributesIsNotReported() throws Exception {
        // The constructor's feature ID is separate from the ID attribute used by the rule.
        GFF3Feature first = cds("cds1", 1, 9);
        GFF3Feature second = cds("cds2", 13, 21);
        first.addAttribute(GFF3Attributes.PROTEIN_ID, "protein1");
        second.addAttribute(GFF3Attributes.PROTEIN_ID, "protein1");
        assertEquals(0, errors(run(null, null, first, second), DUPLICATE));
    }

    @Test
    void sameProteinIdOnJoinedSegmentsIsNotDuplicate() throws Exception {
        GFF3Feature first = cds("cds1", 1, 9);
        GFF3Feature second = cds("cds1", 13, 21);
        first.addAttribute(GFF3Attributes.ATTRIBUTE_ID, "cds1");
        second.addAttribute(GFF3Attributes.ATTRIBUTE_ID, "cds1");
        first.addAttribute(GFF3Attributes.PROTEIN_ID, "protein1");
        second.addAttribute(GFF3Attributes.PROTEIN_ID, "protein1");
        assertEquals(0, errors(run(null, null, first, second), DUPLICATE));
    }
}
