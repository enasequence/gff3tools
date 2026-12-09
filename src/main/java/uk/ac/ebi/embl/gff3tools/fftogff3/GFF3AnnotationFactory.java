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

import java.util.*;
import java.util.function.Function;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.feature.Feature;
import uk.ac.ebi.embl.api.entry.location.CompoundLocation;
import uk.ac.ebi.embl.api.entry.location.Location;
import uk.ac.ebi.embl.api.entry.qualifier.Qualifier;
import uk.ac.ebi.embl.api.entry.sequence.Sequence;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.*;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3SequenceRegion;
import uk.ac.ebi.embl.gff3tools.utils.CdsLayout;
import uk.ac.ebi.embl.gff3tools.utils.ConversionUtils;
import uk.ac.ebi.embl.gff3tools.utils.CoordinateShiftUtils;
import uk.ac.ebi.embl.gff3tools.utils.Gff3Utils;
import uk.ac.ebi.embl.gff3tools.utils.TopologyUtils;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;
import uk.ac.ebi.embl.gff3tools.validation.ValidationEngine;
import uk.ac.ebi.embl.gff3tools.validation.provider.FlatfileSequenceTopologyProvider;

public class GFF3AnnotationFactory {

    Logger LOG = LoggerFactory.getLogger(GFF3AnnotationFactory.class);

    // Map of features with parent-child relation
    static final Map<String, Set<String>> featureRelationMap = ConversionUtils.getFeatureRelationMap();
    // Base Id ends with _ and digit (e.g. ppk_2)
    static final Pattern incrementIdpattern = Pattern.compile(".*_\\d+$");

    /// Keeps track of all the features belonging to a gene.
    Map<String, List<GFF3Feature>> geneMap;
    /// List of features that do not belong to a gene.
    List<GFF3Feature> nonGeneFeatures;

    // Map of Id with count, used for incrementing when same id is found.
    Map<String, Integer> idMap = new HashMap<>();

    GFF3DirectivesFactory directivesFactory;
    ValidationEngine validationEngine;

    // Sequence length when circular, for writing virtual coordinates; otherwise null.
    Long circularSequenceLength;
    // Per gene, how far its origin-crossing features run past the origin (1..L numbering).
    Map<String, Long> wrappedEndByGene = new HashMap<>();

    /** One GFF3 line of a feature: its span, partiality and strand. */
    private record Segment(long start, long end, boolean startPartial, boolean endPartial, String strand) {}

    public GFF3AnnotationFactory(ValidationEngine validationEngine, GFF3DirectivesFactory directivesFactory) {
        this.validationEngine = validationEngine;
        this.directivesFactory = directivesFactory;
    }

    public GFF3Annotation from(Entry entry) throws ValidationException {

        geneMap = new LinkedHashMap<>();
        nonGeneFeatures = new ArrayList<>();

        String accession = ConversionUtils.getEffectiveAccession(entry);
        LOG.info("Converting entry: {}", accession);
        GFF3SequenceRegion sequenceRegion = directivesFactory.createSequenceRegion(entry);
        recordTopology(sequenceRegion, entry);
        // Same topology as validation, so virtual coordinates are written only where accepted.
        circularSequenceLength =
                TopologyUtils.isCircularSequence(sequenceRegion.accession(), validationEngine.getContext())
                        ? sequenceRegion.end()
                        : null;
        recordWrappedGenes(entry);

        for (Feature feature : entry.getFeatures().stream().sorted().toList()) {

            if (feature.getName().equalsIgnoreCase("source")) {
                continue; // early exit
            }
            buildGeneFeatureMap(sequenceRegion, feature);
        }

        // For circular topologies; We have not found a circular feature so we must
        // include a region
        // encompasing all source.
        if (isCircularTopology(entry) && lacksCircularAttribute()) {
            nonGeneFeatures.add(createLandmarkFeature(sequenceRegion, entry));
        }
        sortFeaturesAndAssignId();

        List<GFF3Feature> features =
                geneMap.values().stream().flatMap(List::stream).collect(Collectors.toList());
        features.addAll(nonGeneFeatures);

        // Create annotation and set values
        GFF3Annotation annotation = new GFF3Annotation();
        annotation.setSequenceRegion(sequenceRegion);
        annotation.setFeatures(features);

        validationEngine.validate(annotation, -1);

        return annotation;
    }

    /** Makes the entry's declared topology visible to the topology-aware rules that validate it. */
    private void recordTopology(GFF3SequenceRegion sequenceRegion, Entry entry) {
        ValidationContext context = validationEngine.getContext();
        if (!context.contains(FlatfileSequenceTopologyProvider.class)) {
            context.register(FlatfileSequenceTopologyProvider.class, new FlatfileSequenceTopologyProvider());
        }
        context.get(FlatfileSequenceTopologyProvider.class)
                .record(sequenceRegion.accession(), entry.getSequence().getTopology());
    }

    private boolean lacksCircularAttribute() {
        return !geneMap.values().stream()
                .flatMap(List::stream)
                .anyMatch(feature -> feature.hasAttribute("Is_circular"));
    }

    private boolean isCircularTopology(Entry entry) {
        return entry.getSequence().getTopology() == Sequence.Topology.CIRCULAR;
    }

    private GFF3Feature createLandmarkFeature(GFF3SequenceRegion sequenceRegion, Entry entry) {
        CompoundLocation<Location> locations = entry.getPrimarySourceFeature().getLocations();
        GFF3Feature feature = new GFF3Feature(
                Optional.of(sequenceRegion.accession()),
                Optional.empty(),
                sequenceRegion.accessionId(),
                sequenceRegion.accessionVersion(),
                ".",
                "region",
                locations.getMinPosition(),
                locations.getMaxPosition(),
                ".",
                "+",
                ".");

        feature.addAttribute("ID", sequenceRegion.accession());
        feature.addAttribute("Is_circular", "true");

        return feature;
    }

    private List<GFF3Feature> transformFeature(
            GFF3SequenceRegion sequenceRegion, Feature ffFeature, Optional<String> geneName)
            throws ValidationException {
        List<GFF3Feature> gff3Features = new ArrayList<>();

        String source = ".";
        String score = ".";

        String featureName = FeatureMapping.getGFF3FeatureName(ffFeature);

        Optional<String> id = Optional.of(getIncrementalId(featureName, geneName));
        Optional<String> parentId = getParentFeature(featureName, geneName);

        Map<String, List<String>> baseAttributes = getAttributeMap(ffFeature);

        geneName.ifPresent(v -> baseAttributes.put("gene", List.of(v)));
        id.ifPresent(v -> baseAttributes.put("ID", List.of(v)));
        parentId.ifPresent(v -> baseAttributes.put(GFF3Attributes.ATTRIBUTE_PARENT, List.of(v)));

        // Translation attribute is left on the feature; TranslationFix captures it
        // into TranslationState during validation, and GFF3File writes the FASTA section.

        VirtualLayout layout = virtualLayout(ffFeature, geneName);
        if (layout != null) {
            shiftPositions(baseAttributes, layout);
        }

        List<Segment> segments = getSegments(ffFeature, layout);
        List<String> phases = getRowPhases(ffFeature, segments, baseAttributes);
        for (int i = 0; i < segments.size(); i++) {
            Segment segment = segments.get(i);
            Map<String, List<String>> attributes = new LinkedHashMap<>(baseAttributes);

            GFF3Feature gff3Feature = new GFF3Feature(
                    id,
                    parentId,
                    sequenceRegion.accessionId(),
                    sequenceRegion.accessionVersion(),
                    source,
                    featureName,
                    segment.start(),
                    segment.end(),
                    score,
                    segment.strand(),
                    phases.get(i));
            gff3Feature.addAttributes(attributes);
            gff3Feature.setCoordinatePartiality(segment.startPartial(), segment.endPartial());
            validationEngine.validate(gff3Feature, -1);
            gff3Features.add(gff3Feature);
        }

        return gff3Features;
    }

    public Map<String, List<String>> getAttributeMap(Feature ffFeature) {
        Map<String, String> qualifierMap = ConversionUtils.getFF2GFF3QualifierMap();
        Map<String, List<String>> attributes = new LinkedHashMap<>();

        ffFeature.getQualifiers().stream()
                .filter(q -> !"gene".equals(q.getName()))
                .forEach(q -> {
                    String key = qualifierMap.getOrDefault(q.getName(), q.getName());
                    String value = q.isValue() ? q.getValue() : "true";
                    Gff3Utils.addAttribute(attributes, key, value);
                });
        return attributes;
    }

    private void buildGeneFeatureMap(GFF3SequenceRegion sequenceRegion, Feature ffFeature) throws ValidationException {

        List<Qualifier> genes = ffFeature.getQualifiers(Qualifier.GENE_QUALIFIER_NAME);

        if (genes.isEmpty()) {
            nonGeneFeatures.addAll(transformFeature(sequenceRegion, ffFeature, Optional.empty()));
        } else {

            for (Qualifier gene : genes) {
                String geneName = gene.getValue();

                List<GFF3Feature> gfFeatures = geneMap.getOrDefault(geneName, new ArrayList<>());

                gfFeatures.addAll(transformFeature(sequenceRegion, ffFeature, Optional.of(geneName)));
                geneMap.put(geneName, gfFeatures);
            }
        }
    }

    private void sortFeaturesAndAssignId() {
        for (String geneName : geneMap.keySet()) {
            List<GFF3Feature> gffFeatures = geneMap.get(geneName);

            // build a tree of parent node and its children
            List<GFF3Feature> rootNode = buildFeatureTree(gffFeatures);

            // Clear and re-add in correct order
            gffFeatures.clear();
            for (GFF3Feature root : rootNode) {
                orderRootAndChildren(gffFeatures, root);
            }
        }
    }

    public List<GFF3Feature> buildFeatureTree(List<GFF3Feature> gffFeatures) {
        List<GFF3Feature> rootNode = new ArrayList<>();

        Map<String, GFF3Feature> idMap = gffFeatures.stream()
                .filter(f -> f.getId().isPresent())
                .collect(Collectors.toMap(
                        f -> f.getId().get(), Function.identity(), (existing, replacement) -> replacement));

        for (GFF3Feature feature : gffFeatures) {
            String parentId = feature.getParentId().orElse(null);
            if (parentId != null && idMap.containsKey(parentId)) {
                GFF3Feature parent = idMap.get(parentId);
                parent.addChild(feature);
                feature.setParent(parent);
            } else {
                rootNode.add(feature);
            }
        }

        return rootNode;
    }

    public void orderRootAndChildren(List<GFF3Feature> gffFeatures, GFF3Feature root) {

        String locusTag = root.getAttribute("locus_tag").orElse(null);
        gffFeatures.add(root);

        // Recursively process children
        for (GFF3Feature child : root.getChildren()) {
            if (child.hasChildren()) {
                orderRootAndChildren(gffFeatures, child);
            } else {
                // Leaf node processing
                if (locusTag != null && !child.hasAttribute("locus_tag")) {
                    // Add parent's locus_tag only when it is not present in children
                    child.addAttribute("locus_tag", locusTag);
                }
                child.removeAttributeList("gene");
                gffFeatures.add(child);
            }
        }

        if (hasParent(root, gffFeatures)) {
            // Parent cleanup
            root.removeAttributeList("gene");
        } else {
            // Child cleanup
            root.removeAttributeList(GFF3Attributes.ATTRIBUTE_PARENT);
        }
    }

    /**
     * The GFF3 lines of a feature, one per location. On a circular sequence a plain path is written in
     * virtual space, merged where it runs straight through the origin, and shifted with its gene.
     */
    private List<Segment> getSegments(Feature ffFeature, VirtualLayout layout) {
        if (layout == null) {
            return locationSegments(ffFeature);
        }
        long length = circularSequenceLength;
        List<Segment> result = new ArrayList<>();
        for (int i = 0; i < layout.path().size(); i++) {
            Segment segment = layout.path().get(i);
            CoordinateShiftUtils.Span span = layout.virtual().get(i);
            Segment shifted = new Segment(
                    span.start(), span.end(), segment.startPartial(), segment.endPartial(), segment.strand());
            Segment previous = result.isEmpty() ? null : result.get(result.size() - 1);
            if (previous != null
                    && CoordinateShiftUtils.continuesAcrossOrigin(
                            new CoordinateShiftUtils.Span(previous.start(), previous.end()), span, length)) {
                result.set(result.size() - 1, mergeAcrossOrigin(previous, shifted));
            } else {
                result.add(shifted);
            }
        }
        return result;
    }

    /** A plain path's locations in plus-strand order and where each lands in virtual space. */
    private record VirtualLayout(List<Segment> path, List<CoordinateShiftUtils.Span> virtual) {}

    /** Null when the locations are written as they are (sequence not circular, or not a plain path). */
    private VirtualLayout virtualLayout(Feature ffFeature, Optional<String> geneName) {
        if (circularSequenceLength == null) {
            return null;
        }
        List<Segment> path = plusStrandPath(ffFeature, locationSegments(ffFeature));
        if (path == null) {
            return null;
        }
        long length = circularSequenceLength;
        List<CoordinateShiftUtils.Span> pieces = path.stream()
                .map(s -> new CoordinateShiftUtils.Span(s.start(), s.end()))
                .toList();
        List<CoordinateShiftUtils.Span> virtual = CoordinateShiftUtils.toVirtualSpace(pieces, length);
        if (virtual.equals(pieces) && liesPastOriginOfGene(pieces, geneName)) {
            virtual = pieces.stream()
                    .map(s -> new CoordinateShiftUtils.Span(s.start() + length, s.end() + length))
                    .toList();
        }
        return new VirtualLayout(path, virtual);
    }

    private List<Segment> locationSegments(Feature ffFeature) {
        CompoundLocation<Location> compoundLocation = ffFeature.getLocations();
        List<Segment> segments = new ArrayList<>();
        for (Location location : compoundLocation.getLocations()) {
            segments.add(new Segment(
                    location.getBeginPosition(),
                    location.getEndPosition(),
                    isFfLocationStartPartial(location),
                    isFfLocationEndPartial(location),
                    getStrand(location, compoundLocation)));
        }
        return segments;
    }

    /** Anticodon and transl_except positions take the shift of the location they lie in. */
    private void shiftPositions(Map<String, List<String>> attributes, VirtualLayout layout) {
        List<CoordinateShiftUtils.Span> pieces = layout.path().stream()
                .map(segment -> new CoordinateShiftUtils.Span(segment.start(), segment.end()))
                .toList();
        for (String key : List.of(GFF3Attributes.ANTI_CODON, GFF3Attributes.TRANSL_EXCEPT)) {
            List<String> values = attributes.get(key);
            if (values != null) {
                attributes.put(
                        key,
                        values.stream()
                                .map(value -> CoordinateShiftUtils.mapPosition(
                                        value,
                                        position -> CoordinateShiftUtils.toVirtualPosition(
                                                position, pieces, layout.virtual())))
                                .toList());
            }
        }
    }

    /**
     * The locations in plus-strand order ({@code join(complement(..),..)} reversed), or null for a
     * trans-spliced, mixed-strand or remote feature, whose order is biological, not a path.
     */
    private List<Segment> plusStrandPath(Feature ffFeature, List<Segment> segments) {
        CompoundLocation<Location> compoundLocation = ffFeature.getLocations();
        if (!ffFeature.getQualifiers(Qualifier.TRANS_SPLICING).isEmpty() || compoundLocation.hasRemoteLocation()) {
            return null;
        }
        long complemented = compoundLocation.getLocations().stream()
                .filter(Location::isComplement)
                .count();
        if (complemented == 0) {
            return segments;
        }
        if (complemented == segments.size() && !compoundLocation.isComplement()) {
            List<Segment> reversed = new ArrayList<>(segments);
            Collections.reverse(reversed);
            return reversed;
        }
        return null;
    }

    /** The low end's partiality from the first piece, the high end's from the second. */
    private Segment mergeAcrossOrigin(Segment first, Segment second) {
        return new Segment(first.start(), second.end(), first.startPartial(), second.endPartial(), first.strand());
    }

    /** Fills {@link #wrappedEndByGene} for the entry. */
    private void recordWrappedGenes(Entry entry) {
        wrappedEndByGene.clear();
        if (circularSequenceLength == null) {
            return;
        }
        long length = circularSequenceLength;
        for (Feature feature : entry.getFeatures()) {
            List<Qualifier> genes = feature.getQualifiers(Qualifier.GENE_QUALIFIER_NAME);
            if (genes.isEmpty() || feature.getLocations() == null) {
                continue;
            }
            List<Segment> segments = new ArrayList<>();
            for (Location location : feature.getLocations().getLocations()) {
                segments.add(new Segment(location.getBeginPosition(), location.getEndPosition(), false, false, ""));
            }
            List<Segment> path = plusStrandPath(feature, segments);
            if (path == null) {
                continue;
            }
            List<CoordinateShiftUtils.Span> spans = path.stream()
                    .map(s -> new CoordinateShiftUtils.Span(s.start(), s.end()))
                    .toList();
            List<CoordinateShiftUtils.Span> virtual = CoordinateShiftUtils.toVirtualSpace(spans, length);
            if (virtual.equals(spans)) {
                continue;
            }
            long wrappedEnd = virtual.stream()
                            .mapToLong(CoordinateShiftUtils.Span::end)
                            .max()
                            .orElse(length)
                    - length;
            for (Qualifier gene : genes) {
                wrappedEndByGene.merge(gene.getValue(), wrappedEnd, Math::max);
            }
        }
    }

    /** Whether the spans lie wholly in the part of their gene that runs past the origin. */
    private boolean liesPastOriginOfGene(List<CoordinateShiftUtils.Span> spans, Optional<String> geneName) {
        Long wrappedEnd = geneName.map(wrappedEndByGene::get).orElse(null);
        return wrappedEnd != null && spans.stream().allMatch(s -> s.end() <= wrappedEnd);
    }

    private String getStrand(Location location, CompoundLocation<Location> compoundLocation) {
        boolean effectivelyComplemented = location.isComplement() || compoundLocation.isComplement();
        return effectivelyComplemented ? "-" : "+";
    }

    private String getPhase(Feature feature) {

        // Rule: Use the phase value if present in a qualified.
        // Rule: If phase qualifier is not present, calculate it only for CDS (default
        // 0) or use "." otherwise

        Qualifier phase = feature.getQualifiers().stream()
                .filter(qualifier -> qualifier.getName().equalsIgnoreCase("phase"))
                .findFirst()
                .orElse(null);
        Qualifier codonStart = feature.getQualifiers().stream()
                .filter(qualifier -> qualifier.getName().equalsIgnoreCase("codon_start"))
                .findFirst()
                .orElse(null);
        if (phase != null) {
            return phase.getValue();
        } else if (feature.getName().equalsIgnoreCase("CDS")) {
            return codonStart == null ? "0" : String.valueOf((Long.parseLong(codonStart.getValue()) - 1));
        }

        return ".";
    }

    /**
     * The phase of each row, in the order of {@code segments}. A CDS's 5'-most row takes
     * {@link #getPhase}, and each later row in reading order follows from the phase and length of the
     * row before it, using the same {@link CdsLayout} that {@code CDS_PHASE_INCONSISTENT} checks with.
     * Other features, single-row CDS and a first phase outside 0..2 keep one value on every row.
     */
    private List<String> getRowPhases(
            Feature ffFeature, List<Segment> segments, Map<String, List<String>> baseAttributes) {
        String firstPhase = getPhase(ffFeature);
        if (!ffFeature.getName().equalsIgnoreCase("CDS")
                || segments.size() < 2
                || !Set.of("0", "1", "2").contains(firstPhase)) {
            return Collections.nCopies(segments.size(), firstPhase);
        }

        // GFF3Feature.phase is final, so the rows are laid out first with only what CdsLayout reads:
        // coordinates, strand and trans_splicing.
        List<GFF3Feature> rows = new ArrayList<>();
        for (Segment segment : segments) {
            GFF3Feature row = new GFF3Feature(
                    Optional.empty(),
                    Optional.empty(),
                    "",
                    Optional.empty(),
                    ".",
                    ffFeature.getName(),
                    segment.start(),
                    segment.end(),
                    ".",
                    segment.strand(),
                    firstPhase);
            if (baseAttributes.containsKey(GFF3Attributes.TRANS_SPLICING)) {
                row.addAttributes(GFF3Attributes.TRANS_SPLICING, baseAttributes.get(GFF3Attributes.TRANS_SPLICING));
            }
            rows.add(row);
        }

        // Rule: each later row's phase follows from the phase and length of the row before it.
        CdsLayout cdsLayout = new CdsLayout(rows);
        List<Integer> phasesInReadingOrder = cdsLayout.phases(Integer.parseInt(firstPhase));
        Map<GFF3Feature, Integer> phaseByRow = new IdentityHashMap<>();
        for (int i = 0; i < phasesInReadingOrder.size(); i++) {
            phaseByRow.put(cdsLayout.readingOrder().get(i), phasesInReadingOrder.get(i));
        }
        return rows.stream().map(row -> String.valueOf(phaseByRow.get(row))).toList();
    }

    /** Flat file location partiality to GFF3 feature partiality */
    private static boolean isFfLocationStartPartial(Location location) {
        return location.isComplement() ? location.isThreePrimePartial() : location.isFivePrimePartial();
    }

    /** Flat file location partiality to GFF3 feature partiality */
    private static boolean isFfLocationEndPartial(Location location) {
        return location.isComplement() ? location.isFivePrimePartial() : location.isThreePrimePartial();
    }

    private boolean hasParent(GFF3Feature feature, List<GFF3Feature> gffFeatures) {
        Optional<String> parentId = feature.getParentId();
        // Check if gffFeatures has the parent
        return parentId.isPresent()
                && gffFeatures.stream().anyMatch(f -> f.getId()
                        .map(id -> id.equalsIgnoreCase(parentId.get()))
                        .orElse(false));
    }

    public String getIncrementalId(String featureName, Optional<String> geneName) {

        String baseId = geneName.filter(gene -> !gene.isEmpty())
                .map(gene -> "%s_%s".formatted(featureName, gene))
                .orElse(featureName);

        // Add ".S" to baseId when the id ends with _ and a digit (e.g ppk_2 -> ppk_2.S)
        if (incrementIdpattern.matcher(baseId).matches()) {
            baseId = baseId + ".S";
        }
        int count = idMap.getOrDefault(baseId, 0);
        idMap.put(baseId, count + 1);

        return count > 0 ? "%s_%d".formatted(baseId, count) : baseId;
    }

    private Optional<String> getParentFeature(String emblFeatureName, Optional<String> geneName) {

        if (!geneName.isPresent()) {
            return Optional.empty();
        }

        List<GFF3Feature> gffFeatures = geneMap.getOrDefault(geneName.orElse(""), Collections.emptyList());
        Set<String> definedParents = featureRelationMap.getOrDefault(emblFeatureName, Collections.emptySet());

        // As the features are ordered by location, iterating the features from last to first to get the immediate
        // parent of a child feature.
        for (int i = gffFeatures.size() - 1; i >= 0; i--) {
            GFF3Feature feature = gffFeatures.get(i);
            if (definedParents.contains(feature.getName())) {
                return feature.getId();
            }
        }
        return Optional.empty();
    }
}
