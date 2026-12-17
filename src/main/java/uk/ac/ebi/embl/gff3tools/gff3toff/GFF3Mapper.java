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
package uk.ac.ebi.embl.gff3tools.gff3toff;

import java.nio.ByteBuffer;
import java.util.*;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.EntryFactory;
import uk.ac.ebi.embl.api.entry.Text;
import uk.ac.ebi.embl.api.entry.feature.Feature;
import uk.ac.ebi.embl.api.entry.feature.FeatureFactory;
import uk.ac.ebi.embl.api.entry.feature.SourceFeature;
import uk.ac.ebi.embl.api.entry.location.*;
import uk.ac.ebi.embl.api.entry.qualifier.Qualifier;
import uk.ac.ebi.embl.api.entry.qualifier.QualifierFactory;
import uk.ac.ebi.embl.api.entry.reference.Reference;
import uk.ac.ebi.embl.api.entry.sequence.Sequence;
import uk.ac.ebi.embl.api.entry.sequence.SequenceFactory;
import uk.ac.ebi.embl.gff3tools.exception.ReadException;
import uk.ac.ebi.embl.gff3tools.exception.ValidationException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Annotation;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Attributes;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Feature;
import uk.ac.ebi.embl.gff3tools.gff3.TranslationKey;
import uk.ac.ebi.embl.gff3tools.gff3.directives.*;
import uk.ac.ebi.embl.gff3tools.gff3.reader.GFF3FileReader;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadataProvider;
import uk.ac.ebi.embl.gff3tools.sequence.SequenceLookup;
import uk.ac.ebi.embl.gff3tools.sequence.fasta.header.FastaHeaderProvider;
import uk.ac.ebi.embl.gff3tools.sequence.fasta.header.utils.ControlledVocabularyUtils;
import uk.ac.ebi.embl.gff3tools.sequence.fasta.header.utils.FastaHeader;
import uk.ac.ebi.embl.gff3tools.utils.ConversionEntry;
import uk.ac.ebi.embl.gff3tools.utils.ConversionUtils;
import uk.ac.ebi.embl.gff3tools.utils.CoordinateShiftUtils;
import uk.ac.ebi.embl.gff3tools.utils.OntologyTerm;
import uk.ac.ebi.embl.gff3tools.utils.TopologyUtils;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;

public class GFF3Mapper {

    private final Map<String, String> qmap = ConversionUtils.getGFF32FFQualifierMap();
    private final EntryFactory entryFactory = new EntryFactory();
    private final FeatureFactory featureFactory = new FeatureFactory();
    private final QualifierFactory qualifierFactory = new QualifierFactory();
    private final LocationFactory locationFactory = new LocationFactory();
    private final SequenceFactory sequenceFactory = new SequenceFactory();
    private static final Logger LOGGER = LoggerFactory.getLogger(GFF3Mapper.class);

    Map<String, GFF3Feature> parentFeatures;
    // Used to keep track of features that will be merged using a location join
    Map<String, Feature> joinableFeatureMap;

    Entry entry;
    GFF3FileReader gff3FileReader;
    private final SourceQualifierMapper sourceQualifierMapper = new SourceQualifierMapper();
    private final MasterMetadataMapper masterMetadataMapper;
    private final FastaHeaderProvider headerProvider;
    private final SequenceLookup sequenceLookup;
    private final ValidationContext context;
    // Sequence length when circular, for unwrapping virtual coordinates; otherwise null.
    private Long circularSequenceLength;
    private GFF3SequenceRegion gff3AnnotationRegion;

    public GFF3Mapper(GFF3FileReader gff3FileReader, ValidationContext context) {
        this(gff3FileReader, context, null);
    }

    public GFF3Mapper(GFF3FileReader gff3FileReader, ValidationContext context, SequenceLookup sequenceLookup) {
        parentFeatures = new HashMap<>();
        joinableFeatureMap = new HashMap<>();
        entry = null;
        this.gff3FileReader = gff3FileReader;
        this.masterMetadataMapper = new MasterMetadataMapper(
                context.contains(MasterMetadataProvider.class) ? context.get(MasterMetadataProvider.class) : null,
                sourceQualifierMapper);
        this.headerProvider =
                context.contains(FastaHeaderProvider.class) ? context.get(FastaHeaderProvider.class) : null;
        this.sequenceLookup = sequenceLookup;
        this.context = context;
    }

    public Entry mapGFF3ToEntry(GFF3Annotation gff3Annotation) throws ValidationException, ReadException {

        GFF3SequenceRegion sequenceRegion = gff3Annotation.getSequenceRegion();
        SourceFeature sourceFeature = initializeEntry(sequenceRegion);
        Sequence sequence = entry.getSequence();

        List<Reference> masterReferences = masterMetadataMapper.apply(sequenceRegion, entry, sequence, sourceFeature);
        applyFastaHeader(sequenceRegion, sequence, sourceFeature);
        applyTopology(sequenceRegion, sequence);
        circularSequenceLength = sequenceRegion != null && sequence.getTopology() == Sequence.Topology.CIRCULAR
                ? sequenceRegion.end()
                : null;

        mapFeatures(gff3Annotation, sourceFeature);

        // Load sequence data after feature mapping to minimise time it spends in memory.
        applySequenceData(sequenceRegion, sequence);
        masterMetadataMapper.finalizeReferenceRanges(entry, masterReferences);

        return entry;
    }

    private SourceFeature initializeEntry(GFF3SequenceRegion sequenceRegion) {
        parentFeatures.clear();
        joinableFeatureMap.clear();
        entry = entryFactory.createEntry();
        Sequence sequence = sequenceFactory.createSequence();

        SourceFeature sourceFeature = this.featureFactory.createSourceFeature();

        gff3AnnotationRegion = sequenceRegion;
        if (sequenceRegion != null) {
            entry.setPrimaryAccession(sequenceRegion.accessionId());
            sequence.setAccession(sequenceRegion.accessionId());
            sequence.setVersion(sequenceRegion.accessionVersion().orElse(1));
            Location location = this.locationFactory.createLocalRange(sequenceRegion.start(), sequenceRegion.end());
            Join<Location> compoundJoin = new Join<>();
            compoundJoin.addLocation(location);
            sourceFeature.setLocations(compoundJoin);
        }

        entry.addFeature(sourceFeature);
        entry.setSequence(sequence);

        return sourceFeature;
    }

    private void mapFeatures(GFF3Annotation gff3Annotation, SourceFeature sourceFeature)
            throws ValidationException, ReadException {
        for (GFF3Feature gff3Feature : gff3Annotation.getFeatures()) {
            if (gff3Feature.getId().isPresent()) {
                parentFeatures.put(gff3Feature.getId().get(), gff3Feature);
            }

            mapGFF3Feature(gff3Feature, gff3FileReader.getTranslationOffsetMap(), sourceFeature);
        }
    }

    private void mapGFF3Feature(GFF3Feature gff3Feature, Map<String, Long> translationMap, SourceFeature sourceFeature)
            throws ValidationException, ReadException {
        // A segment crossing the origin maps to two, joined like two lines sharing an ID.
        for (Location location : mapGFF3Location(gff3Feature)) {
            mapGFF3Feature(gff3Feature, location, translationMap, sourceFeature);
        }
    }

    private void mapGFF3Feature(
            GFF3Feature gff3Feature, Location location, Map<String, Long> translationMap, SourceFeature sourceFeature)
            throws ValidationException, ReadException {

        String existingID = gff3Feature.getAttribute("ID").orElse(null);
        String featureHashId = existingID == null ? gff3Feature.hashCodeString() : existingID;

        Feature ffFeature = joinableFeatureMap.get(featureHashId);
        if (ffFeature != null) {
            joinFeatureLocation(ffFeature, location);
        } else {
            String gff3FeatureName = gff3Feature.getName();
            String gff3Id = ConversionUtils.getOntologyClient()
                    .getSoTermId(gff3FeatureName)
                    .orElse(null);
            if (gff3Feature.getAttribute("Is_circular").isPresent()
                    && OntologyTerm.REGION.ID.equalsIgnoreCase(gff3Id)) {
                // Preserve the historical presence-based suppression, including Is_circular=false.
                // It is not itself a source qualifier or an instruction to change topology.
                sourceQualifierMapper.applyLandmark(
                        gff3Feature, gff3AnnotationRegion, entry.getSequence(), sourceFeature);
                return;
            }
            LOGGER.debug("Found GFF3ID: \"%s\" for feature \"%s\"".formatted(gff3Id, gff3FeatureName));
            ConversionEntry conversionEntry =
                    ConversionUtils.getINSDCFeatureForSOTerm(gff3Id, getAttributesMap(gff3Feature));
            if (conversionEntry != null) {
                ffFeature = createMappedFeature(gff3Feature, location, featureHashId, translationMap, conversionEntry);
            } else {
                throw new ValidationException(
                        "GFF3_UNMAPPED_FEATURE",
                        "The gff3 feature \"%s\" has no equivalent INSDC mapping".formatted(gff3FeatureName));
            }
        }
        applyParentQualifiers(gff3Feature, ffFeature);
    }

    private void joinFeatureLocation(Feature ffFeature, Location location) {
        CompoundLocation<Location> parentFeatureLocation = ffFeature.getLocations();
        // If the compoundlocation isComplement but the new location we are adding is
        // not complement
        // we need to restructure the locations that it contains
        if (parentFeatureLocation.isComplement() && !location.isComplement()) {
            parentFeatureLocation.getLocations().forEach((l) -> {
                l.setComplement(true);
                setLocationPartiality(l);
            });
            parentFeatureLocation.setComplement(false);
        } else if (parentFeatureLocation.isComplement() && location.isComplement()) {
            location.setComplement(false);
        } else if (!parentFeatureLocation.isComplement() && location.isComplement()) {
            setLocationPartiality(location);
        }
        parentFeatureLocation.addLocation(location);
    }

    private Feature createMappedFeature(
            GFF3Feature gff3Feature,
            Location location,
            String featureHashId,
            Map<String, Long> translationMap,
            ConversionEntry conversionEntry)
            throws ReadException {
        Feature ffFeature = featureFactory.createFeature(conversionEntry.getFeature());
        CompoundLocation<Location> locations = new Join();
        if (location.isComplement()) {
            locations.setComplement(true);
            location.setComplement(false);
        }
        locations.addLocation(location);
        ffFeature.setLocations(locations);

        for (String key : gff3Feature.getAttributeKeys()) {
            List<String> attributes = gff3Feature.getAttributeList(key).orElse(new ArrayList<>());
            ffFeature.addQualifiers(mapGFF3Attributes(key, attributes));
        }

        // Add qualifiers from feature mapping when it's not present in the flat file qualifier
        for (Map.Entry<String, String> entry : conversionEntry.getQualifiers().entrySet()) {
            if (ffFeature.getQualifiers(entry.getKey()).isEmpty()) {
                String value = entry.getValue();
                if (value == null || value.isEmpty()) {
                    ffFeature.addQualifier(entry.getKey());
                } else {
                    ffFeature.addQualifier(entry.getKey(), value);
                }
            }
        }

        joinableFeatureMap.put(featureHashId, ffFeature);

        // Transform GFF3 translation to /translation qualifier
        mapTranslation(gff3Feature, ffFeature, featureHashId, translationMap);

        entry.addFeature(ffFeature);
        return ffFeature;
    }

    private void applyParentQualifiers(GFF3Feature gff3Feature, Feature ffFeature) {
        if (ffFeature.getQualifiers("gene").isEmpty()) {
            String gene = getGeneForFeature(gff3Feature);
            if (gene != null) {
                ffFeature.addQualifier("gene", gene);
            }
        }
        // A flat file pairs a CDS with its mRNA by a shared /transcript_id rather than by Parent
        if (Feature.CDS_FEATURE_NAME.equals(ffFeature.getName())
                && ffFeature.getQualifiers(GFF3Attributes.TRANSCRIPT_ID).isEmpty()) {
            String transcriptId = getTranscriptIdOfParentMrna(gff3Feature);
            if (transcriptId != null) {
                ffFeature.addQualifier(GFF3Attributes.TRANSCRIPT_ID, transcriptId);
            }
        }
    }

    /**
     * Transform GFF3 translation to /translation qualifier
     */
    private void mapTranslation(
            GFF3Feature gff3Feature, Feature ffFeature, String featureId, Map<String, Long> translationMap)
            throws ReadException {
        String translationKey = TranslationKey.of(gff3Feature.accession(), featureId);
        if (translationMap.get(translationKey) != null) {
            ffFeature.addQualifier("translation", gff3FileReader.getTranslation(translationMap.get(translationKey)));
        }
    }

    private void setLocationPartiality(Location location) {
        // Swap partiality in case of individual location complement. This should be
        // done because the location
        // writer swaps partiality in case of the complement of the inner location.
        boolean fivePrime = location.isThreePrimePartial();
        boolean threePrime = location.isFivePrimePartial();

        location.setFivePrimePartial(fivePrime);
        location.setThreePrimePartial(threePrime);
    }

    private String getGeneForFeature(GFF3Feature gff3Feature) {
        if (gff3Feature == null) {
            return null;
        }
        if (gff3Feature.hasAttribute("gene")) {
            return gff3Feature.getAttribute("gene").get();
        } else if (gff3Feature.getParentId().isPresent()) {
            GFF3Feature parent = parentFeatures.get(gff3Feature.getParentId().get());
            return getGeneForFeature(parent);
        } else {
            return null;
        }
    }

    /**
     * The transcript_id of the feature's Parent, or null where that parent is not an mRNA or carries
     * none. Like the /gene lookup, it only sees parents that come before the feature in the file.
     */
    private String getTranscriptIdOfParentMrna(GFF3Feature gff3Feature) {
        GFF3Feature parent = gff3Feature.getParentId().map(parentFeatures::get).orElse(null);
        if (parent == null || !ConversionUtils.getOntologyClient().isSoTerm(parent.getName(), OntologyTerm.MRNA.ID)) {
            return null;
        }
        return parent.getAttribute(GFF3Attributes.TRANSCRIPT_ID).orElse(null);
    }

    /**
     * The feature's location as one range, or two when it crosses the origin of a circular sequence
     * ({@link CoordinateShiftUtils#unwrapOriginSpan}); partials stay on the outer ends.
     */
    private List<Location> mapGFF3Location(GFF3Feature gff3Feature) {

        // The flags below are by coordinate (low end / high end), as the location is built.
        // This will consider attribute value + strand
        boolean fivePrimePartial = gff3Feature.isStartCoordinatePartial();
        boolean threePrimePartial = gff3Feature.isEndCoordinatePartial();

        boolean isComplement = gff3Feature.getStrand().equals("-");

        List<CoordinateShiftUtils.Span> spans = CoordinateShiftUtils.unwrapOriginSpan(
                gff3Feature.getStart(), gff3Feature.getEnd(), circularSequenceLength);
        List<Location> locations = new ArrayList<>();
        for (int i = 0; i < spans.size(); i++) {
            CoordinateShiftUtils.Span span = spans.get(i);
            locations.add(createRange(
                    span.start(),
                    span.end(),
                    isComplement,
                    i == 0 && fivePrimePartial,
                    i == spans.size() - 1 && threePrimePartial));
        }
        return locations;
    }

    private Location createRange(
            long start, long end, boolean isComplement, boolean fivePrimePartial, boolean threePrimePartial) {
        Location location = this.locationFactory.createLocalRange(start, end, isComplement);
        location.setFivePrimePartial(fivePrimePartial);
        location.setThreePrimePartial(threePrimePartial);
        return location;
    }

    /** The {@code pos:} of an anticodon or transl_except value, renumbered from virtual coordinates. */
    private String toFlatFilePosition(String value) {
        if (circularSequenceLength == null) {
            return value;
        }
        long length = circularSequenceLength;
        return CoordinateShiftUtils.mapPosition(
                value, position -> CoordinateShiftUtils.toFlatFilePosition(position, length));
    }

    private Collection<Qualifier> mapGFF3Attributes(String attributeKey, List<String> attributes) {
        Collection<Qualifier> qualifierList = new ArrayList<>();
        boolean hasPosition =
                GFF3Attributes.ANTI_CODON.equals(attributeKey) || GFF3Attributes.TRANSL_EXCEPT.equals(attributeKey);

        if (qmap.containsKey(attributeKey)) {
            attributeKey = qmap.get(attributeKey);
        }

        if (!attributeKey.isBlank()) {
            for (String val : attributes) {
                qualifierList.add(createQualifier(attributeKey, hasPosition ? toFlatFilePosition(val) : val));
            }
        }

        return qualifierList;
    }

    private Qualifier createQualifier(String name, String value) {
        if ("true".equals(value)) {
            // Create qualifier without value when value is "true"
            return qualifierFactory.createQualifier(name);
        } else {
            return qualifierFactory.createQualifier(name, value);
        }
    }

    /**
     * Populates the nucleotide sequence data on the Sequence object from the SequenceLookup.
     * Gracefully skips if no lookup is available or no sequence region is defined.
     */
    private void applySequenceData(GFF3SequenceRegion sequenceRegion, Sequence sequence) throws ReadException {
        if (sequenceLookup == null || sequenceRegion == null) {
            LOGGER.info(
                    "No sequence source provided — skipping sequence data for '{}'",
                    sequenceRegion != null ? sequenceRegion.accessionId() : "unknown");
            return;
        }
        String seqId = sequenceRegion.lookupIds().stream()
                .filter(sequenceLookup::hasSequence)
                .findFirst()
                .orElse(sequenceRegion.accessionId());
        try {
            String nucleotides = sequenceLookup.getSequenceSlice(seqId, sequenceRegion.start(), sequenceRegion.end());
            if (nucleotides == null || nucleotides.isEmpty()) {
                throw new ReadException("No sequence data returned for '" + seqId + "'");
            }
            // Convert to lowercase bytes in a single pass to avoid an intermediate
            // String allocation from toLowerCase() (saves ~2N bytes of peak memory).
            byte[] seqBytes = new byte[nucleotides.length()];
            for (int i = 0; i < nucleotides.length(); i++) {
                seqBytes[i] = (byte) Character.toLowerCase(nucleotides.charAt(i));
            }
            sequence.setSequence(ByteBuffer.wrap(seqBytes));
            sequence.setLength((long) seqBytes.length);
        } catch (ReadException e) {
            throw e;
        } catch (Exception e) {
            throw new ReadException(
                    "Failed to retrieve sequence for '" + seqId + "': " + e.getMessage(),
                    ReadException.wrapAsIOException(e));
        }
    }

    /**
     * Extracts the attributes from a GFF3Feature as a map for use in feature mapping lookup.
     *
     * @param gff3Feature the GFF3 feature to extract attributes from
     * @return a map of attribute names to their values
     */
    private Map<String, List<String>> getAttributesMap(GFF3Feature gff3Feature) {
        Map<String, List<String>> attributesMap = new HashMap<>();
        for (String key : gff3Feature.getAttributeKeys()) {
            gff3Feature.getAttributeList(key).ifPresent(values -> attributesMap.put(key, values));
        }
        return attributesMap;
    }

    /**
     * Applies FASTA header metadata (description, molecule type, chromosome) to the EMBL
     * entry, sequence, and source feature. Master metadata takes precedence: fields already set by
     * {@link MasterMetadataMapper} are left untouched and the header only fills the gaps.
     */
    private void applyFastaHeader(GFF3SequenceRegion sequenceRegion, Sequence sequence, SourceFeature sourceFt) {
        if (headerProvider == null || sequenceRegion == null) {
            return;
        }

        Optional<FastaHeader> opt = headerProvider.getHeader(sequenceRegion.lookupIds());
        if (opt.isEmpty()) {
            return;
        }
        FastaHeader h = opt.get();

        // DE line: description
        if (h.getDescription() != null
                && (entry.getDescription() == null || entry.getDescription().getText() == null)) {
            entry.setDescription(new Text(h.getDescription()));
        }

        // Molecule type: ID line field 4 + /mol_type source qualifier
        if (h.getMoleculeType() != null && sequence.getMoleculeType() == null) {
            sequence.setMoleculeType(h.getMoleculeType());
            sourceFt.addQualifier("mol_type", h.getMoleculeType());
        }

        // Chromosome type and name -> /chromosome, /plasmid, etc.
        if (!sourceQualifierMapper.hasChromosomeQualifier(sourceFt)) {
            if (h.getChromosomeType() != null) {
                sourceQualifierMapper.mapChromosomeType(h.getChromosomeType(), h.getChromosomeName(), sourceFt);
            } else if (h.getChromosomeName() != null) {
                sourceFt.addQualifier("chromosome", h.getChromosomeName());
            }
        }

        // Chromosome location -> /organelle qualifier
        if (h.getChromosomeLocation() != null
                && sourceFt.getQualifiers("organelle").isEmpty()) {
            sourceQualifierMapper.mapChromosomeLocation(h.getChromosomeLocation(), sourceFt);
        }
    }

    /** ID line field 3, resolved as validation resolves it; unset when no source declares one. */
    private void applyTopology(GFF3SequenceRegion sequenceRegion, Sequence sequence) {
        if (sequenceRegion == null) {
            return;
        }
        TopologyUtils.resolveTopology(sequenceRegion.lookupIds(), context)
                .map(topology -> topology == ControlledVocabularyUtils.Topology.CIRCULAR
                        ? Sequence.Topology.CIRCULAR
                        : Sequence.Topology.LINEAR)
                .ifPresent(sequence::setTopology);
    }
}
