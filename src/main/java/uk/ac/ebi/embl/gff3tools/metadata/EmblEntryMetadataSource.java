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
package uk.ac.ebi.embl.gff3tools.metadata;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Optional;
import java.util.regex.Pattern;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.XRef;
import uk.ac.ebi.embl.api.entry.feature.SourceFeature;
import uk.ac.ebi.embl.api.entry.qualifier.Qualifier;
import uk.ac.ebi.embl.flatfile.FlatFileDateUtils;
import uk.ac.ebi.ena.taxonomy.taxon.Taxon;

/**
 * Adapts a parsed EMBL master {@link Entry} into {@link MasterMetadata}. It is a global
 * fallback (same metadata for any seqId), so extraction is deliberately partial; see
 * docs/master-embl-extraction-limitations.md.
 */
public class EmblEntryMetadataSource implements MasterMetadataSource {

    private final MasterMetadata metadata;

    public EmblEntryMetadataSource(Entry entry) {
        this.metadata = fromEntry(entry);
    }

    @Override
    public Optional<MasterMetadata> getMetadata(String seqId) {
        return Optional.of(metadata);
    }

    /**
     * Returns the pre-built MasterMetadata for use outside the provider chain
     * (e.g. in FFToGff3Converter direction).
     */
    public MasterMetadata getMetadata() {
        return metadata;
    }

    private static MasterMetadata fromEntry(Entry entry) {
        MasterMetadata meta = new MasterMetadata();
        meta.setEmblSource(true);
        meta.setId(entry.getId());
        // The reader never sets contigDataclass or wgsSet, so an EMBL master can't signal WGS contigs.
        meta.setContigDataclass(entry.getContigDataclass());
        // Reader and writer both use the JVM default zone; getLocalDate avoids a one-day shift.
        if (entry.getFirstPublic() != null) {
            meta.setFirstPublic(
                    FlatFileDateUtils.getLocalDate(entry.getFirstPublic()).toString());
        }
        if (entry.getLastUpdated() != null) {
            meta.setLastUpdated(
                    FlatFileDateUtils.getLocalDate(entry.getLastUpdated()).toString());
        }
        meta.setFirstPublicRelease(entry.getFirstPublicRelease());
        meta.setLastUpdatedRelease(entry.getLastUpdatedRelease());
        // No length: the ID-line number isn't per-entry (SET masters hold a contig count, "63 SQ").

        if (entry.getPrimaryAccession() != null) {
            meta.setAccession(entry.getPrimaryAccession());
        }
        if (entry.getDescription() != null && entry.getDescription().getText() != null) {
            meta.setDescription(entry.getDescription().getText());
        }
        if (entry.getDivision() != null) {
            meta.setDivision(entry.getDivision());
        }
        if (entry.getDataClass() != null) {
            meta.setDataClass(entry.getDataClass());
        }
        if (entry.getVersion() != null) {
            meta.setVersion(entry.getVersion());
        }
        if (entry.getSequence() != null && entry.getSequence().getVersion() != null) {
            meta.setSequenceVersion(entry.getSequence().getVersion());
        }
        if (entry.getComment() != null && entry.getComment().getText() != null) {
            meta.setComment(entry.getComment().getText());
        }

        if (entry.getSequence() != null) {
            if (entry.getSequence().getMoleculeType() != null) {
                meta.setMoleculeType(entry.getSequence().getMoleculeType());
            }
            if (entry.getSequence().getTopology() != null) {
                meta.setTopology(entry.getSequence().getTopology().name().toLowerCase());
            }
        }

        // Source feature fields. SourceFeature.getTaxon() returns the Taxon populated
        // by the EMBL reader (from OS/OC/organism lines), so we read all taxon-shaped
        // fields from there.
        SourceFeature sourceFeature = entry.getPrimarySourceFeature();
        if (sourceFeature != null) {

            List<SourceQualifierData> occurrences = new ArrayList<>();
            sourceFeature.getQualifiers().stream()
                    .map(q -> new SourceQualifierData(q.getName(), q.getValue()))
                    .forEach(occurrences::add);
            meta.setSourceQualifiers(occurrences);
            var fields = new LinkedHashMap<String, String>();
            for (Qualifier qualifier : sourceFeature.getQualifiers()) {
                if (qualifier.getValue() != null
                        && !"organism".equals(qualifier.getName())
                        && !("db_xref".equals(qualifier.getName())
                                && qualifier.getValue().startsWith("taxon:"))) {
                    fields.putIfAbsent(qualifier.getName(), qualifier.getValue());
                }
            }
            // The ID-line molecule type wins; the qualifier is only a fallback.
            if (meta.getMoleculeType() == null
                    && sourceFeature.getQualifiers("mol_type").size() == 1) {
                meta.setMoleculeType(fields.get("mol_type"));
            }
            // The DTO holds a single chromosome-type qualifier, so skip when ambiguous.
            var types = java.util.List.of("chromosome", "plasmid", "segment", "linkage_group").stream()
                    .filter(name -> sourceFeature.getQualifiers(name).size() == 1 && fields.containsKey(name))
                    .toList();
            long typeCount = java.util.List.of("chromosome", "plasmid", "segment", "linkage_group").stream()
                    .filter(name -> !sourceFeature.getQualifiers(name).isEmpty())
                    .count();
            if (typeCount == 1 && types.size() == 1) {
                meta.setChromosomeType(types.get(0));
                meta.setChromosomeName(fields.get(types.get(0)));
            }
            if (sourceFeature.getQualifiers("organelle").size() == 1) {
                meta.setChromosomeLocation(fields.get("organelle"));
            }
            if (!fields.isEmpty()) meta.setSearchFields(fields);
            Taxon taxon = sourceFeature.getTaxon();
            if (taxon != null) {
                if (taxon.getScientificName() != null) {
                    meta.setScientificName(taxon.getScientificName());
                }
                if (taxon.getCommonName() != null) {
                    meta.setCommonName(taxon.getCommonName());
                }
                if (taxon.getLineage() != null) {
                    meta.setLineage(taxon.getLineage());
                }
                if (taxon.getTaxId() != null) {
                    meta.setTaxon(String.valueOf(taxon.getTaxId()));
                }
            }

            // Fallback: recover the taxon ID from db_xref="taxon:N" when the Taxon path
            // didn't supply one. Only the raw ID is recovered; scientific name and lineage
            // remain whatever the EMBL reader provided.
            if (meta.getTaxon() == null) {
                sourceFeature.getQualifiers("db_xref").stream()
                        .map(Qualifier::getValue)
                        .filter(v -> v != null && v.startsWith("taxon:"))
                        .findFirst()
                        .map(v -> v.substring("taxon:".length()))
                        .ifPresent(meta::setTaxon);
            }

            // Fallback: recover scientific name from a plain /organism qualifier value
            // when the Taxon path didn't supply one.
            if (meta.getScientificName() == null) {
                sourceFeature.getQualifiers("organism").stream()
                        .findFirst()
                        .map(Qualifier::getValue)
                        .ifPresent(meta::setScientificName);
            }
        }

        if (!entry.getKeywords().isEmpty()) {
            meta.setKeywords(entry.getKeywords().stream()
                    .map(uk.ac.ebi.embl.api.entry.Text::getText)
                    .filter(t -> t != null)
                    .toList());
        }

        if (!entry.getProjectAccessions().isEmpty()) {
            meta.setProject(entry.getProjectAccessions().stream()
                    .map(uk.ac.ebi.embl.api.entry.Text::getText)
                    .filter(t -> t != null)
                    .findFirst()
                    .orElse(null));
        }

        if (!entry.getSecondaryAccessions().isEmpty()) {
            meta.setSecondaryAccessions(entry.getSecondaryAccessions().stream()
                    .map(uk.ac.ebi.embl.api.entry.Text::getText)
                    .filter(t -> t != null)
                    .toList());
        }

        List<XRef> globalXRefs = entry.getXRefs().stream()
                .filter(EmblEntryMetadataSource::isGlobalXRef)
                .toList();
        if (!globalXRefs.isEmpty()) {
            meta.setPublications(globalXRefs.stream()
                    .map(xref -> {
                        CrossReference result = new CrossReference();
                        result.setSource(xref.getDatabase());
                        result.setId(xref.getPrimaryAccession());
                        result.setSecondaryId(xref.getSecondaryAccession());
                        return result;
                    })
                    .toList());
            if (meta.getProject() == null) {
                globalXRefs.stream()
                        .filter(x -> "BioProject".equalsIgnoreCase(x.getDatabase()))
                        .map(XRef::getPrimaryAccession)
                        .filter(java.util.Objects::nonNull)
                        .findFirst()
                        .ifPresent(meta::setProject);
            }
            globalXRefs.stream()
                    .filter(x -> "BioSample".equalsIgnoreCase(x.getDatabase()))
                    .map(XRef::getPrimaryAccession)
                    .filter(java.util.Objects::nonNull)
                    .findFirst()
                    .ifPresent(meta::setSample);
        }

        meta.setReferences(EntryReferenceMapper.map(entry.getReferences()));
        return meta;
    }

    private static final Pattern RUN_ACCESSION = Pattern.compile("^[EDS]RR\\d+$");

    /**
     * Keeps only master DRs that hold for every entry, since this source is applied to all of
     * them. Anything else (MD5, ENA-CON, literature, links to individual sequences) would be
     * stamped on every entry. BioProject is kept only to fill PR; the mapper doesn't emit it as DR.
     */
    static boolean isGlobalXRef(XRef xref) {
        String database = xref.getDatabase();
        String primary = xref.getPrimaryAccession();
        if (database == null || primary == null || primary.isBlank()) {
            return false;
        }
        if ("BioSample".equalsIgnoreCase(database) || "BioProject".equalsIgnoreCase(database)) {
            return true;
        }
        if ("ENA".equalsIgnoreCase(database)) {
            return RUN_ACCESSION.matcher(primary.trim()).matches()
                    || "SET".equalsIgnoreCase(xref.getSecondaryAccession());
        }
        return false;
    }
}
