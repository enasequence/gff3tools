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
package uk.ac.ebi.embl.gff3tools.sequence.fasta.header;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import uk.ac.ebi.embl.gff3tools.sequence.fasta.header.utils.FastaHeader;
import uk.ac.ebi.embl.gff3tools.validation.ContextProvider;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;

/**
 * Composite that chains multiple {@link FastaHeaderSource} instances in priority order
 * and returns the first non-empty {@link FastaHeader} for a given seqId.
 *
 * <p>Sources are queried in registration order (highest priority first). Once at least one
 * source is registered, the resolved result for each seqId (including a miss) is cached, so
 * repeated lookups for the same seqId do not walk the source chain again.
 *
 * <p>Registered on the validation engine context as a {@link ContextProvider} so consumers
 * can resolve it via {@code context.get(FastaHeaderProvider.class)}. Currently exposed for
 * downstream use; not consumed during conversion.
 */
public class FastaHeaderProvider implements ContextProvider<FastaHeaderProvider> {

    private final List<FastaHeaderSource> sources;

    // Holds the same FastaHeader instance the source returned, so in-place edits
    // (e.g. FASTA_HEADER_VALUE_NORMALISATION) stay visible to later lookups.
    private final Map<String, Resolved> headerCache;

    /** A cached lookup: the header and the index of the source that supplied it (-1 on a miss). */
    private record Resolved(int sourceIndex, Optional<FastaHeader> header) {}

    public FastaHeaderProvider() {
        this.sources = new ArrayList<>();
        this.headerCache = new HashMap<>();
    }

    @Override
    public FastaHeaderProvider get(ValidationContext context) {
        return this;
    }

    @Override
    public Class<FastaHeaderProvider> type() {
        return FastaHeaderProvider.class;
    }

    /**
     * A header provider with no sources can never resolve a header, so it is kept off the
     * context entirely. This stops header-aware rules (e.g. FASTA_HEADER_MAPPING) from firing
     * against accessions for which no header was ever supplied.
     */
    @Override
    public boolean isActive() {
        return hasSources();
    }

    /**
     * Registers a header source. Sources are queried in registration order.
     */
    public void addSource(FastaHeaderSource source) {
        this.sources.add(source);
        // Invalidate cached lookups so the new source is consulted.
        this.headerCache.clear();
    }

    /**
     * Returns {@code true} if at least one header source is registered. A provider with no sources
     * can never resolve a header, so callers may choose not to register it at all.
     */
    public boolean hasSources() {
        return !sources.isEmpty();
    }

    /**
     * Returns the first non-empty header for the given seqId across all registered sources.
     * Results are cached per seqId while the provider has sources.
     */
    public Optional<FastaHeader> getHeader(String seqId) {
        if (!hasSources()) {
            return Optional.empty();
        }
        return resolved(seqId).header();
    }

    /**
     * Returns the header for a sequence known by several seqIds, most specific first (e.g. a
     * versioned accession, then the bare accession). Source priority still decides: the
     * highest-priority source that knows any of the seqIds wins, and within that source the
     * earliest seqId wins. A low-priority catch-all source therefore cannot shadow a
     * higher-priority source that only knows a later seqId.
     */
    public Optional<FastaHeader> getHeader(List<String> seqIds) {
        if (!hasSources()) {
            return Optional.empty();
        }
        Resolved best = null;
        for (String seqId : seqIds) {
            Resolved candidate = resolved(seqId);
            if (candidate.header().isPresent() && (best == null || candidate.sourceIndex() < best.sourceIndex())) {
                best = candidate;
            }
        }
        return best == null ? Optional.empty() : best.header();
    }

    private Resolved resolved(String seqId) {
        return headerCache.computeIfAbsent(seqId, this::resolveHeader);
    }

    private Resolved resolveHeader(String seqId) {
        for (int i = 0; i < sources.size(); i++) {
            Optional<FastaHeader> header = sources.get(i).getHeader(seqId);
            if (header.isPresent()) {
                return new Resolved(i, header);
            }
        }
        return new Resolved(-1, Optional.empty());
    }
}
