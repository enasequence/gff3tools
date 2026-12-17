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

import static org.junit.jupiter.api.Assertions.*;
import static org.mockito.ArgumentMatchers.anyLong;
import static org.mockito.ArgumentMatchers.anyString;
import static org.mockito.Mockito.*;

import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.sequence.Sequence;
import uk.ac.ebi.embl.gff3tools.exception.ReadException;
import uk.ac.ebi.embl.gff3tools.gff3.GFF3Annotation;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3SequenceRegion;
import uk.ac.ebi.embl.gff3tools.gff3.reader.GFF3FileReader;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadata;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadataProvider;
import uk.ac.ebi.embl.gff3tools.sequence.SequenceLookup;
import uk.ac.ebi.embl.gff3tools.sequence.fasta.header.FastaHeaderProvider;
import uk.ac.ebi.embl.gff3tools.sequence.fasta.header.utils.FastaHeader;
import uk.ac.ebi.embl.gff3tools.validation.ValidationContext;

/**
 * The mapper looks a sequence region up by its versioned accession first and falls back to the bare
 * accession, so sources keyed either way resolve, and a versioned request never picks another
 * version's data.
 */
class GFF3MapperVersionedLookupTest {

    private static final String ACC = "OZ375371";

    @Test
    void lookupIdsListVersionedAccessionBeforeBareAccession() {
        assertEquals(List.of("OZ375371.2", ACC), region(Optional.of(2)).lookupIds());
        assertEquals(List.of(ACC), region(Optional.empty()).lookupIds());
    }

    @Test
    void versionedRegionReadsItsOwnVersionWhenSeveralVersionsAreLoaded() throws Exception {
        SequenceLookup lookup = lookupWith(Map.of("OZ375371.1", "AAAA", "OZ375371.2", "CCCC"));
        FastaHeaderProvider headers = headersWith(Map.of(
                "OZ375371.1", header("version one", "linear"),
                "OZ375371.2", header("version two", "circular")));
        List<String> masterKeys = new ArrayList<>();
        MasterMetadataProvider masters = mastersWith(Map.of(), masterKeys);

        Entry entry = map(region(Optional.of(2)), lookup, headers, masters);

        assertEquals("cccc", bases(entry));
        assertEquals("version two", entry.getDescription().getText());
        assertEquals(Sequence.Topology.CIRCULAR, entry.getSequence().getTopology());
        verify(lookup, never()).getSequenceSlice(eq(ACC), anyLong(), anyLong());
        verify(lookup, never()).getSequenceSlice(eq("OZ375371.1"), anyLong(), anyLong());
        assertEquals("OZ375371.2", masterKeys.get(0));
    }

    @Test
    void versionedRegionFallsBackToSourcesKeyedByBareAccession() throws Exception {
        SequenceLookup lookup = lookupWith(Map.of(ACC, "GGGG"));
        FastaHeaderProvider headers = headersWith(Map.of(ACC, header("bare header", "circular")));
        MasterMetadata master = new MasterMetadata();
        master.setMoleculeType("genomic DNA");
        List<String> masterKeys = new ArrayList<>();
        MasterMetadataProvider masters = mastersWith(Map.of(ACC, master), masterKeys);

        Entry entry = map(region(Optional.of(1)), lookup, headers, masters);

        assertEquals("gggg", bases(entry));
        assertEquals("bare header", entry.getDescription().getText());
        assertEquals("genomic DNA", entry.getSequence().getMoleculeType());
        assertEquals(Sequence.Topology.CIRCULAR, entry.getSequence().getTopology());
        assertTrue(masterKeys.contains("OZ375371.1"));
        assertTrue(masterKeys.contains(ACC));
    }

    @Test
    void topologyKeepsSourcePrecedenceAcrossLookupKeys() throws Exception {
        // The header is keyed by the bare accession; the master answers any key. The header must
        // still win, as it did when the mapper looked up the bare accession only.
        FastaHeaderProvider headers = headersWith(Map.of(ACC, header("bare header", "circular")));
        MasterMetadata master = new MasterMetadata();
        master.setTopology("linear");
        MasterMetadataProvider masters = new MasterMetadataProvider();
        masters.addSource(seqId -> Optional.of(master));

        Entry entry = map(region(Optional.of(1)), null, headers, masters);

        assertEquals(Sequence.Topology.CIRCULAR, entry.getSequence().getTopology());
    }

    @Test
    void catchAllSourcesDoNotShadowHigherPrioritySourcesKeyedByBareAccession() throws Exception {
        // Mirrors the CLI: a file header source (exact keys) registered before a catch-all
        // --fasta-header source, and likewise for master sources.
        FastaHeaderProvider headers = new FastaHeaderProvider();
        headers.addSource(seqId -> ACC.equals(seqId) ? Optional.of(header("file header", null)) : Optional.empty());
        headers.addSource(seqId -> Optional.of(header("catch-all header", null)));
        MasterMetadata keyed = new MasterMetadata();
        keyed.setMoleculeType("genomic DNA");
        MasterMetadata catchAll = new MasterMetadata();
        catchAll.setMoleculeType("mRNA");
        MasterMetadataProvider masters = new MasterMetadataProvider();
        masters.addSource(seqId -> ACC.equals(seqId) ? Optional.of(keyed) : Optional.empty());
        masters.addSource(seqId -> Optional.of(catchAll));

        Entry entry = map(region(Optional.of(1)), null, headers, masters);

        assertEquals("file header", entry.getDescription().getText());
        assertEquals("genomic DNA", entry.getSequence().getMoleculeType());
    }

    @Test
    void unversionedRegionLooksUpTheBareAccessionOnly() throws Exception {
        SequenceLookup lookup = lookupWith(Map.of(ACC, "TTTT"));
        List<String> masterKeys = new ArrayList<>();
        MasterMetadataProvider masters = mastersWith(Map.of(), masterKeys);

        Entry entry = map(region(Optional.empty()), lookup, null, masters);

        assertEquals("tttt", bases(entry));
        assertFalse(masterKeys.isEmpty());
        assertTrue(masterKeys.stream().allMatch(ACC::equals), masterKeys.toString());
    }

    @Test
    void missingSequenceStillFailsNamingTheBareAccession() throws Exception {
        SequenceLookup lookup = lookupWith(Map.of("OTHER.1", "AAAA"));

        ReadException e = assertThrows(ReadException.class, () -> map(region(Optional.of(1)), lookup, null, null));
        assertTrue(e.getMessage().contains("'" + ACC + "'"), e.getMessage());
    }

    private static GFF3SequenceRegion region(Optional<Integer> version) {
        return new GFF3SequenceRegion(ACC, version, 1, 4);
    }

    private static Entry map(
            GFF3SequenceRegion region,
            SequenceLookup lookup,
            FastaHeaderProvider headers,
            MasterMetadataProvider masters)
            throws Exception {
        GFF3FileReader reader = mock(GFF3FileReader.class);
        when(reader.getTranslationOffsetMap()).thenReturn(Map.of());
        ValidationContext context = new ValidationContext();
        if (headers != null) {
            context.register(FastaHeaderProvider.class, headers);
        }
        if (masters != null) {
            context.register(MasterMetadataProvider.class, masters);
        }
        GFF3Annotation annotation = new GFF3Annotation();
        annotation.setSequenceRegion(region);
        return new GFF3Mapper(reader, context, lookup).mapGFF3ToEntry(annotation);
    }

    private static SequenceLookup lookupWith(Map<String, String> sequences) throws Exception {
        SequenceLookup lookup = mock(SequenceLookup.class);
        when(lookup.hasSequence(anyString())).thenAnswer(inv -> sequences.containsKey(inv.getArgument(0)));
        when(lookup.getSequenceSlice(anyString(), anyLong(), anyLong())).thenAnswer(inv -> {
            String bases = sequences.get(inv.<String>getArgument(0));
            if (bases == null) {
                throw new IllegalArgumentException("No sequence source found for seqId: " + inv.getArgument(0));
            }
            return bases;
        });
        return lookup;
    }

    private static FastaHeaderProvider headersWith(Map<String, FastaHeader> headers) {
        FastaHeaderProvider provider = new FastaHeaderProvider();
        provider.addSource(seqId -> Optional.ofNullable(headers.get(seqId)));
        return provider;
    }

    private static MasterMetadataProvider mastersWith(Map<String, MasterMetadata> masters, List<String> keysSeen) {
        MasterMetadataProvider provider = new MasterMetadataProvider();
        provider.addSource(seqId -> {
            keysSeen.add(seqId);
            return Optional.ofNullable(masters.get(seqId));
        });
        return provider;
    }

    private static FastaHeader header(String description, String topology) {
        FastaHeader header = new FastaHeader();
        header.setDescription(description);
        header.setTopology(topology);
        return header;
    }

    private static String bases(Entry entry) {
        return new String(entry.getSequence().getSequenceByte(), StandardCharsets.US_ASCII);
    }
}
