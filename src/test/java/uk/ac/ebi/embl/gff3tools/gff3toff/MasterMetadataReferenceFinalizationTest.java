/*
 * Copyright 2025 EMBL - European Bioinformatics Institute
 * Licensed under the Apache License, Version 2.0.
 */
package uk.ac.ebi.embl.gff3tools.gff3toff;

import static org.junit.jupiter.api.Assertions.*;

import java.nio.ByteBuffer;
import java.util.List;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.location.LocationFactory;
import uk.ac.ebi.embl.api.entry.location.Order;
import uk.ac.ebi.embl.api.entry.reference.Reference;
import uk.ac.ebi.embl.api.entry.reference.ReferenceFactory;
import uk.ac.ebi.embl.api.entry.sequence.SequenceFactory;

class MasterMetadataReferenceFinalizationTest {
    @Test
    void finalizesOnlyMasterReferencesUsingLoadedSequenceThenAnnotationFallback() {
        var mapper = new MasterMetadataMapper(null, new SourceQualifierMapper());
        Entry entry = new Entry();
        var sequence = new SequenceFactory().createSequence();
        sequence.setSequence(ByteBuffer.wrap("ACGTACGT".getBytes()));
        entry.setSequence(sequence);
        entry.setAnnotationOnlyCON(true);
        entry.setIdLineSequenceLength(100L);
        Reference master = reference(4);
        Reference unrelated = reference(7);
        entry.addReference(master);
        entry.addReference(unrelated);

        mapper.finalizeReferenceRanges(entry, List.of(master));
        assertEquals(8L, master.getLocations().getLocations().get(0).getEndPosition());
        assertEquals(7L, unrelated.getLocations().getLocations().get(0).getEndPosition());
        mapper.finalizeReferenceRanges(entry, List.of());
        assertEquals(8L, master.getLocations().getLocations().get(0).getEndPosition());
        assertEquals(7L, unrelated.getLocations().getLocations().get(0).getEndPosition());

        entry.setSequence(new SequenceFactory().createSequence());
        mapper.finalizeReferenceRanges(entry, List.of(master));
        assertEquals(100L, master.getLocations().getLocations().get(0).getEndPosition());
        assertEquals(7L, unrelated.getLocations().getLocations().get(0).getEndPosition());
    }

    private static Reference reference(long end) {
        Reference reference = new ReferenceFactory().createReference();
        var ranges = new Order<uk.ac.ebi.embl.api.entry.location.LocalRange>();
        ranges.addLocation(new LocationFactory().createLocalRange(1L, end));
        reference.setLocations(ranges);
        return reference;
    }
}
