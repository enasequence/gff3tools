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
package uk.ac.ebi.embl.gff3tools.gff3.directives;

import java.io.IOException;
import java.io.Writer;
import java.util.List;
import java.util.Optional;
import uk.ac.ebi.embl.gff3tools.exception.WriteException;
import uk.ac.ebi.embl.gff3tools.gff3.IGFF3Feature;

public record GFF3SequenceRegion(String accessionId, Optional<Integer> accessionVersion, long start, long end)
        implements IGFF3Feature {

    public String accession() {
        String versionSuffix = accessionVersion().map(v -> "." + v).orElse("");
        return accessionId + versionSuffix;
    }

    /**
     * Keys to look this region up by in sequence, header, topology and master sources, most specific
     * first: the versioned accession, then the bare accession when a version is present. Sources keyed
     * by the bare accession keep resolving through the fallback.
     */
    public List<String> lookupIds() {
        return accessionVersion().isPresent() ? List.of(accession(), accessionId) : List.of(accessionId);
    }

    @Override
    public void writeGFF3String(Writer writer) throws WriteException {
        try {
            writer.write("##sequence-region %s %d %d\n".formatted(accession(), start, end));
        } catch (IOException e) {
            throw new WriteException(e);
        }
    }
}
