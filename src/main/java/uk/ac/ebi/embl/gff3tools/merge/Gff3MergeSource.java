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
package uk.ac.ebi.embl.gff3tools.merge;

import java.io.IOException;
import java.io.InputStream;

/**
 * A single GFF3 document that participates in a merge operation.
 *
 * <p>Implementations open the raw bytes of their document: {@code GridFsMergeSource} in
 * webin-gff3-service reads from GridFS, {@link LocalFileMergeSource} from a local file.
 */
public interface Gff3MergeSource {

    /** The object ID (filename without extension) of this GFF3 document. */
    String getObjectId();

    /**
     * Opens a sequential byte stream from the beginning of the GFF3 document. The stream starts with
     * {@code ##gff-version}. The caller is responsible for closing the returned stream.
     *
     * <p>Rule: may be called more than once (the merger reads each source twice when it has a FASTA
     * section); every call must return the same bytes from the start, and {@code skip} should jump
     * ahead without reading the skipped bytes where the storage allows it.
     */
    InputStream openStream() throws IOException;
}
