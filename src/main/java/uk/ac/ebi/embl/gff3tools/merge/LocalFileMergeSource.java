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
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPInputStream;
import uk.ac.ebi.embl.gff3tools.exception.NonExistingFile;
import uk.ac.ebi.embl.gff3tools.exception.ReadException;
import uk.ac.ebi.embl.gff3tools.utils.GzipUtils;

/** A {@link Gff3MergeSource} backed by a local GFF3 file, plain or gzip-compressed. */
public class LocalFileMergeSource implements Gff3MergeSource {

    private final String objectId;
    private final Path gff3Path;

    public LocalFileMergeSource(Path gff3Path) {
        this.gff3Path = gff3Path;
        this.objectId = objectIdFromFilename(gff3Path);
    }

    private static String objectIdFromFilename(Path path) {
        String name = path.getFileName().toString();
        if (name.endsWith(".gz")) name = name.substring(0, name.length() - 3);
        if (name.endsWith(".gff3")) name = name.substring(0, name.length() - 5);
        return name;
    }

    @Override
    public String getObjectId() {
        return objectId;
    }

    /** Rule: gzip input is detected from the file content and decompressed, as in the other commands. */
    @Override
    public InputStream openStream() throws IOException {
        boolean gzipped;
        try {
            gzipped = GzipUtils.isGzipped(gff3Path);
        } catch (NonExistingFile | ReadException e) {
            throw ReadException.wrapAsIOException(e);
        }
        InputStream in = Files.newInputStream(gff3Path);
        return gzipped ? new GZIPInputStream(in) : in;
    }
}
