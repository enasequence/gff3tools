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

/**
 * A merge source could not be opened, or is not a valid GFF3 document (for example it has no
 * {@code ##gff-version} line). Lets callers tell a bad input apart from a failure to write the
 * merged output.
 *
 * <p>It is still an {@link IOException}, so callers that catch {@code IOException} from
 * {@link Gff3Merger#merge} are unaffected.
 */
public class MergeException extends IOException {

    private final String objectId;

    public MergeException(String objectId, String message) {
        super(message);
        this.objectId = objectId;
    }

    public MergeException(String objectId, String message, IOException cause) {
        super(message, cause);
        this.objectId = objectId;
    }

    /** The object ID of the source that failed. */
    public String getObjectId() {
        return objectId;
    }
}
