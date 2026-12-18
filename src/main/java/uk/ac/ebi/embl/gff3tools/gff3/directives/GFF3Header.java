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
import uk.ac.ebi.embl.gff3tools.exception.WriteException;
import uk.ac.ebi.embl.gff3tools.gff3.IGFF3Feature;

/**
 * The header of a GFF3 document: the {@code ##gff-version} line and, when {@code insdcVersion} is
 * set, an {@code #!insdc-gff-version} line right after it.
 *
 * <p>Rule: {@code ##gff-version} is always the first line, as the GFF3 spec requires; the INSDC
 * line is the second.
 *
 * @param version the GFF3 version, e.g. {@link #DEFAULT_VERSION}
 * @param insdcVersion the INSDC GFF3 version, or null to write no INSDC line
 */
public record GFF3Header(String version, String insdcVersion) implements IGFF3Feature {

    public static final String DEFAULT_VERSION = "3.1.26";

    /** The INSDC GFF3 version written by validating code. Becomes "1.0.0" when INSDC publishes it. */
    public static final String INSDC_GFF_VERSION = "0.5.1-ena";

    /** A header without the INSDC line. */
    public GFF3Header(String version) {
        this(version, null);
    }

    /** The header of a file gff3tools has validated: the current GFF3 and INSDC versions. */
    public static GFF3Header validated() {
        return new GFF3Header(DEFAULT_VERSION, INSDC_GFF_VERSION);
    }

    /**
     * This header's GFF3 version with the current INSDC version, e.g. for the header of a submitted
     * file that was validated. Any INSDC version this header had is replaced.
     */
    public GFF3Header withCurrentInsdcVersion() {
        return new GFF3Header(version, INSDC_GFF_VERSION);
    }

    @Override
    public void writeGFF3String(Writer writer) throws WriteException {
        try {
            writer.write("##gff-version %s\n".formatted(version));
            if (insdcVersion != null) {
                writer.write("#!insdc-gff-version %s\n".formatted(insdcVersion));
            }
        } catch (IOException exception) {
            throw new WriteException(exception);
        }
    }
}
