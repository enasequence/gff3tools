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
package uk.ac.ebi.embl.gff3tools.gff3;

import java.util.Set;

/**
 * What the reader saw once the last annotation of a file was handled: the target of
 * {@code ValidationType.FILE} validations.
 *
 * <p>Holds only what the reader itself knows. Anything a provider serves, such as the
 * {@code ##FASTA} headers, is read from the validation context.
 *
 * @param accessions every accession the file annotated, including {@code ##sequence-region}s
 *     without features
 */
public record GFF3FileSummary(Set<String> accessions) {

    public GFF3FileSummary {
        accessions = Set.copyOf(accessions);
    }
}
