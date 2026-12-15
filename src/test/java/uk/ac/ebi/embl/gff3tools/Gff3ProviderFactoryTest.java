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
package uk.ac.ebi.embl.gff3tools;

import static org.junit.jupiter.api.Assertions.*;

import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import uk.ac.ebi.embl.gff3tools.exception.CLIException;

class Gff3ProviderFactoryTest {
    @TempDir
    Path tempDir;

    private String masterText() throws Exception {
        return Files.readString(Path.of("src/test/resources/fftogff3_rules/reduced/master.embl"));
    }

    @Test
    void acceptsSingleMasterEntry() throws Exception {
        Path path = tempDir.resolve("master.embl");
        Files.writeString(path, masterText());
        assertEquals(
                "CAXMMS010000000",
                Gff3ProviderFactory.parseMasterEntrySource(path)
                        .getMetadata("any")
                        .orElseThrow()
                        .getAccession());
    }

    @Test
    void rejectsEmptyMasterFile() throws Exception {
        Path path = tempDir.resolve("empty.embl");
        Files.writeString(path, "");
        CLIException error = assertThrows(CLIException.class, () -> Gff3ProviderFactory.parseMasterEntrySource(path));
        assertTrue(error.getMessage().contains("No entry found"));
        assertTrue(error.getMessage().contains(path.toString()));
    }

    @Test
    void rejectsMultipleMasterEntries() throws Exception {
        Path path = tempDir.resolve("multiple.embl");
        String master = masterText();
        Files.writeString(path, master + "\n" + master);
        CLIException error = assertThrows(CLIException.class, () -> Gff3ProviderFactory.parseMasterEntrySource(path));
        assertTrue(error.getMessage().contains("Multiple entries"));
        assertTrue(error.getMessage().contains(path.toString()));
    }
}
