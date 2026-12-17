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
package uk.ac.ebi.embl.gff3tools.utils;

import static org.junit.jupiter.api.Assertions.*;
import static org.mockito.Mockito.spy;
import static org.mockito.Mockito.verify;

import java.io.ByteArrayInputStream;
import java.io.EOFException;
import java.io.IOException;
import java.io.InputStream;
import org.junit.jupiter.api.Test;

class GzipUtilsTest {

    @Test
    void truncatedGzipHeader_closesUnderlyingStream() throws IOException {
        InputStream raw = spy(new ByteArrayInputStream(new byte[] {0x1f, (byte) 0x8b}));

        IOException error = assertThrows(IOException.class, () -> GzipUtils.openGzipStream(raw));

        assertEquals("Truncated gzip header", error.getMessage());
        assertInstanceOf(EOFException.class, error.getCause());
        verify(raw).close();
    }
}
