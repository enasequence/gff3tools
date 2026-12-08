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

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LocalFileMergeSourceTest {

    @TempDir
    Path tempDir;

    private Path plain(String name, String content) throws IOException {
        return Files.writeString(tempDir.resolve(name), content);
    }

    private Path gzipped(String name, String content) throws IOException {
        Path path = tempDir.resolve(name);
        try (OutputStream out = new GZIPOutputStream(Files.newOutputStream(path))) {
            out.write(content.getBytes(StandardCharsets.UTF_8));
        }
        return path;
    }

    private static String read(InputStream in) throws IOException {
        try (in) {
            return new String(in.readAllBytes(), StandardCharsets.UTF_8);
        }
    }

    /** About 1 MB of GFF3, so a skip covers many decompression buffers. */
    private static String largeGff3() {
        StringBuilder sb = new StringBuilder("##gff-version 3\n");
        for (int i = 0; sb.length() < 1 << 20; i++) {
            sb.append("seq1\t.\tgene\t")
                    .append(i)
                    .append("\t")
                    .append(i + 9)
                    .append("\t.\t+\t.\tID=g")
                    .append(i)
                    .append('\n');
        }
        return sb.toString();
    }

    @Test
    void objectIdDerivedFromFilename() throws IOException {
        assertEquals(
                "ERZ123456.1", new LocalFileMergeSource(plain("ERZ123456.1.gff3", "##gff-version 3\n")).getObjectId());
    }

    @Test
    void objectIdStripsGzExtensionBeforeGff3() throws IOException {
        assertEquals(
                "ERZ999999.1",
                new LocalFileMergeSource(gzipped("ERZ999999.1.gff3.gz", "##gff-version 3\n")).getObjectId());
    }

    @Test
    void plainFile_isReadAsIs() throws IOException {
        String content = "##gff-version 3\nseq1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n";

        assertEquals(content, read(new LocalFileMergeSource(plain("a.gff3", content)).openStream()));
    }

    @Test
    void gzippedFile_isDecompressed() throws IOException {
        String content = "##gff-version 3\nseq1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n";

        assertEquals(content, read(new LocalFileMergeSource(gzipped("a.gff3.gz", content)).openStream()));
    }

    @Test
    void gzipIsDetectedFromTheContent_notTheFileName() throws IOException {
        String content = "##gff-version 3\nseq1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n";

        assertEquals(content, read(new LocalFileMergeSource(gzipped("compressed.gff3", content)).openStream()));
        assertEquals(content, read(new LocalFileMergeSource(plain("plain.gff3.gz", content)).openStream()));
    }

    @Test
    void concatenatedGzipMembers_areAllRead() throws IOException {
        // bgzip and `cat a.gz b.gz` produce several gzip members in one file
        Path path = tempDir.resolve("multi.gff3.gz");
        ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        for (String part : new String[] {"##gff-version 3\n", "seq1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n"}) {
            try (OutputStream out = new GZIPOutputStream(bytes)) {
                out.write(part.getBytes(StandardCharsets.UTF_8));
            }
        }
        Files.write(path, bytes.toByteArray());

        assertEquals(
                "##gff-version 3\nseq1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n",
                read(new LocalFileMergeSource(path).openStream()));
    }

    @Test
    void skip_landsOnTheSameByte_forPlainAndGzippedFiles() throws IOException {
        String content = largeGff3();
        int offset = content.length() - 100;

        for (Path path : new Path[] {plain("big.gff3", content), gzipped("big.gff3.gz", content)}) {
            InputStream in = new LocalFileMergeSource(path).openStream();
            in.skipNBytes(offset);
            assertEquals(content.substring(offset), read(in), path.getFileName().toString());
        }
    }

    @Test
    void skipPastTheEnd_ofAGzippedFile_throwsEof() throws IOException {
        Path path = gzipped("short.gff3.gz", "##gff-version 3\n");

        try (InputStream in = new LocalFileMergeSource(path).openStream()) {
            assertThrows(java.io.EOFException.class, () -> in.skipNBytes(1000));
        }
    }
}
