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

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import org.junit.jupiter.api.Test;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3Directives;

class Gff3MergerTest {

    // --- helpers ---

    private static Gff3MergeSource source(String objectId, String content) {
        return new Gff3MergeSource() {
            @Override
            public String getObjectId() {
                return objectId;
            }

            @Override
            public InputStream openStream() {
                return new ByteArrayInputStream(content.getBytes(StandardCharsets.UTF_8));
            }
        };
    }

    private static String merge(List<? extends Gff3MergeSource> sources) throws IOException {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        new Gff3Merger().merge(sources, out);
        return out.toString(StandardCharsets.UTF_8);
    }

    // --- correctness ---

    @Test
    void singleSourceWithNoFasta() throws IOException {
        String content = "##gff-version 3.1.26\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n";
        String result = merge(List.of(source("obj1", content)));

        assertTrue(result.startsWith("##gff-version"));
        assertTrue(result.contains("ID=g1"));
        assertFalse(result.contains("##FASTA"));
    }

    @Test
    void singleSourceWithFasta() throws IOException {
        String annotation = "##gff-version 3.1.26\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n";
        String fasta = "##FASTA\n>seq1|g1\nMACKW\n";
        String content = annotation + fasta;

        String result = merge(List.of(source("obj1", content)));

        assertTrue(result.contains("ID=g1"));
        assertTrue(result.contains("##FASTA"));
        assertTrue(result.contains(">seq1|g1"));
        assertTrue(result.contains("MACKW"));
    }

    @Test
    void twoSourcesAnnotationsBeforeFasta() throws IOException {
        String annoA = "##gff-version 3.1.26\nseqA\t.\tgene\t1\t100\t.\t+\t.\tID=gA\n";
        String fastaA = "##FASTA\n>seqA|gA\nMAA\n";
        String contentA = annoA + fastaA;

        String annoB = "##gff-version 3.1.26\nseqB\t.\tgene\t1\t200\t.\t+\t.\tID=gB\n";
        String fastaB = "##FASTA\n>seqB|gB\nMKK\n";
        String contentB = annoB + fastaB;

        String result = merge(List.of(source("A", contentA), source("B", contentB)));

        // single ##gff-version at top
        assertEquals(1, countOccurrences(result, "##gff-version"));

        // both annotations present
        assertTrue(result.contains("ID=gA"));
        assertTrue(result.contains("ID=gB"));

        // single ##FASTA directive
        assertEquals(1, countOccurrences(result, "##FASTA"));

        // all annotations precede ##FASTA
        int fastaPos = result.indexOf("##FASTA");
        assertTrue(result.indexOf("ID=gA") < fastaPos);
        assertTrue(result.indexOf("ID=gB") < fastaPos);

        // both translations present after ##FASTA
        assertTrue(result.indexOf(">seqA|gA") > fastaPos);
        assertTrue(result.indexOf(">seqB|gB") > fastaPos);
    }

    @Test
    void mixedSourcesOnlyOneHasFasta() throws IOException {
        String contentA = "##gff-version 3.1.26\nseqA\t.\tgene\t1\t100\t.\t+\t.\tID=gA\n";
        String annoB = "##gff-version 3.1.26\nseqB\t.\tgene\t1\t200\t.\t+\t.\tID=gB\n";
        String contentB = annoB + "##FASTA\n>seqB|gB\nMKK\n";

        String result = merge(List.of(source("A", contentA), source("B", contentB)));

        assertTrue(result.contains("ID=gA"));
        assertTrue(result.contains("ID=gB"));
        assertEquals(1, countOccurrences(result, "##FASTA"));
        assertTrue(result.contains(">seqB|gB"));
    }

    @Test
    void noSourcesThrowsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> merge(List.of()));
    }

    @Test
    void bareGffVersionWithNoNumber_isAcceptedAndReplaced() throws IOException {
        // Rule: the input's version line is dropped, so its value is not checked.
        String content = "##gff-version\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n";

        String merged = merge(List.of(source("obj1", content)));

        assertEquals(GFF3Directives.VERSION_LINE + "seq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n", merged);
    }

    @Test
    void emptyStreamThrowsIOException() {
        assertThrows(IOException.class, () -> merge(List.of(source("obj1", ""))));
    }

    @Test
    void versionLineWithNoTrailingNewlineIsAccepted() throws IOException {
        // EOF immediately after ##gff-version line with no trailing \n
        String content = "##gff-version 3.1.26";
        String result = merge(List.of(source("obj1", content)));
        assertTrue(result.startsWith("##gff-version"));
    }

    @Test
    void blankLinesBeforeVersionLineAreSkipped() throws IOException {
        // leading blank lines are allowed before ##gff-version
        String content = "\n\n##gff-version 3.1.26\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n";
        String result = merge(List.of(source("obj1", content)));

        assertEquals(1, countOccurrences(result, "##gff-version"));
        assertTrue(result.contains("ID=g1"));
    }

    @Test
    void leadingCommentsAreDroppedWithoutAffectingFastaOffsets() throws IOException {
        String body = "# retained comment\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n##FASTA\n>seq1\nACGT\n";
        String content = "#!processor ENA\r\n# café\n\n# " + "metadata ".repeat(30) + "\n##gff-version 3\n" + body;

        assertEquals(GFF3Directives.VERSION_LINE + body, merge(List.of(source("obj1", content))));
    }

    @Test
    void commentsWithoutVersionLine_areASourceFailure() {
        MergeException failure =
                assertThrows(MergeException.class, () -> merge(List.of(source("obj1", "#!processor ENA\n# EOF"))));

        assertEquals("Missing ##gff-version directive in obj1", failure.getMessage());
    }

    @Test
    void otherDirectiveBeforeVersionLine_isNotSkipped() {
        String content = "#!processor ENA\n##sequence-region seq1 1 100\n##gff-version 3\n";

        MergeException failure = assertThrows(MergeException.class, () -> merge(List.of(source("obj1", content))));

        assertTrue(failure.getMessage().contains("##sequence-region seq1 1 100"));
    }

    // --- sources without a trailing newline ---

    @Test
    void fastaWithoutTrailingNewline_nextSourceFastaStartsOnNewLine() throws IOException {
        String annoA = "##gff-version 3.1.26\nseqA\t.\tgene\t1\t100\t.\t+\t.\tID=gA\n";
        String contentA = annoA + "##FASTA\n>seqA|gA\nMAA"; // no trailing newline
        String annoB = "##gff-version 3.1.26\nseqB\t.\tgene\t1\t200\t.\t+\t.\tID=gB\n";
        String contentB = annoB + "##FASTA\n>seqB|gB\nMKK\n";

        String result = merge(List.of(source("A", contentA), source("B", contentB)));

        assertTrue(result.contains("MAA\n>seqB|gB\n"), result);
        assertFalse(result.contains("MAA>"), result);
    }

    @Test
    void annotationWithoutTrailingNewline_nextSourceStartsOnNewLine() throws IOException {
        String contentA = "##gff-version 3.1.26\nseqA\t.\tgene\t1\t100\t.\t+\t.\tID=gA"; // no trailing newline
        String contentB = "##gff-version 3.1.26\nseqB\t.\tgene\t1\t200\t.\t+\t.\tID=gB\n";

        String result = merge(List.of(source("A", contentA), source("B", contentB)));

        assertTrue(result.contains("ID=gA\nseqB"), result);
    }

    @Test
    void lastAnnotationWithoutTrailingNewline_fastaDirectiveOnOwnLine() throws IOException {
        String annoA = "##gff-version 3.1.26\nseqA\t.\tgene\t1\t100\t.\t+\t.\tID=gA\n";
        String contentA = annoA + "##FASTA\n>seqA|gA\nMAA\n";
        String contentB = "##gff-version 3.1.26\nseqB\t.\tgene\t1\t200\t.\t+\t.\tID=gB"; // no trailing newline

        String result = merge(List.of(source("A", contentA), source("B", contentB)));

        assertTrue(result.contains("ID=gB\n##FASTA\n"), result);
    }

    @Test
    void sourcesEndingWithNewline_areCopiedUnchanged() throws IOException {
        String annoA = "##gff-version 3.1.26\nseqA\t.\tgene\t1\t100\t.\t+\t.\tID=gA\n";
        String contentA = annoA + "##FASTA\n>seqA|gA\nMAA\n";
        String contentB = "##gff-version 3.1.26\nseqB\t.\tgene\t1\t200\t.\t+\t.\tID=gB\n";
        String versionOnly = "##gff-version 3.1.26\n";

        String result = merge(List.of(source("A", contentA), source("B", contentB), source("C", versionOnly)));

        String expected = GFF3Directives.VERSION_LINE
                + "seqA\t.\tgene\t1\t100\t.\t+\t.\tID=gA\n"
                + "seqB\t.\tgene\t1\t200\t.\t+\t.\tID=gB\n"
                + "##FASTA\n"
                + ">seqA|gA\nMAA\n";
        assertEquals(expected, result);
    }

    // --- source failures vs output failures ---

    @Test
    void missingVersionLine_isASourceFailure() {
        String content = "seq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n";

        MergeException e = assertThrows(MergeException.class, () -> merge(List.of(source("obj1", content))));

        assertEquals("obj1", e.getObjectId());
    }

    @Test
    void invalidHeaderErrorShowsUtf8Text() {
        for (String ending : List.of("\n", "")) {
            MergeException failure = assertThrows(
                    MergeException.class, () -> merge(List.of(source("obj1", "é##gff-version 3" + ending))));

            assertEquals(
                    "Expected a ##gff-version line as first directive in obj1 but found: \"é##gff-version 3\"",
                    failure.getMessage());
        }
    }

    @Test
    void malformedVersionValue_isAcceptedAndReplaced() throws IOException {
        // Rule: the input's version line is dropped, so its value is not checked.
        String content = "##gff-version 3.1:.26\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n";

        String merged = merge(List.of(source("obj1", content)));

        assertEquals(GFF3Directives.VERSION_LINE + "seq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n", merged);
    }

    @Test
    void longFirstLine_failsWithoutReadingTheWholeLine() {
        int lineLength = 8 * 1024 * 1024; // 8 MB first line with no '\n'
        int[] bytesRead = {0};
        Gff3MergeSource source = new Gff3MergeSource() {
            @Override
            public String getObjectId() {
                return "obj1";
            }

            @Override
            public InputStream openStream() {
                return new InputStream() {
                    @Override
                    public int read() {
                        if (bytesRead[0] == lineLength) {
                            return -1;
                        }
                        bytesRead[0]++;
                        return 'x';
                    }
                };
            }
        };

        MergeException e = assertThrows(MergeException.class, () -> merge(List.of(source)));

        assertEquals("obj1", e.getObjectId());
        assertTrue(e.getMessage().contains("longer than"), e.getMessage());
        assertTrue(bytesRead[0] <= 256, "read " + bytesRead[0] + " bytes of the first line");
    }

    @Test
    void versionWithTrailingWhitespace_isAccepted() throws IOException {
        String content = "##gff-version 3.1.26 \t\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n";

        assertTrue(merge(List.of(source("obj1", content))).contains("ID=g1"));
    }

    @Test
    void fastaRecordWithoutFastaDirective_isASourceFailure() {
        String content = "##gff-version 3\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n>seq1|g1\nMK\n";

        MergeException e = assertThrows(MergeException.class, () -> merge(List.of(source("obj1", content))));

        assertEquals("obj1", e.getObjectId());
        assertTrue(e.getMessage().contains("without a ##FASTA directive"), e.getMessage());
    }

    @Test
    void fastaDirectiveWithTrailingSpace_isAccepted() throws IOException {
        String content = "##gff-version 3\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n##FASTA \n>seq1|g1\nMK\n";

        String result = merge(List.of(source("obj1", content)));

        assertEquals("##gff-version 3.1.26\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n##FASTA\n>seq1|g1\nMK\n", result);
    }

    @Test
    void sourceThatCannotBeOpened_isASourceFailure() {
        MergeException e = assertThrows(MergeException.class, () -> merge(List.of(failingSource("broken"))));

        assertEquals("broken", e.getObjectId());
        assertTrue(e.getMessage().contains("broken"), e.getMessage());
    }

    @Test
    void fastaMarkerSplitAcrossReads_isFoundAtEveryReadSize() throws IOException {
        String a = "##gff-version 3\nseqA\t.\tgene\t1\t9\t.\t+\t.\tID=a\n#comment\n##FAS not it\n\n##FASTA\n>a\nACGT";
        String b = "##gff-version 3\nseqB\t.\tgene\t1\t9\t.\t+\t.\tID=b";
        String c = "##gff-version 3\n##FASTA\n>c\nGG\n";
        String expected = merge(List.of(source("a", a), source("b", b), source("c", c)));

        for (int max = 1; max <= 16; max++) {
            assertEquals(
                    expected,
                    merge(List.of(chunked("a", a, max), chunked("b", b, max), chunked("c", c, max))),
                    "reads of at most " + max + " bytes");
        }
        assertEquals(
                "##gff-version 3.1.26\nseqA\t.\tgene\t1\t9\t.\t+\t.\tID=a\n#comment\n##FAS not it\n\n"
                        + "seqB\t.\tgene\t1\t9\t.\t+\t.\tID=b\n##FASTA\n>a\nACGT\n>c\nGG\n",
                expected);
    }

    @Test
    void sourceWithFasta_isOpenedTwice_sourceWithoutFasta_once() throws IOException {
        java.util.Map<String, Integer> opens = new java.util.HashMap<>();
        String withFasta = "##gff-version 3\nseq1\t.\tgene\t1\t9\t.\t+\t.\tID=g1\n##FASTA\n>s\nMK\n";
        String withoutFasta = "##gff-version 3\nseq2\t.\tgene\t1\t9\t.\t+\t.\tID=g2\n";

        merge(List.of(counting("with", withFasta, opens), counting("without", withoutFasta, opens)));

        assertEquals(2, opens.get("with"));
        assertEquals(1, opens.get("without"));
    }

    @Test
    void sourceThatShrinksBetweenPasses_isASourceFailure() {
        String full = "##gff-version 3\nseq1\t.\tgene\t1\t9\t.\t+\t.\tID=g1\n##FASTA\n>s\nMK\n";
        int[] opens = {0};
        Gff3MergeSource shrinking = new Gff3MergeSource() {
            @Override
            public String getObjectId() {
                return "obj1";
            }

            @Override
            public InputStream openStream() {
                String content = opens[0]++ == 0 ? full : "##gff-version 3\n";
                return new ByteArrayInputStream(content.getBytes(StandardCharsets.UTF_8));
            }
        };

        MergeException e = assertThrows(MergeException.class, () -> merge(List.of(shrinking)));
        assertEquals("obj1", e.getObjectId());
    }

    private static Gff3MergeSource chunked(String objectId, String content, int maxRead) {
        return new Gff3MergeSource() {
            @Override
            public String getObjectId() {
                return objectId;
            }

            @Override
            public InputStream openStream() {
                return new ByteArrayInputStream(content.getBytes(StandardCharsets.UTF_8)) {
                    @Override
                    public synchronized int read(byte[] b, int off, int len) {
                        return super.read(b, off, Math.min(len, maxRead));
                    }
                };
            }
        };
    }

    private static Gff3MergeSource counting(String objectId, String content, java.util.Map<String, Integer> opens) {
        return new Gff3MergeSource() {
            @Override
            public String getObjectId() {
                return objectId;
            }

            @Override
            public InputStream openStream() {
                opens.merge(objectId, 1, Integer::sum);
                return new ByteArrayInputStream(content.getBytes(StandardCharsets.UTF_8));
            }
        };
    }

    @Test
    void readFailurePartWayThroughASource_isASourceFailure() {
        // e.g. a truncated .gz file, or a GridFS read that fails after the first chunk
        byte[] head = "##gff-version 3\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n".getBytes(StandardCharsets.UTF_8);
        Gff3MergeSource breaking = new Gff3MergeSource() {
            @Override
            public String getObjectId() {
                return "obj2";
            }

            @Override
            public InputStream openStream() {
                return new java.io.SequenceInputStream(new ByteArrayInputStream(head), new InputStream() {
                    @Override
                    public int read() throws IOException {
                        throw new java.io.EOFException("Unexpected end of ZLIB input stream");
                    }
                });
            }
        };
        String good = "##gff-version 3\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g0\n";

        MergeException e = assertThrows(MergeException.class, () -> merge(List.of(source("obj1", good), breaking)));

        assertEquals("obj2", e.getObjectId());
        assertTrue(e.getMessage().contains("Unexpected end of ZLIB input stream"), e.getMessage());
    }

    @Test
    void outputThatCannotBeWritten_isNotASourceFailure() {
        String content = "##gff-version 3\nseq1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n";
        java.io.OutputStream full = new java.io.OutputStream() {
            @Override
            public void write(int b) throws IOException {
                throw new IOException("No space left on device");
            }
        };

        IOException e =
                assertThrows(IOException.class, () -> new Gff3Merger().merge(List.of(source("obj1", content)), full));

        assertFalse(e instanceof MergeException, "a write failure must not be reported as a bad input");
    }

    // --- concurrency ---

    @Test
    void concurrentMergesDoNotInterfere() throws Exception {
        int threads = 20;
        ExecutorService pool = Executors.newFixedThreadPool(threads);
        CountDownLatch startLatch = new CountDownLatch(1);
        List<Future<String>> futures = new ArrayList<>();

        for (int i = 0; i < threads; i++) {
            final int idx = i;
            futures.add(pool.submit(() -> {
                startLatch.await();
                String anno = "##gff-version 3.1.26\nseq" + idx + "\t.\tgene\t1\t100\t.\t+\t.\tID=g" + idx + "\n";
                String content = anno + "##FASTA\n>seq" + idx + "|g" + idx + "\nMACKW\n";
                return merge(List.of(source("obj" + idx, content)));
            }));
        }

        startLatch.countDown();
        pool.shutdown();

        for (int i = 0; i < threads; i++) {
            String result = futures.get(i).get();
            assertTrue(result.contains("ID=g" + i), "Thread " + i + " must see its own annotation");
            assertTrue(result.contains(">seq" + i + "|g" + i), "Thread " + i + " must see its own FASTA");
            assertEquals(1, countOccurrences(result, "##FASTA"), "Thread " + i + " must have exactly one ##FASTA");
        }
    }

    // --- helpers ---

    private static Gff3MergeSource failingSource(String objectId) {
        return new Gff3MergeSource() {
            @Override
            public String getObjectId() {
                return objectId;
            }

            @Override
            public InputStream openStream() throws IOException {
                throw new IOException("simulated GridFS failure");
            }
        };
    }

    private static int countOccurrences(String text, String token) {
        int count = 0;
        int idx = 0;
        while ((idx = text.indexOf(token, idx)) != -1) {
            count++;
            idx += token.length();
        }
        return count;
    }
}
