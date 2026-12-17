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

import java.io.EOFException;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.List;
import uk.ac.ebi.embl.gff3tools.gff3.directives.GFF3Directives;

/**
 * Merges N GFF3 documents into a single stream in two passes, with no temp file:
 *
 * <ol>
 *   <li>Write one {@code ##gff-version} header.
 *   <li>Pass 1: for each source, copy the annotation bytes to {@code out} and find where its
 *       {@code ##FASTA} line starts by scanning the bytes as they are copied.
 *   <li>Write one {@code ##FASTA} directive.
 *   <li>Pass 2: for each source with FASTA, reopen it, skip to that offset, check the marker is
 *       there and copy the rest.
 * </ol>
 *
 * <p>Rule: the offset is always found from the bytes themselves; no stored offset is needed. Pass 1
 * reads only the bytes it copies, so finding the offset costs CPU only, not extra reads.
 *
 * <p>Rule: {@link Gff3MergeSource#openStream()} is called once per source in pass 1 and once more in
 * pass 2 for sources with FASTA; each call must return the same bytes from the start.
 *
 * <p>Each merge reuses one 256 KiB copy buffer across both passes, regardless of source size.
 */
public class Gff3Merger {

    private static final byte[] VERSION_HEADER = GFF3Directives.VERSION_LINE.getBytes(StandardCharsets.UTF_8);
    private static final byte[] FASTA_DIRECTIVE = GFF3Directives.FASTA_LINE.getBytes(StandardCharsets.UTF_8);
    private static final byte[] FASTA_MARKER = GFF3Directives.FASTA.getBytes(StandardCharsets.UTF_8);
    private static final int COPY_BUFFER_SIZE = 256 * 1024;
    private static final int MAX_VERSION_LINE = 128;
    private static final String VERSION_LINE_PREFIX = "##gff-version";

    /**
     * Merges the given sources into {@code out}. Sources are processed in list order.
     *
     * @param sources the GFF3 documents to merge; must not be empty
     * @param out     destination stream; not closed by this method
     * @throws IllegalArgumentException if {@code sources} is empty
     * @throws MergeException if a source cannot be opened or is not a valid GFF3 document
     * @throws IOException on any other I/O failure, e.g. writing {@code out}
     */
    public void merge(List<? extends Gff3MergeSource> sources, OutputStream out) throws IOException {
        if (sources.isEmpty()) {
            throw new IllegalArgumentException("No GFF3 sources to merge");
        }
        byte[] buf = new byte[COPY_BUFFER_SIZE];
        long[] fastaOffsets = new long[sources.size()];

        out.write(VERSION_HEADER);

        // Pass 1: annotations; find each source's ##FASTA while copying
        for (int i = 0; i < sources.size(); i++) {
            Gff3MergeSource source = sources.get(i);
            try (InputStream in = openSource(source)) {
                long versionLineBytes = skipVersionLine(in, source.getObjectId());
                AnnotationCopy copied = copyUntilFasta(in, out, buf, versionLineBytes, source.getObjectId());
                fastaOffsets[i] = copied.fastaOffset;
                endLine(out, copied.lastByte);
            }
        }

        // Pass 2: FASTA; reopen each source and skip straight to its ##FASTA line
        boolean fastaWritten = false;
        for (int i = 0; i < sources.size(); i++) {
            if (fastaOffsets[i] < 0) {
                continue;
            }
            Gff3MergeSource source = sources.get(i);
            if (!fastaWritten) {
                out.write(FASTA_DIRECTIVE);
                fastaWritten = true;
            }
            try (InputStream in = openSource(source)) {
                skipTo(in, source.getObjectId(), fastaOffsets[i]);
                verifyAndSkipFastaDirective(in, source.getObjectId(), fastaOffsets[i]);
                endLine(out, copy(in, out, buf, source.getObjectId()));
            }
        }
    }

    /** Opens the source; a failure to open it (missing, access denied) is a failure of that source. */
    private static InputStream openSource(Gff3MergeSource source) throws MergeException {
        try {
            return source.openStream();
        } catch (IOException e) {
            throw new MergeException(
                    source.getObjectId(), "Failed to open " + source.getObjectId() + ": " + e.getMessage(), e);
        }
    }

    /**
     * Reads from the source into {@code buf}; a failure while reading it (a truncated .gz file, a
     * GridFS read error) is a failure of that source, never a failure to write the output.
     */
    private static int read(InputStream in, byte[] buf, String objectId) throws MergeException {
        try {
            return in.read(buf);
        } catch (IOException e) {
            throw readFailure(objectId, e);
        }
    }

    /** Reads one byte from the source; see {@link #read(InputStream, byte[], String)}. */
    private static int read(InputStream in, String objectId) throws MergeException {
        try {
            return in.read();
        } catch (IOException e) {
            throw readFailure(objectId, e);
        }
    }

    private static MergeException readFailure(String objectId, IOException e) {
        return new MergeException(objectId, "Failed to read " + objectId + ": " + e.getMessage(), e);
    }

    /** Skips to {@code offset}; a source shorter than in pass 1 is a failure of that source. */
    private static void skipTo(InputStream in, String objectId, long offset) throws MergeException {
        try {
            in.skipNBytes(offset);
        } catch (EOFException e) {
            throw new MergeException(
                    objectId, "##FASTA offset " + offset + " for " + objectId + " is past end of file", e);
        } catch (IOException e) {
            throw new MergeException(objectId, "Failed to skip to ##FASTA in " + objectId + ": " + e.getMessage(), e);
        }
    }

    private record AnnotationCopy(long fastaOffset, int lastByte) {}

    /**
     * Copies annotation bytes to {@code out} until a line that starts with {@code ##FASTA}, and
     * returns that line's offset in the source (-1 when there is none) with the last byte written.
     *
     * <p>Rule: a line whose first byte is not {@code '#'} cannot be {@code ##FASTA}, so it is
     * skipped to its {@code '\n'} without comparing more bytes; feature lines never start with
     * {@code '#'}.
     *
     * <p>Rule: a line starting with {@code >} before any {@code ##FASTA} is a FASTA record without
     * the directive. Copying it would put sequences into the annotation part, so it is a failure of
     * that source.
     *
     * <p>Rule: a marker that is only partly read at the end of a buffer is held back (it is a known
     * prefix of {@code ##FASTA}) and written later only if the line turns out not to be {@code
     * ##FASTA}, so a marker split across reads is still found and never copied.
     */
    private static AnnotationCopy copyUntilFasta(
            InputStream in, OutputStream out, byte[] buf, long startOffset, String objectId) throws IOException {
        long bufferOffset = startOffset; // source offset of buf[0]
        boolean atLineStart = true;
        int matched = 0; // marker bytes matched on the current line
        int heldBack = 0; // of those, how many came from earlier reads and are not yet written
        long candidate = -1; // source offset of the line being matched
        int lastByte = -1;
        int n;
        while ((n = read(in, buf, objectId)) != -1) {
            int writeFrom = 0;
            int i = 0;
            while (i < n) {
                if (atLineStart && buf[i] == '>') {
                    throw new MergeException(
                            objectId,
                            objectId + " has a FASTA record (line starting with '>') at byte " + (bufferOffset + i)
                                    + " without a ##FASTA directive before it");
                }
                if (atLineStart || matched > 0) {
                    if (buf[i] == FASTA_MARKER[matched]) {
                        if (matched == 0) {
                            if (i > writeFrom) {
                                out.write(buf, writeFrom, i - writeFrom);
                                lastByte = buf[i - 1] & 0xFF;
                            }
                            writeFrom = i;
                            candidate = bufferOffset + i;
                        }
                        atLineStart = false;
                        i++;
                        if (++matched == FASTA_MARKER.length) {
                            return new AnnotationCopy(candidate, lastByte);
                        }
                        continue;
                    }
                    if (heldBack > 0) { // not ##FASTA after all: release the held-back prefix
                        out.write(FASTA_MARKER, 0, heldBack);
                        lastByte = FASTA_MARKER[heldBack - 1] & 0xFF;
                        heldBack = 0;
                    }
                    matched = 0;
                    atLineStart = false;
                }
                while (i < n && buf[i] != '\n') {
                    i++;
                }
                if (i < n) {
                    i++;
                    atLineStart = true;
                }
            }
            int end = n;
            if (matched > 0) {
                heldBack = matched;
                end = writeFrom; // the candidate's bytes in this buffer are held back
            }
            if (end > writeFrom) {
                out.write(buf, writeFrom, end - writeFrom);
                lastByte = buf[end - 1] & 0xFF;
            }
            bufferOffset += n;
        }
        if (heldBack > 0) {
            out.write(FASTA_MARKER, 0, heldBack);
            lastByte = FASTA_MARKER[heldBack - 1] & 0xFF;
        }
        return new AnnotationCopy(-1, lastByte);
    }

    /**
     * Skips leading blank lines and single-{@code #} comments, then the {@code ##gff-version} line,
     * returning total bytes consumed. Other directives and feature lines before the header are errors.
     *
     * <p>Unlike the validation reader, merge does not parse the version value: it replaces the
     * input header with {@link GFF3Directives#VERSION_LINE}. Merge skips only single-{@code #}
     * comments so it does not silently discard other directives before the header.
     *
     * <p>Rule: lines other than comments are capped at {@link #MAX_VERSION_LINE} bytes while
     * looking for the header. Long comments are discarded without buffering the rest of the line.
     */
    private long skipVersionLine(InputStream in, String objectId) throws IOException {
        long count = 0;
        byte[] line = new byte[MAX_VERSION_LINE];
        int length = 0;
        int b;

        while ((b = read(in, objectId)) != -1) {
            count++;
            if (b == '\n') {
                String text = new String(line, 0, length, StandardCharsets.UTF_8).strip();
                if (text.isEmpty() || isLeadingComment(line, length)) {
                    length = 0;
                    continue;
                }
                validateVersionDirective(text, objectId);
                return count;
            }
            if (length == MAX_VERSION_LINE) {
                if (isLeadingComment(line, length)) {
                    while ((b = read(in, objectId)) != -1) {
                        count++;
                        if (b == '\n') {
                            break;
                        }
                    }
                    length = 0;
                    if (b == -1) {
                        break;
                    }
                    continue;
                }
                throw new MergeException(
                        objectId,
                        "Expected a ##gff-version line as first directive in " + objectId
                                + " but a line is longer than " + MAX_VERSION_LINE + " bytes");
            }
            line[length++] = (byte) b;
        }

        // EOF without trailing newline
        String text = new String(line, 0, length, StandardCharsets.UTF_8).strip();
        if (!text.isEmpty() && !isLeadingComment(line, length)) {
            validateVersionDirective(text, objectId);
            return count;
        }

        throw new MergeException(objectId, "Missing ##gff-version directive in " + objectId);
    }

    private static boolean isLeadingComment(byte[] line, int length) {
        return length > 0 && line[0] == '#' && (length == 1 || line[1] != '#');
    }

    private void validateVersionDirective(String text, String objectId) throws IOException {
        if (!text.startsWith(VERSION_LINE_PREFIX)) {
            throw new MergeException(
                    objectId,
                    "Expected a ##gff-version line as first directive in " + objectId + " but found: \"" + text + "\"");
        }
    }

    private void verifyAndSkipFastaDirective(InputStream in, String objectId, long fastaOffset) throws IOException {
        byte[] actual;
        try {
            actual = in.readNBytes(FASTA_MARKER.length);
        } catch (IOException e) {
            throw readFailure(objectId, e);
        }
        if (!Arrays.equals(actual, FASTA_MARKER)) {
            throw new MergeException(
                    objectId,
                    "fastaOffset " + fastaOffset + " for " + objectId
                            + " does not point to ##FASTA — the source changed between passes");
        }
        int b;
        while ((b = read(in, objectId)) != -1 && b != '\n') {}
    }

    /** Writes {@code '\n'} when {@code lastByte} is a written byte other than {@code '\n'}. */
    private static void endLine(OutputStream out, int lastByte) throws IOException {
        if (lastByte != -1 && lastByte != '\n') {
            out.write('\n');
        }
    }

    /** Copies until end of stream; returns the last byte written, or -1 if none. */
    private int copy(InputStream in, OutputStream out, byte[] buf, String objectId) throws IOException {
        int read;
        int lastByte = -1;
        while ((read = read(in, buf, objectId)) != -1) {
            if (read > 0) {
                out.write(buf, 0, read);
                lastByte = buf[read - 1] & 0xFF;
            }
        }
        return lastByte;
    }
}
