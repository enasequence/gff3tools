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
package uk.ac.ebi.embl.gff3tools.metadata;

import com.fasterxml.jackson.annotation.JsonInclude;
import com.fasterxml.jackson.core.JsonGenerator;
import com.fasterxml.jackson.databind.JsonSerializer;
import com.fasterxml.jackson.databind.ObjectMapper;
import com.fasterxml.jackson.databind.ObjectWriter;
import com.fasterxml.jackson.databind.SerializerProvider;
import com.fasterxml.jackson.databind.module.SimpleModule;
import java.io.IOException;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.time.format.DateTimeFormatter;
import java.util.ArrayList;
import java.util.Date;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import uk.ac.ebi.embl.api.entry.Entry;
import uk.ac.ebi.embl.api.entry.XRef;
import uk.ac.ebi.embl.flatfile.FlatFileDateUtils;

/**
 * Builds the master-entry JSON (see docs/reference-data-v2/master-entry.schema.json) for a parsed
 * EMBL flat file entry and writes it to disk.
 *
 * <p>Starts from {@link EmblEntryMetadataSource} (identity, description, classification, taxonomy,
 * keywords, project, DT dates and release numbers, and references) and adds the literature
 * cross-references that source leaves out. Fields the flat file does not carry (assembly
 * level, chromosome, search fields, ...) are left out of the JSON rather than guessed.
 */
public final class MasterEntryJsonWriter {

    private static final Logger LOGGER = LoggerFactory.getLogger(MasterEntryJsonWriter.class);

    /** DR databases that point at literature; everything else is per-entry and stays out of the master. */
    private static final Set<String> LITERATURE_DATABASES = Set.of("EUROPEPMC", "PUBMED", "PMC", "DOI", "AGRICOLA");

    private static final DateTimeFormatter EMBL_DATE = DateTimeFormatter.ofPattern("dd-MMM-yyyy", Locale.ENGLISH);

    private static final ObjectWriter WRITER = new ObjectMapper()
            .setSerializationInclusion(JsonInclude.Include.NON_EMPTY)
            .registerModule(
                    new SimpleModule().addSerializer(CrossReference.class, new OutputCrossReferenceSerializer()))
            .writerWithDefaultPrettyPrinter();

    private static class OutputCrossReferenceSerializer extends JsonSerializer<CrossReference> {
        @Override
        public void serialize(CrossReference value, JsonGenerator json, SerializerProvider provider)
                throws IOException {
            json.writeStartObject();
            writeNonEmpty(json, "primaryId", value.getId());
            writeNonEmpty(json, "source", value.getSource());
            writeNonEmpty(json, "secondaryId", value.getSecondaryId());
            writeNonEmpty(json, "url", value.getUrl());
            json.writeEndObject();
        }

        private void writeNonEmpty(JsonGenerator json, String name, String value) throws IOException {
            if (value != null && !value.isEmpty()) {
                json.writeStringField(name, value);
            }
        }
    }

    private MasterEntryJsonWriter() {}

    public static MasterMetadata fromEntry(Entry entry) {
        MasterMetadata meta = new EmblEntryMetadataSource(entry).getMetadata();

        meta.setFirstPublic(emblDate(entry.getFirstPublic()));
        meta.setFirstPublicRelease(entry.getFirstPublicRelease());
        meta.setLastUpdated(emblDate(entry.getLastUpdated()));
        meta.setLastUpdatedRelease(entry.getLastUpdatedRelease());

        // No sequence length: the ID-line count is not per-entry (SET masters hold a contig count).
        // The source already holds the DRs that are global (BioSample, run accessions, ENA SET) in
        // publications/sample; they are kept as they are. Literature and database links (EuropePMC, RFAM,
        // ...) are what the PR adds on top; Per-entry links (MD5, ENA-*, RFAM, ...) stay out and are logged.
        addLiteratureCrossReferences(entry, meta);
        meta.setReferences(EntryReferenceMapper.map(entry.getReferences()));
        return meta;
    }

    private static void addLiteratureCrossReferences(Entry entry, MasterMetadata meta) {
        List<CrossReference> publications =
                meta.getPublications() == null ? new ArrayList<>() : new ArrayList<>(meta.getPublications());
        for (XRef xref : entry.getXRefs()) {
            String db = xref.getDatabase();
            String id = xref.getPrimaryAccession();
            if (db == null || id == null || id.isBlank() || EmblEntryMetadataSource.isGlobalXRef(xref)) {
                continue; // global ones are already in publications; valueless ones carry nothing
            }
            if (!LITERATURE_DATABASES.contains(db.trim().toUpperCase(Locale.ROOT))) {
                // Per-entry links (MD5, ENA-*, ENA CON/..., RFAM, ...) would be stamped on every entry of the
                // set; only literature support is carried over. Say what was left out.
                LOGGER.warn("Master entry: not carrying DR {}; {} (per-entry, not literature)", db, id);
                continue;
            }
            CrossReference publication = new CrossReference();
            publication.setSource(db);
            publication.setPrimaryId(id);
            publication.setSecondaryId(xref.getSecondaryAccession());
            publications.add(publication);
        }
        meta.setPublications(publications.isEmpty() ? null : publications);
    }

    /** Writes the JSON to {@code path}, replacing it atomically so a failure never leaves a partial file. */
    public static void write(MasterMetadata metadata, Path path) throws IOException {
        Path temp = Files.createTempFile(path.toAbsolutePath().getParent(), "master-", ".json.tmp");
        try {
            WRITER.writeValue(temp.toFile(), metadata);
            try {
                Files.move(temp, path, StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE);
            } catch (AtomicMoveNotSupportedException e) {
                Files.move(temp, path, StandardCopyOption.REPLACE_EXISTING);
            }
        } finally {
            Files.deleteIfExists(temp);
        }
    }

    private static String emblDate(Date date) {
        return date == null
                ? null
                : FlatFileDateUtils.getLocalDate(date).format(EMBL_DATE).toUpperCase(Locale.ENGLISH);
    }
}
