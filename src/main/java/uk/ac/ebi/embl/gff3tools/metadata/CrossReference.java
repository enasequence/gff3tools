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

import com.fasterxml.jackson.annotation.JsonIgnore;
import com.fasterxml.jackson.annotation.JsonIgnoreProperties;
import com.fasterxml.jackson.annotation.JsonProperty;
import lombok.Getter;
import lombok.Setter;

/**
 * Represents a database cross-reference from MasterEntry JSON.
 * Maps to DR lines in EMBL output (e.g., BioSample, ENA); {@code secondaryId} is the DR
 * line's third field where the database has one (e.g. EuropePMC's PubMed id).
 */
@Getter
@Setter
@JsonIgnoreProperties(ignoreUnknown = true)
public class CrossReference {

    // Precedence id > pid > primaryId; blank counts as absent, whatever the JSON property order.
    private String id;

    @Getter(lombok.AccessLevel.NONE)
    private String pid;

    @Getter(lombok.AccessLevel.NONE)
    private String primaryId;

    public String getId() {
        for (String candidate : new String[] {id, pid, primaryId}) {
            if (candidate != null && !candidate.isBlank()) {
                return candidate;
            }
        }
        return null;
    }

    @JsonProperty(access = JsonProperty.Access.WRITE_ONLY)
    public void setPid(String pid) {
        this.pid = pid;
    }

    @JsonIgnore
    public String getPrimaryId() {
        return getId();
    }

    @JsonProperty(access = JsonProperty.Access.WRITE_ONLY)
    public void setPrimaryId(String primaryId) {
        this.primaryId = primaryId;
    }

    // Precedence secondaryId > sid; blank counts as absent, whatever the JSON property order.
    @Getter(lombok.AccessLevel.NONE)
    private String secondaryId;

    @Getter(lombok.AccessLevel.NONE)
    private String sid;

    public String getSecondaryId() {
        for (String candidate : new String[] {secondaryId, sid}) {
            if (candidate != null && !candidate.isBlank()) {
                return candidate;
            }
        }
        return null;
    }

    @JsonProperty(access = JsonProperty.Access.WRITE_ONLY)
    public void setSid(String sid) {
        this.sid = sid;
    }

    private String source;
    private String url;
}
