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
package uk.ac.ebi.embl.gff3tools.cli;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.atomic.AtomicReference;
import lombok.extern.slf4j.Slf4j;
import picocli.CommandLine;
import uk.ac.ebi.embl.gff3tools.Converter;
import uk.ac.ebi.embl.gff3tools.Gff3ProviderFactory;
import uk.ac.ebi.embl.gff3tools.exception.CLIException;
import uk.ac.ebi.embl.gff3tools.exception.FormatSupportException;
import uk.ac.ebi.embl.gff3tools.fftogff3.FFToGff3Converter;
import uk.ac.ebi.embl.gff3tools.fftogff3.FastaToGff3Converter;
import uk.ac.ebi.embl.gff3tools.gff3toff.Gff3ToFFConverter;
import uk.ac.ebi.embl.gff3tools.metadata.MasterEntryJsonWriter;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadata;
import uk.ac.ebi.embl.gff3tools.metadata.MasterMetadataProvider;
import uk.ac.ebi.embl.gff3tools.metrics.MetricsCollector;
import uk.ac.ebi.embl.gff3tools.sequence.SequenceLookup;
import uk.ac.ebi.embl.gff3tools.sequence.fasta.header.FastaHeaderProvider;
import uk.ac.ebi.embl.gff3tools.tsvconverter.TSVToGFF3Converter;
import uk.ac.ebi.embl.gff3tools.utils.GapOptionsValidator;
import uk.ac.ebi.embl.gff3tools.validation.ContextProvider;
import uk.ac.ebi.embl.gff3tools.validation.ValidationEngine;
import uk.ac.ebi.embl.gff3tools.validation.meta.RuleSeverity;
import uk.ac.ebi.embl.gff3tools.validation.provider.AnalysisContextProvider;
import uk.ac.ebi.embl.gff3tools.validation.provider.AnalysisType;
import uk.ac.ebi.embl.gff3tools.validation.provider.CompositeSequenceProvider;
import uk.ac.ebi.embl.gff3tools.validation.provider.ConversionDirectionProvider;
import uk.ac.ebi.embl.gff3tools.validation.provider.FileSequenceSource;

// Using pandoc CLI interface conventions
@CommandLine.Command(name = "conversion", description = "Performs format conversions to or from gff3")
@Slf4j
public class FileConversionCommand extends AbstractCommand {

    @CommandLine.Option(names = "-f", description = "The type of the input file to be converted")
    public ConversionFileFormat fromFileType;

    @CommandLine.Option(names = "-t", description = "The type of the file to convert to")
    public ConversionFileFormat toFileType;

    @CommandLine.Option(
            names = {"--master-entry", "-m"},
            description = "Optional master entry file. Accepts MasterEntry JSON (.json) or EMBL flatfile (.embl/.ff).")
    public Path masterFilePath;

    @CommandLine.Option(
            names = {"--output-master-entry", "-om"},
            description = "Output path for a master entry JSON generated from the input flat file "
                    + "(EMBL to GFF3 conversion only). Written once the conversion succeeds; "
                    + "describes the first entry when the input holds several.")
    public Path masterOutputPath;

    @CommandLine.Option(
            names = {"--output-sequence", "-os"},
            description = "Output path for nucleotide sequences in FASTA format (TSV to GFF3 conversion only)")
    public Path fastaOutputPath;

    @CommandLine.Option(
            names = {"--min-gap-length", "-mgl"},
            description = "Minimum run of N bases reported as a gap feature (FASTA to GFF3 conversion only). "
                    + "Default: ${DEFAULT-VALUE}.")
    public int minGapLength = AnalysisContextProvider.DEFAULT_MIN_GAP_SIZE;

    @CommandLine.Option(
            names = {"--gap-type", "-gt"},
            description = "Optional INSDC gap_type for generated gap features (FASTA to GFF3 conversion only). "
                    + "When set, gaps map to assembly_gap; otherwise a plain gap is emitted.")
    public String gapType;

    @CommandLine.Option(
            names = {"--linkage-evidence", "-le"},
            description = "Optional INSDC linkage_evidence for generated gap features (FASTA to GFF3 conversion "
                    + "only). Only valid with a gap_type that requires it (e.g. \"within scaffold\").")
    public String linkageEvidence;

    @CommandLine.Parameters(
            paramLabel = "[output-file]",
            defaultValue = "",
            showDefaultValue = CommandLine.Help.Visibility.NEVER)
    public Path outputFilePath;

    @CommandLine.Mixin
    public SequenceOptions sequenceOptions;

    @Override
    public void run() {
        Map<String, RuleSeverity> ruleOverrides = getRuleOverrides();

        // "-" is an explicit alias for stdout, kept alongside the (unchanged) default of an
        // absent output-file argument also meaning stdout.
        boolean toStdout = isStdioSentinel(outputFilePath);
        boolean writingToFile = !toStdout;

        try {
            // Resolve formats up front so the input FASTA can be registered as a sequence source
            // before the engine providers are built.
            fromFileType = validateFileType(fromFileType, inputFilePath, "-f");
            toFileType = validateFileType(toFileType, outputFilePath, "-t");
            List<FileSequenceSource> sources = new ArrayList<>(
                    buildFastaSourceList(sequenceOptions.sequenceSpecs, sequenceOptions.sequenceFormat));

            // For FASTA -> GFF3, register the input FASTA as a sequence source so the engine gains
            // its sequence/header context (read once) and the same sequence/annotation/fasta-header
            // validations run as in the FASTA+GFF3 case.
            FileSequenceSource inputFastaSource = null;
            boolean fastaToGff3 = fromFileType == ConversionFileFormat.fasta && toFileType == ConversionFileFormat.gff3;
            if (masterOutputPath != null
                    && !(fromFileType == ConversionFileFormat.embl && toFileType == ConversionFileFormat.gff3)) {
                throw new CLIException("--output-master-entry is only supported for EMBL to GFF3 conversion");
            }

            if (masterOutputPath != null) {
                rejectMasterOutputConflicts(toStdout);
            }

            if (fastaToGff3) {
                // Only this direction generates gaps, so this is the only direction whose gap
                // options mean anything.
                validateGapOptions();
                SequenceFormat fmt = resolveSequenceFormat(inputFilePath, sequenceOptions.sequenceFormat);
                // Plain (headerless) sequences carry no submission ID, so there is nothing to put
                // in the GFF3 seqId column or sequence-region directive. Fail fast with a clear
                // message rather than silently emitting an empty GFF3.
                if (fmt == SequenceFormat.plain) {
                    throw new CLIException("FASTA to GFF3 conversion requires FASTA input with sequence headers; "
                            + "plain sequence input (--sequence-format plain) has no sequence ID to emit.");
                }
                // FileSequenceSource will decompress a gzipped input automatically.
                inputFastaSource = new FileSequenceSource(inputFilePath, fmt, null);
                sources.add(inputFastaSource);
            }

            CompositeSequenceProvider compositeProvider = Gff3ProviderFactory.buildCompositeProvider(sources);
            MasterMetadataProvider metadataProvider = Gff3ProviderFactory.buildMetadataProvider(masterFilePath);
            FastaHeaderProvider headerProvider =
                    Gff3ProviderFactory.buildHeaderProvider(sources, sequenceOptions.fastaHeaderPath);
            // Registered explicitly so --min-gap-length / --gap-type / --linkage-evidence reach
            // GapGenerationFix, overriding the classpath-scanned default instance. Only for
            // FASTA -> GFF3: elsewhere the options are inert and unvalidated, so they must not reach
            // AnalysisContext's constructor.
            AnalysisContextProvider analysisContextProvider = fastaToGff3
                    ? new AnalysisContextProvider(AnalysisType.UNKNOWN, minGapLength, gapType, linkageEvidence)
                    : null;

            final FileSequenceSource inputFastaSourceFinal = inputFastaSource;
            final AtomicReference<MasterMetadata> generatedMaster = new AtomicReference<>();
            WriterAction writeAction = writer -> {
                // FASTA -> GFF3 reads the sequence exclusively through the shared FileSequenceSource,
                // so we avoid opening (and, for gzip, decompressing) the input a second time here.
                try (BufferedReader inputReader = inputFastaSourceFinal != null
                        ? new BufferedReader(new StringReader(""))
                        : createInputReader(inputFilePath)) {
                    SequenceLookup sequenceLookup = compositeProvider.hasSources() ? compositeProvider.get(null) : null;
                    // The header provider self-skips when it carries no header source (see
                    // FastaHeaderProvider#isActive), so an empty one never lands on the context and
                    // header-aware rules (e.g. FASTA_HEADER_MAPPING) stay inert.
                    // The conversion direction that will be used by validations and fixes
                    ConversionDirectionProvider conversionDirectionProvider =
                            new ConversionDirectionProvider(fromFileType, toFileType);
                    ContextProvider<?>[] providers = analysisContextProvider != null
                            ? new ContextProvider<?>[] {
                                compositeProvider,
                                metadataProvider,
                                headerProvider,
                                conversionDirectionProvider,
                                analysisContextProvider
                            }
                            : new ContextProvider<?>[] {
                                compositeProvider, metadataProvider, headerProvider, conversionDirectionProvider
                            };
                    // Gap generation belongs to FASTA -> GFF3, where the gap features are the entire
                    // output. Every other direction is converting annotation the submitter already
                    // wrote, so synthesising extra features into it is not this command's job.
                    Map<String, Boolean> fixOverrides = fastaToGff3 ? Map.of() : Map.of("GAP_GENERATION", false);
                    MetricsCollector metrics = metricsFilePath != null ? new MetricsCollector() : null;
                    try (ValidationEngine engine = initValidationEngine(ruleOverrides, fixOverrides, providers)) {
                        engine.setMetrics(metrics);
                        Converter converter = getConverter(
                                engine,
                                fromFileType,
                                toFileType,
                                inputFastaSourceFinal,
                                sequenceLookup,
                                generatedMaster);
                        try {
                            converter.convert(inputReader, writer);
                        } finally {
                            // Written in a finally so a failed conversion still reports what it counted.
                            writeMetricsReport(metrics, metricsFilePath, metricsFormat);
                        }
                    }
                }
            };

            if (writingToFile) {
                writeAtomically(outputFilePath, writeAction);
            } else {
                try (BufferedWriter stdout = createStdoutWriter()) {
                    writeAction.run(stdout);
                }
            }
            // The master is persisted only now: the GFF3 is flushed, closed, its metrics reported and
            // (for a file) moved into place, so a failed conversion never leaves a master behind.
            MasterMetadata master = generatedMaster.get();
            if (master != null) {
                MasterEntryJsonWriter.write(master, masterOutputPath);
            }
        } catch (Exception e) {
            throw new RuntimeException(e.getMessage(), e);
        }
    }

    /** Rejects a master output path that is, or resolves to, a file this command reads or writes. */
    private void rejectMasterOutputConflicts(boolean toStdout) throws CLIException {
        if (isStdioSentinel(masterOutputPath)) {
            throw new CLIException("--output-master-entry needs a file path; '-' (stdout) is not supported");
        }
        if (Files.isDirectory(masterOutputPath)) {
            throw new CLIException("--output-master-entry must be a file path, not a directory: " + masterOutputPath);
        }
        Map<String, Path> others = new LinkedHashMap<>();
        if (!toStdout) others.put("the output file", outputFilePath);
        if (inputFilePath != null && !isStdioSentinel(inputFilePath)) others.put("the input file", inputFilePath);
        if (masterFilePath != null) others.put("the --master-entry file", masterFilePath);
        if (fastaOutputPath != null) others.put("the --output-sequence file", fastaOutputPath);
        if (metricsFilePath != null && !isStdioSentinel(metricsFilePath)) {
            others.put("the --metrics file", metricsFilePath);
        }
        if (sequenceOptions.fastaHeaderPath != null) {
            others.put("the --fasta-header file", sequenceOptions.fastaHeaderPath);
        }
        if (sequenceOptions.sequenceSpecs != null) {
            for (String spec : sequenceOptions.sequenceSpecs) {
                others.put(
                        "the --sequence file " + spec, parseSequenceSpec(spec).path());
            }
        }
        for (Map.Entry<String, Path> other : others.entrySet()) {
            if (samePath(masterOutputPath, other.getValue())) {
                throw new CLIException("--output-master-entry must not be the same file as " + other.getKey() + ": "
                        + masterOutputPath);
            }
        }
    }

    private static boolean samePath(Path a, Path b) {
        try {
            if (Files.exists(a) && Files.exists(b)) {
                return Files.isSameFile(a, b);
            }
        } catch (IOException e) {
            // fall through to the lexical comparison
        }
        return a.toAbsolutePath().normalize().equals(b.toAbsolutePath().normalize());
    }

    /**
     * Fails fast with a clear usage message for invalid gap options, instead of surfacing the
     * {@code IllegalArgumentException} that {@code AnalysisContext} would otherwise throw when the
     * provider is constructed. The same rules are enforced there as a backstop.
     */
    private void validateGapOptions() throws CLIException {
        if (minGapLength < 1) {
            throw new CLIException("--min-gap-length must be at least 1, but was " + minGapLength);
        }
        Optional<String> problem = GapOptionsValidator.validate(gapType, linkageEvidence);
        if (problem.isPresent()) {
            throw new CLIException(problem.get() + " (see --gap-type / --linkage-evidence)");
        }
    }

    private Converter getConverter(
            ValidationEngine engine,
            ConversionFileFormat inputFileType,
            ConversionFileFormat outputFileType,
            FileSequenceSource inputFastaSource,
            SequenceLookup sequenceLookup,
            AtomicReference<MasterMetadata> generatedMaster)
            throws FormatSupportException, CLIException {
        if (inputFileType == ConversionFileFormat.gff3 && outputFileType == ConversionFileFormat.embl) {
            return new Gff3ToFFConverter(engine, inputFilePath, sequenceLookup);
        } else if (inputFileType == ConversionFileFormat.embl && outputFileType == ConversionFileFormat.gff3) {
            // Master metadata (from -m) is registered on the engine via buildMetadataProvider
            return masterOutputPath == null
                    ? new FFToGff3Converter(engine)
                    : new FFToGff3Converter(engine, generatedMaster::set);
        } else if (inputFileType == ConversionFileFormat.tsv && outputFileType == ConversionFileFormat.gff3) {
            // TSV to GFF3 conversion using sequencetools template processing
            return new TSVToGFF3Converter(engine, fastaOutputPath);
        } else if (inputFileType == ConversionFileFormat.fasta && outputFileType == ConversionFileFormat.gff3) {
            // inputFastaSource is the same source registered on the engine, so the FASTA is read once.
            return new FastaToGff3Converter(engine, inputFastaSource);
        } else {
            throw new FormatSupportException(fromFileType, toFileType);
        }
    }

    private ConversionFileFormat validateFileType(ConversionFileFormat fileFormat, Path filePath, String cliOption)
            throws CLIException {
        if (fileFormat == null) {
            if (!isStdioSentinel(filePath)) {
                String fileExtension = getFileExtension(filePath)
                        .orElseThrow(() -> new CLIException("No file extension present, use the " + cliOption
                                + " option to specify the format manually or set the file extension"));
                try {
                    fileFormat = ConversionFileFormat.valueOf(fileExtension);
                } catch (IllegalArgumentException e) {
                    throw new CLIException("Unrecognized file format: " + fileExtension + " use the " + cliOption
                            + " option to specify the format manually or update the file extension");
                }
            } else {
                throw new CLIException("When streaming " + cliOption + " must be specified");
            }
        }
        return fileFormat;
    }
}
