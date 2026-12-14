package uk.ac.ebi.embl.gff3tools.gff3;

import java.io.StringReader;
import java.nio.charset.Charset;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import uk.ac.ebi.embl.gff3tools.gff3.reader.GFF3FileReader;
import uk.ac.ebi.embl.gff3tools.validation.ValidationEngine;
import uk.ac.ebi.embl.gff3tools.validation.ValidationEngineBuilder;

/** Throwaway: runs the user's sample through a whole engine and prints what happens. */
class ScratchWholeEngineTest {

    @TempDir
    Path tempDir;

    static final String AS_PASTED = "##gff-version 3\n"
            + "##sequence-region seq1 1 300\n"
            + "seq1    .       CDS     1       99      .       +       0       ID=cds1;locus_tag=ABC_1;product=p\n"
            + "\n"
            + ">seq1|cds1\n"
            + "MKVMKVMKVMKVMKVMKVMKVMKVMKVMKVMK\n";

    static final String TABS = AS_PASTED.replace(
            "seq1    .       CDS     1       99      .       +       0       ",
            "seq1\t.\tCDS\t1\t99\t.\t+\t0\t");

    static final String TABS_WITH_FASTA_DIRECTIVE = TABS.replace("\n>seq1|cds1", "##FASTA\n>seq1|cds1");

    @Test
    void run() throws Exception {
        for (String[] c : new String[][] {
            {"as pasted (spaces, no ##FASTA)", AS_PASTED},
            {"tabs, no ##FASTA", TABS},
            {"tabs, with ##FASTA", TABS_WITH_FASTA_DIRECTIVE}
        }) {
            for (boolean failFast : new boolean[] {false, true}) {
                runOne(c[0] + (failFast ? " / fail-fast" : " / collect-all"), c[1], failFast);
            }
        }
    }

    private void runOne(String label, String content, boolean failFast) throws Exception {
        System.out.println("\n===== " + label + " =====");
        Path source = tempDir.resolve("in" + System.nanoTime() + ".gff3");
        Files.writeString(source, content, Charset.defaultCharset());
        ValidationEngine engine = new ValidationEngineBuilder().failFast(failFast).build();
        List<GFF3Annotation> annotations = new ArrayList<>();
        try (GFF3FileReader reader = new GFF3FileReader(engine, new StringReader(content), source)) {
            reader.readHeader();
            reader.read(a -> {
                annotations.add(a);
                engine.logAndClearWarnings();
            });
            engine.logAndClearWarnings();
            System.out.println("read() returned normally");
        } catch (Throwable t) {
            System.out.println("THREW " + t.getClass().getName() + ": " + t.getMessage());
            for (Throwable c = t.getCause(); c != null; c = c.getCause()) {
                System.out.println("  caused by " + c.getClass().getName() + ": " + c.getMessage());
            }
        }
        System.out.println("annotations handled: " + annotations.size() + " "
                + annotations.stream()
                        .map(a -> a == null ? "null" : a.getAccession() + " features=" + a.getFeatures().size())
                        .toList());
        System.out.println("collected errors: " + engine.getCollectedErrors().size());
        engine.getCollectedErrors()
                .forEach(e -> System.out.println("  [" + e.getValidationRule() + "] " + e.getMessage()));
    }
}
