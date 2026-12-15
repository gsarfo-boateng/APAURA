package org.apaura.audit;

import org.apaura.annotation.GtfAnnotation;
import org.apaura.analysis.IsoQuantEndExtractor;
import org.apaura.analysis.DirectApaPipeline;
import org.apaura.io.SampleSheet;
import org.apaura.model.Sample;
import org.apaura.model.SiteCluster;
import org.apaura.model.Strand;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Collections;
import java.util.List;
import static org.junit.jupiter.api.Assertions.*;

class Phase1RegressionTest {
    @TempDir Path dir;

    private Path write(String name, String data) throws IOException {
        Path p = dir.resolve(name);
        Files.createDirectories(p.getParent());
        Files.write(p, data.getBytes(StandardCharsets.UTF_8));
        return p;
    }
    private String exon(String gene, String tx, String strand, int start, int end) {
        return "chr1\ttest\texon\t" + start + "\t" + end + "\t.\t" + strand
            + "\t.\tgene_id \"" + gene + "\"; transcript_id \"" + tx + "\";\n";
    }
    @Test void nestedGeneDoesNotHideHost() throws Exception {
        for (String strand : new String[]{"+", "-"}) {
            Path gtf = write("host.gtf", exon("HOST", "HT", "+", 101, 200)
                + exon("HOST", "HT", "+", 901, 1000)
                + exon("NESTED", "NT", strand, 401, 500));
            SiteCluster site = new SiteCluster("P", "chr1", Strand.PLUS, 949, 949, 949);
            GtfAnnotation.load(gtf.toString()).annotate(Collections.singletonList(site), 0);
            assertEquals("HOST", site.geneId, "Nested gene strand=" + strand);
        }
    }
    @Test void rejectsEmptyGtf() throws Exception {
        Path gtf = write("empty.gtf", "# no annotation records\n");
        assertThrows(IOException.class, () -> GtfAnnotation.load(gtf.toString()));
    }
    @Test void rejectsGff3() throws Exception {
        Path gff = write("host.gff3", "##gff-version 3\n"
            + "chr1\ttest\tgene\t101\t1000\t.\t+\t.\tID=gene:HOST\n"
            + "chr1\ttest\tmRNA\t101\t1000\t.\t+\t.\tID=tx:HT;Parent=gene:HOST\n"
            + "chr1\ttest\texon\t901\t1000\t.\t+\t.\tParent=tx:HT\n");
        assertThrows(IOException.class, () -> GtfAnnotation.load(gff.toString()));
    }
    @Test void duplicateHardLinkInputRejected() throws Exception {
        Path a = write("a.sam", "");
        Files.createLink(dir.resolve("b.sam"), a);
        Path s = write("samples.tsv", "sample\tcondition\tpath\nS1\tCTRL\ta.sam\nS2\tU1\tb.sam\n");
        IOException e = assertThrows(IOException.class, () -> SampleSheet.read(s.toString()));
        assertTrue(e.getMessage().contains("Duplicate input"), e.getMessage());
    }
    @Test void duplicateSampleNamesRejected() throws Exception {
        write("a.sam", ""); write("b.sam", "");
        Path s = write("samples.tsv", "sample\tcondition\tpath\nS1\tCTRL\ta.sam\nS1\tU1\tb.sam\n");
        assertThrows(IOException.class, () -> SampleSheet.read(s.toString()));
    }
    @Test void duplicateCanonicalInputRejected() throws Exception {
        write("a.sam", "");
        Path s = write("samples.tsv", "sample\tcondition\tpath\nS1\tCTRL\ta.sam\nS2\tU1\t./a.sam\n");
        IOException e = assertThrows(IOException.class, () -> SampleSheet.read(s.toString()));
        assertTrue(e.getMessage().contains("Duplicate input"));
    }
    @Test void isoQuantDirectoryAndExplicitBedCannotReuseInput() throws Exception {
        write("iso/a.corrected_reads.bed", "chr1\t100\t200\tr1\t0\t+\nchr1\t100\t300\tr2\t0\t+\n");
        Path gtf = write("host.gtf", exon("HOST", "HT", "+", 101, 400));
        Path s = write("samples.tsv", "sample\tcondition\tpath\nS1\tCTRL\tiso\nS2\tU1\tiso/a.corrected_reads.bed\n");
        IOException e = assertThrows(IOException.class, () -> DirectApaPipeline.run(
                s.toString(), gtf.toString(), dir.resolve("out").toString(),
                "CTRL", "U1", 0, false, "auto", 0, 0, 1, 0.1, 0.05, 0.1,
                "isoquant", "mode", 1, 1, 0.0, 0.1, 0.1, 0.1, 0.1));
        assertTrue(e.getMessage().contains("Duplicate resolved IsoQuant input"));
    }
    @Test void malformedSampleRowRejected() throws Exception {
        write("a.sam", ""); write("b.sam", "");
        Path s = write("samples.tsv", "sample\tcondition\tpath\nS1\tCTRL\ta.sam\nS2 U1 b.sam\n");
        assertThrows(IOException.class, () -> SampleSheet.read(s.toString()));
    }
    @Test void blankRequiredSampleFieldRejected() throws Exception {
        write("a.sam", ""); write("b.sam", "");
        Path s = write("samples.tsv", "sample\tcondition\tpath\nS1\tCTRL\ta.sam\nS2\t\tb.sam\n");
        assertThrows(IOException.class, () -> SampleSheet.read(s.toString()));
    }
    @Test void validRelativeSamplePathsPreserved() throws Exception {
        Path a = write("a.sam", ""); Path b = write("b.sam", "");
        Path s = write("samples.tsv", "sample\tcondition\tpath\nS1\tCTRL\ta.sam\nS2\tU1\tb.sam\n");
        List<Sample> samples = SampleSheet.read(s.toString());
        assertEquals(2, samples.size());
        assertEquals(a.toString(), samples.get(0).path);
        assertEquals(b.toString(), samples.get(1).path);
    }
    @Test void ambiguousIsoQuantParentRejected() throws Exception {
        write("iso/a/a.corrected_reads.bed", "chr1\t100\t200\tr1\t0\t+\n");
        write("iso/b/b.corrected_reads.bed", "chr1\t200\t300\tr2\t0\t+\n");
        assertThrows(IOException.class, () -> IsoQuantEndExtractor.extract(dir.resolve("iso").toString(), "auto"));
    }
    @Test void explicitIsoQuantBedAndUniqueDirectoryWork() throws Exception {
        Path bed = write("iso/a.corrected_reads.bed", "chr1\t100\t200\tr1\t0\t+\n");
        assertEquals(1, IsoQuantEndExtractor.extract(bed.toString(), "auto").size());
        assertEquals(1, IsoQuantEndExtractor.extract(bed.getParent().toString(), "auto").size());
    }
}
