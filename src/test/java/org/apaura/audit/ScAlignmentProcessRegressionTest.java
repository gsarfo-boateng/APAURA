package org.apaura.audit;

import io.sc3utr.cli.QuantifyCommand;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.junit.jupiter.api.Assumptions.assumeTrue;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;

class ScAlignmentProcessRegressionTest {
    @TempDir Path dir;
    private Path write(String name, String value) throws IOException {
        return Files.write(dir.resolve(name), value.getBytes(StandardCharsets.UTF_8));
    }
    private String read(Path p) throws IOException {
        return new String(Files.readAllBytes(p),StandardCharsets.UTF_8);
    }
    private Path sites() throws IOException {
        return write("sites.tsv", "site_id\tgene_id\tgene_symbol\tchrom\tposition\tstrand\nP1\tG\tG\tchr1\t100\t+\n");
    }
    private Path alignment(String name) throws IOException {
        return write(name, "@SQ\tSN:chr1\tLN:1000\nr1\t0\tchr1\t91\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tFFFFFFFFFF\tCB:Z:00014273\tUB:Z:U1\tGX:Z:G\n");
    }
    private Path tool(int status) throws IOException {
        assumeTrue(Files.isExecutable(Paths.get("/bin/sh")));
        Path p=write("samtools", "#!/bin/sh\ncat \"$3\"\nexit "+status+"\n");
        assertTrue(p.toFile().setExecutable(true));
        return p;
    }
    private void run(Path input,Path output,Path tool) throws Exception {
        new QuantifyCommand().run(new String[]{"--sites",sites().toString(),"--alignment",input.toString(),"--sample-id","S","--samtools",tool.toString(),"--out",output.toString()});
    }
    @Test void successfulStreamMatchesSam() throws Exception {
        Path sam=alignment("reads.sam"), bam=alignment("reads.bam"), tool=tool(0);
        Path a=dir.resolve("direct.tsv"),b=dir.resolve("stream.tsv");
        run(sam,a,tool);run(bam,b,tool);
        assertEquals(read(a),read(b));
        assertTrue(read(b).contains("S\t00014273\tP1\t1"));
    }
    @Test void nonzeroExitAfterValidRecordsCannotProduceCounts() throws Exception {
        Path bam=alignment("reads.bam"), tool=tool(7),out=dir.resolve("counts.tsv");
        IOException e=assertThrows(IOException.class,()->run(bam,out,tool));
        assertTrue(e.getMessage().contains("status 7"));
        assertFalse(Files.exists(out));
    }
    @Test void failedStreamDoesNotOverwriteExistingOutput() throws Exception {
        Path bam=alignment("reads.bam"),tool=tool(9),out=write("counts.tsv","sentinel\n");
        assertThrows(IOException.class,()->run(bam,out,tool));
        assertEquals("sentinel\n",read(out));
    }
}
