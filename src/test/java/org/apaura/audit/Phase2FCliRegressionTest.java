package org.apaura.audit;

import org.apaura.APAURA;
import org.apaura.util.Args;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class Phase2FCliRegressionTest {
    @TempDir Path tmp;
    static class Result {
        final int exit; final String log;
        Result(int exit,String log) {this.exit=exit;this.log=log;}
    }
    Result run(String... args) throws Exception {
        List<String> cmd=new ArrayList<String>();
        cmd.add(Paths.get(System.getProperty("java.home"),"bin","java").toString());
        cmd.add("-cp");
        cmd.add(Paths.get(APAURA.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
        cmd.add("org.apaura.APAURA"); Collections.addAll(cmd,args);
        Path output=Files.createTempFile(tmp,"cli-",".log");
        Process p=new ProcessBuilder(cmd).redirectErrorStream(true).redirectOutput(output.toFile()).start();
        int status=p.waitFor();
        return new Result(status,new String(Files.readAllBytes(output),StandardCharsets.UTF_8));
    }
    void rejected(String message,String... args) throws Exception {
        Result r=run(args);
        assertEquals(2,r.exit,r.log); assertTrue(r.log.contains(message),r.log);
    }
    String sam() throws IOException {
        Path p=tmp.resolve("test.sam");
        String s="@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n"
            +"r1\t0\tchr1\t101\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n"
            +"r2\t1024\tchr1\t201\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n";
        Files.write(p,s.getBytes(StandardCharsets.UTF_8)); return p.toString();
    }
    String[] ends(String... extra) throws IOException {
        List<String> x=new ArrayList<String>(Arrays.asList("ends","--bam",sam(),"--out",tmp.resolve("out.bed").toString()));
        Collections.addAll(x,extra); return x.toArray(new String[0]);
    }
    @Test void unknownDirect() throws Exception {
        rejected("Unknown option --fdr-threshold for run-direct","run-direct","--fdr-threshold","1e-7");
    }
    @Test void unknownShort() throws Exception {
        rejected("Unknown option --min-site-read for run-short","run-short","--min-site-read","1000");
    }
    @Test void unknownRbp() throws Exception {
        rejected("Unknown option --permutation for rbp-enrich","rbp-enrich","--permutation","1000");
    }
    @Test void unknownPlot() throws Exception {
        rejected("Unknown option --bin-sze for plot-region","plot-region","--bin-sze","10");
    }
    @Test void wrongCommandOption() throws Exception {
        rejected("Unknown option --protocol for ends",ends("--protocol","quantseq-rev"));
    }
    @Test void missingValue() throws Exception {
        rejected("Missing value for --min-mapq",ends("--min-mapq"));
    }
    @Test void duplicateOption() throws Exception {
        rejected("Duplicate option --min-mapq",ends("--min-mapq","10","--min-mapq=20"));
    }
    @Test void invalidBoolean() throws Exception {
        rejected("Expected true or false for --keep-duplicates",ends("--keep-duplicates=maybe"));
    }
    @Test void unexpectedPositional() throws Exception {
        // A positional argument preceding the options cannot be consumed as a value.
        String[] x=ends(); List<String> a=new ArrayList<String>(Arrays.asList(x)); a.add(1,"unexpected");
        rejected("Unexpected positional argument: unexpected",a.toArray(new String[0]));
    }
    @Test void emptyValue() throws Exception {
        rejected("Empty value for --strand-mode",ends("--strand-mode="));
    }
    @Test void nonfiniteDouble() {
        assertThrows(IllegalArgumentException.class,()->new Args(new String[]{"--fdr=NaN"},0).getDouble("fdr",0.05));
        assertThrows(IllegalArgumentException.class,()->new Args(new String[]{"--fdr=Infinity"},0).getDouble("fdr",0.05));
    }
    @Test void validEqualsAndBooleanFalse() throws Exception {
        Result r=run(ends("--min-mapq=10","--keep-duplicates=false")); assertEquals(0,r.exit,r.log);
        assertEquals(2,Files.readAllLines(tmp.resolve("out.bed"),StandardCharsets.UTF_8).size());
    }
    @Test void validBareFlag() throws Exception {
        Result r=run(ends("--keep-duplicates")); assertEquals(0,r.exit,r.log);
        assertEquals(3,Files.readAllLines(tmp.resolve("out.bed"),StandardCharsets.UTF_8).size());
    }
    @Test void versionAlias() throws Exception {
        Result r=run("-v");assertEquals(0,r.exit,r.log);assertTrue(r.log.contains("APAURA 0.10.1"),r.log);
    }
    @Test void singleCellHelpUnaffected() throws Exception {
        Result r=run("sc","quantify","--help");assertEquals(0,r.exit,r.log);
    }
}
