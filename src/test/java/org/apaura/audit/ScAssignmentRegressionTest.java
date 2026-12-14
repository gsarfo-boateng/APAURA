package org.apaura.audit;
import io.sc3utr.cli.QuantifyCommand;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
class ScAssignmentRegressionTest {
    @TempDir Path dir;
    private String read(String name,int flag,String umi,String tag) {
        return name+"\t"+flag+"\tchr1\t91\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tFFFFFFFFFF\tCB:Z:00014273\tUB:Z:"+umi+(tag.isEmpty()?"":"\t"+tag)+"\n";
    }
    private String run(String tag,String records) throws Exception {
        Path sites=dir.resolve("sites.tsv"),sam=dir.resolve("reads.sam"),out=dir.resolve("counts.tsv");
        Files.write(sites,("site_id\tgene_id\tgene_symbol\tchrom\tposition\tstrand\nP1\tG1.1\tGeneOne\tchr1\t100\t+\nP2\tG2\tGeneTwo\tchr1\t110\t+\n").getBytes(StandardCharsets.UTF_8));
        Files.write(sam,("@SQ\tSN:chr1\tLN:1000\n"+records).getBytes(StandardCharsets.UTF_8));
        new QuantifyCommand().run(new String[]{"--sites",sites.toString(),"--alignment",sam.toString(),"--sample-id","S","--gene-tag",tag,"--out",out.toString()});
        return new String(Files.readAllBytes(out),StandardCharsets.UTF_8);
    }
    private void one(String result){assertEquals("sample_id\tbarcode\tsite_id\tcount\nS\t00014273\tP1\t1\n",result.replace("\r\n","\n"));}
    private void none(String result){assertEquals("sample_id\tbarcode\tsite_id\tcount\n",result.replace("\r\n","\n"));}
    @Test void primaryOnly() throws Exception {one(run("GX",read("p",0,"U1","GX:Z:G1.1")+read("s",256,"U2","GX:Z:G1.1")+read("u",2048,"U3","GX:Z:G1.1")+read("b",2304,"U4","GX:Z:G1.1")));}
    @Test void conflictingGx() throws Exception {none(run("GX",read("r",0,"U1","GX:Z:G1.1;G2")));}
    @Test void conflictingXf() throws Exception {none(run("XF",read("r",0,"U1","XF:Z:GeneOne,GeneTwo")));}
    @Test void equivalentAliases() throws Exception {one(run("GX",read("r",0,"U1","GX:Z:G1.1;G1;GeneOne")));}
    @Test void unknownOrEmptyListMemberCannotFallBack() throws Exception {none(run("GX",read("a",0,"U1","GX:Z:G1.1;UNKNOWN")+read("b",0,"U2","GX:Z:G1.1;")));}
    @Test void bdStatusAndFallbackPreserved() throws Exception {one(run("XF",read("a",0,"U1","XF:Z:__intergenic")+read("b",0,"U2","XF:Z:__ambiguous")+read("c",0,"U3","XF:Z:GeneOne[ intronic ]")));}
}
