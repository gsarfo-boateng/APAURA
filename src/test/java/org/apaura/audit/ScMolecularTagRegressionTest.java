package org.apaura.audit;
import io.sc3utr.cli.QuantifyCommand;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
class ScMolecularTagRegressionTest {
    @TempDir Path dir;
    private static final String H="sample_id\tbarcode\tsite_id\tcount\n";
    private String read(String name,String tags){return name+"\t0\tchr1\t91\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tFFFFFFFFFF\tGX:Z:G1"+tags+"\n";}
    private String run(String records,String... opts)throws Exception{
        Path sites=dir.resolve("sites.tsv"),sam=dir.resolve("reads.sam"),out=dir.resolve("out.tsv");
        Files.write(sites,("site_id\tgene_id\tgene_symbol\tchrom\tposition\tstrand\nP1\tG1\tG1\tchr1\t100\t+\n").getBytes(java.nio.charset.StandardCharsets.UTF_8));
        Files.write(sam,("@SQ\tSN:chr1\tLN:1000\n"+records).getBytes(java.nio.charset.StandardCharsets.UTF_8));
        List<String> args=new ArrayList<>(Arrays.asList("--sites",sites.toString(),"--alignment",sam.toString(),"--sample-id","S","--out",out.toString(),"--site-window","5"));
        args.addAll(Arrays.asList(opts));new QuantifyCommand().run(args.toArray(new String[0]));
        return new String(Files.readAllBytes(out),java.nio.charset.StandardCharsets.UTF_8).replace("\r\n","\n");
    }
    @Test void invalidBarcodeValuesRejected()throws Exception{
        for(String v:Arrays.asList("-","*",""," "))assertEquals(H,run(read("a","\tCB:Z:"+v+"\tUB:Z:U1")));
        assertEquals(H,run(read("a","\tUB:Z:U1")));
    }
    @Test void invalidUmiValuesRejectedInBothPolicies()throws Exception{
        for(String policy:Arrays.asList("legacy","discard")){
            for(String v:Arrays.asList("-","*",""," "))assertEquals(H,run(read("a","\tCB:Z:0001\tUB:Z:"+v),"--umi-conflict-policy",policy));
            assertEquals(H,run(read("a","\tCB:Z:0001"),"--umi-conflict-policy",policy));
        }
    }
    @Test void customAndNumericIdentifiersPreserved()throws Exception{
        String r=read("a","\tXC:Z:0001\tXM:Z:A")+read("b","\tXC:Z:0001\tXM:Z:A");
        assertEquals(H+"S\t0001\tP1\t1\n",run(r,"--barcode-tag","XC","--umi-tag","XM"));
    }
    @Test void intentionalNoTagModePreserved()throws Exception{
        assertEquals(H+"S\tALL\tP1\t2\n",run(read("a","")+read("b",""),"--barcode-tag","NONE","--umi-tag","NONE"));
    }
}
