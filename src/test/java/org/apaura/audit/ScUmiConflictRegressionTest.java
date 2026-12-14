package org.apaura.audit;
import io.sc3utr.cli.QuantifyCommand;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
class ScUmiConflictRegressionTest {
    @TempDir Path dir;
    private Path write(String name,String content)throws Exception{return Files.write(dir.resolve(name),content.getBytes(StandardCharsets.UTF_8));}
    private String read(String name,int pos,String cell,String umi,String gene){return name+"\t0\tchr1\t"+pos+"\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tFFFFFFFFFF\tCB:Z:"+cell+"\tUB:Z:"+umi+"\tGX:Z:"+gene+"\n";}
    private Path sites()throws Exception{return write("sites.tsv","site_id\tgene_id\tgene_symbol\tchrom\tposition\tstrand\nP1\tG1\tG1\tchr1\t100\t+\nP2\tG1\tG1\tchr1\t200\t+\nP3\tG2\tG2\tchr1\t300\t+\n");}
    private String run(String records,String... opts)throws Exception{
        Path out=dir.resolve("out.tsv");
        List<String> args=new ArrayList<>(Arrays.asList("--sites",sites().toString(),"--alignment",write("reads.sam","@SQ\tSN:chr1\tLN:1000\n"+records).toString(),"--sample-id","S","--out",out.toString(),"--site-window","5"));
        args.addAll(Arrays.asList(opts));new QuantifyCommand().run(args.toArray(new String[0]));
        return new String(Files.readAllBytes(out),StandardCharsets.UTF_8).replace("\r\n","\n");
    }
    private static final String H="sample_id\tbarcode\tsite_id\tcount\n";
    private String p1(){return read("a",91,"0001","U1","G1");}
    private String p2(){return read("b",191,"0001","U1","G1");}
    @Test void defaultAndExplicitLegacyPreserveCounts()throws Exception{
        String expected=H+"S\t0001\tP1\t1\nS\t0001\tP2\t1\n";
        assertEquals(expected,run(p1()+p2()));assertEquals(expected,run(p1()+p2(),"--umi-conflict-policy","legacy"));
    }
    @Test void samePasDuplicatesRemainOne()throws Exception{assertEquals(H+"S\t0001\tP1\t1\n",run(p1()+p1(),"--umi-conflict-policy","discard"));}
    @Test void conflictingPasRevokeEarlierCountAndNeverReinstate()throws Exception{assertEquals(H,run(p1()+p1()+p2()+p1(),"--umi-conflict-policy","discard"));}
    @Test void conflictOrderDoesNotChangeRemainingMolecules()throws Exception{
        String unrelated=read("c",91,"0001","U2","G1");String expected=H+"S\t0001\tP1\t1\n";
        assertEquals(expected,run(p1()+unrelated+p2(),"--umi-conflict-policy","discard"));
        assertEquals(expected,run(p2()+unrelated+p1(),"--umi-conflict-policy","discard"));
    }
    @Test void sameUmiInDifferentCellsAndGenesIsIndependent()throws Exception{
        assertEquals(H+"S\t0001\tP1\t1\nS\t0001\tP3\t1\nS\t0002\tP2\t1\n",run(p1()+read("b",191,"0002","U1","G1")+read("c",291,"0001","U1","G2"),"--umi-conflict-policy","discard"));
    }
    @Test void samplesRemainIndependent()throws Exception{
        Path a=write("a.sam",p1()),b=write("b.sam",p2()),out=dir.resolve("out.tsv");
        Path manifest=write("manifest.tsv","sample_id\talignment\nS1\t"+a+"\nS2\t"+b+"\n");
        new QuantifyCommand().run(new String[]{"--sites",sites().toString(),"--manifest",manifest.toString(),"--out",out.toString(),"--site-window","5","--umi-conflict-policy","discard"});
        assertEquals(H+"S1\t0001\tP1\t1\nS2\t0001\tP2\t1\n",new String(Files.readAllBytes(out),StandardCharsets.UTF_8).replace("\r\n","\n"));
    }
    @Test void invalidPolicyAndMissingMolecularIdentityRejected()throws Exception{
        assertThrows(IllegalArgumentException.class,()->run(p1(),"--umi-conflict-policy","bogus"));
        assertThrows(IllegalArgumentException.class,()->run(p1(),"--umi-conflict-policy","discard","--dedup","false"));
        assertThrows(IllegalArgumentException.class,()->run(p1(),"--umi-conflict-policy","discard","--umi-tag","NONE"));
        assertThrows(IllegalArgumentException.class,()->run(p1(),"--umi-conflict-policy","discard","--barcode-tag","NONE"));
    }
}
