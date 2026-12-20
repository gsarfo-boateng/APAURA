package org.apaura.audit;

import org.apaura.APAURA;
import org.apaura.stats.TieAdjustedKs;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class Phase3APermutationRegressionTest {
    @TempDir Path tmp;
    Map<String,String> run(int[][] counts,int n0,int minDepth,String method) throws Exception {
        Path dir=Files.createTempDirectory(tmp,"run-");
        Path gtf=dir.resolve("mini.gtf");
        String attr="gene_id \"G1\"; transcript_id \"T1\"; gene_name \"G1\"; gene_type \"protein_coding\";";
        Files.write(gtf,("chr1\ttest\texon\t101\t500\t.\t+\t.\t"+attr+"\n").getBytes(StandardCharsets.UTF_8));
        StringBuilder sheet=new StringBuilder("sample\tcondition\tfile\n");
        for(int i=0;i<counts.length;i++) {
            String name="S"+i; Path sam=dir.resolve(name+".sam");
            StringBuilder s=new StringBuilder("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:2000\n");
            int k=0;
            for(int j=0;j<2;j++) for(int z=0;z<counts[i][j];z++) {
                s.append("r").append(k++).append("\t0\tchr1\t").append(j==0?191:391).append("\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n");
            }
            if(k==0) s.append("other\t0\tchr1\t1501\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n");
            Files.write(sam,s.toString().getBytes(StandardCharsets.UTF_8));
            sheet.append(name).append('\t').append(i<n0?"control":"treated").append('\t').append(sam).append('\n');
        }
        Path samples=dir.resolve("samples.tsv"),out=dir.resolve("out");
        Files.write(samples,sheet.toString().getBytes(StandardCharsets.UTF_8));
        List<String> cmd=new ArrayList<String>(Arrays.asList(Paths.get(System.getProperty("java.home"),"bin","java").toString(),"-cp",Paths.get(APAURA.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toString(),"org.apaura.APAURA","run-direct","--samples",samples.toString(),"--gtf",gtf.toString(),"--out",out.toString(),"--cluster-distance","0","--annotation-slop","0","--min-gene-reads",Integer.toString(minDepth),"--min-site-reads","1","--min-pau","0"));
        Collections.addAll(cmd,"--gene-test",method==null?"permutation":method);
        Path log=dir.resolve("run.log"); Process p=new ProcessBuilder(cmd).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        assertEquals(0,p.waitFor(),new String(Files.readAllBytes(log),StandardCharsets.UTF_8));
        Map<String,String> row=row(out.resolve("apa.tsv"));
        Path diag=out.resolve("details/gene_permutation.tsv");
        if(Files.isRegularFile(diag)) for(Map.Entry<String,String> e:row(diag).entrySet()) row.put("diag."+e.getKey(),e.getValue());
        return row;
    }
    Map<String,String> row(Path p) throws Exception {
        List<String> lines=Files.readAllLines(p,StandardCharsets.UTF_8);assertEquals(2,lines.size(),p.toString());
        String[] h=lines.get(0).split("\t",-1),v=lines.get(1).split("\t",-1);assertEquals(h.length,v.length);
        Map<String,String> m=new HashMap<String,String>();for(int j=0;j<h.length;j++) m.put(h[j],v[j]);return m;
    }
    int[][] separated(int n0,int n1,int depth) {
        int[][] x=new int[n0+n1][2];for(int i=0;i<x.length;i++) x[i][i<n0?0:1]=depth;return x;
    }
    double p(Map<String,String> r){return Double.parseDouble(r.get("pvalue"));}
    @Test void pooledKsNoLongerReturnsPvalue(){
        Map<Integer,Integer> c=Collections.singletonMap(100,100),t=Collections.singletonMap(200,100);
        TieAdjustedKs.Result r=TieAdjustedKs.test(c,t);assertEquals(1.0,r.d,1e-12);assertTrue(Double.isNaN(r.pvalue));assertTrue(Double.isNaN(r.z));
    }
    @Test void twoVsTwoExact() throws Exception {Map<String,String> r=run(separated(2,2,100),2,1,null);assertEquals(1.0/3,p(r),1e-9);assertEquals("6",r.get("diag.permutations"));}
    @Test void threeVsThreeExact() throws Exception {assertEquals(.1,p(run(separated(3,3,100),3,1,null)),1e-9);}
    @Test void fourVsFourExact() throws Exception {assertEquals(2.0/70,p(run(separated(4,4,100),4,1,null)),1e-9);}
    @Test void unequalGroupsExact() throws Exception {assertEquals(.1,p(run(separated(2,3,100),2,1,null)),1e-9);}
    @Test void depthScalingInvariant() throws Exception {assertEquals(p(run(separated(2,2,5),2,1,null)),p(run(separated(2,2,100),2,1,null)),1e-12);}
    @Test void oneVsOneNotTested() throws Exception {assertEquals("NA",run(separated(1,1,100),1,1,null).get("pvalue"));}
    @Test void legacyKsIsDescriptive() throws Exception {assertEquals("NA",run(separated(2,2,100),2,1,"ks").get("pvalue"));}
    @Test void missingReplicateNotTested() throws Exception {assertEquals("NA",run(new int[][]{{0,0},{100,0},{0,100},{0,100}},2,1,null).get("pvalue"));}
    @Test void labelDependentFilterNotTested() throws Exception {Map<String,String> r=run(new int[][]{{2,0},{20,0},{0,2},{0,20}},2,10,null);assertEquals("NA",r.get("pvalue"));assertEquals("label_sensitive_depth_filter",r.get("diag.status"));}
    @Test void largeDesignMonteCarlo() throws Exception {Map<String,String> r=run(separated(10,10,20),10,1,null);assertEquals("monte_carlo",r.get("diag.method"));assertEquals("9999",r.get("diag.permutations"));assertTrue(p(r)>=.0001&&p(r)<.01);assertEquals(p(r),p(run(separated(10,10,20),10,1,null)),1e-12);}
    @Test void identicalComposition() throws Exception {assertEquals(1.0,p(run(new int[][]{{50,50},{50,50},{50,50},{50,50}},2,1,null)),1e-12);}
    @Test void descriptiveEffectRetained() throws Exception {assertEquals(1.0,Double.parseDouble(run(separated(2,2,100),2,1,null).get("effect_size")),1e-12);}
}
