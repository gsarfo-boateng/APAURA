package org.apaura.analysis;

import org.apaura.model.ShortReadGroup;
import org.apaura.model.Strand;
import org.apaura.output.CanonicalOutputWriter;
import org.apaura.output.ShortReadCanonicalAdapter;
import org.apaura.stats.MultipleTesting;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

/** Pure reporting regression: deliberately conflicting supported and unsupported native events. */
public final class ShortReadCompactSummaryChecks {
    static final String QL="QL-DM-F-experimental";
    static final String DM="moderated-DM-LRT";
    static ShortReadIntegratedApa.Result gene(String id) {
        ShortReadIntegratedApa.Result g=new ShortReadIntegratedApa.Result();
        ArchitectureCatalog.Entry a=new ArchitectureCatalog.Entry();
        a.geneId=id; a.geneName=id; a.chrom="chr1"; a.strand=Strand.PLUS;
        a.biotype="protein_coding"; a.architectureClass="mixed";
        a.geneStart1based=1; a.geneEnd1based=1000; a.annotatedPas=9;
        g.architecture=a;
        // These deliberately misleading legacy observed summaries must not drive the compact row.
        g.apaDirection="complex"; g.apaChange=true; g.changedMechanisms="ALE+TUTR";
        return g;
    }
    static ShortReadDifferential.GroupResult tutr(String gene,String event,double p,double q,double effect,
                                                   String direction,boolean supported,String method) {
        ShortReadDifferential.GroupResult r=new ShortReadDifferential.GroupResult();
        r.group=new ShortReadGroup(gene+"|"+event,gene,gene,"protein_coding","chr1",
                Strand.PLUS,"TANDEM_3UTR",100,Collections.emptyList(),Collections.emptyList());
        r.eventPvalue=p; r.eventFdr=q; r.apd=effect; r.apaDirection=direction;
        r.apaChange=supported; r.eventMethod=method; return r;
    }
    static ShortReadAle.GeneResult ale(String gene,double p,double q,double effect,
                                      String direction,boolean supported,String method) {
        ShortReadAle.GeneResult r=new ShortReadAle.GeneResult();
        r.group=new ShortReadAle.Group(gene+"|ALE",gene,gene,"protein_coding","chr1",
                Strand.PLUS,Collections.emptyList());
        r.eventPvalue=p;r.eventFdr=q;r.switchIndex=effect;r.aleDirection=direction;
        r.aleChange=supported;r.eventMethod=method;return r;
    }
    static ShortReadIpa.SiteResult ipa(String gene,String event,double p,double q,double effect,
                                      String direction,boolean supported,String method) {
        ShortReadIpa.SiteResult r=new ShortReadIpa.SiteResult();
        r.group=new ShortReadIpa.Group(gene+"|"+event,gene,gene,"protein_coding","chr1",
                Strand.PLUS,100,200,150,Collections.emptyList(),null,null,null);
        r.p=p;r.q=q;r.delta=effect;r.direction=direction;r.significant=supported;r.method=method;
        return r;
    }
    static Map<String,Map<String,String>> read(Path file)throws Exception{
        List<String> lines=Files.readAllLines(file,StandardCharsets.UTF_8);
        String[] header=lines.get(0).split("\t",-1);
        Map<String,Map<String,String>> result=new LinkedHashMap<>();
        for(String line:lines.subList(1,lines.size())){
            String[] field=line.split("\t",-1);Map<String,String> row=new HashMap<>();
            for(int i=0;i<header.length;i++)row.put(header[i],field[i]);result.put(row.get("gene_id"),row);
        }
        return result;
    }
    static void eq(String actual,String expected){if(!expected.equals(actual))throw new AssertionError(actual+" != "+expected);}
    static void near(String actual,double expected){if(Math.abs(Double.parseDouble(actual)-expected)>Math.max(1e-12,1e-8*Math.abs(expected)))throw new AssertionError(actual+" != "+expected);}
    static void check(Map<String,String> g,String dir,String changed,String primary,double effect){
        eq(g.get("apa_direction"),dir);eq(g.get("changed_mechanisms"),changed);eq(g.get("primary_mechanism"),primary);
        if(Double.isNaN(effect))eq(g.get("effect_size"),"NA");else near(g.get("effect_size"),effect);
    }
    public static void main(String[] args)throws Exception{
        Path dir=Files.createTempDirectory("apaura-compact-reporting");
        List<ShortReadIntegratedApa.Result> genes=new ArrayList<>();
        for(String id:Arrays.asList("PLCG2","PMPCB","MIXED","MULTI_IPA","UNTESTED","STABLE","TUTR_ONLY","ONE_SAMPLE"))
            genes.add(gene(id));
        List<ShortReadDifferential.GroupResult> t=Arrays.asList(
                tutr("PLCG2","TE001",Double.NaN,Double.NaN,.114,"lengthening",false,QL),
                tutr("PMPCB","TE001",1e-9,1e-6,.077,"redistribution",false,QL),
                tutr("MIXED","TE001",1e-10,1e-8,.02,"stable",false,DM),
                tutr("MIXED","TE002",.001,.03,.30,"lengthening",true,DM),
                tutr("TUTR_ONLY","TE001",.0001,.01,.30,"shortening",true,QL),
                tutr("TUTR_ONLY","TE002",.3,.7,.40,"lengthening",false,QL));
        List<ShortReadAle.GeneResult> a=Arrays.asList(
                ale("PLCG2",1e-13,1e-10,.037,"stable",false,QL),
                ale("UNTESTED",Double.NaN,Double.NaN,.2,"lengthening",false,DM),
                ale("STABLE",1e-9,1e-6,.0004,"stable",false,QL),
                ale("MIXED",.002,.04,.25,"switch",true,DM));
        List<ShortReadIpa.SiteResult> i=Arrays.asList(
                ipa("PLCG2","IPA001",.0016,.046,-.177,"loss",true,QL),
                ipa("PMPCB","IPA001",.003,.06,-.138,"loss",false,QL),
                ipa("MIXED","IPA001",.005,.02,.20,"gain",true,DM),
                ipa("MULTI_IPA","IPA001",.001,.01,.21,"gain",true,DM),
                ipa("MULTI_IPA","IPA002",.002,.02,-.23,"loss",true,DM),
                ipa("ONE_SAMPLE","IPA001",1e-10,1e-7,.3,"gain",true,"IPA-coverage-Fisher-exact"));
        Path file=dir.resolve("apa.tsv");
        ShortReadCanonicalAdapter.writeApa(file.toFile(),genes,t,a,i);
        eq(Files.readAllLines(file).get(0),String.join("\t",CanonicalOutputWriter.APA_COLUMNS));
        Map<String,Map<String,String>> rows=read(file);
        check(rows.get("PLCG2"),"loss","IPA","IPA",.177);
        check(rows.get("PMPCB"),"stable","none","none",.077);
        check(rows.get("MIXED"),"complex","IPA+ALE+TUTR","IPA",.20);
        check(rows.get("MULTI_IPA"),"complex","IPA","IPA",.21);
        check(rows.get("UNTESTED"),"not_applicable","none","none",Double.NaN);
        check(rows.get("STABLE"),"stable","none","none",.0004);
        check(rows.get("TUTR_ONLY"),"shortening","TUTR","TUTR",.30);
        check(rows.get("ONE_SAMPLE"),"not_applicable","none","none",Double.NaN);
        double[] p={3e-13,2e-9,4e-10,.002,1,1e-9,.0002,1};
        double[] q=MultipleTesting.bh(p);
        for(int j=0;j<genes.size();j++){
            Map<String,String> r=rows.get(genes.get(j).architecture.geneId);
            if(p[j]==1){eq(r.get("pvalue"),"NA");eq(r.get("fdr"),"NA");}
            else {near(r.get("pvalue"),p[j]);near(r.get("fdr"),q[j]);}
        }
        Map<String,Map<String,String>> d=read(dir.resolve("details/gene_statistics.tsv"));
        eq(d.get("PLCG2").get("representative_event"),"ALE:PLCG2");
        eq(d.get("MIXED").get("representative_event"),"TUTR:MIXED|TE001");
        near(d.get("PLCG2").get("min_event_pvalue"),1e-13);
        System.out.println("PASS: existing 15 columns; supported directions and effects; conflicting events; missing/unreplicated tests; unchanged gene omnibus and diagnostic event.");
    }
}
