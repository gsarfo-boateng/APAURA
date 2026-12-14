package org.apaura.analysis;

import org.apaura.model.Sample;
import org.apaura.model.SiteCluster;
import org.apaura.stats.DirichletMultinomial;
import org.apaura.stats.ExchangeableDm;
import org.apaura.stats.MultipleTesting;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.*;

/** Optional exchangeable-sample reference inference for actual PAS counts.
 * Gene, PAS and gene-mechanism hypotheses are separate testing families.
 * No minimum-site-q shortcut is used for event inference.
 */
public final class ExchangeableBulkInference {
    private ExchangeableBulkInference() {}
    private static final String METHOD="pooled-regularized-DM-score-permutation";
    private static final String[] MECHANISMS={"TUTR","ALE","IPA","internal_exon"};
    private static final class Test {
        final String gene,level,id;
        double p=Double.NaN,q=Double.NaN,phi=Double.NaN,minP=Double.NaN;
        String status="not_tested",method="none";
        long allocations,extreme;
        Test(String gene,String level,String id){this.gene=gene;this.level=level;this.id=id;}
        void assign(ExchangeableDm.Result r){p=r.p;phi=r.precision;minP=r.minimumP;status=r.status;method=r.method;allocations=r.allocations;extreme=r.extreme;}
    }
    public static void run(List<Sample> samples,List<SiteCluster> sites,DifferentialApa.Results result,
            Map<String,Map<String,Integer>> prefilterTotals,String control,String caseCondition,int minGeneReads,
            double alpha,double minEffect,Map<String,ArchitectureAnalysis.Metrics> architecture,
            double internal,double ale,double ipa,double tutr,File details) throws IOException {
        List<Sample> selected=new ArrayList<>();
        for(Sample s:samples)if(control.equals(s.condition)||caseCondition.equals(s.condition))selected.add(s);
        selected.sort(Comparator.comparing(s->s.name));
        int n=selected.size();int[] labels=new int[n];int n0=0;
        for(int i=0;i<n;i++){labels[i]=control.equals(selected.get(i).condition)?0:1;if(labels[i]==0)n0++;}
        Map<String,List<SiteCluster>> byGene=new LinkedHashMap<>();
        for(SiteCluster s:sites)byGene.computeIfAbsent(s.geneId,k->new ArrayList<>()).add(s);
        Map<String,Test> siteTests=new HashMap<>();
        Map<String,Test> geneTests=new HashMap<>();
        Map<String,Test> eventTests=new HashMap<>();
        List<Test> genes=new ArrayList<>(),pas=new ArrayList<>(),events=new ArrayList<>();
        // Preserve the old model-based site results as diagnostics, not as reference p-values.
        try(BufferedWriter w=Files.newBufferedWriter(new File(details,"legacy_model_site_statistics.tsv").toPath(),StandardCharsets.UTF_8)){
            w.write("gene_id\tsite_id\tpvalue\tfdr\trho\tmethod\tstatus\tlog_pvalue\tlog_fdr\n");
            for(DifferentialApa.SiteResult s:result.sites)w.write(s.site.geneId+"\t"+s.site.id+"\t"+fmt(s.p)+"\t"+fmt(s.q)+"\t"+fmt(s.rho)+"\t"+s.method+"\t"+s.status+"\t"+fmt(s.logP)+"\t"+fmt(s.logQ)+"\n");
        }
        Set<String> testedSiteIds=new HashSet<>();for(DifferentialApa.SiteResult s:result.sites)testedSiteIds.add(s.site.id);
        for(Map.Entry<String,List<SiteCluster>> e:byGene.entrySet()){
            String gene=e.getKey();List<SiteCluster> ss=e.getValue();int k=ss.size();
            int[][] full=new int[n][k+1];int[] depth=new int[n];
            Map<String,Integer> totals=prefilterTotals.get(gene);
            String reason="ok";
            if(totals==null)throw new IllegalStateException("Missing prefilter totals for "+gene);
            for(int i=0;i<n;i++){
                String sample=selected.get(i).name;long retained=0;
                for(int j=0;j<k;j++){int c=ss.get(j).counts.getOrDefault(sample,0);if(c<0)throw new IllegalArgumentException("Negative count");full[i][j]=c;retained+=c;}
                depth[i]=totals.getOrDefault(sample,0);
                if(retained>depth[i]||depth[i]<0)throw new IllegalStateException("Retained PAS exceeds gene total: "+gene);
                full[i][k]=(int)(depth[i]-retained);
                if(depth[i]==0)reason="missing_sample_evidence";
            }
            int[] sorted=depth.clone();Arrays.sort(sorted);long lowest=0;for(int i=0;i<Math.min(n0,n-n0);i++)lowest+=sorted[i];
            if(n0<2||n-n0<2)reason="insufficient_replicates";
            else if(lowest<minGeneReads)reason="label_sensitive_depth_filter";
            double phi=Double.NaN;double[] proportions=null;
            if("ok".equals(reason)){
                phi=ExchangeableDm.pooledPrecision(full);
                if(Double.isFinite(phi))proportions=DirichletMultinomial.fitOneGroup(full,phi).proportions;
                else reason="precision_unavailable";
            }
            int[] retainedColumns=new int[k];for(int j=0;j<k;j++)retainedColumns[j]=j;
            Test gt=new Test(gene,"gene",gene);genes.add(gt);geneTests.put(gene,gt);
            evaluate(gt,subset(full,retainedColumns),labels,conditionalPhi(phi,proportions,retainedColumns),reason);
            for(int j=0;j<k;j++)if(testedSiteIds.contains(ss.get(j).id)){
                Test t=new Test(gene,"site",ss.get(j).id);pas.add(t);siteTests.put(t.id,t);
                evaluate(t,binary(full,new int[]{j}),labels,phi,reason);
            }
            int[][] retained=subset(full,retainedColumns);
            double retainedPhi=conditionalPhi(phi,proportions,retainedColumns);
            Map<Integer,List<Integer>> branches=new TreeMap<>();boolean unresolved=false;
            for(int j=0;j<k;j++)if(ss.get(j).terminalExon){
                if(ss.get(j).terminalStructureAnchor0<0)unresolved=true;
                else branches.computeIfAbsent(ss.get(j).terminalStructureAnchor0,z->new ArrayList<>()).add(j);
            }
            List<int[]> branchColumns=new ArrayList<>();for(List<Integer> b:branches.values())branchColumns.add(ints(b));
            for(String mechanism:MECHANISMS){
                boolean exists=false;for(SiteCluster s:ss)if(belongs(s,mechanism))exists=true;if(!exists)continue;
                Test t=new Test(gene,"mechanism",mechanism);events.add(t);eventTests.put(gene+"\t"+mechanism,t);
                if(!"ok".equals(reason)){t.status=reason;continue;}
                if((mechanism.equals("ALE")||mechanism.equals("TUTR"))&&unresolved){t.status="unresolved_terminal_structure";continue;}
                if(mechanism.equals("TUTR")){
                    // Each branch is a conditional composition. Bonferroni across
                    // all planned branches (untestable branches consume a slot).
                    int planned=0,valid=0;double min=1,minBound=1;
                    for(int[] b:branchColumns)if(b.length>=2){planned++;
                        Test bt=new Test(gene,"branch","TUTR:"+b[0]);
                        evaluate(bt,subset(full,b),labels,conditionalPhi(phi,proportions,b),reason);
                        if(Double.isFinite(bt.p)){valid++;min=Math.min(min,bt.p);minBound=Math.min(minBound,bt.minP);}
                    }
                    t.p=valid>0?Math.min(1,planned*min):Double.NaN;
                    t.minP=valid>0?Math.min(1,planned*minBound):Double.NaN;
                    t.method="branch-Bonferroni-DM-score-permutation";t.status=valid==0?"no_evaluable_branch":valid==planned?"ok":"partial_branch_coverage";
                }else if(mechanism.equals("ALE")){
                    int[][] aggregate=new int[n][branchColumns.size()];List<Integer> all=new ArrayList<>();
                    for(int j=0;j<branchColumns.size();j++)for(int c:branchColumns.get(j)){all.add(c);for(int i=0;i<n;i++)aggregate[i][j]+=full[i][c];}
                    evaluate(t,aggregate,labels,conditionalPhi(phi,proportions,ints(all)),reason);
                }else{
                    List<Integer> cols=new ArrayList<>();for(int j=0;j<k;j++)if(belongs(ss.get(j),mechanism))cols.add(j);
                    evaluate(t,binary(retained,ints(cols)),labels,retainedPhi,reason);
                }
            }
        }
        adjust(genes);adjust(pas);adjust(events);
        Map<String,Double> siteMin=new HashMap<>();
        for(DifferentialApa.SiteResult s:result.sites){Test t=siteTests.get(s.site.id);if(t==null)throw new IllegalStateException("Missing site test");
            s.p=t.p;s.q=t.q;s.logP=Math.log(t.p);s.logQ=Math.log(t.q);s.rho=Double.isFinite(t.phi)?1/(1+t.phi):Double.NaN;s.method=METHOD;s.status=status(t,alpha);
            if(Double.isFinite(s.q))siteMin.merge(s.site.geneId,s.q,Math::min);
        }
        for(DifferentialApa.GeneResult g:result.genes){
            Test t=geneTests.get(g.geneId);if(t==null)throw new IllegalStateException("Missing gene test");
            g.compositionPvalue=t.p;g.compositionFdr=t.q;g.compositionMethod=METHOD;g.independentMechanismInference=true;
            g.minFdr=Double.POSITIVE_INFINITY;
            for(String m:MECHANISMS){Test ev=eventTests.get(g.geneId+"\t"+m);double q=ev==null||!Double.isFinite(ev.q)?Double.POSITIVE_INFINITY:ev.q;
                if(ev!=null){g.mechanismPvalues.put(m,ev.p);g.mechanismFdrs.put(m,ev.q);g.mechanismStatuses.put(m,status(ev,alpha));}
                g.minFdr=Math.min(g.minFdr,q);
                if(m.equals("TUTR"))g.tutrMinFdr=q;else if(m.equals("ALE"))g.aleMinFdr=q;else if(m.equals("IPA"))g.ipaMinFdr=q;else g.internalExonMinFdr=q;
            }
        }
        ArchitectureAnalysis.enrichGeneResults(result.genes,architecture,alpha,internal,ale,ipa,tutr);
        // Gene calls and mechanism calls refer to different hypothesis families.
        for(DifferentialApa.GeneResult g:result.genes){
            g.minFdr=siteMin.getOrDefault(g.geneId,Double.NaN);
            g.apaChange=Double.isFinite(g.compositionFdr)&&g.compositionFdr<=alpha&&Double.isFinite(g.apd)&&g.apd>=minEffect;
        }
        try(BufferedWriter w=Files.newBufferedWriter(new File(details,"exchangeable_dm_statistics.tsv").toPath(),StandardCharsets.UTF_8)){
            w.write("gene_id\tlevel\thypothesis_id\tpvalue\tfdr_BY\tprecision\tmethod\tallocations\textreme\tminimum_p_bound\tstatus\n");
            for(List<Test> family:Arrays.asList(genes,pas,events))for(Test t:family)
                w.write(t.gene+"\t"+t.level+"\t"+t.id+"\t"+fmt(t.p)+"\t"+fmt(t.q)+"\t"+fmt(t.phi)+"\t"+t.method+"\t"+t.allocations+"\t"+t.extreme+"\t"+fmt(t.minP)+"\t"+status(t,alpha)+"\n");
        }
        System.err.println("[APAURA] exchangeable DM-score reference: gene, PAS and mechanism BY families; exchangeability required; not a calibrated unequal-dispersion model");
    }
    private static boolean belongs(SiteCluster s,String m){return m.equals(s.architectureRole)||("ALE+TUTR".equals(s.architectureRole)&&(m.equals("ALE")||m.equals("TUTR")));}
    private static int[] ints(List<Integer> a){int[] b=new int[a.size()];for(int i=0;i<b.length;i++)b[i]=a.get(i);return b;}
    private static int[][] subset(int[][] x,int[] c){int[][] out=new int[x.length][c.length];for(int i=0;i<x.length;i++)for(int j=0;j<c.length;j++)out[i][j]=x[i][c[j]];return out;}
    private static int[][] binary(int[][] x,int[] c){int[][] out=new int[x.length][2];for(int i=0;i<x.length;i++){for(int z:x[i])out[i][1]+=z;for(int j:c)out[i][0]+=x[i][j];out[i][1]-=out[i][0];}return out;}
    private static double conditionalPhi(double phi,double[] p,int[] c){if(p==null)return Double.NaN;double a=0;for(int j:c)a+=p[j];return phi*a;}
    private static void evaluate(Test t,int[][] x,int[] labels,double phi,String reason){
        t.phi=phi;if(!"ok".equals(reason)){t.status=reason;return;}if(x.length==0||x[0].length<2){t.status="insufficient_features";return;}
        t.assign(ExchangeableDm.test(x,labels,phi,20261213L+31L*t.gene.hashCode()+t.id.hashCode()));
    }
    private static void adjust(List<Test> family){double[] p=new double[family.size()];for(int i=0;i<p.length;i++)p[i]=family.get(i).p;double[] q=MultipleTesting.by(p);for(int i=0;i<q.length;i++)family.get(i).q=q[i];}
    private static String status(Test t,double alpha){return Double.isFinite(t.minP)&&t.minP>alpha?"limited_permutation_resolution":t.status;}
    private static String fmt(double x){return Double.isFinite(x)?String.format(Locale.ROOT,"%.12g",x):"NA";}
}
