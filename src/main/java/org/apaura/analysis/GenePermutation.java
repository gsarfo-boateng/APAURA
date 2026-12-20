package org.apaura.analysis;

import org.apaura.model.Sample;
import org.apaura.model.SiteCluster;
import org.apaura.stats.MultipleTesting;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.*;

/**
 * Reference gene-level randomization test of total variation between equal-weight
 * biological-sample PAU means. Requires exchangeable independent samples.
 * This is NOT a test of equal mean PAU under arbitrary unequal dispersion/depth.
 */
public final class GenePermutation {
    private static final int EXACT_LIMIT=20000;
    private static final int MONTE_CARLO_DRAWS=9999;
    private static final long BASE_SEED=20261213L;
    private static final double TIE_TOL=1e-12;
    private GenePermutation() {}

    private static final class Result {
        String status="not_tested",method="none";
        int nControl,nCase,nSites,permutations,extreme;
        double observed=Double.NaN,p=Double.NaN,q=Double.NaN,minP=Double.NaN;
    }

    public static void run(List<Sample> samples,List<SiteCluster> sites,
            List<DifferentialApa.GeneResult> genes,Map<String,Map<String,Integer>> prefilterTotals,
            String control,String caseCondition,int minGeneReads,double alpha,File output) throws IOException {
        if(control.equals(caseCondition)) throw new IllegalArgumentException("Control and case must be distinct");
        if(minGeneReads<0) throw new IllegalArgumentException("min-gene-reads must be nonnegative");
        if(!(alpha>0&&alpha<=1)) throw new IllegalArgumentException("fdr must be in (0,1]");
        List<Sample> selected=new ArrayList<Sample>();
        for(Sample s:samples) if(control.equals(s.condition)||caseCondition.equals(s.condition)) selected.add(s);
        selected.sort(Comparator.comparing(s->s.name));
        Map<String,List<SiteCluster>> byGene=new HashMap<String,List<SiteCluster>>();
        for(SiteCluster s:sites) byGene.computeIfAbsent(s.geneId,k->new ArrayList<SiteCluster>()).add(s);
        Map<String,Result> results=new LinkedHashMap<String,Result>();
        List<Result> valid=new ArrayList<Result>();
        for(DifferentialApa.GeneResult gene:genes) {
            Result r=test(gene.geneId,selected,byGene.get(gene.geneId),prefilterTotals.get(gene.geneId),control,minGeneReads,alpha);
            results.put(gene.geneId,r);
            if(Double.isFinite(r.p)) valid.add(r);
        }
        double[] p=new double[valid.size()];
        for(int i=0;i<p.length;i++) p[i]=valid.get(i).p;
        double[] q=MultipleTesting.bh(p);
        for(int i=0;i<q.length;i++) valid.get(i).q=q[i];
        try(BufferedWriter w=Files.newBufferedWriter(output.toPath(),StandardCharsets.UTF_8)) {
            w.write("gene_id\tn_control\tn_case\tn_sites\tobserved_apd\tpvalue\tfdr\tmethod\tpermutations\textreme\tminimum_p_bound\tstatus\n");
            for(DifferentialApa.GeneResult gene:genes) {
                Result r=results.get(gene.geneId);
                gene.compositionPvalue=r.p;
                gene.compositionFdr=r.q;
                gene.compositionMethod=Double.isFinite(r.p)?"sample-label-APD-permutation-"+r.method:"not_tested";
                w.write(gene.geneId+"\t"+r.nControl+"\t"+r.nCase+"\t"+r.nSites+"\t"+fmt(r.observed)+"\t"+fmt(r.p)+"\t"+fmt(r.q)+"\t"+r.method+"\t"+r.permutations+"\t"+r.extreme+"\t"+fmt(r.minP)+"\t"+r.status+"\n");
            }
        }
        System.err.println("[APAURA] gene APD permutation tested=" + valid.size() + " of " + genes.size()
                + ". Independent, exchangeable biological samples are required.");
        if (!valid.isEmpty() && valid.get(0).minP > alpha) {
            Result example = valid.get(0);
            System.err.println("[APAURA] WARNING: limited_permutation_resolution for "
                    + example.nControl + " vs " + example.nCase + ". Minimum possible p >= "
                    + fmt(example.minP) + " exceeds " + alpha
                    + ". No gene can pass this FDR threshold. Report descriptive effect sizes.");
        }
    }

    private static Result test(String geneId,List<Sample> samples,List<SiteCluster> sites,
            Map<String,Integer> prefilter,String control,int minGeneReads,double alpha) {
        Result r=new Result();
        int n=samples.size();
        for(Sample s:samples) if(control.equals(s.condition)) r.nControl++; else r.nCase++;
        r.nSites=sites==null?0:sites.size();
        if(r.nSites<2){r.status="insufficient_sites";return r;}
        if(r.nControl<2||r.nCase<2){r.status="insufficient_biological_replicates";return r;}
        if(prefilter==null){r.status="missing_prefilter_depth";return r;}
        int k=r.nSites;
        // Stable PAS ordering independent of sample labels; no changes to input lists.
        List<SiteCluster> ordered=new ArrayList<SiteCluster>(sites);
        ordered.sort(Comparator.comparingInt(s->s.representativePos0));
        double[][] x=new double[n][k];
        double[] all=new double[k];
        long[] pooled=new long[k];
        long[] depths=new long[n];
        int[] observedControl=new int[r.nControl];int c=0;
        for(int i=0;i<n;i++) {
            Sample sample=samples.get(i);
            if(control.equals(sample.condition)) observedControl[c++]=i;
            Integer d=prefilter.get(sample.name);depths[i]=d==null?0:d;
            long total=0;
            for(int j=0;j<k;j++) {
                Integer v=ordered.get(j).counts.get(sample.name);
                int count=v==null?0:v;
                if(count<0)throw new IllegalArgumentException("Negative PAS count: "+geneId);
                x[i][j]=count;total+=count;pooled[j]+=count;
            }
            if(total<=0){r.status="missing_retained_pas_evidence";return r;}
            for(int j=0;j<k;j++){x[i][j]/=total;all[j]+=x[i][j];}
        }
        int active=0;for(long value:pooled)if(value>0)active++;
        if(active<2){r.status="insufficient_active_sites";return r;}
        r.observed=statistic(x,all,observedControl,r.nCase);
        // Existing upstream per-condition pooled depth filter is label sensitive.
        // Only test genes for which even the smallest possible group passes it.
        // This eligibility criterion depends on the pooled depths and group sizes,
        // not on which samples happen to belong to a condition.
        Arrays.sort(depths);long minPossibleDepth=0;
        for(int i=0;i<Math.min(r.nControl,r.nCase);i++)minPossibleDepth+=depths[i];
        if(minPossibleDepth<minGeneReads){r.status="label_sensitive_depth_filter";return r;}
        long assignments=binomialCapped(n,r.nControl);
        int[] choose=new int[r.nControl];
        if(assignments<=EXACT_LIMIT) {
            r.method="exact";
            for(int i=0;i<choose.length;i++)choose[i]=i;
            do {
                if(statistic(x,all,choose,r.nCase)>=r.observed-TIE_TOL)r.extreme++;
                r.permutations++;
            } while(advance(choose,n));
            if(r.permutations!=assignments||r.extreme==0)throw new IllegalStateException("Permutation enumeration failed: "+geneId);
            r.p=r.extreme/(double)r.permutations;
            r.minP=(r.nControl==r.nCase?2.0:1.0)/assignments;
        } else {
            r.method="monte_carlo";
            Random random=new Random(BASE_SEED+geneId.hashCode());
            int[] order=new int[n];
            for(int b=0;b<MONTE_CARLO_DRAWS;b++) {
                for(int i=0;i<n;i++)order[i]=i;
                for(int i=0;i<choose.length;i++) {
                    int j=i+random.nextInt(n-i);int t=order[i];order[i]=order[j];order[j]=t;
                    choose[i]=order[i];
                }
                if(statistic(x,all,choose,r.nCase)>=r.observed-TIE_TOL)r.extreme++;
                r.permutations++;
            }
            r.p=(r.extreme+1.0)/(r.permutations+1.0);
            r.minP=1.0/(r.permutations+1.0);
        }
        r.status=r.minP>alpha?"limited_permutation_resolution":"ok";
        return r;
    }

    private static long binomialCapped(int n,int k) {
        k=Math.min(k,n-k);long ways=1;
        for(int i=1;i<=k;i++) {
            ways=ways*(n-k+(long)i)/i;
            if(ways>EXACT_LIMIT)return EXACT_LIMIT+1L;
        }
        return ways;
    }
    private static boolean advance(int[] c,int n) {
        for(int i=c.length-1;i>=0;i--)if(c[i]<n-c.length+i) {
            c[i]++;for(int j=i+1;j<c.length;j++)c[j]=c[j-1]+1;return true;
        }
        return false;
    }
    private static double statistic(double[][] x,double[] all,int[] control,int nCase) {
        double out=0;
        for(int j=0;j<all.length;j++) {
            double c=0;for(int i:control)c+=x[i][j];
            out+=Math.abs(c/control.length-(all[j]-c)/nCase);
        }
        return 0.5*out;
    }
    private static String fmt(double v){return Double.isFinite(v)?String.format(Locale.ROOT,"%.12g",v):"NA";}
}
