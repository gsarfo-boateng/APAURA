package org.apaura.stats;

import java.util.Arrays;
import java.util.Random;

/**
 * Research reference: randomization-calibrated DM score statistic.
 * The pooled nuisance fit is independent of condition labels, and only
 * biological sample labels are exchanged. Requires exchangeable sample
 * vectors under the tested null. It is not an unequal-dispersion mean test.
 */
public final class ExchangeableDm {
    private static final long EXACT_LIMIT = 20000;
    private static final int DRAWS = 9999;
    private static final double TOL = 1e-12;
    private ExchangeableDm() {}

    public static final class Result {
        public final double p, score, minimumP, precision;
        public final long allocations, extreme;
        public final String method, status;
        Result(double p,double score,double minimumP,double precision,long allocations,long extreme,String method,String status) {
            this.p=p;this.score=score;this.minimumP=minimumP;this.precision=precision;
            this.allocations=allocations;this.extreme=extreme;this.method=method;this.status=status;
        }
    }
    private static Result unavailable(double precision,String reason) {
        return new Result(Double.NaN,Double.NaN,Double.NaN,precision,0,0,"none",reason);
    }

    /** Pooled profile on a fixed log2 grid, with a fixed weak log-precision penalty.
     * The prior center/scale are tuning constants for the score, not calibrated
     * biological dispersion estimates. No group labels or other genes are used.
     */
    public static double pooledPrecision(int[][] counts) {
        int[][] x=activeMatrix(counts);
        if(x==null || x[0].length<2)return Double.NaN;
        double best=Double.NEGATIVE_INFINITY, out=Double.NaN;
        for(int k=-6;k<=10;k++){
            double phi=20.0*Math.pow(2.0,k);
            DirichletMultinomial.FitResult fit=DirichletMultinomial.fitOneGroup(x,phi);
            double ll=fit.logLikelihood - 0.5*(k/3.0)*(k/3.0);
            if(Double.isFinite(ll)&&ll>best){best=ll;out=phi;}
        }
        return out;
    }

    /** Fixed-precision marginal BB is the two-feature special case of DM. */
    public static Result test(int[][] counts,int[] labels,double precision,long seed) {
        if(labels==null||counts==null||labels.length!=counts.length)throw new IllegalArgumentException("counts/labels mismatch");
        int a=0;for(int l:labels){if(l==0)a++;else if(l!=1)throw new IllegalArgumentException("labels must be 0/1");}
        if(a<2||labels.length-a<2)return unavailable(precision,"insufficient_replicates");
        if(!(precision>0)||!Double.isFinite(precision))return unavailable(precision,"precision_unavailable");
        int[][] x=activeMatrix(counts);
        if(x==null)return unavailable(precision,"missing_sample_evidence");
        if(x[0].length<2)return unavailable(precision,"insufficient_active_features");
        DirichletMultinomial.FitResult fit=DirichletMultinomial.fitOneGroup(x,precision);
        if(!Double.isFinite(fit.logLikelihood))return unavailable(precision,"pooled_fit_failed");
        int n=x.length,k=x[0].length;
        double[][] scores=new double[n][k];
        // DM derivatives wrt proportions. Project onto the simplex tangent
        // space, then center/scale each score dimension using pooled samples.
        // Multiplicative phi cancels in the standardization.
        for(int i=0;i<n;i++){
            double mean=0;
            for(int j=0;j<k;j++){
                double alpha=precision*fit.proportions[j];
                if(!(alpha>0))return unavailable(precision,"pooled_fit_failed");
                scores[i][j]=DirichletMultinomial.digamma(alpha+x[i][j])-DirichletMultinomial.digamma(alpha);
                mean+=scores[i][j]/k;
            }
            for(int j=0;j<k;j++)scores[i][j]-=mean;
        }
        for(int j=0;j<k;j++){
            double mean=0,ss=0;
            for(int i=0;i<n;i++)mean+=scores[i][j]/n;
            for(int i=0;i<n;i++){scores[i][j]-=mean;ss+=scores[i][j]*scores[i][j];}
            double scale=Math.sqrt(ss);
            if(!Double.isFinite(scale))return unavailable(precision,"nonfinite_score");
            for(int i=0;i<n;i++)scores[i][j]=scale>0?scores[i][j]/scale:0;
        }
        int[] observed=new int[a];int pos=0;for(int i=0;i<n;i++)if(labels[i]==0)observed[pos++]=i;
        double obs=statistic(scores,observed);
        long combinations=chooseCapped(n,a), extreme=0,total=0;
        int[] selected=new int[a];
        if(combinations<=EXACT_LIMIT){
            for(int i=0;i<a;i++)selected[i]=i;
            do{if(statistic(scores,selected)>=obs-TOL)extreme++;total++;}while(advance(selected,n));
            if(total!=combinations||extreme==0)throw new IllegalStateException("permutation enumeration failed");
            return new Result((double)extreme/total,obs,(a==n-a?2.0:1.0)/total,precision,total,extreme,"exact","ok");
        }
        Random rng=new Random(seed);int[] order=new int[n];
        for(int b=0;b<DRAWS;b++){
            for(int i=0;i<n;i++)order[i]=i;
            for(int i=0;i<a;i++){int j=i+rng.nextInt(n-i),t=order[i];order[i]=order[j];order[j]=t;selected[i]=order[i];}
            if(statistic(scores,selected)>=obs-TOL)extreme++;
        }
        return new Result((extreme+1.0)/(DRAWS+1),obs,1.0/(DRAWS+1),precision,DRAWS,extreme,"monte_carlo","ok");
    }
    private static double statistic(double[][] x,int[] a){
        double out=0;for(int j=0;j<x[0].length;j++){double sum=0;for(int i:a)sum+=x[i][j];out+=sum*sum;}return out;
    }
    private static int[][] activeMatrix(int[][] counts){
        if(counts==null||counts.length==0||counts[0]==null||counts[0].length==0)throw new IllegalArgumentException("empty counts");
        int k=counts[0].length;boolean[] active=new boolean[k];boolean missing=false;
        for(int[] row:counts){if(row==null||row.length!=k)throw new IllegalArgumentException("ragged counts");long total=0;
            for(int j=0;j<k;j++){if(row[j]<0)throw new IllegalArgumentException("negative count");total+=row[j];active[j]|=row[j]>0;}
            if(total>Integer.MAX_VALUE)throw new IllegalArgumentException("count depth overflow");missing|=total==0;}
        if(missing)return null;
        int activeN=0;for(boolean b:active)if(b)activeN++;
        int[][] out=new int[counts.length][activeN];
        for(int i=0;i<counts.length;i++){int j2=0;for(int j=0;j<k;j++)if(active[j])out[i][j2++]=counts[i][j];}return out;
    }
    private static long chooseCapped(int n,int k){k=Math.min(k,n-k);long c=1;for(int i=1;i<=k;i++){c=c*(n-k+(long)i)/i;if(c>EXACT_LIMIT)return EXACT_LIMIT+1;}return c;}
    private static boolean advance(int[] c,int n){for(int i=c.length-1;i>=0;i--)if(c[i]<n-c.length+i){c[i]++;for(int j=i+1;j<c.length;j++)c[j]=c[j-1]+1;return true;}return false;}
}
