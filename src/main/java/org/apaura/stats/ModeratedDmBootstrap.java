package org.apaura.stats;

import java.util.Arrays;
import java.util.List;
import java.util.Random;

/** Candidate DM likelihood-ratio inference, with condition-specific moment moderation.
 * A fitted-null (not exact composite-null) parametric bootstrap. The external
 * training prior must be frozen and independent of the tested gene. Every draw
 * refits parent precision and all mean parameters; no chi-square fallback.
 */
public final class ModeratedDmBootstrap {
    private ModeratedDmBootstrap() {}
    private static final double PRIOR_DF=4, MIN_RHO=1.0/2001, MAX_RHO=1.0/1.5;
    private static final int STOP_HITS=20;
    public static final class Prior {
        public final double rho0,rho1;
        public Prior(double a,double b){if(!validRho(a)||!validRho(b))throw new IllegalArgumentException("invalid prior rho");rho0=a;rho1=b;}
        double rho(int g){return g==0?rho0:rho1;}
    }
    public static final class Result {
        public final double p,lr,phi0,phi1;
        public final int draws,exceedances,failed;
        public final String status;
        Result(double p,double lr,double a,double b,int d,int e,int f,String s){this.p=p;this.lr=lr;phi0=a;phi1=b;draws=d;exceedances=e;failed=f;status=s;}
    }
    private static boolean validRho(double r){return r>0&&r<1&&Double.isFinite(r);}
    private static double clamp(double r){return Math.max(MIN_RHO,Math.min(MAX_RHO,r));}
    private static int total(int[] row){int n=0;for(int x:row){if(x<0)throw new IllegalArgumentException("negative count");n=Math.addExact(n,x);}return n;}
    private static void validate(int[][] x,int[] g){if(x==null||g==null||x.length!=g.length||x.length==0||x[0].length<2)throw new IllegalArgumentException("invalid matrix");for(int i=0;i<x.length;i++)if(x[i].length!=x[0].length||g[i]<0||g[i]>1)throw new IllegalArgumentException("invalid row or label");}
    private static double[] moment(int[][] x,int[] g,int group){
        double num=0,den=0;int n=0;
        int[] d=new int[x.length];for(int i=0;i<x.length;i++){d[i]=total(x[i]);if(g[i]==group&&d[i]>0)n++;}
        for(int i=0;i<x.length;i++)if(g[i]==group&&d[i]>0)for(int j=i+1;j<x.length;j++)if(g[j]==group&&d[j]>0){
            double dist=0,dot=0;for(int k=0;k<x[i].length;k++){double a=x[i][k]/(double)d[i],b=x[j][k]/(double)d[j];dist+=(a-b)*(a-b);dot+=a*b;}
            double h=Math.max(0,1-dot),z=1.0/d[i]+1.0/d[j];num+=dist-z*h;den+=(2-z)*h;
        }
        return new double[]{num,den,n};
    }
    /** Pool independent training-gene within-condition moments. No truth labels required. */
    public static Prior train(List<int[][]> genes,int[] labels){
        double[] a=new double[2],b=new double[2];int[] informative=new int[2];
        for(int[][] x:genes){validate(x,labels);for(int g=0;g<2;g++){double[] m=moment(x,labels,g);if(m[2]>=2&&m[1]>1e-12){a[g]+=m[0];b[g]+=m[1];informative[g]++;}}}
        if(informative[0]<20||informative[1]<20)throw new IllegalArgumentException("need >=20 independent informative training genes per condition");
        return new Prior(clamp(a[0]/b[0]),clamp(a[1]/b[1]));
    }
    public static double[] precision(int[][] x,int[] g,Prior prior){validate(x,g);double[] p=new double[2];for(int k=0;k<2;k++){double[] m=moment(x,g,k);double df=Math.max(0,m[2]-1);double raw=m[1]>1e-12?clamp(m[0]/m[1]):prior.rho(k);double rho=clamp((df*raw+PRIOR_DF*prior.rho(k))/(df+PRIOR_DF));p[k]=1/rho-1;}return p;}
    private static int[][] group(int[][] x,int[] g,int k){int n=0;for(int a:g)if(a==k)n++;int[][] y=new int[n][];int j=0;for(int i=0;i<x.length;i++)if(g[i]==k)y[j++]=x[i];return y;}
    private static int[][] collapse(int[][] x,int[][] bins){int[][] y=new int[x.length][bins.length];for(int i=0;i<x.length;i++)for(int j=0;j<bins.length;j++)for(int k:bins[j])y[i][j]=Math.addExact(y[i][j],x[i][k]);return y;}
    private static final class Fit {double[] parentPhi,phi,mean;double[][] parentMean;double lr;}
    private static Fit fit(int[][] x,int[] labels,int[][] bins,Prior prior){
        int[][] y=collapse(x,bins);for(int[] row:y)if(total(row)==0)return null;
        Fit f=new Fit();f.parentPhi=precision(x,labels,prior);f.phi=new double[2];f.parentMean=new double[2][];
        boolean identity=bins.length==x[0].length;
        for(int b=0;b<bins.length;b++)identity &= bins[b].length==1&&bins[b][0]==b;
        double full=0;for(int g=0;g<2;g++){
            DirichletMultinomial.FitResult parent=DirichletMultinomial.fitOneGroup(group(x,labels,g),f.parentPhi[g]);
            if(!parent.converged||!Double.isFinite(parent.logLikelihood))return null;
            f.parentMean[g]=parent.proportions;
            double mass=0;for(int[] bin:bins)for(int j:bin)mass+=parent.proportions[j];
            f.phi[g]=identity?f.parentPhi[g]:f.parentPhi[g]*Math.min(1,mass);
            if(!(f.phi[g]>0))return null;
            DirichletMultinomial.FitResult alt=identity?parent:DirichletMultinomial.fitOneGroup(group(y,labels,g),f.phi[g]);
            if(!alt.converged||!Double.isFinite(alt.logLikelihood))return null;full+=alt.logLikelihood;
        }
        double[] rowPhi=new double[x.length];for(int i=0;i<x.length;i++)rowPhi[i]=f.phi[labels[i]];
        DirichletMultinomial.FitResult nul=DirichletMultinomial.fitOneGroup(y,rowPhi);
        if(!nul.converged||!Double.isFinite(nul.logLikelihood))return null;
        double lr=2*(full-nul.logLikelihood);if(lr < -1e-5)return null;
        f.lr=Math.max(0,lr);f.mean=nul.proportions;return f;
    }
    /** Bins partition the selected parent columns; unselected counts are conditioned on.
     * A gene uses singleton bins, a PAS or aggregate mechanism uses binary bins,
     * a conditional branch uses its own subset. Same parent precision shared by all.
     */
    public static Result test(int[][] parent,int[] labels,int[][] bins,Prior prior,int maxDraws,long seed){
        validate(parent,labels);if(maxDraws<99||bins==null||bins.length<2)throw new IllegalArgumentException("invalid bootstrap design");
        boolean[] seen=new boolean[parent[0].length];for(int[] b:bins){if(b.length==0)throw new IllegalArgumentException("empty bin");for(int j:b){if(j<0||j>=seen.length||seen[j])throw new IllegalArgumentException("overlapping/invalid bins");seen[j]=true;}}
        int[] n=new int[2];for(int i=0;i<parent.length;i++){n[labels[i]]++;if(total(parent[i])==0)return na("missing_sample_evidence");}if(n[0]<2||n[1]<2)return na("insufficient_replicates");
        int[][] observed=collapse(parent,bins);for(int[] row:observed)if(total(row)==0)return na("missing_conditional_evidence");int active=0;for(int j=0;j<bins.length;j++){long sum=0;for(int[] row:observed)sum+=row[j];if(sum>0)active++;}if(active<2)return na("insufficient_active_features");
        Fit f=fit(parent,labels,bins,prior);if(f==null)return na("fit_failed");
        // Nested DM factorization under the null. For a bin absent in one group,
        // use pooled observed composition within that bin, a boundary nuisance rule.
        double[][][] within=new double[2][bins.length][];
        for(int g=0;g<2;g++)for(int b=0;b<bins.length;b++){
            double[] v=new double[bins[b].length];double sum=0;for(int j=0;j<v.length;j++){v[j]=f.parentMean[g][bins[b][j]];sum+=v[j];}
            if(sum==0){for(int j=0;j<v.length;j++){for(int[] row:parent)v[j]+=row[bins[b][j]];sum+=v[j];}}
            if(sum==0)Arrays.fill(v,1.0/v.length);else for(int j=0;j<v.length;j++)v[j]/=sum;within[g][b]=v;
        }
        Random r=new Random(seed);int hits=0,fail=0,draw=0;
        while(draw<maxDraws&&hits<STOP_HITS){
            int[][] sim=new int[parent.length][];
            for(int i=0;i<sim.length;i++){
                sim[i]=parent[i].clone();int g=labels[i];int[] agg=sample(total(observed[i]),f.mean,f.phi[g],r);
                for(int b=0;b<bins.length;b++){
                    int[] v=sample(agg[b],within[g][b],f.phi[g]*f.mean[b],r);
                    for(int j=0;j<v.length;j++)sim[i][bins[b][j]]=v[j];
                }
            }
            Fit refit=fit(sim,labels,bins,prior);draw++;
            if(refit==null){fail++;hits++;}else if(refit.lr>=f.lr-1e-8)hits++;
        }
        // Sequential Monte Carlo rank p under a simple null; fitted nuisance
        // parameters make this a plug-in approximation requiring validation.
        double p=hits==STOP_HITS?hits/(double)draw:(hits+1.0)/(draw+1.0);
        if(fail*20L>draw)p=Double.NaN;
        return new Result(p,f.lr,f.parentPhi[0],f.parentPhi[1],draw,hits,fail,Double.isFinite(p)?"provisional_bootstrap":"excess_failed_refits");
    }
    private static Result na(String s){return new Result(Double.NaN,Double.NaN,Double.NaN,Double.NaN,0,0,0,s);}
    /** Exact DM simulation at fixed total, including structural-zero categories. */
    public static int[] sample(int n,double[] p,double phi,Random r){
        int[] out=new int[p.length];if(n==0)return out;
        if(n<0||!(phi>0)||!Double.isFinite(phi))throw new IllegalArgumentException("invalid DM simulation");
        int positive=0,only=-1;double mass=0;
        for(int j=0;j<p.length;j++){if(!Double.isFinite(p[j])||p[j]<0)throw new IllegalArgumentException("invalid p");if(p[j]>0){positive++;only=j;}mass+=p[j];}
        if(Math.abs(mass-1)>1e-8)throw new IllegalArgumentException("composition must sum to one");
        if(positive==1){out[only]=n;return out;}
        double[] log=new double[p.length];double max=Double.NEGATIVE_INFINITY;int last=-1;
        for(int j=0;j<p.length;j++){log[j]=p[j]==0?Double.NEGATIVE_INFINITY:logGammaDraw(phi*p[j],r);if(p[j]>0)last=j;max=Math.max(max,log[j]);}
        if(last<0||!Double.isFinite(max))throw new IllegalArgumentException("empty composition");
        double[] w=new double[p.length];double sum=0;for(int j=0;j<p.length;j++){w[j]=Math.exp(log[j]-max);sum+=w[j];}
        double[] suffix=new double[w.length+1];for(int j=w.length-1;j>=0;j--)suffix[j]=w[j]+suffix[j+1];
        int remaining=n;for(int j=0;j<last;j++){if(w[j]>0&&remaining>0){out[j]=binomial(remaining,Math.min(1,w[j]/suffix[j]),r);remaining-=out[j];}}out[last]=remaining;return out;
    }
    private static double uniform(Random r){return 1-r.nextDouble();}
    private static double logGammaDraw(double a,Random r){
        if(!(a>0))throw new IllegalArgumentException("invalid alpha");
        if(a<1)return logGammaDraw(a+1,r)+Math.log(uniform(r))/a;
        double d=a-1.0/3,c=1/Math.sqrt(9*d);
        for(;;){double z=r.nextGaussian(),v=1+c*z;if(v<=0)continue;v=v*v*v;double u=uniform(r);if(u<1-.0331*z*z*z*z||Math.log(u)<.5*z*z+d*(1-v+Math.log(v)))return Math.log(d)+Math.log(v);}
    }
    // Recursive beta order-statistic decomposition, exact binomial sampling.
    private static int binomial(int n,double p,Random r){if(n==0||p<=0)return 0;if(p>=1)return n;if(n<=32){int k=0;for(int i=0;i<n;i++)if(r.nextDouble()<p)k++;return k;}
        int a=n/2+1,b=n-a+1;double x=logGammaDraw(a,r),y=logGammaDraw(b,r);double beta=1/(1+Math.exp(y-x));
        if(beta>=p)return binomial(a-1,p/beta,r);return a+binomial(b-1,(p-beta)/(1-beta),r);
    }
}
