import java.util.*;
import org.apaura.stats.*;

/** Independent fixed-seed smoke simulation; not a genome-wide calibration gate. */
public class ExchangeableDmSmoke {
    static final Random random=new Random(2026121423L);
    static double gamma(double a){
        if(a<1)return gamma(a+1)*Math.pow(Math.max(Double.MIN_NORMAL,random.nextDouble()),1/a);
        double d=a-1.0/3,c=1/Math.sqrt(9*d);
        for(;;){double z=random.nextGaussian(),v=1+c*z;if(v<=0)continue;v=v*v*v;
            double u=random.nextDouble();if(u<1-.0331*z*z*z*z||Math.log(u)<.5*z*z+d*(1-v+Math.log(v)))return d*v;}
    }
    static int[] dm(int n,double[] p,double phi){double[] x=new double[p.length];double sum=0;
        for(int j=0;j<p.length;j++){x[j]=gamma(p[j]*phi);sum+=x[j];}
        int[] out=new int[p.length];for(int i=0;i<n;i++){double u=random.nextDouble()*sum;int j=0;for(;j<x.length-1;j++){u-=x[j];if(u<0)break;}out[j]++;}return out;}
    static void check(boolean b,String m){if(!b)throw new IllegalStateException(m);}
    public static void main(String[] args){
        int[][] fixed={{30,4},{25,9},{8,26},{4,30},{18,16},{12,22}};
        double phi=ExchangeableDm.pooledPrecision(fixed);double[] ps=new double[20];int z=0;
        for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int c=b+1;c<6;c++){
            int[] g={1,1,1,1,1,1};g[a]=g[b]=g[c]=0;ps[z++]=ExchangeableDm.test(fixed,g,phi,1).p;}
        Arrays.sort(ps);for(int i=0;i<ps.length;i++)check(ps[i]+1e-12>=(i+1)/20.0,"exact rank invalid");
        check(Math.abs(DirichletMultinomial.logChiSquareSurvival(4000,2)+2000)<1e-10,"log tail invalid");
        double[] q=MultipleTesting.bhLog(new double[]{-2000,-1000,Double.NaN});
        check(q[0]<q[1]&&Double.isNaN(q[2]),"log BH invalid");
        System.err.println("PASS: all 20 allocations super-uniform; extreme chi-square log tail and log BH");
        int genes=args.length==0?300:Integer.parseInt(args[0]);
        System.out.println("scenario\treplicates_per_group\tnull_genes\tvalid_null\tnull_p_le_0.05\talt_genes\tvalid_alt\talt_p_le_0.05\tnote");
        for(String scenario:new String[]{"exchangeable_2v2","exchangeable_6v6","unequal_depth_6v6","unequal_dispersion_6v6"}){
            int n=scenario.contains("2v2")?2:6,validNull=0,validAlt=0,rejectNull=0,rejectAlt=0;
            for(int g=0;g<2*genes;g++){
                boolean alt=g>=genes;double prec=Math.exp(Math.log(5)+random.nextDouble()*Math.log(20));
                int[][] x=new int[2*n][];int[] labels=new int[2*n];
                for(int i=0;i<2*n;i++){boolean caseGroup=i>=n;labels[i]=caseGroup?1:0;
                    int depth=80+random.nextInt(181);double pp=prec;
                    if(caseGroup&&scenario.startsWith("unequal_depth"))depth*=8;
                    if(caseGroup&&scenario.startsWith("unequal_dispersion"))pp/=8;
                    x[i]=dm(depth,alt&&caseGroup?new double[]{.25,.45,.30}:new double[]{.55,.25,.20},pp);
                }
                ExchangeableDm.Result r=ExchangeableDm.test(x,labels,ExchangeableDm.pooledPrecision(x),g+123L);
                if(Double.isFinite(r.p)){if(alt){validAlt++;if(r.p<=.05)rejectAlt++;}else{validNull++;if(r.p<=.05)rejectNull++;}}
            }
            System.out.printf(Locale.ROOT,"%s\t%d\t%d\t%d\t%.6f\t%d\t%d\t%.6f\t%s%n",scenario,n,genes,validNull,rejectNull/(double)validNull,genes,validAlt,rejectAlt/(double)validAlt,scenario.startsWith("exchangeable")?"model-compatible smoke":"nonexchangeable stress; no validity claim");
        }
    }
}
