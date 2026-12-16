import java.util.*;
import org.apaura.stats.*;

/** Engineering pilot; independent random seed and training/test split. Not genomewide calibration. */
public class ModeratedDmBootstrapPilot {
    static int[] labels(int n){int[] g=new int[2*n];Arrays.fill(g,n,2*n,1);return g;}
    static int[][] data(Random rng,int n,boolean unequal,boolean depth,boolean alt,int k){return data(rng,n,unequal,depth,alt,k,null);}
    /** Same draws as above; truth[0] records condition 1's precision (the more dispersed one), truth[1] condition 0's. */
    static int[][] data(Random rng,int n,boolean unequal,boolean depth,boolean alt,int k,double[] truth){
        double[] p=new double[k];double sum=0;for(int j=0;j<k;j++){p[j]=.2+rng.nextDouble();sum+=p[j];}for(int j=0;j<k;j++)p[j]/=sum;
        double[] q=p.clone();if(alt){int max=0,min=0;for(int j=1;j<k;j++){if(q[j]>q[max])max=j;if(q[j]<q[min])min=j;}double shift=Math.min(.25,.75*q[max]);q[max]-=shift;q[min]+=shift;}
        double phi=Math.exp(Math.log(3)+rng.nextDouble()*Math.log(50));double phi1=unequal?phi/4:phi;if(truth!=null){truth[0]=phi1;if(truth.length>1)truth[1]=phi;}
        int[][] x=new int[2*n][];for(int i=0;i<x.length;i++){int d=50+rng.nextInt(251);if(depth&&i>=n)d*=5;x[i]=ModeratedDmBootstrap.sample(d,i<n?p:q,i<n?phi:phi1,rng);}return x;
    }
    /** Optional third argument: comma-separated replicate counts (default 2,3,6,10). */
    static int[] sizes(String[] args){if(args.length<3)return new int[]{2,3,6,10};String[] t=args[2].split(",");int[] s=new int[t.length];for(int i=0;i<t.length;i++)s[i]=Integer.parseInt(t[i]);return s;}
    public static void main(String[] args){
        int ng=Integer.parseInt(args[0]),B=Integer.parseInt(args[1]);
        System.out.println("n\tunequal_dispersion\tunequal_depth\ttruth\tgenes\tfinite\treject_05\treject_01\tmean_draws\tfailed_refits\tprior_rho0\tprior_rho1\treject_05_q1_lowest_phi\treject_05_q2\treject_05_q3\treject_05_q4_highest_phi");
        for(int n:sizes(args))for(int scenario=0;scenario<3;scenario++){
            boolean unequal=scenario==2,depth=scenario==1;Random tr=new Random(202612140701L+n*100+scenario);List<int[][]> train=new ArrayList<>();for(int i=0;i<400;i++)train.add(data(tr,n,unequal,depth,i%5==0,2+i%5));
            int[] g=labels(n);ModeratedDmBootstrap.Prior prior=ModeratedDmBootstrap.train(train,g);
            for(int alt=0;alt<2;alt++){
                Random rng=new Random(202612149001L+n*100+scenario*10+alt);int finite=0,reject=0,reject01=0;long draws=0,fail=0;
                double[] truePhi=new double[ng],pv=new double[ng];
                for(int i=0;i<ng;i++){
                    int k=2+i%5;double[] t=new double[1];int[][] x=data(rng,n,unequal,depth,alt==1,k,t);int[][] bins=new int[k][1];for(int j=0;j<k;j++)bins[j][0]=j;
                    ModeratedDmBootstrap.Result r=ModeratedDmBootstrap.test(x,g,bins,prior,B,rng.nextLong(),2);
                    truePhi[i]=t[0];pv[i]=r.p;
                    if(Double.isFinite(r.p)){finite++;if(r.p<=.05)reject++;if(r.p<=.01)reject01++;}draws+=r.draws;fail+=r.failed;
                }
                // Rejection at 0.05 by quarter of the more dispersed condition's true precision.
                Integer[] order=new Integer[ng];for(int i=0;i<ng;i++)order[i]=i;Arrays.sort(order,(a,b)->Double.compare(truePhi[a],truePhi[b]));
                double[] q=new double[4];int[] qn=new int[4];
                for(int rank=0;rank<ng;rank++){int i=order[rank],c=Math.min(3,rank*4/ng);if(Double.isFinite(pv[i])){qn[c]++;if(pv[i]<=.05)q[c]++;}}
                System.out.printf(Locale.ROOT,"%d\t%b\t%b\t%d\t%d\t%d\t%d\t%d\t%.2f\t%d\t%.6f\t%.6f\t%.4f\t%.4f\t%.4f\t%.4f%n",n,unequal,depth,alt,ng,finite,reject,reject01,draws/(double)ng,fail,prior.rho0,prior.rho1,q[0]/qn[0],q[1]/qn[1],q[2]/qn[2],q[3]/qn[3]);
            }
        }
    }
}
