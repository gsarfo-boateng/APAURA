import java.util.*;
import org.apaura.stats.*;

/** Engineering pilot; independent random seed and training/test split. Not genomewide calibration. */
public class ModeratedDmBootstrapPilot {
    static int[] labels(int n){int[] g=new int[2*n];Arrays.fill(g,n,2*n,1);return g;}
    static int[][] data(Random rng,int n,boolean unequal,boolean depth,boolean alt,int k){
        double[] p=new double[k];double sum=0;for(int j=0;j<k;j++){p[j]=.2+rng.nextDouble();sum+=p[j];}for(int j=0;j<k;j++)p[j]/=sum;
        double[] q=p.clone();if(alt){int max=0,min=0;for(int j=1;j<k;j++){if(q[j]>q[max])max=j;if(q[j]<q[min])min=j;}double shift=Math.min(.25,.75*q[max]);q[max]-=shift;q[min]+=shift;}
        double phi=Math.exp(Math.log(3)+rng.nextDouble()*Math.log(50));double phi1=unequal?phi/4:phi;
        int[][] x=new int[2*n][];for(int i=0;i<x.length;i++){int d=50+rng.nextInt(251);if(depth&&i>=n)d*=5;x[i]=ModeratedDmBootstrap.sample(d,i<n?p:q,i<n?phi:phi1,rng);}return x;
    }
    public static void main(String[] args){
        int ng=Integer.parseInt(args[0]),B=Integer.parseInt(args[1]);
        System.out.println("n\tunequal_dispersion\tunequal_depth\ttruth\tgenes\tfinite\treject_05\tmean_draws\tfailed_refits\tprior_rho0\tprior_rho1");
        for(int n:new int[]{2,3,6,10})for(int scenario=0;scenario<3;scenario++){
            boolean unequal=scenario==2,depth=scenario==1;Random tr=new Random(202612140701L+n*100+scenario);List<int[][]> train=new ArrayList<>();for(int i=0;i<400;i++)train.add(data(tr,n,unequal,depth,i%5==0,2+i%5));
            int[] g=labels(n);ModeratedDmBootstrap.Prior prior=ModeratedDmBootstrap.train(train,g);
            for(int alt=0;alt<2;alt++){
                Random rng=new Random(202612149001L+n*100+scenario*10+alt);int finite=0,reject=0;long draws=0,fail=0;
                for(int i=0;i<ng;i++){
                    int k=2+i%5;int[][] x=data(rng,n,unequal,depth,alt==1,k);int[][] bins=new int[k][1];for(int j=0;j<k;j++)bins[j][0]=j;
                    ModeratedDmBootstrap.Result r=ModeratedDmBootstrap.test(x,g,bins,prior,B,rng.nextLong());
                    if(Double.isFinite(r.p)){finite++;if(r.p<=.05)reject++;}draws+=r.draws;fail+=r.failed;
                }
                System.out.printf(Locale.ROOT,"%d\t%b\t%b\t%d\t%d\t%d\t%d\t%.2f\t%d\t%.6f\t%.6f%n",n,unequal,depth,alt,ng,finite,reject,draws/(double)ng,fail,prior.rho0,prior.rho1);
            }
        }
    }
}
