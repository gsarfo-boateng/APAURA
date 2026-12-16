package org.apaura.audit;
import org.apaura.stats.*;
import org.junit.jupiter.api.Test;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class ModeratedDmBootstrapRegressionTest {
    private final int[][] x={{90,10,0},{85,15,0},{22,78,0},{18,82,0}};
    private final int[] g={0,0,1,1};
    private final ModeratedDmBootstrap.Prior prior=new ModeratedDmBootstrap.Prior(.05,.12);
    @Test void varyingPrecisionMatchesIndependentLikelihood(){
        DirichletMultinomial.FitResult f=DirichletMultinomial.fitOneGroup(x,new double[]{12,12,60,60});
        assertTrue(f.converged);assertEquals(.34938038056024195,f.proportions[0],1e-7);
        assertEquals(-197.03060668442697,f.logLikelihood,1e-7);assertEquals(0,f.proportions[2],0);
    }
    @Test void constantPrecisionMatchesExistingFit(){
        assertEquals(DirichletMultinomial.fitOneGroup(x,20).logLikelihood,
          DirichletMultinomial.fitOneGroup(x,new double[]{20,20,20,20}).logLikelihood,1e-8);
    }
    @Test void seededBootstrapAndNoAsymptoticFallback(){
        int[][] bins={{0},{1}};
        ModeratedDmBootstrap.Result a=ModeratedDmBootstrap.test(x,g,bins,prior,99,42,2),b=ModeratedDmBootstrap.test(x,g,bins,prior,99,42,2);
        assertTrue(Double.isFinite(a.p));assertEquals(a.p,b.p,0);assertTrue(a.p>=.01);
        assertTrue(Double.isNaN(ModeratedDmBootstrap.test(new int[][]{{0,0},{1,1},{3,4},{4,1}},g,bins,prior,99,42,2).p));
    }
    @Test void sharedParentPrecisionAndCompleteSwitch(){
        int[][] y={{30,30,40},{40,30,30},{20,50,30},{30,50,20}};
        double[] phi=ModeratedDmBootstrap.precision(y,g,prior);
        for(int[][] bins:new int[][][]{{{0},{1,2}},{{0},{1}},{{0,1},{2}}}){
            ModeratedDmBootstrap.Result r=ModeratedDmBootstrap.test(y,g,bins,prior,99,43,2);
            assertTrue(Double.isFinite(r.p));assertEquals(phi[0],r.phi0,0);assertEquals(phi[1],r.phi1,0);
        }
        assertTrue(Double.isFinite(ModeratedDmBootstrap.test(new int[][]{{100,0},{100,0},{0,100},{0,100}},g,new int[][]{{0},{1}},prior,99,42,2).p));
    }
    private static int[][] gene(Random r,int n,double phi0,double phi1,int depth){
        double[] p={.5,.3,.2};int[][] x=new int[2*n][];
        for(int i=0;i<2*n;i++)x[i]=ModeratedDmBootstrap.sample(depth,p,i<n?phi0:phi1,r);return x;
    }
    private static int[] labels(int n){int[] g=new int[2*n];Arrays.fill(g,n,2*n,1);return g;}
    @Test void priorRecoversTwoComponentPrecisionMix(){
        Random r=new Random(11);List<int[][]> train=new ArrayList<>();
        for(int i=0;i<300;i++){double phi=i%2==0?3:100;train.add(gene(r,6,phi,phi,300));}
        ModeratedDmBootstrap.Prior prior=ModeratedDmBootstrap.train(train,labels(6));
        for(int c=0;c<2;c++){
            assertTrue(ModeratedDmBootstrap.priorMass(prior,c,1.8,5)>0.3,"mass near phi=3");
            assertTrue(ModeratedDmBootstrap.priorMass(prior,c,55,180)>0.3,"mass near phi=100");
            assertTrue(ModeratedDmBootstrap.priorMass(prior,c,8,35)<0.15,"little mass between the components");
        }
    }
    @Test void posteriorNarrowsWithReplicatesAndDepth(){
        ModeratedDmBootstrap.Prior flat=new ModeratedDmBootstrap.Prior(1/21.0,1/21.0);
        double sd2=0,sd6=0,sdShallow=0,sdDeep=0;Random r=new Random(5);
        for(int k=0;k<50;k++){
            sd2+=ModeratedDmBootstrap.posteriorLogPhi(gene(r,2,10,10,300),labels(2),flat)[0][1];
            sd6+=ModeratedDmBootstrap.posteriorLogPhi(gene(r,6,10,10,300),labels(6),flat)[0][1];
            sdShallow+=ModeratedDmBootstrap.posteriorLogPhi(gene(r,4,30,30,40),labels(4),flat)[0][1];
            sdDeep+=ModeratedDmBootstrap.posteriorLogPhi(gene(r,4,30,30,2000),labels(4),flat)[0][1];
        }
        assertTrue(sd6<sd2,"more replicates: "+sd6/50+" vs "+sd2/50);
        assertTrue(sdDeep<sdShallow,"more depth: "+sdDeep/50+" vs "+sdShallow/50);
    }
    @Test void adjustedLikelihoodRecoversPrecisionWithFewReplicates(){
        // Median posterior-mean precision under a broad prior, 3 replicates, true phi 10: within a factor 1.6 of truth.
        ModeratedDmBootstrap.Prior wide=new ModeratedDmBootstrap.Prior(1/21.0,1/21.0);
        Random r=new Random(9);double[] est=new double[400];
        for(int k=0;k<est.length;k++)est[k]=ModeratedDmBootstrap.posteriorLogPhi(gene(r,3,10,10,500),labels(3),wide)[0][0];
        Arrays.sort(est);double median=Math.exp(est[est.length/2]);
        assertTrue(median>10/1.6&&median<10*1.6,"median posterior precision "+median);
    }
    @Test void fixedPrecisionPriorPinsThePrecision(){
        double[] phi=ModeratedDmBootstrap.precision(x,g,ModeratedDmBootstrap.fixedPrecision(10,40));
        assertEquals(10,phi[0],10*0.13);assertEquals(40,phi[1],40*0.13);
    }
}
