package org.apaura.audit;
import org.apaura.stats.*;
import org.junit.jupiter.api.Test;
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
        ModeratedDmBootstrap.Result a=ModeratedDmBootstrap.test(x,g,bins,prior,99,42),b=ModeratedDmBootstrap.test(x,g,bins,prior,99,42);
        assertTrue(Double.isFinite(a.p));assertEquals(a.p,b.p,0);assertTrue(a.p>=.01);
        assertTrue(Double.isNaN(ModeratedDmBootstrap.test(new int[][]{{0,0},{1,1},{3,4},{4,1}},g,bins,prior,99,42).p));
    }
    @Test void sharedParentPrecisionAndCompleteSwitch(){
        int[][] y={{30,30,40},{40,30,30},{20,50,30},{30,50,20}};
        double[] phi=ModeratedDmBootstrap.precision(y,g,prior);
        for(int[][] bins:new int[][][]{{{0},{1,2}},{{0},{1}},{{0,1},{2}}}){
            ModeratedDmBootstrap.Result r=ModeratedDmBootstrap.test(y,g,bins,prior,99,43);
            assertTrue(Double.isFinite(r.p));assertEquals(phi[0],r.phi0,0);assertEquals(phi[1],r.phi1,0);
        }
        assertTrue(Double.isFinite(ModeratedDmBootstrap.test(new int[][]{{100,0},{100,0},{0,100},{0,100}},g,new int[][]{{0},{1}},prior,99,42).p));
    }
}
