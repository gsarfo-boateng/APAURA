package org.apaura.audit;
import org.apaura.stats.MultipleTesting;
import org.apaura.stats.DirichletMultinomial;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
class FinalStatisticsRegressionTest {
    @Test void missingPDoesNotPoisonBH(){
        double[] q=MultipleTesting.bh(new double[]{0.01,Double.NaN,0.04,0.03});
        assertEquals(0.03,q[0],1e-12);assertTrue(Double.isNaN(q[1]));
        assertEquals(0.04,q[2],1e-12);assertEquals(0.04,q[3],1e-12);
    }
    @Test void rejectsInvalidP(){assertThrows(IllegalArgumentException.class,()->MultipleTesting.bh(new double[]{0.1,-0.01}));}
    @Test void rejectsInfiniteP(){assertThrows(IllegalArgumentException.class,()->MultipleTesting.bh(new double[]{Double.POSITIVE_INFINITY}));}
    @Test void emptyAndAllMissing(){assertEquals(0,MultipleTesting.bh(new double[0]).length);assertTrue(Double.isNaN(MultipleTesting.bh(new double[]{Double.NaN})[0]));}
    @Test void finiteFamilyUnchanged(){assertArrayEquals(new double[]{0.03,0.04,0.04},MultipleTesting.bh(new double[]{0.01,0.03,0.04}),1e-12);}
    @Test void singleSampleUsesLikelihoodOptimum(){
        int[][] x={{2,18}}; double phi=5;
        DirichletMultinomial.FitResult f=DirichletMultinomial.fitOneGroup(x,phi);
        double grid=Double.NEGATIVE_INFINITY;
        for(int i=1;i<10000;i++){double p=i/10000.0;grid=Math.max(grid,DirichletMultinomial.logLikelihood(x,new double[]{p,1-p},phi));}
        assertTrue(Double.isFinite(f.logLikelihood));assertTrue(f.logLikelihood>=grid-1e-7,"fit="+f.logLikelihood+" grid="+grid);
    }
}
