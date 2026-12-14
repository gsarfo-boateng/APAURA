package org.apaura.audit;

import org.apaura.stats.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import java.util.Arrays;

class StatisticalClosureRegressionTest {
    @Test void exactCompleteSwitchTwoVsTwo(){
        int[][] x={{100,0},{120,0},{0,90},{0,140}};
        double phi=ExchangeableDm.pooledPrecision(x);
        ExchangeableDm.Result r=ExchangeableDm.test(x,new int[]{0,0,1,1},phi,4);
        assertEquals(6,r.allocations);assertEquals(2,r.extreme);assertEquals(1.0/3,r.p,1e-12);
    }
    @Test void exactCompleteSwitchThreeVsThree(){
        int[][] x={{100,0},{100,0},{100,0},{0,100},{0,100},{0,100}};
        ExchangeableDm.Result r=ExchangeableDm.test(x,new int[]{0,0,0,1,1,1},20,4);
        assertEquals(20,r.allocations);assertEquals(.1,r.p,1e-12);
    }
    @Test void labelReversalAndSeedInvariantForExact(){
        int[][] x={{30,10,5},{20,15,10},{10,30,5},{5,40,5}};
        double phi=ExchangeableDm.pooledPrecision(x);
        assertEquals(ExchangeableDm.test(x,new int[]{0,0,1,1},phi,1).p,
                ExchangeableDm.test(x,new int[]{1,1,0,0},phi,99).p,0);
    }
    @Test void missingSampleNotSilentlyDropped(){
        ExchangeableDm.Result r=ExchangeableDm.test(new int[][]{{4,1},{0,0},{2,4},{1,4}},new int[]{0,0,1,1},20,2);
        assertTrue(Double.isNaN(r.p));assertEquals("missing_sample_evidence",r.status);
    }
    @Test void identicalRowsAreTied(){
        assertEquals(1,ExchangeableDm.test(new int[][]{{5,5},{5,5},{5,5},{5,5}},new int[]{0,0,1,1},20,4).p,1e-12);
    }
    @Test void unusedFeatureDoesNotChangeResult(){
        int[] g={0,0,1,1};
        assertEquals(ExchangeableDm.test(new int[][]{{3,8},{4,7},{8,3},{7,4}},g,20,2).p,
                ExchangeableDm.test(new int[][]{{3,8,0},{4,7,0},{8,3,0},{7,4,0}},g,20,2).p,0);
    }
    @Test void logChiSquareRetainsExtremeTail(){
        assertEquals(-1000,DirichletMultinomial.logChiSquareSurvival(2000,2),1e-10);
        assertEquals(-2000,DirichletMultinomial.logChiSquareSurvival(4000,2),1e-10);
    }
    @Test void logBhRetainsExtremeRankingAndNaN(){
        double[] q=MultipleTesting.bhLog(new double[]{-2000,-1000,Double.NaN,Math.log(.01)});
        assertEquals(-2000+Math.log(3),q[0],1e-10);
        assertEquals(-1000+Math.log(1.5),q[1],1e-10);
        assertTrue(Double.isNaN(q[2]));assertEquals(Math.log(.01),q[3],1e-10);
    }
    @Test void byAdjustsSeparateValidFamily(){
        double[] q=MultipleTesting.by(new double[]{.01,.04,Double.NaN});
        assertEquals(.03,q[0],1e-10);assertEquals(.06,q[1],1e-10);assertTrue(Double.isNaN(q[2]));
    }
    @Test void exactAllocationRanksAreSuperUniform(){
        int[][] x={{30,4},{25,9},{8,26},{4,30},{18,16},{12,22}};
        double phi=ExchangeableDm.pooledPrecision(x);double[] p=new double[20];int j=0;
        for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int c=b+1;c<6;c++){
            int[] g={1,1,1,1,1,1};g[a]=g[b]=g[c]=0;p[j++]=ExchangeableDm.test(x,g,phi,5).p;
        }
        Arrays.sort(p);for(int i=0;i<p.length;i++)assertTrue(p[i]+1e-12>=(i+1)/20.0);
    }
}
