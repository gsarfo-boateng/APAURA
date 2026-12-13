package org.apaura.audit;

import org.apaura.stats.DirichletMultinomial;
import org.apaura.stats.ModeratedDirichletMultinomial;
import org.junit.jupiter.api.Test;
import java.util.Arrays;
import java.util.Collections;
import static org.junit.jupiter.api.Assertions.*;

class Phase2ADmRegressionTest {
    private static final int[] G = {0,0,0,1,1,1};
    private static final double PRECISION = 20.0;
    private static final int[][] SWITCH = {
        {100,0},{100,0},{100,0},{0,100},{0,100},{0,100}
    };
    private static final int[][] INTERIOR = {
        {80,20},{65,35},{90,10},{20,80},{35,65},{10,90}
    };
    private static ModeratedDirichletMultinomial.Event event(String id,int[][] x) {
        return new ModeratedDirichletMultinomial.Event(id,x,G);
    }
    @Test void oneActiveGroupIsValidBoundaryFit() {
        DirichletMultinomial.FitResult fit = DirichletMultinomial.fitOneGroup(
            new int[][]{{0,100,0},{0,120,0},{0,0,0}}, PRECISION);
        assertTrue(fit.converged);
        assertArrayEquals(new double[]{0,1,0},fit.proportions,0.0);
        assertEquals(0.0,fit.logLikelihood,0.0);
    }
    @Test void boundaryLikelihoodMatchesFit() {
        assertEquals(0.0, DirichletMultinomial.logLikelihood(
            new int[][]{{100,0},{200,0}},new double[]{1,0},PRECISION),1e-10);
        double reduced = DirichletMultinomial.logLikelihood(
            INTERIOR,new double[]{0.4,0.6},PRECISION);
        double padded = DirichletMultinomial.logLikelihood(
            new int[][]{{80,20,0},{65,35,0},{90,10,0},{20,80,0},{35,65,0},{10,90,0}},
            new double[]{0.4,0.6,0},PRECISION);
        assertEquals(reduced,padded,1e-10);
    }
    @Test void impossibleBoundaryHasZeroProbability() {
        assertEquals(Double.NEGATIVE_INFINITY,DirichletMultinomial.logLikelihood(
            new int[][]{{99,1}},new double[]{1,0},PRECISION));
    }
    @Test void fixedPrecisionCompleteSwitchMatchesIndependentOracle() {
        // Symmetric null MLE (0.5,0.5); full MLE at opposite simplex vertices.
        // Reference: 6*(lgamma(20)-lgamma(120)+lgamma(110)-lgamma(10)).
        DirichletMultinomial.TestResult r=DirichletMultinomial.testTwoGroup(SWITCH,G,PRECISION);
        assertTrue(r.converged);
        assertEquals(1,r.degreesOfFreedom);
        assertEquals(-125.18726022139907,r.nullLogLikelihood,1e-7);
        assertEquals(0.0,r.fullLogLikelihood,1e-10);
        assertEquals(250.37452044279814,r.likelihoodRatio,1e-7);
        assertEquals(2.151746405318406e-56,r.pvalue,2.2e-61);
    }
    @Test void inactiveColumnsAndExcludedGroupDoNotChangeTest() {
        DirichletMultinomial.TestResult a=DirichletMultinomial.testTwoGroup(INTERIOR,G,PRECISION);
        DirichletMultinomial.TestResult b=DirichletMultinomial.testTwoGroup(
            new int[][]{{80,20,0,0},{65,35,0,0},{90,10,0,0},
                {20,80,0,0},{35,65,0,0},{10,90,0,0},{0,0,0,500}},
            new int[]{0,0,0,1,1,1,-1},PRECISION);
        assertTrue(a.converged && b.converged);
        assertEquals(1,b.degreesOfFreedom);
        assertEquals(a.likelihoodRatio,b.likelihoodRatio,1e-9);
        assertEquals(a.pvalue,b.pvalue,1e-12);
    }
    @Test void sameSinglePasInBothGroupsIsUntestable() {
        DirichletMultinomial.TestResult r=DirichletMultinomial.testTwoGroup(
            new int[][]{{100,0},{120,0},{90,0},{100,0},{110,0},{130,0}},G,PRECISION);
        assertFalse(r.converged);
        assertEquals(0,r.degreesOfFreedom);
        assertTrue(Double.isNaN(r.pvalue));
    }
    @Test void oneBoundaryGroupSupportsModeratedAndCommonFits() {
        ModeratedDirichletMultinomial.Event e=event("partial",new int[][]{
            {100,0},{100,0},{100,0},{55,45},{45,55},{60,40}});
        for (ModeratedDirichletMultinomial.BatchResult batch: Arrays.asList(
                ModeratedDirichletMultinomial.test(Arrays.asList(event("interior",INTERIOR),e)),
                ModeratedDirichletMultinomial.testCommonPrecision(Arrays.asList(event("interior",INTERIOR),e)))) {
            ModeratedDirichletMultinomial.Result r=batch.get("partial");
            assertNotNull(r);
            assertTrue(r.converged && Double.isFinite(r.pvalue));
            assertEquals(1,r.degreesOfFreedom);
            assertTrue(r.likelihoodRatio>0);
        }
    }
    @Test void completeSwitchBorrowsPrecisionWithoutTrainingOnFlatProfile() {
        ModeratedDirichletMultinomial.Event informative=event("interior",INTERIOR);
        ModeratedDirichletMultinomial.Event flat=event("switch",SWITCH);
        ModeratedDirichletMultinomial.BatchResult base=ModeratedDirichletMultinomial.test(Collections.singletonList(informative));
        for (ModeratedDirichletMultinomial.BatchResult batch: Arrays.asList(
                ModeratedDirichletMultinomial.test(Arrays.asList(informative,flat)),
                ModeratedDirichletMultinomial.testCommonPrecision(Arrays.asList(informative,flat)))) {
            ModeratedDirichletMultinomial.Result r=batch.get("switch");
            assertNotNull(r);
            assertTrue(r.converged && Double.isFinite(r.pvalue));
            assertEquals(base.commonPrecision,batch.commonPrecision,0.0);
            assertEquals(batch.commonPrecision,r.precision,0.0);
            assertEquals(1,r.degreesOfFreedom);
            DirichletMultinomial.TestResult fixed=DirichletMultinomial.testTwoGroup(SWITCH,G,r.precision);
            assertEquals(fixed.likelihoodRatio,r.likelihoodRatio,1e-9);
        }
        ModeratedDirichletMultinomial.BatchResult moderated=ModeratedDirichletMultinomial.test(Arrays.asList(informative,flat));
        assertEquals(base.get("interior").precision,moderated.get("interior").precision,0.0);
    }
    @Test void noInformativeEventDoesNotInventPrecision() {
        for (ModeratedDirichletMultinomial.BatchResult batch: Arrays.asList(
                ModeratedDirichletMultinomial.test(Collections.singletonList(event("switch",SWITCH))),
                ModeratedDirichletMultinomial.testCommonPrecision(Collections.singletonList(event("switch",SWITCH))))) {
            assertTrue(Double.isNaN(batch.commonPrecision));
            ModeratedDirichletMultinomial.Result r=batch.get("switch");
            assertNotNull(r);
            assertFalse(r.converged);
            assertTrue(Double.isNaN(r.precision) && Double.isNaN(r.pvalue));
            assertEquals(1,r.degreesOfFreedom);
        }
    }
    @Test void positiveControlIdenticalGroupsHaveNullLrt() {
        DirichletMultinomial.TestResult r=DirichletMultinomial.testTwoGroup(
            new int[][]{{80,20},{65,35},{90,10},{80,20},{65,35},{90,10}},G,PRECISION);
        assertTrue(r.converged);
        assertEquals(1,r.degreesOfFreedom);
        assertEquals(0.0,r.likelihoodRatio,1e-8);
    }
    @Test void positiveControlEmptyGroupCannotBeFitted() {
        DirichletMultinomial.FitResult fit=DirichletMultinomial.fitOneGroup(new int[][]{{0,0},{0,0}},PRECISION);
        assertFalse(fit.converged);
        assertTrue(Double.isNaN(fit.logLikelihood));
    }
}
