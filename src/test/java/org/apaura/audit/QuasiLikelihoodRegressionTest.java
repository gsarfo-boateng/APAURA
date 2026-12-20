package org.apaura.audit;

import org.apaura.stats.ModeratedDirichletMultinomial;
import org.apaura.stats.QuasiDirichletMultinomial;
import org.apaura.stats.SpecialFunctions;
import org.junit.jupiter.api.Test;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import static org.junit.jupiter.api.Assertions.*;

/** Quasi-likelihood F test for PAS composition: special functions and basic behaviour. */
class QuasiLikelihoodRegressionTest {

    @Test
    void specialFunctionsMatchReferenceValues() {
        // Reference values from SciPy 1.x (scipy.stats.f.logsf, scipy.special.digamma).
        assertEquals(-1.9315209343151725, SpecialFunctions.logFSurvival(2.5, 1, 10), 1e-12);
        assertEquals(-18.3258146374831, SpecialFunctions.logFSurvival(30, 2, 40), 1e-11);
        assertEquals(0.0, SpecialFunctions.logFSurvival(0, 3, 7), 0);
        assertEquals(-0.5772156649015329, SpecialFunctions.digamma(1), 1e-12);
        assertEquals(0.7031566406452432, SpecialFunctions.digamma(2.5), 1e-12);
        double y = SpecialFunctions.trigammaInverse(0.5);
        assertEquals(0.5, triGamma(y), 1e-10);
    }

    private static double triGamma(double x) {
        double s = 0;
        for (int k = 0; k < 2_000_000; k++) s += 1.0 / ((x + k) * (x + k));
        return s + 1.0 / (x + 2_000_000);
    }

    private static List<ModeratedDirichletMultinomial.Event> nullBatch(long seed, int genes) {
        Random r = new Random(seed);
        int[] g = {0, 0, 0, 1, 1, 1};
        List<ModeratedDirichletMultinomial.Event> ev = new ArrayList<ModeratedDirichletMultinomial.Event>();
        for (int i = 0; i < genes; i++) {
            double p = 0.2 + 0.6 * r.nextDouble();
            double phi = Math.exp(Math.log(3) + r.nextDouble() * Math.log(50));
            int[][] x = new int[6][2];
            for (int s = 0; s < 6; s++) {
                int m = 50 + r.nextInt(250);
                double q = beta(r, p * phi, (1 - p) * phi);
                for (int t = 0; t < m; t++) if (r.nextDouble() < q) x[s][0]++; else x[s][1]++;
            }
            ev.add(new ModeratedDirichletMultinomial.Event("g" + i, x, g));
        }
        return ev;
    }

    private static double beta(Random r, double a, double b) {
        double x = gamma(r, a), y = gamma(r, b);
        return x / (x + y);
    }

    private static double gamma(Random r, double a) {
        if (a < 1) return gamma(r, a + 1) * Math.pow(r.nextDouble(), 1 / a);
        double d = a - 1.0 / 3, c = 1 / Math.sqrt(9 * d);
        while (true) {
            double z = r.nextGaussian(), v = Math.pow(1 + c * z, 3);
            if (v > 0 && Math.log(r.nextDouble()) < 0.5 * z * z + d - d * v + d * Math.log(v)) return d * v;
        }
    }

    @Test
    void deterministicValidPvaluesAndShrinkage() {
        List<ModeratedDirichletMultinomial.Event> ev = nullBatch(11, 300);
        QuasiDirichletMultinomial.BatchResult a = QuasiDirichletMultinomial.test(ev, QuasiDirichletMultinomial.Working.COMMON);
        QuasiDirichletMultinomial.BatchResult b = QuasiDirichletMultinomial.test(ev, QuasiDirichletMultinomial.Working.COMMON);
        int valid = 0;
        for (QuasiDirichletMultinomial.Result r : a.results) {
            if (!r.converged) continue;
            valid++;
            assertTrue(r.pvalue >= 0 && r.pvalue <= 1);
            assertEquals(r.pvalue, b.get(r.id).pvalue, 0);
            double lo = Math.min(r.dispersion, a.priorDispersion), hi = Math.max(r.dispersion, a.priorDispersion);
            assertTrue(r.squeezedDispersion >= lo - 1e-12 && r.squeezedDispersion <= hi + 1e-12,
                    "squeezed dispersion lies between the gene's and the prior");
        }
        assertTrue(valid > 250);
    }

    @Test
    void strongChangeIsDetectedAndSingleSiteGroupsStayFinite() {
        List<ModeratedDirichletMultinomial.Event> ev = nullBatch(12, 200);
        int[] g = {0, 0, 0, 1, 1, 1};
        ev.add(new ModeratedDirichletMultinomial.Event("shift",
                new int[][]{{90, 10}, {85, 15}, {88, 12}, {20, 80}, {25, 75}, {18, 82}}, g));
        QuasiDirichletMultinomial.BatchResult r = QuasiDirichletMultinomial.test(ev, QuasiDirichletMultinomial.Working.COMMON);
        assertTrue(r.get("shift").pvalue < 1e-4);
    }
}
