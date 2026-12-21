package org.apaura.stats;

import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Quasi-likelihood F test for two-condition PAS composition.
 *
 * <p>Each gene is fitted with a Dirichlet-multinomial at a working precision
 * (the moderated genewise precision, or the batch common precision). The
 * likelihood-ratio statistic is divided by a quasi-dispersion: the gene's
 * Pearson dispersion under the full model, shrunk across genes by empirical
 * Bayes (scaled-F prior, as in limma's squeezeVar). The p-value is read from
 * F(K - 1, d0 + d), so uncertainty in the dispersion is carried into the
 * reference distribution instead of being treated as known.</p>
 */
public final class QuasiDirichletMultinomial {
    private QuasiDirichletMultinomial() {
    }

    /** Which precision the working DM model uses. */
    public enum Working { MODERATED, COMMON, COMMON_WELCH }

    public static final class Result {
        public final String id;
        public final double precision;
        public final double likelihoodRatio;
        public final int df1;
        public final double residualDf;
        public final double dispersion;
        public final double squeezedDispersion;
        public final double priorDf;
        public final double fStatistic;
        public final double pvalue;
        public final double logPvalue;
        public final boolean converged;

        Result(String id, double precision, double lr, int df1, double residualDf, double dispersion,
               double squeezed, double priorDf, double f, double logP, boolean converged) {
            this.id = id;
            this.precision = precision;
            this.likelihoodRatio = lr;
            this.df1 = df1;
            this.residualDf = residualDf;
            this.dispersion = dispersion;
            this.squeezedDispersion = squeezed;
            this.priorDf = priorDf;
            this.fStatistic = f;
            this.logPvalue = logP;
            this.pvalue = Double.isFinite(logP) ? Math.exp(logP) : Double.NaN;
            this.converged = converged;
        }
    }

    public static final class BatchResult {
        public final double priorDf;
        public final double priorDispersion;
        public final List<Result> results;
        private final Map<String, Result> byId = new LinkedHashMap<String, Result>();

        BatchResult(double priorDf, double priorDispersion, List<Result> results) {
            this.priorDf = priorDf;
            this.priorDispersion = priorDispersion;
            this.results = Collections.unmodifiableList(results);
            for (Result r : results) byId.put(r.id, r);
        }

        public Result get(String id) {
            return byId.get(id);
        }
    }

    public static BatchResult test(List<ModeratedDirichletMultinomial.Event> events) {
        return test(events, Working.MODERATED);
    }

    public static BatchResult test(List<ModeratedDirichletMultinomial.Event> events, Working working) {
        List<Result> out = new ArrayList<Result>();
        if (events == null || events.isEmpty()) return new BatchResult(Double.NaN, Double.NaN, out);
        ModeratedDirichletMultinomial.BatchResult moderated = ModeratedDirichletMultinomial.test(events);
        double common = moderated.commonPrecision;

        int n = events.size();
        String[] id = new String[n];
        double[] phi = new double[n], lr = new double[n], s2 = new double[n], d = new double[n];
        double[] s2a = new double[n], s2b = new double[n], da = new double[n], db = new double[n], wa = new double[n], wb = new double[n];
        int[] df1 = new int[n];
        boolean[] ok = new boolean[n];
        for (int g = 0; g < n; g++) {
            ModeratedDirichletMultinomial.Event e = events.get(g);
            id[g] = e.id;
            ModeratedDirichletMultinomial.Result m = moderated.get(e.id);
            double precision = working != Working.MODERATED ? common : (m == null ? Double.NaN : m.precision);
            phi[g] = precision;
            if (m == null || !m.converged || !(precision > 0) || !Double.isFinite(precision)) continue;
            Fit fit = fit(e.counts, e.groups, precision);
            if (fit == null) continue;
            lr[g] = fit.lr;
            df1[g] = fit.df1;
            s2[g] = fit.pearson / fit.residualDf;
            d[g] = fit.residualDf;
            s2a[g] = fit.pearsonGroup[0] / fit.dfGroup[0]; s2b[g] = fit.pearsonGroup[1] / fit.dfGroup[1];
            da[g] = fit.dfGroup[0]; db[g] = fit.dfGroup[1]; wa[g] = fit.weight[0]; wb[g] = fit.weight[1];
            // A zero Pearson dispersion (replicates fit exactly, e.g. a complete switch or
            // identical samples) is still tested; it is floored only for prior estimation.
            ok[g] = Double.isFinite(lr[g]) && Double.isFinite(s2[g]) && s2[g] >= 0 && d[g] > 0;
        }

        if (working == Working.COMMON_WELCH) return welch(events, phi, lr, df1, s2a, s2b, da, db, wa, wb, ok, out, id);
        double[] prior = fitScaledF(s2, d, ok);
        double d0 = prior[0], s0 = prior[1];
        for (int g = 0; g < n; g++) {
            if (!ok[g]) {
                out.add(new Result(id[g], phi[g], Double.NaN, df1[g], d[g], Double.NaN, Double.NaN, d0, Double.NaN, Double.NaN, false));
                continue;
            }
            double post, df2;
            if (Double.isInfinite(d0)) { post = s0; df2 = Double.POSITIVE_INFINITY; }
            else { post = (d0 * s0 + d[g] * s2[g]) / (d0 + d[g]); df2 = d0 + d[g]; }
            double f = lr[g] / df1[g] / post;
            double logP = Double.isInfinite(df2)
                    ? DirichletMultinomial.logChiSquareSurvival(f * df1[g], df1[g])
                    : SpecialFunctions.logFSurvival(f, df1[g], df2);
            out.add(new Result(id[g], phi[g], lr[g], df1[g], d[g], s2[g], post, d0, f, logP, Double.isFinite(logP)));
        }
        return new BatchResult(d0, s0, out);
    }

    static final class Fit {
        final double lr, pearson, residualDf;
        final int df1;
        final double[] pearsonGroup = new double[2], dfGroup = new double[2], weight = new double[2];

        Fit(double lr, double pearson, double residualDf, int df1) {
            this.lr = lr;
            this.pearson = pearson;
            this.residualDf = residualDf;
            this.df1 = df1;
        }
    }

    /** Group-specific quasi-dispersions combined Welch-style, with Satterthwaite residual df. */
    private static BatchResult welch(List<ModeratedDirichletMultinomial.Event> events, double[] phi, double[] lr, int[] df1,
                                     double[] s2a, double[] s2b, double[] da, double[] db, double[] wa, double[] wb,
                                     boolean[] ok, List<Result> out, String[] id) {
        int n = phi.length;
        double[] all = new double[2 * n], dall = new double[2 * n];
        boolean[] okAll = new boolean[2 * n];
        for (int g = 0; g < n; g++) {
            all[2 * g] = s2a[g]; dall[2 * g] = da[g]; okAll[2 * g] = ok[g] && s2a[g] > 0 && da[g] > 0;
            all[2 * g + 1] = s2b[g]; dall[2 * g + 1] = db[g]; okAll[2 * g + 1] = ok[g] && s2b[g] > 0 && db[g] > 0;
        }
        double[] prior = fitScaledF(all, dall, okAll);
        double d0 = prior[0], s0 = prior[1];
        for (int g = 0; g < n; g++) {
            if (!okAll[2 * g] || !okAll[2 * g + 1]) {
                out.add(new Result(id[g], phi[g], Double.NaN, df1[g], Double.NaN, Double.NaN, Double.NaN, d0, Double.NaN, Double.NaN, false));
                continue;
            }
            double pa = Double.isInfinite(d0) ? s0 : (d0 * s0 + da[g] * s2a[g]) / (d0 + da[g]);
            double pb = Double.isInfinite(d0) ? s0 : (d0 * s0 + db[g] * s2b[g]) / (d0 + db[g]);
            double na = Double.isInfinite(d0) ? Double.POSITIVE_INFINITY : d0 + da[g];
            double nb = Double.isInfinite(d0) ? Double.POSITIVE_INFINITY : d0 + db[g];
            double ua = pa / wa[g], ub = pb / wb[g];
            double scale = (ua + ub) / (1 / wa[g] + 1 / wb[g]);
            double df2 = (ua + ub) * (ua + ub) / (ua * ua / na + ub * ub / nb);
            double f = lr[g] / df1[g] / scale;
            double logP = Double.isInfinite(df2) ? DirichletMultinomial.logChiSquareSurvival(f * df1[g], df1[g])
                    : SpecialFunctions.logFSurvival(f, df1[g], df2);
            out.add(new Result(id[g], phi[g], lr[g], df1[g], df2, Double.NaN, scale, d0, f, logP, Double.isFinite(logP)));
        }
        return new BatchResult(d0, s0, out);
    }

    /** LR at fixed precision and the Pearson statistic of the full model. */
    static Fit fit(int[][] counts, int[] groups, double precision) {
        DirichletMultinomial.TestResult t = DirichletMultinomial.testTwoGroup(counts, groups, precision);
        if (!Double.isFinite(t.likelihoodRatio) || t.degreesOfFreedom < 1) return null;
        int k = counts[0].length, used = 0;
        double pearson = 0;
        double[] pg = new double[2], ng = new double[2], wg = new double[2];
        for (int grp = 0; grp < 2; grp++) {
            List<int[]> rows = new ArrayList<int[]>();
            for (int i = 0; i < counts.length; i++) {
                if (groups[i] != grp) continue;
                int m = 0;
                for (int v : counts[i]) m += v;
                if (m > 0) rows.add(counts[i]);
            }
            if (rows.isEmpty()) return null;
            used += rows.size();
            ng[grp] = rows.size();
            DirichletMultinomial.FitResult f = DirichletMultinomial.fitOneGroup(rows.toArray(new int[0][]), precision);
            if (!Double.isFinite(f.logLikelihood)) return null;
            for (int[] row : rows) {
                int m = 0;
                for (int v : row) m += v;
                double inflate = (m + precision) / (1.0 + precision);
                wg[grp] += m / inflate;
                for (int j = 0; j < k; j++) {
                    double p = f.proportions[j];
                    if (!(p > 0)) continue;
                    double mu = m * p;
                    double term = (row[j] - mu) * (row[j] - mu) / (mu * inflate);
                    pearson += term;
                    pg[grp] += term;
                }
            }
        }
        double residualDf = (double) (used - 2) * t.degreesOfFreedom;
        if (!(residualDf > 0)) return null;
        Fit out = new Fit(t.likelihoodRatio, pearson, residualDf, t.degreesOfFreedom);
        for (int grp = 0; grp < 2; grp++) {
            out.pearsonGroup[grp] = pg[grp];
            out.dfGroup[grp] = (ng[grp] - 1) * t.degreesOfFreedom;
            out.weight[grp] = wg[grp];
        }
        return out;
    }

    /** Scaled-F prior for dispersions (limma fitFDist moment method); returns {d0, s0^2}. */
    static double[] fitScaledF(double[] s2In, double[] d, boolean[] ok) {
        // Zero dispersions (exact fits) are tested but carry no information about the
        // spread of dispersions, so they are left out of the prior estimate.
        double[] s2 = s2In;
        boolean[] use = new boolean[s2In.length];
        for (int i = 0; i < s2In.length; i++) use[i] = ok[i] && s2In[i] > 0;
        ok = use;
        int m = 0;
        double sumE = 0;
        double[] e = new double[s2.length];
        double meanTri = 0;
        for (int i = 0; i < s2.length; i++) {
            if (!ok[i]) continue;
            e[i] = Math.log(s2[i]) - SpecialFunctions.digamma(d[i] / 2) + Math.log(d[i] / 2);
            sumE += e[i];
            meanTri += ModeratedDirichletMultinomial.trigamma(d[i] / 2);
            m++;
        }
        if (m < 3) return new double[]{Double.POSITIVE_INFINITY, 1.0};
        double eBar = sumE / m;
        meanTri /= m;
        double var = 0;
        for (int i = 0; i < s2.length; i++) if (ok[i]) var += (e[i] - eBar) * (e[i] - eBar);
        var /= (m - 1);
        double excess = var - meanTri;
        if (!(excess > 0)) return new double[]{Double.POSITIVE_INFINITY, Math.exp(eBar)};
        double d0 = 2 * SpecialFunctions.trigammaInverse(excess);
        double s0 = Math.exp(eBar + SpecialFunctions.digamma(d0 / 2) - Math.log(d0 / 2));
        return new double[]{d0, s0};
    }
}
