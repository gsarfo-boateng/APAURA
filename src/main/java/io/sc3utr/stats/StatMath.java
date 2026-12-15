// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.stats;

import java.util.*;

/** Numerical/statistical utilities implemented with no external dependencies. */
public final class StatMath {
    private StatMath() {}

    private static final double[] LANCZOS = {
            0.99999999999980993,
            676.5203681218851,
            -1259.1392167224028,
            771.32342877765313,
            -176.61502916214059,
            12.507343278686905,
            -0.13857109526572012,
            9.9843695780195716e-6,
            1.5056327351493116e-7
    };

    public static double mean(List<Double> x) {
        return x.stream().mapToDouble(Double::doubleValue).average().orElse(Double.NaN);
    }

    public static double sampleVariance(List<Double> x) {
        if (x.size() < 2) return Double.NaN;
        double m = mean(x);
        double ss = 0.0;
        for (double v : x) ss += (v - m) * (v - m);
        return ss / (x.size() - 1.0);
    }

    public static double welchTTestTwoSided(List<Double> a, List<Double> b) {
        if (a.size() < 2 || b.size() < 2) return Double.NaN;
        double ma = mean(a), mb = mean(b);
        double va = sampleVariance(a), vb = sampleVariance(b);
        double na = a.size(), nb = b.size();
        double se2 = va / na + vb / nb;
        if (se2 <= 0.0) return ma == mb ? 1.0 : 0.0;
        double t = Math.abs(ma - mb) / Math.sqrt(se2);
        double numerator = se2 * se2;
        double denominator = (va * va) / (na * na * (na - 1.0)) + (vb * vb) / (nb * nb * (nb - 1.0));
        if (denominator <= 0.0) return Double.NaN;
        double df = numerator / denominator;
        double x = df / (df + t * t);
        return clamp01(regularizedBeta(x, df / 2.0, 0.5));
    }

    public static double fisherExactTwoSided(long a, long b, long c, long d) {
        long row1 = a + b;
        long row2 = c + d;
        long col1 = a + c;
        long n = row1 + row2;
        long min = Math.max(0L, col1 - row2);
        long max = Math.min(row1, col1);
        double logObs = logHypergeom(a, row1, col1, n);
        double p = 0.0;
        for (long x = min; x <= max; x++) {
            double lp = logHypergeom(x, row1, col1, n);
            if (lp <= logObs + 1e-12) p += Math.exp(lp);
        }
        return clamp01(p);
    }

    private static double logHypergeom(long x, long row1, long col1, long n) {
        return logChoose(col1, x) + logChoose(n - col1, row1 - x) - logChoose(n, row1);
    }

    private static double logChoose(long n, long k) {
        if (k < 0 || k > n) return Double.NEGATIVE_INFINITY;
        return logGamma(n + 1.0) - logGamma(k + 1.0) - logGamma(n - k + 1.0);
    }

    /** Pearson chi-square p-value for a 2 x K table. */
    public static double chiSquare2xK(long[] control, long[] treated) {
        if (control.length != treated.length || control.length < 2) return Double.NaN;
        int k = control.length;
        double r1 = 0, r2 = 0;
        long[] col = new long[k];
        for (int i = 0; i < k; i++) {
            r1 += control[i];
            r2 += treated[i];
            col[i] = control[i] + treated[i];
        }
        double total = r1 + r2;
        if (total <= 0 || r1 <= 0 || r2 <= 0) return Double.NaN;
        double chi2 = 0.0;
        int nonzeroCols = 0;
        for (int i = 0; i < k; i++) {
            if (col[i] == 0) continue;
            nonzeroCols++;
            double e1 = r1 * col[i] / total;
            double e2 = r2 * col[i] / total;
            if (e1 > 0) chi2 += square(control[i] - e1) / e1;
            if (e2 > 0) chi2 += square(treated[i] - e2) / e2;
        }
        int df = nonzeroCols - 1;
        if (df <= 0) return Double.NaN;
        return clamp01(regularizedGammaQ(df / 2.0, chi2 / 2.0));
    }

    private static double square(double x) { return x * x; }

    public static Map<String, Double> benjaminiHochberg(Map<String, Double> pvalues) {
        List<Map.Entry<String, Double>> valid = new ArrayList<Map.Entry<String, Double>>();
        for (Map.Entry<String, Double> e : pvalues.entrySet()) {
            if (e.getValue() != null && Double.isFinite(e.getValue())) valid.add(e);
        }
        Collections.sort(valid, new Comparator<Map.Entry<String, Double>>() {
            public int compare(Map.Entry<String, Double> a, Map.Entry<String, Double> b) {
                return Double.compare(a.getValue(), b.getValue());
            }
        });
        int m = valid.size();
        Map<String, Double> out = new HashMap<>();
        double next = 1.0;
        for (int i = m - 1; i >= 0; i--) {
            double raw = valid.get(i).getValue() * m / (i + 1.0);
            next = Math.min(next, raw);
            out.put(valid.get(i).getKey(), clamp01(next));
        }
        return out;
    }

    public static double logGamma(double z) {
        if (z < 0.5) {
            return Math.log(Math.PI) - Math.log(Math.sin(Math.PI * z)) - logGamma(1.0 - z);
        }
        z -= 1.0;
        double x = LANCZOS[0];
        for (int i = 1; i < LANCZOS.length; i++) x += LANCZOS[i] / (z + i);
        double t = z + 7.5;
        return 0.5 * Math.log(2.0 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
    }

    public static double regularizedBeta(double x, double a, double b) {
        if (Double.isNaN(x) || a <= 0.0 || b <= 0.0) return Double.NaN;
        if (x <= 0.0) return 0.0;
        if (x >= 1.0) return 1.0;
        double bt = Math.exp(logGamma(a + b) - logGamma(a) - logGamma(b)
                + a * Math.log(x) + b * Math.log1p(-x));
        if (x < (a + 1.0) / (a + b + 2.0)) {
            return bt * betaContinuedFraction(a, b, x) / a;
        }
        return 1.0 - bt * betaContinuedFraction(b, a, 1.0 - x) / b;
    }

    private static double betaContinuedFraction(double a, double b, double x) {
        final int maxIter = 10000;
        final double eps = 3e-14;
        final double fpmin = 1e-300;
        double qab = a + b;
        double qap = a + 1.0;
        double qam = a - 1.0;
        double c = 1.0;
        double d = 1.0 - qab * x / qap;
        if (Math.abs(d) < fpmin) d = fpmin;
        d = 1.0 / d;
        double h = d;
        for (int m = 1; m <= maxIter; m++) {
            int m2 = 2 * m;
            double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
            d = 1.0 + aa * d;
            if (Math.abs(d) < fpmin) d = fpmin;
            c = 1.0 + aa / c;
            if (Math.abs(c) < fpmin) c = fpmin;
            d = 1.0 / d;
            h *= d * c;

            aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
            d = 1.0 + aa * d;
            if (Math.abs(d) < fpmin) d = fpmin;
            c = 1.0 + aa / c;
            if (Math.abs(c) < fpmin) c = fpmin;
            d = 1.0 / d;
            double del = d * c;
            h *= del;
            if (Math.abs(del - 1.0) < eps) break;
        }
        return h;
    }

    public static double regularizedGammaQ(double a, double x) {
        if (a <= 0 || x < 0 || Double.isNaN(x)) return Double.NaN;
        if (x == 0) return 1.0;
        if (x < a + 1.0) return 1.0 - regularizedGammaPSeries(a, x);

        final int maxIter = 10000;
        final double eps = 1e-14;
        final double fpmin = 1e-300;
        double b = x + 1.0 - a;
        double c = 1.0 / fpmin;
        double d = 1.0 / b;
        double h = d;
        for (int i = 1; i <= maxIter; i++) {
            double an = -i * (i - a);
            b += 2.0;
            d = an * d + b;
            if (Math.abs(d) < fpmin) d = fpmin;
            c = b + an / c;
            if (Math.abs(c) < fpmin) c = fpmin;
            d = 1.0 / d;
            double del = d * c;
            h *= del;
            if (Math.abs(del - 1.0) < eps) break;
        }
        return Math.exp(-x + a * Math.log(x) - logGamma(a)) * h;
    }

    private static double regularizedGammaPSeries(double a, double x) {
        final int maxIter = 10000;
        final double eps = 1e-14;
        double sum = 1.0 / a;
        double del = sum;
        double ap = a;
        for (int n = 1; n <= maxIter; n++) {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if (Math.abs(del) < Math.abs(sum) * eps) break;
        }
        return sum * Math.exp(-x + a * Math.log(x) - logGamma(a));
    }

    private static double clamp01(double x) {
        if (Double.isNaN(x)) return x;
        return Math.max(0.0, Math.min(1.0, x));
    }

    public static double median(Collection<Double> values) {
        double[] x = values.stream().filter(Objects::nonNull).mapToDouble(Double::doubleValue)
                .filter(Double::isFinite).sorted().toArray();
        if (x.length == 0) return Double.NaN;
        int m = x.length / 2;
        return x.length % 2 == 1 ? x[m] : (x[m - 1] + x[m]) / 2.0;
    }

    /** Shannon entropy divided by log(K), therefore in [0,1] for K>1. */
    public static double normalizedEntropy(double[] probabilities) {
        if (probabilities == null || probabilities.length <= 1) return 0.0;
        double sum = 0.0;
        for (double p : probabilities) if (Double.isFinite(p) && p > 0) sum += p;
        if (sum <= 0) return Double.NaN;
        double h = 0.0;
        int k = probabilities.length;
        for (double raw : probabilities) {
            if (!Double.isFinite(raw) || raw <= 0) continue;
            double p = raw / sum;
            h -= p * Math.log(p);
        }
        return h / Math.log(k);
    }

    /** Jensen-Shannon divergence using log base 2, bounded in [0,1]. */
    public static double jensenShannon(double[] pRaw, double[] qRaw) {
        if (pRaw == null || qRaw == null || pRaw.length != qRaw.length || pRaw.length == 0) return Double.NaN;
        double sp = 0.0, sq = 0.0;
        for (int i = 0; i < pRaw.length; i++) {
            if (pRaw[i] < 0 || qRaw[i] < 0) return Double.NaN;
            sp += pRaw[i]; sq += qRaw[i];
        }
        if (sp <= 0 || sq <= 0) return Double.NaN;
        double js = 0.0;
        for (int i = 0; i < pRaw.length; i++) {
            double p = pRaw[i] / sp;
            double q = qRaw[i] / sq;
            double m = 0.5 * (p + q);
            if (p > 0) js += 0.5 * p * (Math.log(p / m) / Math.log(2.0));
            if (q > 0) js += 0.5 * q * (Math.log(q / m) / Math.log(2.0));
        }
        return clamp01(js);
    }


    public static double[] meanVector(List<double[]> vectors) {
        if (vectors == null || vectors.isEmpty()) return new double[0];
        int k = vectors.get(0).length;
        double[] out = new double[k];
        int n = 0;
        for (double[] v : vectors) {
            if (v == null || v.length != k) continue;
            for (int i = 0; i < k; i++) out[i] += v[i];
            n++;
        }
        if (n == 0) return new double[0];
        for (int i = 0; i < k; i++) out[i] /= n;
        return out;
    }

    /**
     * Replicate-aware permutation test for a difference in multi-site usage distributions.
     * Statistic: Jensen-Shannon divergence between the condition mean proportion vectors.
     * Labels are permuted across biological samples, not cells/reads.
     */
    private static final long EXACT_PERMUTATION_LIMIT = 20000L;

    // Saturates at limit+1; intermediate values stay below long overflow.
    private static long permutationCombinations(int a, int b) {
        long n = (long)a + b;
        int k = Math.min(a,b);
        long c = 1;
        for (int i = 1; i <= k; i++) {
            c = c * (n - k + i) / i;
            if (c > EXACT_PERMUTATION_LIMIT) return EXACT_PERMUTATION_LIMIT + 1;
        }
        return c;
    }

    public static boolean jsPermutationResolutionLimited(int a, int b, double alpha) {
        return jsPermutationResolutionLimited(a,b,alpha,9999);
    }

    public static boolean jsPermutationResolutionLimited(int a, int b, double alpha, int draws) {
        if (a < 2 || b < 2 || draws<1) return true;
        long c = permutationCombinations(a,b);
        return c <= EXACT_PERMUTATION_LIMIT ? (a == b ? 2.0 : 1.0) / c > alpha : 1.0/(draws+1.0)>alpha;
    }

    private static boolean nextCombination(int[] x, int n) {
        int i = x.length - 1;
        while (i >= 0 && x[i] == n - x.length + i) i--;
        if (i < 0) return false;
        x[i]++;
        for (int j = i + 1; j < x.length; j++) x[j] = x[j-1] + 1;
        return true;
    }

    public static double permutationJsPvalue(List<double[]> a, List<double[]> b, int permutations, long seed) {
        if (a == null || b == null || a.size() < 2 || b.size() < 2 || permutations < 1) return Double.NaN;
        int k = a.get(0).length;
        List<double[]> all = new ArrayList<>();
        for (double[] v : a) if (v != null && v.length == k) all.add(v);
        for (double[] v : b) if (v != null && v.length == k) all.add(v);
        if (all.size() != a.size() + b.size()) return Double.NaN;
        double observed = jensenShannon(meanVector(a), meanVector(b));
        if (!Double.isFinite(observed)) return Double.NaN;

        int nA = a.size();
        int n = all.size();
        long combinations = permutationCombinations(nA, n - nA);
        // Enumerate each labelled allocation exactly once, including the observed one.
        if (combinations <= EXACT_PERMUTATION_LIMIT) {
            int[] chosen = new int[nA];
            for (int i = 0; i < nA; i++) chosen[i] = i;
            long extreme = 0, total = 0;
            do {
                List<double[]> pa = new ArrayList<>(nA);
                List<double[]> pb = new ArrayList<>(n - nA);
                int j = 0;
                for (int i = 0; i < n; i++) {
                    if (j < nA && chosen[j] == i) { pa.add(all.get(i)); j++; }
                    else pb.add(all.get(i));
                }
                double stat = jensenShannon(meanVector(pa), meanVector(pb));
                if (!Double.isFinite(stat)) return Double.NaN;
                if (stat >= observed - 1e-15) extreme++;
                total++;
            } while (nextCombination(chosen, n));
            if (total != combinations) throw new IllegalStateException("Incomplete exact permutation enumeration");
            return extreme / (double) total;
        }
        int ge = 0;
        Random rng = new Random(seed);
        int[] idx = new int[n];
        for (int i = 0; i < n; i++) idx[i] = i;
        for (int iter = 0; iter < permutations; iter++) {
            for (int i = n - 1; i > 0; i--) {
                int j = rng.nextInt(i + 1);
                int tmp = idx[i]; idx[i] = idx[j]; idx[j] = tmp;
            }
            List<double[]> pa = new ArrayList<>(nA);
            List<double[]> pb = new ArrayList<>(n - nA);
            for (int i = 0; i < n; i++) {
                if (i < nA) pa.add(all.get(idx[i])); else pb.add(all.get(idx[i]));
            }
            double stat = jensenShannon(meanVector(pa), meanVector(pb));
            if (Double.isFinite(stat) && stat >= observed - 1e-15) ge++;
        }
        return (ge + 1.0) / (permutations + 1.0);
    }

}
