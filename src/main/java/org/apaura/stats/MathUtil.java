package org.apaura.stats;

/** Mathematical helper functions used by APAURA statistical tests. */
public final class MathUtil {
    private static final double[] LANCZOS_COEFFICIENTS = {
            676.5203681218851,
            -1259.1392167224028,
            771.3234287776531,
            -176.6150291621406,
            12.507343278686905,
            -0.13857109526572012,
            9.984369578019572E-6,
            1.5056327351493116E-7
    };

    private MathUtil() {
    }

    public static double logGamma(double z) {
        if (z < 0.5) {
            return Math.log(Math.PI)
                    - Math.log(Math.sin(Math.PI * z))
                    - logGamma(1.0 - z);
        }

        double shifted = z - 1.0;
        double series = 0.9999999999998099;
        for (int i = 0; i < LANCZOS_COEFFICIENTS.length; i++) {
            series += LANCZOS_COEFFICIENTS[i] / (shifted + i + 1.0);
        }

        double t = shifted + LANCZOS_COEFFICIENTS.length - 0.5;
        return 0.5 * Math.log(2.0 * Math.PI)
                + (shifted + 0.5) * Math.log(t)
                - t
                + Math.log(series);
    }

    public static double logChoose(int n, int k) {
        if (k < 0 || k > n) {
            return Double.NEGATIVE_INFINITY;
        }
        return logGamma(n + 1.0)
                - logGamma(k + 1.0)
                - logGamma(n - k + 1.0);
    }

    /**
     * Complementary error function via the regularized upper incomplete
     * gamma tail: erfc(x) = P(chi-square_1 > 2x^2) for x >= 0. Replaces a
     * 1e-7 rational approximation so p-values and log p-values agree.
     */
    public static double erfc(double x) {
        if (Double.isNaN(x)) return Double.NaN;
        if (x < 0.0) return 2.0 - erfc(-x);
        if (x == 0.0) return 1.0;
        return Math.exp(DirichletMultinomial.logChiSquareSurvival(2.0 * x * x, 1));
    }

    public static double chiSquare1Survival(double statistic) {
        if (statistic <= 0.0) {
            return 1.0;
        }
        // Same tail as the log-space p used for BH, so p and q stay consistent.
        return Math.exp(DirichletMultinomial.logChiSquareSurvival(statistic, 1));
    }
}
