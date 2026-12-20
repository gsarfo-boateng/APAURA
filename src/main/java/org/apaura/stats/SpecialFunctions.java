package org.apaura.stats;

/** Digamma, inverse trigamma and the F-distribution upper tail (log scale). */
public final class SpecialFunctions {
    private SpecialFunctions() {
    }

    public static double digamma(double x) {
        if (!(x > 0) || !Double.isFinite(x)) return Double.NaN;
        double r = 0;
        while (x < 8) { r -= 1 / x; x += 1; }
        double f = 1 / (x * x);
        return r + Math.log(x) - 0.5 / x
                - f * (1.0 / 12 - f * (1.0 / 120 - f * (1.0 / 252 - f * (1.0 / 240 - f / 132))));
    }

    /** Solves trigamma(y) = x for y > 0 (Newton iteration as in limma). */
    public static double trigammaInverse(double x) {
        if (!(x > 0) || !Double.isFinite(x)) return Double.NaN;
        if (x > 1e7) return 1 / Math.sqrt(x);
        if (x < 1e-6) return 1 / x;
        double y = 0.5 + 1 / x;
        for (int it = 0; it < 50; it++) {
            double tri = ModeratedDirichletMultinomial.trigamma(y);
            double dif = -tri * (1 - tri / x) / tetragammaNeg(y);
            y += dif;
            if (-dif / y < 1e-10) break;
        }
        return y;
    }

    /** -psi''(y), positive; series with recurrence. */
    private static double tetragammaNeg(double y) {
        double r = 0;
        while (y < 8) { r += 2 / (y * y * y); y += 1; }
        double inv = 1 / y, inv2 = inv * inv;
        return r + inv2 + inv2 * inv + inv2 * inv2 / 2 - inv2 * inv2 * inv2 / 6 + inv2 * inv2 * inv2 * inv2 / 6
                - 3 * inv2 * inv2 * inv2 * inv2 * inv2 / 10;
    }

    /** log P(F(d1, d2) > f). */
    public static double logFSurvival(double f, double d1, double d2) {
        if (!(d1 > 0) || !(d2 > 0) || Double.isNaN(f)) return Double.NaN;
        if (f <= 0) return 0.0;
        double x = d2 / (d2 + d1 * f);
        return logRegularizedBeta(x, d2 / 2, d1 / 2);
    }

    /** log I_x(a, b), regularized incomplete beta, by continued fraction. */
    public static double logRegularizedBeta(double x, double a, double b) {
        if (x <= 0) return Double.NEGATIVE_INFINITY;
        if (x >= 1) return 0.0;
        double lbt = MathUtil.logGamma(a + b) - MathUtil.logGamma(a) - MathUtil.logGamma(b)
                + a * Math.log(x) + b * Math.log1p(-x);
        if (x < (a + 1) / (a + b + 2)) {
            return lbt + Math.log(betacf(x, a, b) / a);
        }
        double upper = Math.exp(lbt + Math.log(betacf(1 - x, b, a) / b));
        return Math.log1p(-upper);
    }

    private static double betacf(double x, double a, double b) {
        final double tiny = 1e-300, eps = 1e-16;
        double qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
        if (Math.abs(d) < tiny) d = tiny;
        d = 1 / d;
        double h = d;
        for (int m = 1; m <= 10000; m++) {
            int m2 = 2 * m;
            double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
            d = 1 + aa * d; if (Math.abs(d) < tiny) d = tiny;
            c = 1 + aa / c; if (Math.abs(c) < tiny) c = tiny;
            d = 1 / d; h *= d * c;
            aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
            d = 1 + aa * d; if (Math.abs(d) < tiny) d = tiny;
            c = 1 + aa / c; if (Math.abs(c) < tiny) c = tiny;
            d = 1 / d;
            double del = d * c;
            h *= del;
            if (Math.abs(del - 1) < eps) break;
        }
        return h;
    }
}
