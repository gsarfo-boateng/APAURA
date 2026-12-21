import java.util.*;
import org.apaura.stats.*;

/**
 * Same simulated genes through three gene tests: the moderated DM LRT with a chi-square
 * reference (earlier run-3seq default), and the quasi-likelihood F test with the moderated
 * or the common working precision.
 *
 *   java QlHeadToHead N SCENARIO GENES STREAM
 *     SCENARIO: equal | depth | disp | both   (the pilot's generator)
 *               deep | deepdisp | deepboth   (3'-seq-like depth: 1,000-20,000 reads per sample,
 *               precision log-uniform 100-10,000; deepdisp: one condition 4x as overdispersed;
 *               deepboth: also 3x depth in that condition)
 *               lnorm | lnormdisp | lnormdeep | lnormdeepdisp   (not DM: logistic-normal sample
 *               compositions with multinomial counts; disp doubles the noise SD in one condition)
 *     Every 5th gene is a true change; 2-6 sites spread evenly over both kinds.
 */
public final class QlHeadToHead {
    public static void main(String[] a) {
        int n = Integer.parseInt(a[0]); String scenario = a[1];
        int genes = Integer.parseInt(a[2]); long stream = Long.parseLong(a[3]);
        boolean lnorm = scenario.startsWith("lnorm");
        boolean deep = scenario.startsWith("deep") || scenario.startsWith("lnormdeep");
        boolean disp = scenario.equals("disp") || scenario.equals("both") || scenario.equals("deepdisp") || scenario.equals("deepboth")
                || scenario.endsWith("disp") && lnorm;
        boolean depth = scenario.equals("depth") || scenario.equals("both") || scenario.equals("deepboth");
        if (!Arrays.asList("equal", "depth", "disp", "both", "deep", "deepdisp", "deepboth",
                "lnorm", "lnormdisp", "lnormdeep", "lnormdeepdisp").contains(scenario))
            throw new IllegalArgumentException("unknown SCENARIO " + scenario);
        int code = (scenario.equals("both") || scenario.equals("deepboth") ? 3 : disp ? 2 : depth ? 1 : 0) + (deep ? 4 : 0) + (lnorm ? 8 : 0);
        int[] g = ModeratedDmBootstrapPilot.labels(n);
        Random rng = new Random(202612190001L + n * 100 + code * 10 + 1_000_003L * stream);
        boolean[] alt = new boolean[genes];
        List<ModeratedDirichletMultinomial.Event> events = new ArrayList<>();
        int[] k = new int[genes];
        for (int i = 0; i < genes; i++) {
            alt[i] = i % 5 == 0; k[i] = 2 + (i / 5) % 5;
            int[][] x = lnorm ? lnormData(rng, n, disp, deep, alt[i], k[i])
                    : deep ? deepData(rng, n, disp, depth, alt[i], k[i])
                    : ModeratedDmBootstrapPilot.data(rng, n, disp, depth, alt[i], k[i], new double[2]);
            events.add(new ModeratedDirichletMultinomial.Event("g" + i, x, g));
        }
        ModeratedDirichletMultinomial.BatchResult mod = ModeratedDirichletMultinomial.test(events);
        QuasiDirichletMultinomial.BatchResult qm = QuasiDirichletMultinomial.test(events, QuasiDirichletMultinomial.Working.MODERATED);
        QuasiDirichletMultinomial.BatchResult qc = QuasiDirichletMultinomial.test(events, QuasiDirichletMultinomial.Working.COMMON);
        QuasiDirichletMultinomial.BatchResult qw = QuasiDirichletMultinomial.test(events, QuasiDirichletMultinomial.Working.COMMON_WELCH);
        System.out.println("gene\ttruth\tk\tp_moderated\tp_ql_mod\tp_ql_common\tp_ql_welch");
        for (int i = 0; i < genes; i++) {
            String id = "g" + i;
            ModeratedDirichletMultinomial.Result m = mod.get(id);
            double pm = m == null || !m.converged ? Double.NaN : m.pvalue;
            System.out.printf(Locale.ROOT, "%d\t%s\t%d\t%.6g\t%.6g\t%.6g\t%.6g%n", i, alt[i] ? "change" : "null", k[i], pm, qm.get(id).pvalue, qc.get(id).pvalue, qw.get(id).pvalue);
        }
        System.err.printf(Locale.ROOT, "prior: moderated d0=%.3g s0=%.3g; common d0=%.3g s0=%.3g%n", qm.priorDf, qm.priorDispersion, qc.priorDf, qc.priorDispersion);
    }

    /** 3'-seq-like depth and precision; same usage and effect model as the pilot generator. */
    static int[][] deepData(Random rng, int n, boolean disp, boolean depth, boolean alt, int k) {
        double[] p = new double[k]; double sum = 0;
        for (int j = 0; j < k; j++) { p[j] = .2 + rng.nextDouble(); sum += p[j]; }
        for (int j = 0; j < k; j++) p[j] /= sum;
        double[] q = p.clone();
        if (alt) {
            int max = 0, min = 0;
            for (int j = 1; j < k; j++) { if (q[j] > q[max]) max = j; if (q[j] < q[min]) min = j; }
            double shift = Math.min(.25, .75 * q[max]); q[max] -= shift; q[min] += shift;
        }
        double phi = Math.exp(Math.log(100) + rng.nextDouble() * Math.log(100));
        double phi1 = disp ? phi / 4 : phi;
        double geneDepth = Math.exp(Math.log(1000) + rng.nextDouble() * Math.log(20));
        int[][] x = new int[2 * n][];
        for (int i = 0; i < x.length; i++) {
            int d = (int) Math.round(geneDepth * (0.7 + 0.6 * rng.nextDouble()));
            if (depth && i >= n) d *= 3;
            x[i] = ModeratedDmBootstrap.sample(d, i < n ? p : q, i < n ? phi : phi1, rng);
        }
        return x;
    }

    /** Logistic-normal compositions (not Dirichlet) with multinomial sampling. */
    static int[][] lnormData(Random rng, int n, boolean disp, boolean deep, boolean alt, int k) {
        double[] p = new double[k]; double sum = 0;
        for (int j = 0; j < k; j++) { p[j] = .2 + rng.nextDouble(); sum += p[j]; }
        for (int j = 0; j < k; j++) p[j] /= sum;
        double[] q = p.clone();
        if (alt) {
            int max = 0, min = 0;
            for (int j = 1; j < k; j++) { if (q[j] > q[max]) max = j; if (q[j] < q[min]) min = j; }
            double shift = Math.min(.25, .75 * q[max]); q[max] -= shift; q[min] += shift;
        }
        double sd = deep ? 0.05 + 0.25 * rng.nextDouble() : 0.1 + 0.5 * rng.nextDouble();
        double geneDepth = deep ? Math.exp(Math.log(1000) + rng.nextDouble() * Math.log(20)) : 50 + rng.nextInt(251);
        int[][] x = new int[2 * n][];
        for (int i = 0; i < x.length; i++) {
            double[] base = i < n ? p : q;
            double s = (disp && i >= n) ? 2 * sd : sd;
            double[] w = new double[k]; double tot = 0;
            for (int j = 0; j < k; j++) { w[j] = base[j] * Math.exp(s * rng.nextGaussian()); tot += w[j]; }
            for (int j = 0; j < k; j++) w[j] /= tot;
            int d = (int) Math.round(geneDepth * (0.7 + 0.6 * rng.nextDouble()));
            x[i] = multinomial(d, w, rng);
        }
        return x;
    }

    static int[] multinomial(int d, double[] w, Random rng) {
        int[] out = new int[w.length]; double rest = 1.0; int left = d;
        for (int j = 0; j < w.length - 1 && left > 0; j++) {
            double pj = Math.min(1.0, Math.max(0.0, w[j] / rest));
            int c = 0;
            for (int r = 0; r < left; r++) if (rng.nextDouble() < pj) c++;
            out[j] = c; left -= c; rest -= w[j];
        }
        out[w.length - 1] += left;
        return out;
    }
}
