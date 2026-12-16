import java.util.*;
import org.apaura.stats.*;

/**
 * Per-gene null diagnostics for the moderated DM bootstrap, using the pilot's generator and seeds.
 *
 *   java ModeratedDmBootstrapDiagnostics N SCENARIO GENES DRAWS MODE [STREAM]
 *     SCENARIO: equal | depth | disp      (as in ModeratedDmBootstrapPilot)
 *     MODE:     trained | oracle          (trained prior, or each gene's true precision)
 *     STREAM:   0 (default) reproduces the pilot's null genes; 1, 2, ... give fresh,
 *               independent null genes. The trained prior always uses the pilot's training genes.
 *
 * Prints one row per null gene (true and estimated precision, bootstrap p) and, on stderr,
 * the rejection rate at 0.05 by quarter of the more dispersed condition's true precision.
 * The oracle mode separates precision-estimation error from the rest of the bootstrap.
 */
public final class ModeratedDmBootstrapDiagnostics {
    public static void main(String[] a) {
        int n = Integer.parseInt(a[0]); String scenario = a[1];
        int genes = Integer.parseInt(a[2]), draws = Integer.parseInt(a[3]); boolean oracle = a[4].equals("oracle");
        long stream = a.length > 5 ? Long.parseLong(a[5]) : 0;
        boolean unequal = scenario.equals("disp"), depth = scenario.equals("depth");
        int code = unequal ? 2 : depth ? 1 : 0;
        int[] g = ModeratedDmBootstrapPilot.labels(n);

        // Training genes and prior exactly as in the pilot (training seed, 20% alternatives).
        ModeratedDmBootstrap.Prior trained = null;
        if (!oracle) {
            Random tr = new Random(202612140701L + n * 100 + code); List<int[][]> train = new ArrayList<>();
            for (int i = 0; i < 400; i++) train.add(ModeratedDmBootstrapPilot.data(tr, n, unequal, depth, i % 5 == 0, 2 + i % 5));
            trained = ModeratedDmBootstrap.train(train, g);
        }
        // Null test genes: the pilot's null-row seed.
        Random rng = new Random(202612149001L + n * 100 + code * 10 + 1_000_003L * stream);
        double[] phiTrue = new double[genes], p = new double[genes];
        System.out.println("gene\tk\tphi0_true\tphi1_true\tphi0_est\tphi1_est\tp");
        for (int i = 0; i < genes; i++) {
            int k = 2 + i % 5; double[] t = new double[2];
            int[][] x = ModeratedDmBootstrapPilot.data(rng, n, unequal, depth, false, k, t);
            int[][] bins = new int[k][1]; for (int j = 0; j < k; j++) bins[j][0] = j;
            ModeratedDmBootstrap.Prior prior = oracle ? ModeratedDmBootstrap.fixedPrecision(t[1], t[0]) : trained;
            ModeratedDmBootstrap.Result r = ModeratedDmBootstrap.test(x, g, bins, prior, draws, rng.nextLong(), 2);
            phiTrue[i] = t[0]; p[i] = r.p;
            System.out.printf(Locale.ROOT, "%d\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.6g%n", i, k, t[1], t[0], r.phi0, r.phi1, r.p);
        }
        Integer[] order = new Integer[genes]; for (int i = 0; i < genes; i++) order[i] = i;
        Arrays.sort(order, (u, v) -> Double.compare(phiTrue[u], phiTrue[v]));
        int[] rej = new int[4], cnt = new int[4]; int all = 0, finite = 0;
        for (int rank = 0; rank < genes; rank++) {
            int i = order[rank], q = Math.min(3, rank * 4 / genes);
            if (!Double.isFinite(p[i])) continue;
            finite++; cnt[q]++; if (p[i] <= 0.05) { rej[q]++; all++; }
        }
        System.err.printf(Locale.ROOT, "stream=%d ", stream);
        System.err.printf(Locale.ROOT, "n=%d %s %s: reject@0.05 %.4f (%d/%d); by quarter of true precision, lowest first: %.3f %.3f %.3f %.3f%n",
                n, scenario, oracle ? "oracle" : "trained", all / (double) finite, all, finite,
                rej[0] / (double) cnt[0], rej[1] / (double) cnt[1], rej[2] / (double) cnt[2], rej[3] / (double) cnt[3]);
    }
}
