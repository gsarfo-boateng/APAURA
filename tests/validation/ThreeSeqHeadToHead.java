import java.util.*;
import org.apaura.stats.*;

/**
 * Head-to-head on the same simulated genes: run-3seq's default gene test (moderated DM LRT,
 * one batch over all genes, chi-square p) against the condition-specific moderated DM bootstrap.
 *
 *   java ThreeSeqHeadToHead N SCENARIO GENES DRAWS STREAM
 *     SCENARIO: equal | depth | disp   (the pilot's generator)
 *     Every 5th gene is a true change; the number of sites (2-6) is spread evenly over both kinds.
 *     STREAM 1, 2, ... give independent batches; the seeds are new, not used by earlier checks.
 *
 * One row per gene: truth, sites, true precisions, default p, bootstrap p.
 * The bootstrap prior is trained on 400 independent genes, as in the pilot.
 */
public final class ThreeSeqHeadToHead {
    public static void main(String[] a) {
        int n = Integer.parseInt(a[0]); String scenario = a[1];
        int genes = Integer.parseInt(a[2]), draws = Integer.parseInt(a[3]); long stream = Long.parseLong(a[4]);
        if (!scenario.equals("equal") && !scenario.equals("depth") && !scenario.equals("disp"))
            throw new IllegalArgumentException("SCENARIO must be equal, depth or disp");
        boolean unequal = scenario.equals("disp"), depth = scenario.equals("depth");
        int code = unequal ? 2 : depth ? 1 : 0;
        int[] g = ModeratedDmBootstrapPilot.labels(n);

        Random tr = new Random(202612140701L + n * 100 + code); List<int[][]> train = new ArrayList<>();
        for (int i = 0; i < 400; i++) train.add(ModeratedDmBootstrapPilot.data(tr, n, unequal, depth, i % 5 == 0, 2 + i % 5));
        ModeratedDmBootstrap.Prior prior = ModeratedDmBootstrap.train(train, g);

        Random rng = new Random(202612160001L + n * 100 + code * 10 + 1_000_003L * stream);
        int[][][] x = new int[genes][][]; boolean[] alt = new boolean[genes]; double[][] truth = new double[genes][2];
        long[] seed = new long[genes];
        List<ModeratedDirichletMultinomial.Event> events = new ArrayList<>();
        for (int i = 0; i < genes; i++) {
            alt[i] = i % 5 == 0; int k = 2 + (i / 5) % 5;
            x[i] = ModeratedDmBootstrapPilot.data(rng, n, unequal, depth, alt[i], k, truth[i]);
            seed[i] = rng.nextLong();
            events.add(new ModeratedDirichletMultinomial.Event("g" + i, x[i], g));
        }
        ModeratedDirichletMultinomial.BatchResult batch = ModeratedDirichletMultinomial.test(events);

        System.out.println("gene\ttruth\tk\tphi0_true\tphi1_true\tp_default\tp_bootstrap");
        for (int i = 0; i < genes; i++) {
            int k = x[i][0].length;
            int[][] bins = new int[k][1]; for (int j = 0; j < k; j++) bins[j][0] = j;
            ModeratedDmBootstrap.Result boot = ModeratedDmBootstrap.test(x[i], g, bins, prior, draws, seed[i], 2);
            ModeratedDirichletMultinomial.Result dm = batch.get("g" + i);
            double pDefault = dm == null || !dm.converged ? Double.NaN : dm.pvalue;
            System.out.printf(Locale.ROOT, "%d\t%s\t%d\t%.4f\t%.4f\t%.6g\t%.6g%n",
                    i, alt[i] ? "change" : "null", k, truth[i][1], truth[i][0], pDefault, boot.p);
        }
    }
}
