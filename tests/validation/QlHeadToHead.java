import java.util.*;
import org.apaura.stats.*;

/**
 * Same simulated genes through three gene tests: the moderated DM LRT with a chi-square
 * reference (earlier run-3seq default), and the quasi-likelihood F test with the moderated
 * or the common working precision.
 *
 *   java QlHeadToHead N SCENARIO GENES STREAM
 *     SCENARIO: equal | depth | disp | both   (the pilot's generator)
 *     Every 5th gene is a true change; 2-6 sites spread evenly over both kinds.
 */
public final class QlHeadToHead {
    public static void main(String[] a) {
        int n = Integer.parseInt(a[0]); String scenario = a[1];
        int genes = Integer.parseInt(a[2]); long stream = Long.parseLong(a[3]);
        boolean disp = scenario.equals("disp") || scenario.equals("both");
        boolean depth = scenario.equals("depth") || scenario.equals("both");
        if (!disp && !depth && !scenario.equals("equal")) throw new IllegalArgumentException("SCENARIO must be equal, depth, disp or both");
        int code = scenario.equals("both") ? 3 : disp ? 2 : depth ? 1 : 0;
        int[] g = ModeratedDmBootstrapPilot.labels(n);
        Random rng = new Random(202612190001L + n * 100 + code * 10 + 1_000_003L * stream);
        boolean[] alt = new boolean[genes];
        List<ModeratedDirichletMultinomial.Event> events = new ArrayList<>();
        int[] k = new int[genes];
        for (int i = 0; i < genes; i++) {
            alt[i] = i % 5 == 0; k[i] = 2 + (i / 5) % 5;
            int[][] x = ModeratedDmBootstrapPilot.data(rng, n, disp, depth, alt[i], k[i], new double[2]);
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
}
