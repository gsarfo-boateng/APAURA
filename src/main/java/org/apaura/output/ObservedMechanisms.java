package org.apaura.output;

import org.apaura.analysis.ArchitectureAnalysis;
import org.apaura.analysis.DifferentialApa;
import org.apaura.model.SiteCluster;

import java.util.ArrayList;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Descriptive reporting only; never reads a site p/q or changes a statistical test. */
final class ObservedMechanisms {
    private static final double TIE = 1e-9;
    private ObservedMechanisms() {}

    static final class Labels {
        final String changed, primary;
        Labels(String changed, String primary) {
            this.changed = changed;
            this.primary = primary;
        }
    }

    static Labels classify(boolean eligible, boolean candidate,
                           DifferentialApa.GeneResult gene, ArchitectureAnalysis.Metrics m,
                           List<SiteCluster> sites, List<DifferentialApa.SiteResult> tests,
                           double internalThreshold, double aleThreshold,
                           double ipaThreshold, double tutrThreshold) {
        if (!eligible) return new Labels("not_tested", "not_tested");
        if (!candidate) return new Labels("none", "none");

        List<String> changed = new ArrayList<String>();
        // Same observed direction and configured effect gates as the native architecture metrics.
        add(changed, "IPA", gene.ipaDirection, Math.abs(gene.deltaIpaUsage), ipaThreshold);
        add(changed, "ALE", gene.aleDirection, gene.aleSwitchIndex, aleThreshold);
        add(changed, "TUTR", gene.tutrDirection, gene.tutrShiftMagnitude, tutrThreshold);
        add(changed, "internal_exon", gene.internalExonDirection,
                m == null ? Double.NaN : Math.abs(m.deltaInternalUsage), internalThreshold);
        if (changed.isEmpty()) return new Labels("unresolved", "unresolved");
        String label = String.join("+", changed);
        if (changed.size() == 1) return new Labels(label, changed.get(0));

        double[] terminalScores = terminalScores(sites, tests);
        Map<String, Double> scores = new LinkedHashMap<String, Double>();
        scores.put("IPA", Math.abs(gene.deltaIpaUsage));
        scores.put("internal_exon", m == null ? Double.NaN : Math.abs(m.deltaInternalUsage));
        scores.put("ALE", terminalScores[0]);
        scores.put("TUTR", terminalScores[1]);

        double best = -1.0;
        String primary = "unresolved";
        boolean tie = false;
        for (String name : changed) {
            double score = scores.get(name);
            if (!Double.isFinite(score)) return new Labels(label, "unresolved");
            if (score > best + TIE) {
                best = score;
                primary = name;
                tie = false;
            } else if (Math.abs(score - best) <= TIE) {
                tie = true;
            }
        }
        if (best <= TIE) primary = "unresolved";
        else if (tie) primary = "multiple";
        return new Labels(label, primary);
    }

    private static void add(List<String> result, String name, String direction,
                            double effect, double threshold) {
        boolean active = "gain".equals(direction) || "loss".equals(direction)
                || "lengthening".equals(direction) || "shortening".equals(direction)
                || "redistribution".equals(direction) || "switch".equals(direction);
        if (active && Double.isFinite(effect) && effect >= threshold) result.add(name);
    }

    /**
     * Common-mass weighting on the two mean gene PAS usage vectors. A terminal
     * compartment/branch present in only one condition contributes zero to the
     * conditional redistribution score (its usage change is not a within-branch
     * shift). Scores are comparable fractions of gene usage, not an additive
     * decomposition of APD and not independently significant mechanism tests.
     */
    static double[] terminalScores(List<SiteCluster> sites, List<DifferentialApa.SiteResult> tests) {
        double[] unavailable = {Double.NaN, Double.NaN};
        Map<SiteCluster, DifferentialApa.SiteResult> bySite =
                new IdentityHashMap<SiteCluster, DifferentialApa.SiteResult>();
        for (DifferentialApa.SiteResult t : tests) {
            if (bySite.put(t.site, t) != null) return unavailable;
        }
        double totalC = 0, totalT = 0;
        Map<Integer, List<double[]>> branches = new LinkedHashMap<Integer, List<double[]>>();
        for (SiteCluster site : sites) {
            DifferentialApa.SiteResult t = bySite.get(site);
            if (t == null || !Double.isFinite(t.controlPau) || !Double.isFinite(t.casePau)
                    || t.controlPau < 0 || t.casePau < 0) return unavailable;
            totalC += t.controlPau;
            totalT += t.casePau;
            if (!site.terminalExon) continue;
            if (site.terminalStructureAnchor0 < 0) return unavailable;
            List<double[]> branch = branches.get(site.terminalStructureAnchor0);
            if (branch == null) {
                branch = new ArrayList<double[]>();
                branches.put(site.terminalStructureAnchor0, branch);
            }
            branch.add(new double[]{t.controlPau, t.casePau});
        }
        if (totalC <= 0 || totalT <= 0) return unavailable;
        // Normalize by full gene usage, then compare terminal families.
        List<double[]> masses = new ArrayList<double[]>();
        double terminalC = 0, terminalT = 0, tutr = 0;
        for (List<double[]> branch : branches.values()) {
            double c = 0, t = 0;
            for (double[] p : branch) { c += p[0]; t += p[1]; }
            double mc = c / totalC, mt = t / totalT;
            masses.add(new double[]{mc, mt});
            terminalC += mc;
            terminalT += mt;
            if (branch.size() > 1 && c > 0 && t > 0) {
                double tv = 0;
                for (double[] p : branch) tv += Math.abs(p[0] / c - p[1] / t);
                tutr += Math.min(mc, mt) * tv / 2;
            }
        }
        double ale = 0;
        if (terminalC > 0 && terminalT > 0) {
            for (double[] p : masses) ale += Math.abs(p[0] / terminalC - p[1] / terminalT);
            ale *= Math.min(terminalC, terminalT) / 2;
        }
        return new double[]{ale, tutr};
    }
}
