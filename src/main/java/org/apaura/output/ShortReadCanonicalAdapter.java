package org.apaura.output;

import org.apaura.analysis.ArchitectureCatalog;
import org.apaura.analysis.ShortReadAle;
import org.apaura.analysis.ShortReadDifferential;
import org.apaura.analysis.ShortReadIntegratedApa;
import org.apaura.analysis.ShortReadIpa;
import org.apaura.stats.MultipleTesting;
import java.nio.file.Files;
import java.nio.charset.StandardCharsets;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Presentation-only adapter for conventional short-read APAURA output.
 *
 * This class aggregates existing event p-values into a conservative gene-level omnibus and does not alter native mechanism classification.
 * It maps already-computed short-read results into the canonical APAURA
 * one-row-per-gene apa.tsv schema.
 */
public final class ShortReadCanonicalAdapter {

    private ShortReadCanonicalAdapter() {
    }

    public static void writeApa(
            File file,
            List<ShortReadIntegratedApa.Result> results,
            List<ShortReadDifferential.GroupResult> tutrGroups,
            List<ShortReadAle.GeneResult> aleGenes,
            List<ShortReadIpa.SiteResult> ipaSites
    ) throws IOException {

        Map<String, GeneEvidence> evidenceByGene = new LinkedHashMap<String, GeneEvidence>();
        for (ShortReadDifferential.GroupResult g : tutrGroups) {
            if (g == null || g.group == null) continue;
            collect(evidenceByGene, g.group.geneId, "TUTR:" + g.group.id,
                    g.eventMethod, g.eventPvalue, g.apd,
                    "TUTR", g.apaChange, g.eventFdr, g.apaDirection);
        }
        for (ShortReadAle.GeneResult g : aleGenes) {
            if (g == null || g.group == null) continue;
            collect(evidenceByGene, g.group.geneId, "ALE:" + g.group.geneId,
                    g.eventMethod, g.eventPvalue, g.switchIndex,
                    "ALE", g.aleChange, g.eventFdr, g.aleDirection);
        }
        for (ShortReadIpa.SiteResult g : ipaSites) {
            if (g == null || g.group == null) continue;
            collect(evidenceByGene, g.group.geneId, "IPA:" + g.group.id,
                    g.method, g.p, Math.abs(g.delta),
                    "IPA", g.significant, g.q, g.direction);
        }

        double[] geneP = new double[results.size()];
        for (int i=0; i<results.size(); i++) {
            GeneEvidence e = evidenceByGene.get(results.get(i).architecture.geneId);
            geneP[i] = e != null && e.tested > 0 ? e.pvalue() : 1.0;
        }
        double[] geneQ = geneP.length == 0 ? new double[0] : MultipleTesting.bh(geneP);
        List<String> diagnostics = new ArrayList<String>();
        diagnostics.add("gene_id\tplanned_events\ttested_events\trepresentative_event\tmin_event_pvalue\tpvalue\tfdr");
        int geneIndex = 0;
        List<Map<String, String>> rows =
                new ArrayList<Map<String, String>>();

        for (ShortReadIntegratedApa.Result result : results) {

            ArchitectureCatalog.Entry a = result.architecture;
            GeneEvidence e = evidenceByGene.get(a.geneId);
            boolean tested = e != null && e.tested > 0;
            SupportedEvent primary = tested ? e.primary : null;

            Map<String, String> row =
                    new LinkedHashMap<String, String>();

            row.put("chrom", a.chrom);
            row.put("start", Integer.toString(a.geneStart1based));
            row.put("end", Integer.toString(a.geneEnd1based));
            row.put("strand", Character.toString(a.strand.symbol()));

            row.put("gene_id", a.geneId);
            row.put("gene_name", a.geneName);
            row.put("biotype", a.biotype);

            row.put("apa_architecture", a.architectureClass);
            // Native effect+event-FDR support determines the compact biological call.
            // The independently adjusted gene omnibus remains a gene-level statistic.
            row.put("apa_change", primary != null ? "yes" : "no");
            row.put("apa_direction", tested ? e.supportedDirection() : "not_applicable");
            row.put("changed_mechanisms", primary != null ? e.changedMechanisms() : "none");
            row.put("primary_mechanism", primary != null ? primary.mechanism : "none");
            row.put("number_sites", Integer.toString(a.annotatedPas));
            row.put("effect_size", tested ? fmt(primary != null ? primary.effect : e.effect) : "NA");
            row.put("pvalue", tested ? fmt(geneP[geneIndex]) : "NA");
            row.put("fdr", tested ? fmt(geneQ[geneIndex]) : "NA");
            diagnostics.add(a.geneId + "\t" + (e == null ? 0 : e.planned)
                    + "\t" + (e == null ? 0 : e.tested)
                    + "\t" + (tested ? e.event : "NA")
                    + "\t" + (tested ? fmt(e.minP) : "NA")
                    + "\t" + (tested ? fmt(geneP[geneIndex]) : "NA")
                    + "\t" + (tested ? fmt(geneQ[geneIndex]) : "NA"));
            geneIndex++;

            row.put("status", result.status);

            rows.add(row);
        }

        CanonicalOutputWriter.writeApa(file, rows);
        File details = CanonicalOutputWriter.prepareDetailsDirectory(file.getParentFile());
        Files.write(new File(details, "gene_statistics.tsv").toPath(),
                diagnostics, StandardCharsets.UTF_8);
    }

    private static final class SupportedEvent {
        final String id;
        final String mechanism;
        final String direction;
        final double effect;
        final double p;
        final double q;

        SupportedEvent(String id, String mechanism, String direction,
                       double effect, double p, double q) {
            this.id = id;
            this.mechanism = mechanism;
            this.direction = userDirection(direction);
            this.effect = effect;
            this.p = p;
            this.q = q;
        }

        boolean precedes(SupportedEvent other) {
            int byQ = Double.compare(q, other.q);
            if (byQ != 0) return byQ < 0;
            int byP = Double.compare(p, other.p);
            return byP != 0 ? byP < 0 : id.compareTo(other.id) < 0;
        }
    }

    private static final class GeneEvidence {
        int planned;
        int tested;
        double minP = Double.POSITIVE_INFINITY;
        double effect = Double.NaN;
        String event = "NA";
        // Omnibus diagnostics deliberately retain the lowest-p event, independent
        // of the compact biological classification.
        double pvalue() { return Math.min(1.0, planned * minP); }

        SupportedEvent primary;
        final Set<String> mechanisms = new LinkedHashSet<String>();
        final Set<String> directions = new LinkedHashSet<String>();

        void addSupported(SupportedEvent candidate) {
            mechanisms.add(candidate.mechanism);
            directions.add(candidate.direction);
            if (primary == null || candidate.precedes(primary)) primary = candidate;
        }

        String changedMechanisms() {
            List<String> ordered = new ArrayList<String>();
            for (String mechanism : new String[]{"IPA", "ALE", "TUTR"}) {
                if (mechanisms.contains(mechanism)) ordered.add(mechanism);
            }
            return ordered.isEmpty() ? "none" : String.join("+", ordered);
        }

        String supportedDirection() {
            if (primary == null) return "stable";
            // Multiple supported mechanisms, or conflicting supported events
            // within one mechanism, are complex; unsupported events cannot alter it.
            return mechanisms.size() > 1 || directions.size() > 1
                    ? "complex" : primary.direction;
        }
    }

    private static void collect(Map<String, GeneEvidence> all, String geneId,
            String eventId, String method, double p, double effect,
            String mechanism, boolean supported, double q, String direction) {
        GeneEvidence e = all.computeIfAbsent(geneId, key -> new GeneEvidence());
        e.planned++;
        if ((!"moderated-DM-LRT".equals(method) && !"QL-DM-F-experimental".equals(method)) || !Double.isFinite(p)
                || p < 0.0 || p > 1.0) return;
        e.tested++;
        if (p < e.minP || (p == e.minP && eventId.compareTo(e.event) < 0)) {
            e.minP = p;
            e.effect = effect;
            e.event = eventId;
        }
        // The native flags already enforce each mechanism's configured effect and
        // event-family FDR thresholds; do not apply a new test or alter any p/q.
        if (supported && Double.isFinite(q) && q >= 0.0 && q <= 1.0
                && Double.isFinite(effect)) {
            e.addSupported(new SupportedEvent(eventId, mechanism, direction, effect, p, q));
        }
    }

    private static String userDirection(String direction) {
        if (direction == null) {
            return "not_applicable";
        }

        if ("redistribution".equals(direction)
                || "switch".equals(direction)) {
            return "redistribution";
        }

        return direction;
    }

    private static String fmt(double value) {
        return Double.isFinite(value)
                ? String.format(java.util.Locale.ROOT, "%.10g", value)
                : "NA";
    }
}
