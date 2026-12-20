// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.io;

import io.sc3utr.analysis.Result;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.function.Predicate;

public final class ResultWriter {
    private ResultWriter() {}

    private static final String HEADER = String.join("\t",
            "group","gene_id","gene_symbol","chrom","strand","n_sites","proximal_site","distal_site","pas_sources","max_pas_source_support","analysis_mode",
            "n_control_samples","n_treated_samples","control_total","treated_total",
            "control_dui","treated_dui","delta_dui",
            "control_utr_index","treated_utr_index","delta_utr_index",
            "control_entropy","treated_entropy","delta_entropy","js_divergence",
            "control_dominant_site","treated_dominant_site","dominant_site_switch",
            "pvalue","qvalue","distribution_pvalue","distribution_qvalue","test","distribution_test","classification",
            "context_delta","specificity_score","context_pvalue","context_qvalue","specificity_class");

    public static void writeAll(Path outDir, List<Result> results) throws IOException {
        Files.createDirectories(outDir);
        write(outDir.resolve("all_results.tsv"), results, r -> true);
        write(outDir.resolve("lengthening.tsv"), results, r -> r.classification.equals("LENGTHENING"));
        write(outDir.resolve("shortening.tsv"), results, r -> r.classification.equals("SHORTENING"));
        write(outDir.resolve("complex_switches.tsv"), results, r -> r.classification.equals("COMPLEX_SWITCH") || r.classification.equals("COMPLEX_SWITCH_CANDIDATE"));
        write(outDir.resolve("observed_unreplicated_events.tsv"), results, r -> r.classification.startsWith("OBSERVED_") && !r.analysisMode.equals("REPLICATED_DIFFERENTIAL"));
        write(outDir.resolve("observed_replicated_events.tsv"), results, r -> r.classification.startsWith("OBSERVED_") && r.analysisMode.equals("REPLICATED_DIFFERENTIAL"));
        write(outDir.resolve("celltype_enriched_events.tsv"), results,
                r -> r.specificityClass.startsWith("CELLTYPE_ENRICHED_") || r.specificityClass.startsWith("OBSERVED_CELLTYPE_ENRICHED_"));
        writeSummary(outDir.resolve("celltype_summary.tsv"), results);
        writeNumericMatrix(outDir.resolve("delta_utr_index_matrix.tsv"), results, Metric.DELTA_UTR);
        writeNumericMatrix(outDir.resolve("js_divergence_matrix.tsv"), results, Metric.JS);
        writeNumericMatrix(outDir.resolve("specificity_score_matrix.tsv"), results, Metric.SPECIFICITY);
        writeStringMatrix(outDir.resolve("classification_matrix.tsv"), results, false);
        writeStringMatrix(outDir.resolve("specificity_class_matrix.tsv"), results, true);
    }

    private static void write(Path path, List<Result> results, Predicate<Result> keep) throws IOException {
        try (BufferedWriter bw = Files.newBufferedWriter(path)) {
            bw.write(HEADER); bw.newLine();
            for (Result r : results) {
                if (!keep.test(r)) continue;
                bw.write(row(r)); bw.newLine();
            }
        }
    }

    private static String row(Result r) {
        return String.join("\t",
                r.group, r.gene.geneId(), r.gene.geneSymbol(), r.gene.chrom(), Character.toString(r.gene.strand()),
                Integer.toString(r.gene.nSites()), r.gene.proximalSiteId(), r.gene.distalSiteId(), r.gene.sourceSummary(), Integer.toString(r.gene.maxSourceSupport()), r.analysisMode,
                Integer.toString(r.nControlSamples), Integer.toString(r.nTreatedSamples), Long.toString(r.controlTotal), Long.toString(r.treatedTotal),
                fmt(r.controlDui), fmt(r.treatedDui), fmt(r.deltaDui),
                fmt(r.controlUtrIndex), fmt(r.treatedUtrIndex), fmt(r.deltaUtrIndex),
                fmt(r.controlEntropy), fmt(r.treatedEntropy), fmt(r.deltaEntropy), fmt(r.jsDivergence),
                r.controlDominantSite, r.treatedDominantSite, Boolean.toString(r.dominantSiteSwitch),
                fmtSci(r.pvalue), fmtSci(r.qvalue), fmtSci(r.distributionPvalue), fmtSci(r.distributionQvalue),
                r.test, r.distributionTest, r.classification,
                fmt(r.contextDelta), fmt(r.specificityScore), fmtSci(r.contextPvalue), fmtSci(r.contextQvalue), r.specificityClass);
    }

    private static void writeSummary(Path path, List<Result> results) throws IOException {
        Map<String, Map<String, Integer>> m = new TreeMap<>();
        for (Result r : results) m.computeIfAbsent(r.group, k -> new TreeMap<>()).merge(r.classification, 1, Integer::sum);
        try (BufferedWriter bw = Files.newBufferedWriter(path)) {
            bw.write("group\tgenes_tested\tlengthening\tshortening\tcomplex_switch\tcomplex_candidate\tobserved_lengthening\tobserved_shortening\tobserved_complex\tstable_or_no_major_shift\tlow_coverage\tcelltype_enriched");
            bw.newLine();
            for (Map.Entry<String, Map<String, Integer>> e : m.entrySet()) {
                Map<String, Integer> c = e.getValue();
                int total = c.values().stream().mapToInt(Integer::intValue).sum();
                long specific = results.stream().filter(r -> r.group.equals(e.getKey()) &&
                        (r.specificityClass.startsWith("CELLTYPE_ENRICHED_") || r.specificityClass.startsWith("OBSERVED_CELLTYPE_ENRICHED_"))).count();
                int stable = c.getOrDefault("STABLE",0) + c.getOrDefault("NO_MAJOR_OBSERVED_SHIFT",0);
                bw.write(String.join("\t", e.getKey(), Integer.toString(total),
                        Integer.toString(c.getOrDefault("LENGTHENING",0)),
                        Integer.toString(c.getOrDefault("SHORTENING",0)),
                        Integer.toString(c.getOrDefault("COMPLEX_SWITCH",0)),
                        Integer.toString(c.getOrDefault("COMPLEX_SWITCH_CANDIDATE",0)),
                        Integer.toString(c.getOrDefault("OBSERVED_LENGTHENING",0)),
                        Integer.toString(c.getOrDefault("OBSERVED_SHORTENING",0)),
                        Integer.toString(c.getOrDefault("OBSERVED_COMPLEX_SWITCH",0)),
                        Integer.toString(stable), Integer.toString(c.getOrDefault("LOW_COVERAGE",0)), Long.toString(specific)));
                bw.newLine();
            }
        }
    }

    private enum Metric { DELTA_UTR, JS, SPECIFICITY }
    private static void writeNumericMatrix(Path path, List<Result> results, Metric metric) throws IOException {
        Set<String> groups = new TreeSet<>();
        Map<String, String> symbols = new TreeMap<>();
        Map<String, Map<String, Result>> byGene = index(results, groups, symbols);
        try (BufferedWriter bw = Files.newBufferedWriter(path)) {
            bw.write("gene_id\tgene_symbol"); for (String g : groups) bw.write("\t" + g); bw.newLine();
            for (String gene : byGene.keySet()) {
                bw.write(gene + "\t" + symbols.get(gene));
                for (String g : groups) {
                    Result r = byGene.get(gene).get(g);
                    double v = Double.NaN;
                    if (r != null) {
                        switch (metric) {
                            case DELTA_UTR: v = r.deltaUtrIndex; break;
                            case JS: v = r.jsDivergence; break;
                            case SPECIFICITY: v = r.specificityScore; break;
                            default: v = Double.NaN;
                        }
                    }
                    bw.write("\t" + fmt(v));
                }
                bw.newLine();
            }
        }
    }

    private static void writeStringMatrix(Path path, List<Result> results, boolean specificity) throws IOException {
        Set<String> groups = new TreeSet<>();
        Map<String, String> symbols = new TreeMap<>();
        Map<String, Map<String, Result>> byGene = index(results, groups, symbols);
        try (BufferedWriter bw = Files.newBufferedWriter(path)) {
            bw.write("gene_id\tgene_symbol"); for (String g : groups) bw.write("\t" + g); bw.newLine();
            for (String gene : byGene.keySet()) {
                bw.write(gene + "\t" + symbols.get(gene));
                for (String g : groups) {
                    Result r = byGene.get(gene).get(g);
                    bw.write("\t" + (r == null ? "NA" : (specificity ? r.specificityClass : r.classification)));
                }
                bw.newLine();
            }
        }
    }

    private static Map<String, Map<String, Result>> index(List<Result> results, Set<String> groups, Map<String,String> symbols) {
        Map<String, Map<String, Result>> byGene = new TreeMap<>();
        for (Result r : results) {
            groups.add(r.group); symbols.put(r.gene.geneId(), r.gene.geneSymbol());
            byGene.computeIfAbsent(r.gene.geneId(), k -> new HashMap<>()).put(r.group, r);
        }
        return byGene;
    }

    private static String fmt(double x) { return Double.isFinite(x) ? String.format(Locale.ROOT, "%.6f", x) : "NA"; }
    private static String fmtSci(double x) { return Double.isFinite(x) ? String.format(Locale.ROOT, "%.6g", x) : "NA"; }
}
