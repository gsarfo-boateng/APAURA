// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.io;

import io.sc3utr.analysis.ReferenceResult;

import java.io.*;
import java.nio.file.*;
import java.util.*;

public final class ReferenceWriter {
    private ReferenceWriter() {}

    private static final String HEADER = String.join("\t",
            "group","gene_id","gene_symbol","chrom","strand","n_sites","proximal_site","distal_site","pas_sources","max_pas_source_support",
            "total","proximal_fraction","distal_fraction","utr_index","reference_deviation",
            "normalized_entropy","dominant_site","dominant_rank","dominant_fraction","classification",
            "context_reference_delta","context_reference_class");

    public static void writeAll(Path outDir, List<ReferenceResult> results) throws IOException {
        Files.createDirectories(outDir);
        write(outDir.resolve("reference_usage.tsv"), results, null);
        write(outDir.resolve("proximal_biased.tsv"), results, "PROXIMAL_BIASED");
        write(outDir.resolve("distal_biased.tsv"), results, "DISTAL_BIASED");
        write(outDir.resolve("internal_dominant.tsv"), results, "INTERNAL_DOMINANT");
        write(outDir.resolve("diverse_usage.tsv"), results, "DIVERSE_USAGE");
        writeMatrix(outDir.resolve("reference_utr_index_matrix.tsv"), results, false);
        writeMatrix(outDir.resolve("reference_classification_matrix.tsv"), results, true);
        writeContextMatrix(outDir.resolve("reference_context_matrix.tsv"), results);
    }

    private static void write(Path path, List<ReferenceResult> results, String cls) throws IOException {
        try (BufferedWriter bw = Files.newBufferedWriter(path)) {
            bw.write(HEADER); bw.newLine();
            for (ReferenceResult r : results) {
                if (cls != null && !cls.equals(r.classification)) continue;
                bw.write(String.join("\t",
                        r.group, r.gene.geneId(), r.gene.geneSymbol(), r.gene.chrom(), Character.toString(r.gene.strand()),
                        Integer.toString(r.gene.nSites()), r.gene.proximalSiteId(), r.gene.distalSiteId(), r.gene.sourceSummary(), Integer.toString(r.gene.maxSourceSupport()), Long.toString(r.total),
                        fmt(r.proximalFraction), fmt(r.distalFraction), fmt(r.utrIndex), fmt(r.referenceDeviation),
                        fmt(r.normalizedEntropy), r.dominantSite, Integer.toString(r.dominantRank), fmt(r.dominantFraction), r.classification,
                        fmt(r.contextReferenceDelta), r.contextReferenceClass));
                bw.newLine();
            }
        }
    }

    private static void writeMatrix(Path path, List<ReferenceResult> results, boolean classification) throws IOException {
        Set<String> groups = new TreeSet<>();
        Map<String, String> symbols = new TreeMap<>();
        Map<String, Map<String, ReferenceResult>> byGene = new TreeMap<>();
        for (ReferenceResult r : results) {
            groups.add(r.group);
            symbols.put(r.gene.geneId(), r.gene.geneSymbol());
            byGene.computeIfAbsent(r.gene.geneId(), k -> new HashMap<>()).put(r.group, r);
        }
        try (BufferedWriter bw = Files.newBufferedWriter(path)) {
            bw.write("gene_id\tgene_symbol");
            for (String g : groups) bw.write("\t" + g);
            bw.newLine();
            for (String gene : byGene.keySet()) {
                bw.write(gene + "\t" + symbols.get(gene));
                for (String g : groups) {
                    ReferenceResult r = byGene.get(gene).get(g);
                    bw.write("\t" + (r == null ? "NA" : (classification ? r.classification : fmt(r.utrIndex))));
                }
                bw.newLine();
            }
        }
    }


    private static void writeContextMatrix(Path path, List<ReferenceResult> results) throws IOException {
        Set<String> groups = new TreeSet<>();
        Map<String, String> symbols = new TreeMap<>();
        Map<String, Map<String, ReferenceResult>> byGene = new TreeMap<>();
        for (ReferenceResult r : results) {
            groups.add(r.group); symbols.put(r.gene.geneId(), r.gene.geneSymbol());
            byGene.computeIfAbsent(r.gene.geneId(), k -> new HashMap<>()).put(r.group, r);
        }
        try (BufferedWriter bw = Files.newBufferedWriter(path)) {
            bw.write("gene_id\tgene_symbol"); for (String g : groups) bw.write("\t" + g); bw.newLine();
            for (String gene : byGene.keySet()) {
                bw.write(gene + "\t" + symbols.get(gene));
                for (String g : groups) {
                    ReferenceResult r = byGene.get(gene).get(g);
                    bw.write("\t" + (r == null ? "NA" : r.contextReferenceClass));
                }
                bw.newLine();
            }
        }
    }

    private static String fmt(double x) {
        return Double.isFinite(x) ? String.format(Locale.ROOT, "%.6f", x) : "NA";
    }
}
