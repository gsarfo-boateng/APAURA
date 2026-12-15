// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.cli;

import io.sc3utr.model.PolyASite;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Build a strand-aware candidate 3' end catalog from GTF or basic GFF3 annotations. */
public final class GtfSitesCommand {
    private static final class GeneInfo {
        private final String geneId,geneSymbol,chrom; private final char strand;
        GeneInfo(String geneId,String geneSymbol,String chrom,char strand){this.geneId=geneId;this.geneSymbol=geneSymbol;this.chrom=chrom;this.strand=strand;}
        String geneId(){return geneId;} String geneSymbol(){return geneSymbol;} String chrom(){return chrom;} char strand(){return strand;}
    }
    private static final class Tx {
        String txId;
        String geneId;
        String geneSymbol;
        String chrom;
        char strand;
        long min = Long.MAX_VALUE;
        long max = Long.MIN_VALUE;
        void update(long start, long end) { min = Math.min(min, start); max = Math.max(max, end); }
        long threePrimeEnd() { return strand == '+' ? max : min; }
    }

    public void run(String[] argv) throws Exception {
        Args args = new Args(argv);
        if (args.has("--help")) { printHelp(); return; }
        Path annotation = Paths.get(args.require("--annotation"));
        Path out = Paths.get(args.require("--out"));
        int clusterBp = args.getInt("--cluster-bp", 24);
        if (clusterBp < 0) throw new IllegalArgumentException("--cluster-bp must be >=0");

        Map<String, GeneInfo> genes = new HashMap<>();
        Map<String, Tx> transcripts = new LinkedHashMap<>();
        List<String[]> raw = new ArrayList<>();

        try (BufferedReader br = Files.newBufferedReader(annotation)) {
            String line;
            while ((line = br.readLine()) != null) {
                if (line.trim().isEmpty() || line.startsWith("#")) continue;
                String[] f = line.split("\t", -1);
                if (f.length < 9) continue;
                raw.add(f);
                String feature = f[2];
                long start = Long.parseLong(f[3]);
                long end = Long.parseLong(f[4]);
                char strand = f[6].trim().isEmpty() ? '.' : f[6].charAt(0);
                if (strand != '+' && strand != '-') continue;
                Map<String,String> a = parseAttributes(f[8]);

                if (feature.equalsIgnoreCase("gene")) {
                    String gid = firstNonBlank(a.get("gene_id"), a.get("ID"), a.get("gene"));
                    if (gid != null) {
                        gid = stripPrefix(gid, "gene:");
                        String symbol = firstNonBlank(a.get("gene_name"), a.get("Name"), a.get("gene"), gid);
                        genes.put(gid, new GeneInfo(gid, symbol, f[0], strand));
                    }
                }
            }
        }

        // Second pass so that GFF3 transcript->gene relationships are known even if feature order varies.
        for (String[] f : raw) {
            String feature = f[2];
            if (!(feature.equalsIgnoreCase("transcript") || feature.equalsIgnoreCase("mRNA"))) continue;
            char strand = f[6].charAt(0);
            if (strand != '+' && strand != '-') continue;
            Map<String,String> a = parseAttributes(f[8]);
            String txId = firstNonBlank(a.get("transcript_id"), a.get("ID"));
            String gid = firstNonBlank(a.get("gene_id"), a.get("gene"), a.get("Parent"));
            if (txId == null || gid == null) continue;
            txId = stripPrefix(txId, "transcript:");
            txId = stripPrefix(txId, "rna-");
            gid = firstParent(gid);
            gid = stripPrefix(gid, "gene:");
            Tx tx = transcripts.computeIfAbsent(txId, k -> new Tx());
            tx.txId = txId; tx.geneId = gid; tx.chrom = f[0]; tx.strand = strand;
            GeneInfo gi = genes.get(gid);
            tx.geneSymbol = firstNonBlank(a.get("gene_name"), a.get("Name"), gi == null ? null : gi.geneSymbol(), gid);
            tx.update(Long.parseLong(f[3]), Long.parseLong(f[4]));
        }

        // GTFs often have transcript_id directly on exon/UTR records; use them and also extend transcript bounds.
        for (String[] f : raw) {
            String feature = f[2].toLowerCase(Locale.ROOT);
            if (!(feature.equals("exon") || feature.equals("three_prime_utr") || feature.equals("3utr") || feature.equals("utr"))) continue;
            char strand = f[6].charAt(0);
            if (strand != '+' && strand != '-') continue;
            Map<String,String> a = parseAttributes(f[8]);
            String txField = firstNonBlank(a.get("transcript_id"), a.get("Parent"));
            String gid = firstNonBlank(a.get("gene_id"), a.get("gene"));
            if (txField == null) continue;
            for (String rawTx : txField.split(",")) {
                String txId = stripPrefix(rawTx.trim(), "transcript:");
                txId = stripPrefix(txId, "rna-");
                Tx tx = transcripts.computeIfAbsent(txId, k -> new Tx());
                tx.txId = txId;
                if (gid != null) tx.geneId = stripPrefix(firstParent(gid), "gene:");
                if (tx.geneId == null) {
                    // For GFF3 Parent may point to transcript; gene is filled from transcript feature if available.
                    continue;
                }
                tx.chrom = f[0]; tx.strand = strand;
                GeneInfo gi = genes.get(tx.geneId);
                tx.geneSymbol = firstNonBlank(a.get("gene_name"), gi == null ? null : gi.geneSymbol(), tx.geneId);
                tx.update(Long.parseLong(f[3]), Long.parseLong(f[4]));
            }
        }

        Map<String, List<Long>> endsByGene = new LinkedHashMap<>();
        Map<String, Tx> representative = new HashMap<>();
        for (Tx tx : transcripts.values()) {
            if (tx.geneId == null || tx.chrom == null || (tx.strand != '+' && tx.strand != '-') || tx.min == Long.MAX_VALUE) continue;
            endsByGene.computeIfAbsent(tx.geneId, k -> new ArrayList<>()).add(tx.threePrimeEnd());
            representative.putIfAbsent(tx.geneId, tx);
        }

        Files.createDirectories(out.toAbsolutePath().getParent());
        int siteCount = 0;
        int multiSiteGenes = 0;
        try (BufferedWriter bw = Files.newBufferedWriter(out)) {
            bw.write("site_id\tgene_id\tgene_symbol\tchrom\tposition\tstrand\tsources\tsource_count\tmember_sites\tannotation_transcript_support");
            bw.newLine();
            List<String> geneIds = new ArrayList<>(endsByGene.keySet());
            Collections.sort(geneIds);
            for (String gid : geneIds) {
                Tx tx = representative.get(gid);
                List<Long> clustered = cluster(endsByGene.get(gid), tx.strand, clusterBp);
                if (clustered.size() >= 2) multiSiteGenes++;
                int rank = 1;
                for (long pos : clustered) {
                    int support = supportWithin(endsByGene.get(gid), pos, clusterBp);
                    String siteId = sanitize(gid) + "_PAS" + rank++;
                    bw.write(String.join("\t", siteId, gid, tx.geneSymbol, tx.chrom,
                            Long.toString(pos), Character.toString(tx.strand), "GTF_GFF", "1", siteId, Integer.toString(support)));
                    bw.newLine();
                    siteCount++;
                }
            }
        }
        System.out.printf(Locale.ROOT,
                "sc3UTR gtf-sites complete.%nTranscripts parsed: %d%nGenes with transcript ends: %d%nGenes with >=2 annotated 3' ends: %d%nSites emitted: %d%nOutput: %s%n",
                transcripts.size(), endsByGene.size(), multiSiteGenes, siteCount, out.toAbsolutePath());
    }

    private static List<Long> cluster(List<Long> positions, char strand, int window) {
        List<Long> x = new ArrayList<>(positions);
        x.sort(Long::compare);
        List<List<Long>> clusters = new ArrayList<>();
        for (long p : x) {
            if (clusters.isEmpty()) { clusters.add(new ArrayList<>(Collections.singletonList(p))); continue; }
            List<Long> last = clusters.get(clusters.size() - 1);
            long center = Math.round(last.stream().mapToLong(Long::longValue).average().orElse(p));
            if (Math.abs(p - center) <= window) last.add(p); else clusters.add(new ArrayList<>(Collections.singletonList(p)));
        }
        List<Long> centers = new ArrayList<>();
        for (List<Long> c : clusters) centers.add(Math.round(c.stream().mapToLong(Long::longValue).average().getAsDouble()));
        centers.sort(strand == '+' ? Long::compare : (a,b) -> Long.compare(b,a));
        return centers;
    }

    private static int supportWithin(List<Long> positions, long center, int window) {
        int n = 0;
        for (long p : positions) if (Math.abs(p-center) <= window) n++;
        return n;
    }

    private static Map<String,String> parseAttributes(String s) {
        Map<String,String> out = new HashMap<>();
        for (String token : s.split(";")) {
            token = token.trim();
            if (token.isEmpty()) continue;
            int eq = token.indexOf('=');
            if (eq > 0) {
                out.put(token.substring(0, eq).trim(), unquote(token.substring(eq + 1).trim()));
            } else {
                int sp = token.indexOf(' ');
                if (sp > 0) out.put(token.substring(0, sp).trim(), unquote(token.substring(sp + 1).trim()));
            }
        }
        return out;
    }

    private static String unquote(String s) {
        s = s.trim();
        if (s.length() >= 2 && s.startsWith("\"") && s.endsWith("\"")) return s.substring(1, s.length()-1);
        return s;
    }
    private static String firstParent(String s) { return s == null ? null : s.split(",")[0].trim(); }
    private static String stripPrefix(String s, String p) { return s != null && s.startsWith(p) ? s.substring(p.length()) : s; }
    private static String sanitize(String s) { return s.replaceAll("[^A-Za-z0-9_.-]", "_"); }
    @SafeVarargs
    private static <T> T firstNonBlank(T... values) {
        for (T v : values) if (v != null && !v.toString().trim().isEmpty()) return v;
        return null;
    }

    private static void printHelp() {
        System.out.println("sc3utr gtf-sites --annotation annotation.gtf|gff3 --out sites.tsv [--cluster-bp 24]\n" +
                "Build a strand-aware candidate 3-prime end/PAS catalog from transcript annotations.");
    }
}
