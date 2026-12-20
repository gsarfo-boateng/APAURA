// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.architecture;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * sc3UTR APA architecture extension (Java 8, no third-party dependencies).
 *
 * Adds gene/PAS architecture annotations without modifying the core sc3UTR
 * numerical/statistical logic. Architecture classes:
 *   SINGLE_PAS, TUTR, ALE, MIXED, UNRESOLVED
 */
public final class ArchitectureMain {
    private static final String VERSION = "0.9.5-java8+apaura";
    private static final List<String> ARCH_CLASSES = Arrays.asList(
            "SINGLE_PAS", "TUTR", "ALE", "MIXED", "UNRESOLVED");
    private static final Set<String> RESULT_BASENAMES = new LinkedHashSet<String>(Arrays.asList(
            "all_results.tsv",
            "unified_results.tsv",
            "observed_unreplicated_events.tsv",
            "observed_replicated_events.tsv",
            "remodeling_events.tsv",
            "reference_usage.tsv"));

    private ArchitectureMain() {}

    public static void main(String[] args) {
        try { run(args); }
        catch (IllegalArgumentException e) { System.err.println("ERROR: " + e.getMessage()); System.exit(2); }
        catch (Exception e) { e.printStackTrace(System.err); System.exit(1); }
    }

    public static void run(String[] args) throws Exception {
        if (args.length == 0 || "--help".equals(args[0]) || "help".equals(args[0])) {
            printHelp();
            return;
        }
        if ("--version".equals(args[0]) || "version".equals(args[0])) {
            System.out.println("sc3UTR APA architecture extension " + VERSION);
            return;
        }
        String cmd = args[0];
        String[] sub = Arrays.copyOfRange(args, 1, args.length);
        if ("build".equals(cmd) || "annotate-architecture".equals(cmd)) {
            runBuild(sub);
        } else if ("annotate-results".equals(cmd)) {
            runAnnotateResults(sub);
        } else {
            throw new IllegalArgumentException("Unknown architecture command: " + cmd);
        }
    }

    private static void printHelp() {
        System.out.println("sc3UTR APA architecture extension " + VERSION);
        System.out.println("Commands:");
        System.out.println("  build --annotation annotation.gtf|gff3 --sites sites.tsv [--out-prefix PREFIX]");
        System.out.println("        [--cluster-bp 24] [--terminal-exon-anchor-tolerance 0]");
        System.out.println("        [--terminal-exon-extension 24] [--overwrite]");
        System.out.println("  annotate-results --gene-architecture gene_architecture.tsv --results-root DIR [--overwrite]");
    }

    private static void runBuild(String[] args) throws Exception {
        Cli a = new Cli(args);
        if (a.has("--help")) {
            printHelp();
            return;
        }
        Path annotation = Paths.get(a.require("--annotation"));
        Path sites = Paths.get(a.require("--sites"));
        String prefixValue = a.get("--out-prefix", derivePrefix(sites.toString()));
        Path prefix = Paths.get(prefixValue);
        int clusterBp = a.getInt("--cluster-bp", 24);
        int anchorTolerance = a.getInt("--terminal-exon-anchor-tolerance", 0);
        int exonExtension = a.getInt("--terminal-exon-extension", 24);
        boolean overwrite = a.has("--overwrite");
        if (clusterBp < 0 || anchorTolerance < 0 || exonExtension < 0) {
            throw new IllegalArgumentException("distance/tolerance options must be >= 0");
        }
        if (!Files.isRegularFile(annotation)) throw new IllegalArgumentException("Annotation not found: " + annotation);
        if (!Files.isRegularFile(sites)) throw new IllegalArgumentException("Sites file not found: " + sites);

        Path siteOut = Paths.get(prefix.toString() + ".site_architecture.tsv");
        Path geneOut = Paths.get(prefix.toString() + ".gene_architecture.tsv");
        Path summaryOut = Paths.get(prefix.toString() + ".architecture_summary.tsv");
        ensureWritable(siteOut, overwrite);
        ensureWritable(geneOut, overwrite);
        ensureWritable(summaryOut, overwrite);

        System.err.println("[sc3UTR-architecture] annotation: " + annotation);
        System.err.println("[sc3UTR-architecture] sites:      " + sites);
        System.err.println("[sc3UTR-architecture] cluster-bp: " + clusterBp);

        AnnotationData ad = loadAnnotation(annotation);
        List<SiteRow> siteRows = readSites(sites);
        System.err.println("[sc3UTR-architecture] usable annotated transcripts: " + comma(ad.transcripts.size()));
        System.err.println("[sc3UTR-architecture] input PAS rows: " + comma(siteRows.size()));

        ArchitectureData result = buildArchitecture(ad.transcripts, siteRows, clusterBp, anchorTolerance, exonExtension);
        writeSiteArchitecture(siteOut, result.siteRows);
        writeGeneArchitecture(geneOut, result.geneRows);
        writeSummary(summaryOut, result.geneRows);

        Map<String,Integer> counts = new LinkedHashMap<String,Integer>();
        for (String c : ARCH_CLASSES) counts.put(c, 0);
        for (GeneArchitecture g : result.geneRows) counts.put(g.architecture, counts.get(g.architecture) + 1);
        System.err.println("[sc3UTR-architecture] architecture counts:");
        for (String c : ARCH_CLASSES) {
            System.err.printf(Locale.ROOT, "  %-12s %,d%n", c, counts.get(c));
        }
        System.err.println("[sc3UTR-architecture] wrote: " + siteOut);
        System.err.println("[sc3UTR-architecture] wrote: " + geneOut);
        System.err.println("[sc3UTR-architecture] wrote: " + summaryOut);
    }

    private static void runAnnotateResults(String[] args) throws Exception {
        Cli a = new Cli(args);
        if (a.has("--help")) {
            printHelp();
            return;
        }
        Path geneArch = Paths.get(a.require("--gene-architecture"));
        Path resultsRoot = Paths.get(a.require("--results-root"));
        boolean overwrite = a.has("--overwrite");
        if (!Files.isRegularFile(geneArch)) throw new IllegalArgumentException("Gene architecture file not found: " + geneArch);
        if (!Files.isDirectory(resultsRoot)) throw new IllegalArgumentException("Results root not found: " + resultsRoot);

        Map<String,GeneArchitecture> arch = readGeneArchitecture(geneArch);
        List<Path> resultFiles = collectResultFiles(resultsRoot);
        if (resultFiles.isEmpty()) {
            System.err.println("[sc3UTR-architecture] no recognized result TSVs found under: " + resultsRoot);
            return;
        }
        for (Path in : resultFiles) {
            Path out = outputNameForResult(in);
            if (Files.exists(out) && !overwrite) {
                System.err.println("[sc3UTR-architecture] exists; skipping: " + out);
                continue;
            }
            long[] mt = annotateResultFile(in, out, arch);
            double pct = mt[1] == 0 ? 0.0 : 100.0 * mt[0] / mt[1];
            System.err.printf(Locale.ROOT,
                    "[sc3UTR-architecture] annotated %s -> %s (%,d/%,d; %.2f%% matched)%n",
                    in, out, mt[0], mt[1], pct);
        }
    }

    private static String derivePrefix(String sites) {
        return sites.endsWith(".tsv") ? sites.substring(0, sites.length() - 4) : sites;
    }

    private static String comma(long n) {
        return String.format(Locale.ROOT, "%,d", n);
    }

    private static void ensureWritable(Path p, boolean overwrite) throws IOException {
        Path parent = p.toAbsolutePath().getParent();
        if (parent != null) Files.createDirectories(parent);
        if (Files.exists(p) && !overwrite) {
            throw new IllegalArgumentException("Output exists (use --overwrite): " + p);
        }
    }

    // ------------------------------ annotation parser ------------------------------

    private static final class Exon {
        final long start, end;
        Exon(long start, long end) { this.start = start; this.end = end; }
    }

    private static final class Transcript {
        final String txId;
        String geneId, geneSymbol, chrom;
        char strand = '.';
        Long minCoord, maxCoord;
        final List<Exon> exons = new ArrayList<Exon>();
        Transcript(String txId) { this.txId = txId; }
        void updateBounds(long start, long end) {
            if (minCoord == null || start < minCoord) minCoord = start;
            if (maxCoord == null || end > maxCoord) maxCoord = end;
        }
        Long threePrimeEnd() {
            if (minCoord == null || maxCoord == null) return null;
            if (strand == '+') return maxCoord;
            if (strand == '-') return minCoord;
            return null;
        }
        Exon terminalExon() {
            if (exons.isEmpty()) return null;
            Exon best = exons.get(0);
            for (Exon e : exons) {
                if (strand == '+') {
                    if (e.end > best.end || (e.end == best.end && e.start > best.start)) best = e;
                } else if (strand == '-') {
                    if (e.start < best.start || (e.start == best.start && e.end < best.end)) best = e;
                }
            }
            return best;
        }
        Long terminalAnchor() {
            Exon e = terminalExon();
            if (e == null) return null;
            return strand == '+' ? e.start : e.end;
        }
    }

    private static final class AnnotationData {
        final Map<String,Transcript> transcripts;
        AnnotationData(Map<String,Transcript> transcripts) { this.transcripts = transcripts; }
    }

    /**
     * Load only the annotation state needed for APA architecture.
     *
     * This is intentionally a streaming two-pass parser.  Earlier builds kept
     * every GTF/GFF record and every parsed attribute map in memory, which can
     * consume many GB for a full GENCODE annotation and can be killed by Slurm
     * cgroup memory limits.
     *
     * Pass 1 retains only gene symbols and transcript records.
     * Pass 2 streams exon/UTR records into the retained transcript objects.
     */
    private static AnnotationData loadAnnotation(Path annotation) throws IOException {
        final Map<String,String> geneSymbols = new HashMap<String,String>();
        final Map<String,Transcript> txs = new LinkedHashMap<String,Transcript>();

        // Pass 1: genes and transcript/mRNA records only.
        BufferedReader br = Files.newBufferedReader(annotation, StandardCharsets.UTF_8);
        try {
            String line;
            while ((line = br.readLine()) != null) {
                if (line.trim().isEmpty() || line.startsWith("#")) continue;
                String[] f = line.split("\t", -1);
                if (f.length < 9) continue;
                char strand = f[6].trim().isEmpty() ? '.' : f[6].charAt(0);
                if (strand != '+' && strand != '-') continue;

                String feature = f[2];
                if (!("gene".equalsIgnoreCase(feature) ||
                      "transcript".equalsIgnoreCase(feature) ||
                      "mRNA".equalsIgnoreCase(feature))) {
                    continue;
                }

                Map<String,String> attrs = parseAttributes(f[8]);

                if ("gene".equalsIgnoreCase(feature)) {
                    String gid = normalizeGeneId(firstNonBlank(
                            attrs.get("gene_id"), attrs.get("ID"), attrs.get("gene")));
                    if (gid != null) {
                        String sym = firstNonBlank(
                                attrs.get("gene_name"), attrs.get("Name"), attrs.get("gene"), gid);
                        geneSymbols.put(gid, sym == null ? gid : sym);
                    }
                    continue;
                }

                String txid = normalizeTxId(firstNonBlank(attrs.get("transcript_id"), attrs.get("ID")));
                String gid = normalizeGeneId(firstNonBlank(attrs.get("gene_id"), attrs.get("gene"), attrs.get("Parent")));
                if (txid == null || gid == null) continue;

                Transcript tx = txs.get(txid);
                if (tx == null) {
                    tx = new Transcript(txid);
                    txs.put(txid, tx);
                }
                tx.geneId = gid;
                tx.geneSymbol = firstNonBlank(
                        attrs.get("gene_name"), attrs.get("Name"), geneSymbols.get(gid), gid);
                tx.chrom = f[0];
                tx.strand = strand;
                tx.updateBounds(Long.parseLong(f[3]), Long.parseLong(f[4]));
            }
        } finally {
            br.close();
        }

        // Pass 2: stream exon/UTR records.  No GTF/GFF rows are retained.
        br = Files.newBufferedReader(annotation, StandardCharsets.UTF_8);
        try {
            String line;
            while ((line = br.readLine()) != null) {
                if (line.trim().isEmpty() || line.startsWith("#")) continue;
                String[] f = line.split("\t", -1);
                if (f.length < 9) continue;
                char strand = f[6].trim().isEmpty() ? '.' : f[6].charAt(0);
                if (strand != '+' && strand != '-') continue;

                String feature = f[2].toLowerCase(Locale.ROOT);
                if (!("exon".equals(feature) || "three_prime_utr".equals(feature) ||
                      "3utr".equals(feature) || "utr".equals(feature))) {
                    continue;
                }

                Map<String,String> attrs = parseAttributes(f[8]);
                String txField = firstNonBlank(attrs.get("transcript_id"), attrs.get("Parent"));
                String gidAttr = normalizeGeneId(firstNonBlank(attrs.get("gene_id"), attrs.get("gene")));
                if (txField == null) continue;

                long start = Long.parseLong(f[3]);
                long end = Long.parseLong(f[4]);

                for (String raw : txField.split(",")) {
                    String txid = normalizeTxId(raw.trim());
                    if (txid == null) continue;

                    Transcript tx = txs.get(txid);
                    if (tx == null) {
                        tx = new Transcript(txid);
                        txs.put(txid, tx);
                    }
                    if (gidAttr != null) tx.geneId = gidAttr;
                    if (tx.geneId == null) continue;

                    tx.chrom = f[0];
                    tx.strand = strand;
                    tx.geneSymbol = firstNonBlank(
                            attrs.get("gene_name"), geneSymbols.get(tx.geneId), tx.geneSymbol, tx.geneId);
                    tx.updateBounds(start, end);
                    if ("exon".equals(feature)) tx.exons.add(new Exon(start, end));
                }
            }
        } finally {
            br.close();
        }

        Iterator<Map.Entry<String,Transcript>> it = txs.entrySet().iterator();
        while (it.hasNext()) {
            Transcript tx = it.next().getValue();
            if (tx.geneId == null || tx.chrom == null ||
                    (tx.strand != '+' && tx.strand != '-') || tx.threePrimeEnd() == null) {
                it.remove();
            }
        }
        return new AnnotationData(txs);
    }

    private static Map<String,String> parseAttributes(String text) {
        Map<String,String> out = new LinkedHashMap<String,String>();
        String x = text == null ? "" : text.trim();
        if (x.endsWith(";")) x = x.substring(0, x.length() - 1);
        for (String piece : x.split(";")) {
            piece = piece.trim();
            if (piece.isEmpty()) continue;
            int eq = piece.indexOf('=');
            if (eq >= 0) {
                String k = piece.substring(0, eq).trim();
                String v = unquote(piece.substring(eq + 1).trim());
                out.put(k, v);
            } else {
                Matcher m = Pattern.compile("^(\\S+)\\s+(.+)$").matcher(piece);
                if (m.find()) out.put(m.group(1), unquote(m.group(2).trim()));
            }
        }
        return out;
    }

    private static String unquote(String s) {
        if (s != null && s.length() >= 2 && s.startsWith("\"") && s.endsWith("\"")) return s.substring(1, s.length() - 1);
        return s;
    }

    private static String normalizeTxId(String s) {
        if (s == null) return null;
        s = s.trim();
        if (s.startsWith("transcript:")) s = s.substring("transcript:".length());
        if (s.startsWith("rna-")) s = s.substring("rna-".length());
        return s.isEmpty() ? null : s;
    }

    private static String normalizeGeneId(String s) {
        if (s == null) return null;
        s = s.trim();
        int comma = s.indexOf(',');
        if (comma >= 0) s = s.substring(0, comma).trim();
        if (s.startsWith("gene:")) s = s.substring("gene:".length());
        return s.isEmpty() ? null : s;
    }

    private static String firstNonBlank(String... xs) {
        for (String x : xs) if (x != null && !x.trim().isEmpty()) return x.trim();
        return null;
    }

    // ------------------------------ PAS sites ------------------------------

    private static final class SiteRow {
        String siteId, geneId, geneSymbol, chrom;
        long position;
        char strand;
    }

    private static List<SiteRow> readSites(Path sites) throws IOException {
        List<SiteRow> out = new ArrayList<SiteRow>();
        BufferedReader br = Files.newBufferedReader(sites, StandardCharsets.UTF_8);
        try {
            String header = br.readLine();
            if (header == null) throw new IllegalArgumentException("No header found in sites file: " + sites);
            String[] h = header.split("\t", -1);
            Map<String,Integer> ix = index(h);
            for (String req : Arrays.asList("site_id","gene_id","chrom","position","strand")) {
                if (!ix.containsKey(req)) throw new IllegalArgumentException("Sites file is missing required column: " + req);
            }
            String line;
            while ((line = br.readLine()) != null) {
                if (line.isEmpty()) continue;
                String[] f = line.split("\t", -1);
                SiteRow s = new SiteRow();
                s.siteId = get(f, ix.get("site_id"));
                s.geneId = get(f, ix.get("gene_id"));
                s.geneSymbol = ix.containsKey("gene_symbol") ? get(f, ix.get("gene_symbol")) : s.geneId;
                s.chrom = get(f, ix.get("chrom"));
                s.position = Math.round(Double.parseDouble(get(f, ix.get("position"))));
                String st = get(f, ix.get("strand"));
                s.strand = st.isEmpty() ? '.' : st.charAt(0);
                if (s.geneId != null && !s.geneId.isEmpty()) out.add(s);
            }
        } finally { br.close(); }
        return out;
    }

    private static Map<String,Integer> index(String[] header) {
        Map<String,Integer> out = new LinkedHashMap<String,Integer>();
        for (int i=0; i<header.length; i++) out.put(header[i], i);
        return out;
    }

    private static String get(String[] a, int i) { return i >= 0 && i < a.length ? a[i] : ""; }

    // ------------------------------ architecture ------------------------------

    private static final class PasCluster {
        long representative;
        final List<Transcript> members = new ArrayList<Transcript>();
    }

    private static List<PasCluster> clusterTranscripts(List<Transcript> txs, final char strand, int clusterBp) {
        List<Transcript> ordered = new ArrayList<Transcript>(txs);
        Collections.sort(ordered, new Comparator<Transcript>() {
            public int compare(Transcript a, Transcript b) { return Long.compare(a.threePrimeEnd(), b.threePrimeEnd()); }
        });
        List<PasCluster> clusters = new ArrayList<PasCluster>();
        for (Transcript tx : ordered) {
            long pos = tx.threePrimeEnd();
            if (clusters.isEmpty()) {
                PasCluster c = new PasCluster(); c.members.add(tx); c.representative = pos; clusters.add(c);
            } else {
                PasCluster last = clusters.get(clusters.size()-1);
                long mean = roundedMeanEnds(last.members, false);
                if (Math.abs(pos - mean) <= clusterBp) {
                    last.members.add(tx);
                    last.representative = roundedMeanEnds(last.members, false);
                } else {
                    PasCluster c = new PasCluster(); c.members.add(tx); c.representative = pos; clusters.add(c);
                }
            }
        }
        Collections.sort(clusters, new Comparator<PasCluster>() {
            public int compare(PasCluster a, PasCluster b) {
                int c = Long.compare(a.representative, b.representative);
                return strand == '-' ? -c : c;
            }
        });
        return clusters;
    }

    private static long roundedMeanEnds(List<Transcript> txs, boolean anchors) {
        double sum = 0.0;
        for (Transcript tx : txs) sum += anchors ? tx.terminalAnchor() : tx.threePrimeEnd();
        return Math.round(sum / txs.size());
    }

    private static Map<String,String> terminalFamilies(List<Transcript> txs, final int tolerance) {
        final Map<String,String> out = new HashMap<String,String>();
        Map<String,List<Transcript>> byContext = new LinkedHashMap<String,List<Transcript>>();
        for (Transcript tx : txs) {
            Long anchor = tx.terminalAnchor();
            if (anchor == null || tx.chrom == null) continue;
            String key = tx.chrom + "\t" + tx.strand;
            List<Transcript> list = byContext.get(key);
            if (list == null) { list = new ArrayList<Transcript>(); byContext.put(key, list); }
            list.add(tx);
        }
        for (Map.Entry<String,List<Transcript>> en : byContext.entrySet()) {
            final char strand = en.getKey().charAt(en.getKey().length()-1);
            List<Transcript> list = en.getValue();
            Collections.sort(list, new Comparator<Transcript>() {
                public int compare(Transcript a, Transcript b) {
                    int c = Long.compare(a.terminalAnchor(), b.terminalAnchor());
                    return strand == '-' ? -c : c;
                }
            });
            List<List<Transcript>> groups = new ArrayList<List<Transcript>>();
            for (Transcript tx : list) {
                if (groups.isEmpty()) {
                    List<Transcript> g = new ArrayList<Transcript>(); g.add(tx); groups.add(g);
                } else {
                    List<Transcript> last = groups.get(groups.size()-1);
                    long mean = roundedMeanEnds(last, true);
                    if (Math.abs(tx.terminalAnchor() - mean) <= tolerance) last.add(tx);
                    else { List<Transcript> g = new ArrayList<Transcript>(); g.add(tx); groups.add(g); }
                }
            }
            for (int i=0; i<groups.size(); i++) {
                List<Transcript> g = groups.get(i);
                long mean = roundedMeanEnds(g, true);
                String fam = "TE" + (i+1) + "@" + g.get(0).chrom + ":" + mean + ":" + strand;
                for (Transcript tx : g) out.put(tx.txId, fam);
            }
        }
        return out;
    }

    private static boolean containsTerminalExon(Transcript tx, long pos, int extension) {
        Exon e = tx.terminalExon();
        return e != null && pos >= (e.start - extension) && pos <= (e.end + extension);
    }

    private static final class SiteArchitecture {
        SiteRow site;
        int rank, nSites, transcriptSupportN, familyN, nFamiliesGene;
        String transcriptSupport, families, architecture, confidence, mapping;
    }

    private static final class GeneArchitecture {
        String geneId, geneSymbol, chrom, architecture, confidence;
        char strand;
        int nTranscripts, nSites, nFamilies, unresolvedSites;
        String pasIds, pasPositions, terminalFamilies, transcriptIds;
    }

    private static final class ArchitectureData {
        final List<SiteArchitecture> siteRows = new ArrayList<SiteArchitecture>();
        final List<GeneArchitecture> geneRows = new ArrayList<GeneArchitecture>();
    }

    private static ArchitectureData buildArchitecture(Map<String,Transcript> txs, List<SiteRow> sites,
                                                       int clusterBp, int anchorTolerance, int exonExtension) {
        Map<String,List<Transcript>> txByGene = new LinkedHashMap<String,List<Transcript>>();
        for (Transcript tx : txs.values()) {
            List<Transcript> list = txByGene.get(tx.geneId);
            if (list == null) { list = new ArrayList<Transcript>(); txByGene.put(tx.geneId, list); }
            list.add(tx);
        }
        Map<String,List<SiteRow>> sitesByGene = new LinkedHashMap<String,List<SiteRow>>();
        for (SiteRow s : sites) {
            List<SiteRow> list = sitesByGene.get(s.geneId);
            if (list == null) { list = new ArrayList<SiteRow>(); sitesByGene.put(s.geneId, list); }
            list.add(s);
        }

        List<String> genes = new ArrayList<String>(sitesByGene.keySet());
        Collections.sort(genes);
        ArchitectureData out = new ArchitectureData();

        for (String gid : genes) {
            List<SiteRow> gs = sitesByGene.get(gid);
            List<Transcript> gt = txByGene.get(gid);
            if (gt == null) gt = Collections.emptyList();
            final char strand = gs.get(0).strand;
            Map<String,String> famByTx = terminalFamilies(gt, anchorTolerance);

            Map<Long,PasCluster> reconstructed = new HashMap<Long,PasCluster>();
            if (!gt.isEmpty()) for (PasCluster c : clusterTranscripts(gt, strand, clusterBp)) reconstructed.put(c.representative, c);

            Map<String,Set<String>> siteFams = new LinkedHashMap<String,Set<String>>();
            Map<String,Set<String>> siteTxs = new LinkedHashMap<String,Set<String>>();
            Map<String,String> modes = new LinkedHashMap<String,String>();
            int unresolved = 0;
            boolean ambiguousFamilySite = false;

            List<SiteRow> orderedSites = new ArrayList<SiteRow>(gs);
            Collections.sort(orderedSites, new Comparator<SiteRow>() {
                public int compare(SiteRow a, SiteRow b) {
                    int c = Long.compare(a.position, b.position);
                    return strand == '-' ? -c : c;
                }
            });

            for (SiteRow s : orderedSites) {
                Set<String> fams = new LinkedHashSet<String>();
                Set<String> tids = new LinkedHashSet<String>();
                String mode = "UNRESOLVED";
                PasCluster c = reconstructed.get(s.position);
                if (c != null) {
                    for (Transcript tx : c.members) {
                        tids.add(tx.txId);
                        String fam = famByTx.get(tx.txId);
                        if (fam != null) fams.add(fam);
                    }
                    mode = "EXACT_GTF_CLUSTER";
                } else {
                    for (Transcript tx : gt) {
                        if (Math.abs(tx.threePrimeEnd() - s.position) <= clusterBp) {
                            tids.add(tx.txId);
                            String fam = famByTx.get(tx.txId);
                            if (fam != null) fams.add(fam);
                        }
                    }
                    if (!fams.isEmpty()) mode = "NEAR_ANNOTATED_END";
                    if (fams.isEmpty()) {
                        for (Transcript tx : gt) {
                            if (containsTerminalExon(tx, s.position, exonExtension)) {
                                tids.add(tx.txId);
                                String fam = famByTx.get(tx.txId);
                                if (fam != null) fams.add(fam);
                            }
                        }
                        if (!fams.isEmpty()) mode = "TERMINAL_EXON_CONTAINMENT";
                    }
                }
                if (fams.isEmpty()) unresolved++;
                if (fams.size() > 1) ambiguousFamilySite = true;
                siteFams.put(s.siteId, fams);
                siteTxs.put(s.siteId, tids);
                modes.put(s.siteId, mode);
            }

            Set<String> allFams = new LinkedHashSet<String>();
            for (Set<String> fs : siteFams.values()) allFams.addAll(fs);
            int nSites = orderedSites.size();
            String architecture;
            if (nSites <= 1) architecture = "SINGLE_PAS";
            else if (unresolved > 0 || allFams.isEmpty() || ambiguousFamilySite) architecture = "UNRESOLVED";
            else if (allFams.size() == 1) architecture = "TUTR";
            else {
                Map<String,Integer> famSiteCounts = new LinkedHashMap<String,Integer>();
                for (Set<String> fs : siteFams.values()) for (String f : fs) famSiteCounts.put(f, famSiteCounts.containsKey(f) ? famSiteCounts.get(f)+1 : 1);
                boolean tandemComponent = false;
                for (int n : famSiteCounts.values()) if (n >= 2) { tandemComponent = true; break; }
                architecture = tandemComponent ? "MIXED" : "ALE";
            }

            Set<String> modeSet = new LinkedHashSet<String>(modes.values());
            String confidence;
            if (unresolved > 0 || ambiguousFamilySite) confidence = "UNRESOLVED";
            else if (modeSet.size() == 1 && modeSet.contains("EXACT_GTF_CLUSTER")) confidence = "HIGH";
            else if (modeSet.contains("TERMINAL_EXON_CONTAINMENT")) confidence = "MODERATE";
            else confidence = "HIGH_MODERATE";

            Set<String> txIdsGene = new TreeSet<String>();
            for (Transcript tx : gt) txIdsGene.add(tx.txId);

            for (int i=0; i<orderedSites.size(); i++) {
                SiteRow s = orderedSites.get(i);
                SiteArchitecture sa = new SiteArchitecture();
                sa.site = s; sa.rank = i+1; sa.nSites = nSites;
                sa.transcriptSupportN = siteTxs.get(s.siteId).size();
                sa.transcriptSupport = joinSorted(siteTxs.get(s.siteId));
                sa.familyN = siteFams.get(s.siteId).size();
                sa.families = joinSorted(siteFams.get(s.siteId));
                sa.nFamiliesGene = allFams.size(); sa.architecture = architecture;
                sa.confidence = confidence; sa.mapping = modes.get(s.siteId);
                out.siteRows.add(sa);
            }

            GeneArchitecture ga = new GeneArchitecture();
            SiteRow first = orderedSites.get(0);
            ga.geneId = first.geneId; ga.geneSymbol = first.geneSymbol; ga.chrom = first.chrom; ga.strand = first.strand;
            ga.nTranscripts = txIdsGene.size(); ga.nSites = nSites; ga.nFamilies = allFams.size();
            ga.architecture = architecture; ga.confidence = confidence; ga.unresolvedSites = unresolved;
            List<String> pids = new ArrayList<String>(); List<String> ppos = new ArrayList<String>();
            for (SiteRow s : orderedSites) { pids.add(s.siteId); ppos.add(Long.toString(s.position)); }
            ga.pasIds = join(pids, ";"); ga.pasPositions = join(ppos, ";"); ga.terminalFamilies = joinSorted(allFams); ga.transcriptIds = join(new ArrayList<String>(txIdsGene), ";");
            out.geneRows.add(ga);
        }
        return out;
    }

    private static String joinSorted(Collection<String> xs) {
        List<String> x = new ArrayList<String>(xs); Collections.sort(x); return join(x, ";");
    }
    private static String join(List<String> xs, String sep) {
        StringBuilder sb = new StringBuilder();
        for (int i=0; i<xs.size(); i++) { if (i>0) sb.append(sep); sb.append(xs.get(i)); }
        return sb.toString();
    }

    // ------------------------------ writers ------------------------------

    private static void writeSiteArchitecture(Path path, List<SiteArchitecture> rows) throws IOException {
        BufferedWriter w = Files.newBufferedWriter(path, StandardCharsets.UTF_8);
        try {
            w.write("site_id\tgene_id\tgene_symbol\tchrom\tposition\tstrand\tpas_rank\tn_sites\ttranscript_support_n\ttranscript_support\tterminal_exon_family_n\tterminal_exon_families\tn_terminal_exon_families_gene\tapa_architecture\tarchitecture_confidence\tarchitecture_mapping\n");
            for (SiteArchitecture r : rows) {
                SiteRow s = r.site;
                w.write(tsv(s.siteId, s.geneId, s.geneSymbol, s.chrom, Long.toString(s.position), Character.toString(s.strand),
                        Integer.toString(r.rank), Integer.toString(r.nSites), Integer.toString(r.transcriptSupportN), r.transcriptSupport,
                        Integer.toString(r.familyN), r.families, Integer.toString(r.nFamiliesGene), r.architecture, r.confidence, r.mapping));
                w.newLine();
            }
        } finally { w.close(); }
    }

    private static void writeGeneArchitecture(Path path, List<GeneArchitecture> rows) throws IOException {
        BufferedWriter w = Files.newBufferedWriter(path, StandardCharsets.UTF_8);
        try {
            w.write("gene_id\tgene_symbol\tchrom\tstrand\tn_transcripts\tn_sites\tn_terminal_exon_families\tapa_architecture\tarchitecture_confidence\tunresolved_sites\tpas_ids\tpas_positions\tterminal_exon_families\ttranscript_ids\n");
            for (GeneArchitecture g : rows) {
                w.write(tsv(g.geneId, g.geneSymbol, g.chrom, Character.toString(g.strand), Integer.toString(g.nTranscripts), Integer.toString(g.nSites),
                        Integer.toString(g.nFamilies), g.architecture, g.confidence, Integer.toString(g.unresolvedSites), g.pasIds, g.pasPositions, g.terminalFamilies, g.transcriptIds));
                w.newLine();
            }
        } finally { w.close(); }
    }

    private static void writeSummary(Path path, List<GeneArchitecture> rows) throws IOException {
        Map<String,Integer> counts = new LinkedHashMap<String,Integer>(); for (String c : ARCH_CLASSES) counts.put(c, 0);
        for (GeneArchitecture g : rows) counts.put(g.architecture, counts.get(g.architecture)+1);
        BufferedWriter w = Files.newBufferedWriter(path, StandardCharsets.UTF_8);
        try {
            w.write("apa_architecture\tn_genes\tpercent_genes\n");
            for (String c : ARCH_CLASSES) {
                int n = counts.get(c); double pct = rows.isEmpty() ? 0.0 : 100.0*n/rows.size();
                w.write(c + "\t" + n + "\t" + String.format(Locale.ROOT, "%.4f", pct)); w.newLine();
            }
        } finally { w.close(); }
    }

    private static String tsv(String... xs) {
        StringBuilder sb = new StringBuilder();
        for (int i=0; i<xs.length; i++) { if (i>0) sb.append('\t'); sb.append(xs[i] == null ? "" : xs[i]); }
        return sb.toString();
    }

    // ------------------------------ result annotation ------------------------------

    private static Map<String,GeneArchitecture> readGeneArchitecture(Path p) throws IOException {
        Map<String,GeneArchitecture> out = new HashMap<String,GeneArchitecture>();
        BufferedReader br = Files.newBufferedReader(p, StandardCharsets.UTF_8);
        try {
            String hline = br.readLine(); if (hline == null) return out;
            Map<String,Integer> ix = index(hline.split("\t", -1));
            String line;
            while ((line = br.readLine()) != null) {
                if (line.isEmpty()) continue;
                String[] f = line.split("\t", -1);
                GeneArchitecture g = new GeneArchitecture();
                g.geneId = get(f, ix.get("gene_id"));
                g.geneSymbol = get(f, ix.get("gene_symbol"));
                g.architecture = get(f, ix.get("apa_architecture"));
                g.confidence = get(f, ix.get("architecture_confidence"));
                g.nTranscripts = parseIntSafe(get(f, ix.get("n_transcripts")));
                g.nFamilies = parseIntSafe(get(f, ix.get("n_terminal_exon_families")));
                g.pasIds = get(f, ix.get("pas_ids")); g.pasPositions = get(f, ix.get("pas_positions")); g.terminalFamilies = get(f, ix.get("terminal_exon_families"));
                out.put(g.geneId, g);
                String stripped = stripVersion(g.geneId);
                if (!out.containsKey(stripped)) out.put(stripped, g);
            }
        } finally { br.close(); }
        return out;
    }

    private static int parseIntSafe(String s) { try { return Integer.parseInt(s); } catch (Exception e) { return 0; } }
    private static String stripVersion(String s) { return s == null ? null : s.replaceFirst("\\.\\d+$", ""); }

    private static List<Path> collectResultFiles(Path root) throws IOException {
        final List<Path> out = new ArrayList<Path>();
        Files.walkFileTree(root, new SimpleFileVisitor<Path>() {
            @Override public FileVisitResult visitFile(Path file, BasicFileAttributes attrs) {
                String n = file.getFileName().toString();
                if (RESULT_BASENAMES.contains(n) && !n.contains(".with_architecture.")) out.add(file);
                return FileVisitResult.CONTINUE;
            }
        });
        Collections.sort(out);
        return out;
    }

    private static Path outputNameForResult(Path in) {
        String n = in.getFileName().toString();
        String out = n.endsWith(".tsv") ? n.substring(0,n.length()-4) + ".with_architecture.tsv" : n + ".with_architecture.tsv";
        return in.resolveSibling(out);
    }

    private static long[] annotateResultFile(Path in, Path out, Map<String,GeneArchitecture> arch) throws IOException {
        BufferedReader br = Files.newBufferedReader(in, StandardCharsets.UTF_8);
        BufferedWriter bw = Files.newBufferedWriter(out, StandardCharsets.UTF_8);
        long matched=0,total=0;
        try {
            String hline = br.readLine();
            if (hline == null) throw new IllegalArgumentException("No header in result file: " + in);
            String[] h = hline.split("\t", -1); Map<String,Integer> ix = index(h);
            if (!ix.containsKey("gene_id")) throw new IllegalArgumentException("Result file has no gene_id column: " + in);
            List<String> add = Arrays.asList("apa_architecture","architecture_confidence","n_transcripts_annotation","n_terminal_exon_families","architecture_pas_ids","architecture_pas_positions","terminal_exon_families");
            List<String> oh = new ArrayList<String>(Arrays.asList(h));
            for (String x : add) if (!ix.containsKey(x)) oh.add(x);
            bw.write(join(oh, "\t")); bw.newLine();
            String line;
            while ((line = br.readLine()) != null) {
                String[] f = line.split("\t", -1); total++;
                String gid = get(f, ix.get("gene_id"));
                GeneArchitecture g = arch.get(gid); if (g == null) g = arch.get(stripVersion(gid));
                List<String> vals = new ArrayList<String>(Arrays.asList(f));
                while (vals.size() < h.length) vals.add("");
                Map<String,String> addv = new LinkedHashMap<String,String>();
                if (g != null) {
                    matched++;
                    addv.put("apa_architecture", g.architecture); addv.put("architecture_confidence", g.confidence);
                    addv.put("n_transcripts_annotation", Integer.toString(g.nTranscripts)); addv.put("n_terminal_exon_families", Integer.toString(g.nFamilies));
                    addv.put("architecture_pas_ids", g.pasIds); addv.put("architecture_pas_positions", g.pasPositions); addv.put("terminal_exon_families", g.terminalFamilies);
                } else {
                    addv.put("apa_architecture", "UNRESOLVED"); addv.put("architecture_confidence", "UNRESOLVED");
                    addv.put("n_transcripts_annotation", ""); addv.put("n_terminal_exon_families", ""); addv.put("architecture_pas_ids", ""); addv.put("architecture_pas_positions", ""); addv.put("terminal_exon_families", "");
                }
                // Preserve existing columns if a table already contains them, otherwise append.
                for (String x : add) {
                    Integer pos = ix.get(x);
                    if (pos != null && pos < vals.size()) vals.set(pos, addv.get(x));
                    else vals.add(addv.get(x));
                }
                bw.write(join(vals, "\t")); bw.newLine();
            }
        } finally { br.close(); bw.close(); }
        return new long[]{matched,total};
    }

    // ------------------------------ tiny CLI parser ------------------------------

    private static final class Cli {
        private final Map<String,String> values = new LinkedHashMap<String,String>();
        private final Set<String> flags = new LinkedHashSet<String>();
        Cli(String[] args) {
            for (int i=0; i<args.length; i++) {
                String x = args[i];
                if (!x.startsWith("--")) throw new IllegalArgumentException("Unexpected argument: " + x);
                if (i+1 < args.length && !args[i+1].startsWith("--")) values.put(x, args[++i]);
                else flags.add(x);
            }
        }
        boolean has(String k) { return flags.contains(k) || values.containsKey(k); }
        String require(String k) { String v = values.get(k); if (v == null || v.isEmpty()) throw new IllegalArgumentException("Missing required option: " + k); return v; }
        String get(String k, String d) { String v = values.get(k); return v == null ? d : v; }
        int getInt(String k, int d) { String v = values.get(k); if (v == null) return d; try { return Integer.parseInt(v); } catch (NumberFormatException e) { throw new IllegalArgumentException("Invalid integer for " + k + ": " + v); } }
    }
}
