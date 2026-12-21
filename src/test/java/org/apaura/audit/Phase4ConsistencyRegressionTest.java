package org.apaura.audit;

import org.apaura.APAURA;
import org.apaura.stats.DirichletMultinomial;
import org.apaura.stats.MathUtil;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

/** Canonical-table consistency, one FDR method, one chi-square tail, explicit run-3seq gene tests. */
class Phase4ConsistencyRegressionTest {
    @TempDir Path tmp;

    private int run(Path log, String... args) throws Exception {
        List<String> cmd = new ArrayList<String>();
        cmd.add(Paths.get(System.getProperty("java.home"), "bin", "java").toString());
        cmd.add("-cp");
        cmd.add(Paths.get(APAURA.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
        cmd.add("org.apaura.APAURA");
        Collections.addAll(cmd, args);
        return new ProcessBuilder(cmd).redirectErrorStream(true).redirectOutput(log.toFile()).start().waitFor();
    }

    private Path direct(String name, String... extra) throws Exception {
        Path out = tmp.resolve(name);
        List<String> a = new ArrayList<String>(Arrays.asList("run-direct", "--samples", "examples/samples.tsv",
            "--gtf", "examples/mini.gtf", "--control", "control", "--case", "treated", "--cluster-distance", "0",
            "--min-total", "1", "--min-gene-reads", "10", "--min-site-reads", "5", "--min-pau", "0.01",
            "--out", out.toString()));
        Collections.addAll(a, extra);
        Path log = tmp.resolve(name + ".log");
        assertEquals(0, run(log, a.toArray(new String[0])), new String(Files.readAllBytes(log), StandardCharsets.UTF_8));
        return out;
    }

    private static List<Map<String, String>> rows(Path tsv) throws IOException {
        List<String> lines = Files.readAllLines(tsv, StandardCharsets.UTF_8);
        String[] h = lines.get(0).split("\t", -1);
        List<Map<String, String>> out = new ArrayList<Map<String, String>>();
        for (String line : lines.subList(1, lines.size())) {
            String[] f = line.split("\t", -1);
            Map<String, String> r = new LinkedHashMap<String, String>();
            for (int i = 0; i < h.length; i++) r.put(h[i], f[i]);
            out.add(r);
        }
        return out;
    }

    @Test void canonicalTablesOmitBetaBinomialOutsideDmPermutation() throws Exception {
        Path out = direct("permutation", "--gene-test", "permutation");
        Map<String, String> gene = rows(out.resolve("apa.tsv")).get(0);
        assertEquals("none", gene.get("changed_mechanisms"));
        assertEquals("none", gene.get("primary_mechanism"));
        assertEquals("shortening", gene.get("apa_direction"), "descriptive direction is kept");
        assertEquals(1.0 / 3.0, Double.parseDouble(gene.get("pvalue")), 1e-9);
        for (Map<String, String> r : rows(out.resolve("apa_events.tsv"))) {
            assertEquals("NA", r.get("pvalue")); assertEquals("NA", r.get("fdr"));
        }
        for (Map<String, String> r : rows(out.resolve("apa_sites.tsv"))) {
            assertEquals("NA", r.get("pvalue")); assertEquals("NA", r.get("fdr"));
        }
        for (Map<String, String> r : rows(out.resolve("details/apa_sites.tsv"))) {
            double p = Double.parseDouble(r.get("pvalue")), q = Double.parseDouble(r.get("fdr"));
            assertTrue(q >= p, "BH q must not fall below p: p=" + p + " q=" + q);
        }
    }

    @Test void dmPermutationKeepsCalibratedColumnsWithBh() throws Exception {
        Path out = direct("dmperm", "--gene-test", "dm-permutation");
        for (Map<String, String> r : rows(out.resolve("apa_sites.tsv"))) {
            assertNotEquals("NA", r.get("pvalue")); assertNotEquals("NA", r.get("fdr"));
        }
        List<Map<String, String>> stats = rows(out.resolve("details/exchangeable_dm_statistics.tsv"));
        assertTrue(stats.get(0).containsKey("fdr_BH"));
        // Two PAS, each with exact p = 1/3 in a 2v2 design: BH q = 1/3 (BY would give 1/2).
        for (Map<String, String> r : stats) {
            if (!"site".equals(r.get("level"))) continue;
            assertEquals(1.0 / 3.0, Double.parseDouble(r.get("fdr_BH")), 1e-9);
        }
    }

    @Test void pAndQUseOneChiSquareTail() {
        for (double lr : new double[]{1e-6, 0.5, 3.84, 13.5, 120, 1400}) {
            assertEquals(Math.exp(DirichletMultinomial.logChiSquareSurvival(lr, 1)), MathUtil.chiSquare1Survival(lr), 0.0);
        }
        double[][] ref = {{1.0, 0.15729920705028516}, {3.0, 2.2090496998585445e-05},
            {-0.5, 1.5204998778130465}, {1e-4, 0.9998871620836666}, {10.0, 2.0884875837625446e-45}};
        for (double[] r : ref) assertEquals(r[1], MathUtil.erfc(r[0]), 1e-13 * r[1], "erfc(" + r[0] + ")");
    }

    @Test void run3SeqGeneTestNamesAreExplicit() throws Exception {
        Path help = tmp.resolve("help.log");
        assertEquals(0, run(help, "run-3seq", "--help"));
        assertTrue(new String(Files.readAllBytes(help), StandardCharsets.UTF_8).contains("--gene-test permutation|ql-dm|moderated-dm|dm-permutation"));
        String[] common = {"--samples", "examples/samples.tsv", "--gtf", "examples/mini.gtf", "--control", "control",
            "--case", "treated", "--cluster-distance", "0", "--min-gene-reads", "10", "--min-site-reads", "5", "--min-pau", "0.01"};
        Path out = tmp.resolve("three");
        List<String> a = new ArrayList<String>(); a.add("run-3seq"); Collections.addAll(a, common); a.add("--out"); a.add(out.toString());
        assertEquals(0, run(tmp.resolve("three.log"), a.toArray(new String[0])));
        assertTrue(Files.readAllLines(out.resolve("run_info.txt"), StandardCharsets.UTF_8).contains("gene_test=ql-dm"));
        assertFalse(Files.exists(out.resolve("details/three_seq_dm.tsv")));
        assertTrue(Files.exists(out.resolve("details/three_seq_ql.tsv")));
        assertTrue(Files.readAllLines(out.resolve("run_info.txt"), StandardCharsets.UTF_8).contains("gene_test_requested=auto"));
        for (String method : Arrays.asList("moderated-dm", "ql-dm", "permutation", "dm-permutation")) {
            List<String> args = new ArrayList<String>(a.subList(0, a.size() - 2));
            Path dir = tmp.resolve("three-" + method);
            Collections.addAll(args, "--gene-test", method, "--out", dir.toString());
            assertEquals(0, run(tmp.resolve(method + ".log"), args.toArray(new String[0])));
            assertTrue(Files.readAllLines(dir.resolve("run_info.txt"), StandardCharsets.UTF_8).contains("gene_test=" + method));
            if ("ql-dm".equals(method)) assertTrue(Files.exists(dir.resolve("details/three_seq_ql.tsv")));
            if ("ql-dm".equals(method)) assertArrayEquals(Files.readAllBytes(out.resolve("apa.tsv")), Files.readAllBytes(dir.resolve("apa.tsv")));
            if ("permutation".equals(method)) {
                assertEquals(1.0 / 3.0, Double.parseDouble(rows(dir.resolve("apa.tsv")).get(0).get("pvalue")), 1e-9);
                assertEquals("limited_permutation_resolution", rows(dir.resolve("details/gene_permutation.tsv")).get(0).get("status"));
            }
        }
        List<String> b = new ArrayList<String>(a.subList(0, a.size() - 2));
        Collections.addAll(b, "--gene-test", "common-dm", "--out", tmp.resolve("bad3").toString());
        assertEquals(2, run(tmp.resolve("bad3.log"), b.toArray(new String[0])));
        List<String> c = new ArrayList<String>(); c.add("run-direct"); Collections.addAll(c, common);
        Collections.addAll(c, "--gene-test", "moderated-dm", "--out", tmp.resolve("badd").toString());
        assertEquals(2, run(tmp.resolve("badd.log"), c.toArray(new String[0])));
    }
}
