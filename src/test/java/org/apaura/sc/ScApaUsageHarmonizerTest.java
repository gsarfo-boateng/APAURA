package org.apaura.sc;

import org.junit.jupiter.api.Test;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

class ScApaUsageHarmonizerTest {

    @Test
    void detectsMultiPasRedistributionWhenDirectionalShiftCancels()
            throws Exception {
        Path dir = Files.createTempDirectory("apaura-sc-redistribution-");
        Path out = Files.createDirectories(dir.resolve("out"));

        write(dir.resolve("sites.tsv"),
                "site_id\tgene_id\tgene_symbol\tchrom\tposition\tstrand\n"
                        + "P1\tG1\tG1\tchr1\t100\t+\n"
                        + "P2\tG1\tG1\tchr1\t200\t+\n"
                        + "P3\tG1\tG1\tchr1\t300\t+\n"
                        + "P4\tG1\tG1\tchr1\t400\t+\n");
        write(dir.resolve("samples.tsv"),
                "sample_id\tcondition\n"
                        + "C1\tcontrol\nC2\tcontrol\n"
                        + "T1\ttreated\nT2\ttreated\n");
        write(dir.resolve("counts.tsv"),
                "sample_id\tgroup\tsite_id\tcount\n"
                        + sample("C1", 25, 25, 25, 25)
                        + sample("C2", 25, 25, 25, 25)
                        + sample("T1", 19, 31, 19, 31)
                        + sample("T2", 19, 31, 19, 31));
        writeLegacy(out.resolve("all_results.tsv"),
                "ALL", "G1", 4,
                "REPLICATED_DIFFERENTIAL",
                "0.50", "0.54", "0.04",
                "0.50", "0.50", "0.01", "0.01",
                "WELCH_T_SAMPLE_UTR_INDEX",
                "SAMPLE_LABEL_PERMUTATION_JS",
                "STABLE");

        writeArchitecture(dir, out, "ALL", "TUTR", "TE1", "TE1", "TE1", "TE1");

        ScApaUsageHarmonizer.run(new String[]{
                "compare",
                "--sites", dir.resolve("sites.tsv").toString(),
                "--samples", dir.resolve("samples.tsv").toString(),
                "--counts", dir.resolve("counts.tsv").toString(),
                "--control", "control",
                "--treated", "treated",
                "--min-tvd", "0.10",
                "--wpi-threshold", "0.10",
                "--out", out.toString()
        });

        Table row = firstDataRow(out.resolve("details/apaura_usage.tsv"));
        assertEquals(0.12, row.d("apd"), 1.0e-9);
        assertEquals(0.04, row.d("delta_wpi"), 1.0e-9);
        assertEquals("yes", row.s("observed_change"));
        assertEquals("yes", row.s("formal_support"));
        assertEquals("redistribution", row.s("apa_direction"));
        assertEquals("redistribution", row.s("apa_classification"));

        Table canonical = firstDataRow(out.resolve("apa.tsv"));
        assertEquals("ALL", canonical.s("group"));
        assertEquals("TUTR", canonical.s("apa_architecture"));
        assertEquals(
                "redistribution",
                canonical.s("apa_direction")
        );
        assertEquals("TUTR", canonical.s("primary_mechanism"));
        assertEquals(0.12, canonical.d("effect_size"), 1.0e-9);
        assertEquals(0.01, canonical.d("pvalue"), 1.0e-9);
        assertEquals(0.01, canonical.d("fdr"), 1.0e-9);

        Table event = firstDataRow(out.resolve("apa_events.tsv"));
        assertEquals("ALL|G1|TUTR", event.s("event_id"));
        assertEquals("TUTR", event.s("mechanism"));
        assertEquals(0.01, event.d("fdr"), 1.0e-9);
    }

    @Test
    void averagesBiologicalSamplePauInsteadOfPoolingDepth()
            throws Exception {
        Path dir = Files.createTempDirectory("apaura-sc-sample-mean-");
        Path out = Files.createDirectories(dir.resolve("out"));

        write(dir.resolve("sites.tsv"),
                "site_id\tgene_id\tgene_symbol\tchrom\tposition\tstrand\n"
                        + "P1\tG1\tG1\tchr1\t100\t+\n"
                        + "P2\tG1\tG1\tchr1\t200\t+\n");
        write(dir.resolve("samples.tsv"),
                "sample_id\tcondition\n"
                        + "C1\tcontrol\nC2\tcontrol\n"
                        + "T1\ttreated\nT2\ttreated\n");
        write(dir.resolve("counts.tsv"),
                "sample_id\tgroup\tsite_id\tcount\n"
                        + "C1\tALL\tP1\t90\nC1\tALL\tP2\t10\n"
                        + "C2\tALL\tP1\t1\nC2\tALL\tP2\t9\n"
                        + "T1\tALL\tP1\t50\nT1\tALL\tP2\t50\n"
                        + "T2\tALL\tP1\t5\nT2\tALL\tP2\t5\n");
        writeLegacy(out.resolve("all_results.tsv"),
                "ALL", "G1", 2,
                "REPLICATED_DIFFERENTIAL",
                "0.50", "0.50", "0.00",
                "1.0", "1.0", "1.0", "1.0",
                "WELCH_T_SAMPLE_UTR_INDEX",
                "FISHER_POOLED_DESCRIPTIVE",
                "STABLE");

        ScApaUsageHarmonizer.run(new String[]{
                "compare",
                "--sites", dir.resolve("sites.tsv").toString(),
                "--samples", dir.resolve("samples.tsv").toString(),
                "--counts", dir.resolve("counts.tsv").toString(),
                "--control", "control",
                "--treated", "treated",
                "--out", out.toString()
        });

        List<String> lines = Files.readAllLines(
                out.resolve("details/apaura_site_usage.tsv"),
                StandardCharsets.UTF_8
        );
        String[] header = lines.get(0).split("\\t", -1);
        String[] p1 = lines.get(1).split("\\t", -1);
        int controlPau = index(header, "control_pau");
        int treatedPau = index(header, "treated_pau");

        // C1 PAU(P1)=0.9 and C2 PAU(P1)=0.1; the biological-sample mean is 0.5.
        assertEquals(0.5, Double.parseDouble(p1[controlPau]), 1.0e-9);
        assertEquals(0.5, Double.parseDouble(p1[treatedPau]), 1.0e-9);

        // Coordinates alone must not imply tandem UTR architecture.
        Table canonical = firstDataRow(out.resolve("apa.tsv"));
        assertEquals("UNRESOLVED", canonical.s("apa_architecture"));
        assertEquals("not_tested", canonical.s("primary_mechanism"));
        assertEquals("not_tested", canonical.s("apa_direction"));
        assertEquals(1, Files.readAllLines(out.resolve("apa_events.tsv"),
                StandardCharsets.UTF_8).size());
        Table site = firstDataRow(out.resolve("apa_sites.tsv"));
        assertEquals("none", site.s("mechanism"));
        assertEquals("NA", site.s("event_id"));
        assertEquals(0.5, site.d("control_usage"), 1.0e-9);
        assertEquals(0.5, site.d("case_usage"), 1.0e-9);
    }

    @Test
    void cellRowsAreAggregatedWithinBiologicalSampleAndGroup()
            throws Exception {
        Path dir = Files.createTempDirectory("apaura-sc-cell-group-");
        Path out = Files.createDirectories(dir.resolve("out"));

        write(dir.resolve("sites.tsv"),
                "site_id\tgene_id\tgene_symbol\tchrom\tposition\tstrand\n"
                        + "P1\tG1\tG1\tchr1\t100\t+\n"
                        + "P2\tG1\tG1\tchr1\t200\t+\n");
        write(dir.resolve("samples.tsv"),
                "sample_id\tcondition\n"
                        + "C1\tcontrol\nC2\tcontrol\n"
                        + "T1\ttreated\nT2\ttreated\n");
        write(dir.resolve("cells.tsv"),
                "sample_id\tbarcode\tcell_type\tcell_subtype\n"
                        + "C1\tC1A\tT\tCD4\nC1\tC1B\tT\tCD4\n"
                        + "C2\tC2A\tT\tCD4\nC2\tC2B\tT\tCD4\n"
                        + "T1\tT1A\tT\tCD4\nT1\tT1B\tT\tCD4\n"
                        + "T2\tT2A\tT\tCD4\nT2\tT2B\tT\tCD4\n");
        write(dir.resolve("counts.tsv"),
                "sample_id\tbarcode\tsite_id\tcount\n"
                        + cell("C1", "C1A", 9, 1)
                        + cell("C1", "C1B", 9, 1)
                        + cell("C2", "C2A", 8, 2)
                        + cell("C2", "C2B", 8, 2)
                        + cell("T1", "T1A", 1, 9)
                        + cell("T1", "T1B", 1, 9)
                        + cell("T2", "T2A", 2, 8)
                        + cell("T2", "T2B", 2, 8));
        writeLegacy(out.resolve("all_results.tsv"),
                "T::CD4", "G1", 2,
                "REPLICATED_DIFFERENTIAL",
                "0.15", "0.85", "0.70",
                "0.001", "0.001", "0.001", "0.001",
                "WELCH_T_SAMPLE_UTR_INDEX",
                "FISHER_POOLED_DESCRIPTIVE",
                "LENGTHENING");

        writeArchitecture(dir, out, "T::CD4", "TUTR", "TE1", "TE1");

        ScApaUsageHarmonizer.run(new String[]{
                "compare",
                "--sites", dir.resolve("sites.tsv").toString(),
                "--samples", dir.resolve("samples.tsv").toString(),
                "--counts", dir.resolve("counts.tsv").toString(),
                "--cells", dir.resolve("cells.tsv").toString(),
                "--group-by", "cell_type,cell_subtype",
                "--control", "control",
                "--treated", "treated",
                "--out", out.toString()
        });

        Table row = firstDataRow(out.resolve("details/apaura_usage.tsv"));
        assertEquals("T::CD4", row.s("group"));
        assertEquals("2", row.s("n_control_samples"));
        assertEquals("2", row.s("n_treated_samples"));
        assertTrue(row.d("delta_wpi") > 0.6);
        assertEquals("lengthening", row.s("apa_direction"));

        Table canonical = firstDataRow(out.resolve("apa.tsv"));
        assertEquals("T::CD4", canonical.s("group"));
        assertEquals("G1", canonical.s("gene_id"));
        // This input deliberately contains a significant legacy Welch p-value
        // and no eligible distribution test: it must not yield a formal call.
        assertEquals("not_tested", canonical.s("primary_mechanism"));
        assertEquals("not_tested", canonical.s("apa_direction"));
        assertEquals("no", row.s("formal_support"));
        assertEquals("NA", canonical.s("fdr"));

        Table site = firstDataRow(out.resolve("apa_sites.tsv"));
        assertEquals("T::CD4", site.s("group"));
        assertEquals("T::CD4|G1|TUTR", site.s("event_id"));
        assertEquals("NA", site.s("pvalue"));
        assertEquals("NA", site.s("fdr"));

        assertTrue(Files.isRegularFile(
                out.resolve("details/apaura_usage.tsv")
        ));
        assertTrue(Files.isRegularFile(
                out.resolve("details/apaura_site_usage.tsv")
        ));
        assertTrue(Files.isRegularFile(
                out.resolve("details/all_results.tsv")
        ));
    }

    @Test
    void canonicalSingleCellHeadersRetainGroupIdentity()
            throws Exception {
        Path dir = Files.createTempDirectory("apaura-sc-canonical-header-");
        Path out = Files.createDirectories(dir.resolve("out"));

        write(dir.resolve("sites.tsv"),
                "site_id\tgene_id\tgene_symbol\tchrom\tposition\tstrand\n"
                        + "P1\tG1\tG1\tchr1\t100\t+\n"
                        + "P2\tG1\tG1\tchr1\t200\t+\n");
        write(dir.resolve("samples.tsv"),
                "sample_id\tcondition\n"
                        + "C1\tcontrol\nC2\tcontrol\n"
                        + "T1\ttreated\nT2\ttreated\n");
        write(dir.resolve("counts.tsv"),
                "sample_id\tgroup\tsite_id\tcount\n"
                        + "C1\tALL\tP1\t9\nC1\tALL\tP2\t1\n"
                        + "C2\tALL\tP1\t9\nC2\tALL\tP2\t1\n"
                        + "T1\tALL\tP1\t1\nT1\tALL\tP2\t9\n"
                        + "T2\tALL\tP1\t1\nT2\tALL\tP2\t9\n");
        writeLegacy(out.resolve("all_results.tsv"),
                "ALL", "G1", 2,
                "REPLICATED_DIFFERENTIAL",
                "0.10", "0.90", "0.80",
                "0.001", "0.001", "1.0", "1.0",
                "WELCH_T_SAMPLE_UTR_INDEX",
                "FISHER_POOLED_DESCRIPTIVE",
                "LENGTHENING");

        ScApaUsageHarmonizer.run(new String[]{
                "compare",
                "--sites", dir.resolve("sites.tsv").toString(),
                "--samples", dir.resolve("samples.tsv").toString(),
                "--counts", dir.resolve("counts.tsv").toString(),
                "--control", "control",
                "--treated", "treated",
                "--out", out.toString()
        });

        List<String> apa = Files.readAllLines(
                out.resolve("apa.tsv"),
                StandardCharsets.UTF_8
        );
        List<String> events = Files.readAllLines(
                out.resolve("apa_events.tsv"),
                StandardCharsets.UTF_8
        );
        List<String> sites = Files.readAllLines(
                out.resolve("apa_sites.tsv"),
                StandardCharsets.UTF_8
        );
        List<String> runInfo = Files.readAllLines(
                out.resolve("run_info.txt"),
                StandardCharsets.UTF_8
        );

        assertTrue(apa.get(0).startsWith(
                "group\tchrom\tstart\tend\tstrand\tgene_id"
        ));
        assertTrue(events.get(0).startsWith(
                "group\tchrom\tstart\tend\tstrand\tgene_id"
        ));
        assertTrue(sites.get(0).startsWith(
                "group\tchrom\tposition\tstrand\tgene_id"
        ));
        assertEquals(
                "output_schema_version=1.0",
                runInfo.get(0)
        );
        assertTrue(runInfo.contains(
                "output_schema_variant=single-cell-grouped"
        ));
    }

    // SC_ARCHITECTURE_REGRESSION_FIXTURES
    // These sidecars represent the inputs to the harmonizer/export stage,
    // not a replacement for the architecture engine's own GTF tests.
    private static void writeArchitecture(Path dir, Path out, String group,
            String architecture, String... families) throws Exception {
        String confidence = "UNRESOLVED".equals(architecture) ? "UNRESOLVED" : "HIGH";
        write(out.resolve("all_results.with_architecture.tsv"),
                "group\tgene_id\tapa_architecture\tarchitecture_confidence\n"
                        + group + "\tG1\t" + architecture + "\t" + confidence + "\n");
        StringBuilder site = new StringBuilder(
                "gene_id\tsite_id\tterminal_exon_family_n\tterminal_exon_families\n");
        for (int i = 0; i < families.length; i++) {
            String family = families[i];
            site.append("G1\tP").append(i + 1).append("\t")
                    .append(family.equals("NA") ? "0" : "1").append("\t")
                    .append(family).append("\n");
        }
        write(dir.resolve("sites.site_architecture.tsv"), site.toString());
    }

    @Test
    void canonicalExportPreservesArchitectureWithoutInventingMechanisms()
            throws Exception {
        String[][] cases = {
                {"ALE", "ALE", "TE1", "TE2", "TE3", "TE4"},
                {"MIXED", "none", "TE1", "TE1", "TE2", "TE3"},
                {"UNRESOLVED", "none", "TE1", "NA", "TE2", "TE3"},
                {"ALE", "none", "TE1", "TE2", "TE3", "NA"}
        };
        for (String[] fixture : cases) {
            String architecture = fixture[0];
            String mechanism = fixture[1];
            Path dir = Files.createTempDirectory("apaura-sc-architecture-");
            Path out = Files.createDirectories(dir.resolve("out"));
            write(dir.resolve("sites.tsv"),
                    "site_id\tgene_id\tgene_symbol\tchrom\tposition\tstrand\n"
                            + "P1\tG1\tG1\tchr1\t100\t+\n"
                            + "P2\tG1\tG1\tchr1\t200\t+\n"
                            + "P3\tG1\tG1\tchr1\t300\t+\n"
                            + "P4\tG1\tG1\tchr1\t400\t+\n");
            write(dir.resolve("samples.tsv"),
                    "sample_id\tcondition\nC1\tcontrol\nC2\tcontrol\n"
                            + "T1\ttreated\nT2\ttreated\n");
            write(dir.resolve("counts.tsv"),
                    "sample_id\tgroup\tsite_id\tcount\n"
                            + sample("C1", 25, 25, 25, 25)
                            + sample("C2", 25, 25, 25, 25)
                            + sample("T1", 19, 31, 19, 31)
                            + sample("T2", 19, 31, 19, 31));
            writeLegacy(out.resolve("all_results.tsv"), "ALL", "G1", 4,
                    "REPLICATED_DIFFERENTIAL", "0.50", "0.54", "0.04",
                    "0.50", "0.50", "0.01", "0.01",
                    "WELCH_T_SAMPLE_UTR_INDEX", "SAMPLE_LABEL_PERMUTATION_JS", "STABLE");
            writeArchitecture(dir, out, "ALL", architecture,
                    fixture[2], fixture[3], fixture[4], fixture[5]);
            ScApaUsageHarmonizer.run(new String[]{
                    "compare", "--sites", dir.resolve("sites.tsv").toString(),
                    "--samples", dir.resolve("samples.tsv").toString(),
                    "--counts", dir.resolve("counts.tsv").toString(),
                    "--control", "control", "--treated", "treated",
                    "--min-tvd", "0.10", "--out", out.toString()
            });
            Table gene = firstDataRow(out.resolve("apa.tsv"));
            assertEquals(architecture, gene.s("apa_architecture"));
            assertEquals("none".equals(mechanism) ? "unresolved" : mechanism, gene.s("primary_mechanism"));
            assertEquals("none".equals(mechanism) ? "unresolved" : mechanism, gene.s("changed_mechanisms"));
            assertEquals("redistribution", gene.s("apa_direction"));
            assertEquals(0.12, gene.d("effect_size"), 1.0e-9);
            assertEquals(0.01, gene.d("pvalue"), 1.0e-9);
            assertEquals(0.01, gene.d("fdr"), 1.0e-9);

            List<String> eventRows = Files.readAllLines(out.resolve("apa_events.tsv"),
                    StandardCharsets.UTF_8);
            Table pas = firstDataRow(out.resolve("apa_sites.tsv"));
            assertEquals(5, Files.readAllLines(out.resolve("apa_sites.tsv"),
                    StandardCharsets.UTF_8).size());
            assertEquals(0.25, pas.d("control_usage"), 1.0e-9);
            assertEquals(0.19, pas.d("case_usage"), 1.0e-9);
            assertEquals(-0.06, pas.d("delta_usage"), 1.0e-9);
            assertEquals("NA", pas.s("pvalue"));
            assertEquals("NA", pas.s("fdr"));
            assertEquals(mechanism, pas.s("mechanism"));
            if ("ALE".equals(mechanism)) {
                assertEquals(2, eventRows.size());
                Table event = firstDataRow(out.resolve("apa_events.tsv"));
                assertEquals("ALE", event.s("mechanism"));
                assertEquals("ALL|G1|ALE", event.s("event_id"));
                assertEquals(event.s("event_id"), pas.s("event_id"));
                assertEquals("redistribution", event.s("apa_direction"));
            } else {
                assertEquals(1, eventRows.size());
                assertEquals("NA", pas.s("event_id"));
            }
        }
    }

    private static String sample(String id, int a, int b, int c, int d) {
        return id + "\tALL\tP1\t" + a + "\n"
                + id + "\tALL\tP2\t" + b + "\n"
                + id + "\tALL\tP3\t" + c + "\n"
                + id + "\tALL\tP4\t" + d + "\n";
    }

    private static String cell(String sample, String barcode, int p1, int p2) {
        return sample + "\t" + barcode + "\tP1\t" + p1 + "\n"
                + sample + "\t" + barcode + "\tP2\t" + p2 + "\n";
    }

    private static void writeLegacy(
            Path path,
            String group,
            String gene,
            int nSites,
            String mode,
            String controlWpi,
            String treatedWpi,
            String deltaWpi,
            String p,
            String q,
            String dp,
            String dq,
            String test,
            String distributionTest,
            String classification
    ) throws Exception {
        write(path,
                "group\tgene_id\tgene_symbol\tchrom\tstrand\tn_sites"
                        + "\tanalysis_mode\tn_control_samples\tn_treated_samples"
                        + "\tcontrol_total\ttreated_total"
                        + "\tcontrol_utr_index\ttreated_utr_index\tdelta_utr_index"
                        + "\tpvalue\tqvalue\tdistribution_pvalue\tdistribution_qvalue"
                        + "\ttest\tdistribution_test\tclassification\n"
                        + group + "\t" + gene + "\t" + gene
                        + "\tchr1\t+\t" + nSites
                        + "\t" + mode + "\t2\t2\t200\t200"
                        + "\t" + controlWpi + "\t" + treatedWpi + "\t" + deltaWpi
                        + "\t" + p + "\t" + q + "\t" + dp + "\t" + dq
                        + "\t" + test + "\t" + distributionTest
                        + "\t" + classification + "\n");
    }

    private static Table firstDataRow(Path path) throws Exception {
        List<String> lines = Files.readAllLines(path, StandardCharsets.UTF_8);
        return new Table(
                lines.get(0).split("\\t", -1),
                lines.get(1).split("\\t", -1)
        );
    }

    private static int index(String[] header, String name) {
        for (int i = 0; i < header.length; i++) {
            if (name.equals(header[i])) {
                return i;
            }
        }
        throw new AssertionError("Missing column: " + name);
    }

    private static void write(Path path, String text) throws Exception {
        Files.write(path, text.getBytes(StandardCharsets.UTF_8));
    }

    private static final class Table {
        private final String[] header;
        private final String[] row;

        Table(String[] header, String[] row) {
            this.header = header;
            this.row = row;
        }

        String s(String column) {
            return row[index(header, column)];
        }

        double d(String column) {
            return Double.parseDouble(s(column));
        }
    }
}
