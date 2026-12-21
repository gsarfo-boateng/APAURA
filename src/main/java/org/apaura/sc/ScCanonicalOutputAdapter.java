package org.apaura.sc;

import org.apaura.output.CanonicalOutputWriter;
import org.apaura.util.Citation;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.HashSet;
import java.util.Set;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/**
 * Presentation-only adapter for APAURA single-cell comparison output.
 *
 * <p>The embedded sc3UTR engine and ScApaUsageHarmonizer remain solely
 * responsible for counting, replicate handling, statistical testing and
 * APA classification. This class only maps their completed output tables
 * into the canonical APAURA result layout.</p>
 */
final class ScCanonicalOutputAdapter {

    private static final String[] APA_COLUMNS = {
            "group",
            "chrom",
            "start",
            "end",
            "strand",
            "gene_id",
            "gene_name",
            "biotype",
            "apa_architecture",
            "apa_direction",
            "changed_mechanisms",
            "primary_mechanism",
            "number_sites",
            "effect_size",
            "pvalue",
            "fdr",
    };

    private static final String[] EVENT_COLUMNS = {
            "group",
            "chrom",
            "start",
            "end",
            "strand",
            "gene_id",
            "gene_name",
            "biotype",
            "event_id",
            "mechanism",
            "number_sites",
            "apa_direction",
            "effect_size",
            "pvalue",
            "fdr",
    };

    private static final String[] SITE_COLUMNS = {
            "group",
            "chrom",
            "position",
            "strand",
            "gene_id",
            "gene_name",
            "event_id",
            "mechanism",
            "feature_id",
            "feature_rank",
            "control_usage",
            "case_usage",
            "delta_usage",
            "pvalue",
            "fdr",
    };

    private ScCanonicalOutputAdapter() {
    }

    static void write(Path outDir, String[] args) throws IOException {
        Path geneInput = outDir.resolve(ScApaUsageHarmonizer.GENE_OUTPUT);
        Path siteInput = outDir.resolve(ScApaUsageHarmonizer.SITE_OUTPUT);
        Path allResults = outDir.resolve("all_results.tsv");

        if (!Files.isRegularFile(geneInput)) {
            throw new IOException(
                    "Missing APAURA single-cell gene output: " + geneInput
            );
        }
        if (!Files.isRegularFile(siteInput)) {
            throw new IOException(
                    "Missing APAURA single-cell site output: " + siteInput
            );
        }

        Table genes = Table.read(geneInput);
        genes.require(
                "group",
                "gene_id",
                "gene_symbol",
                "chrom",
                "strand",
                "n_sites",
                "analysis_mode",
                "apd",
                "apa_direction",
                "evidence_status",
                "primary_pvalue",
                "primary_qvalue",
                "distribution_pvalue",
                "distribution_qvalue",
                "primary_test",
                "distribution_test"
        );

        Table sites = Table.read(siteInput);
        sites.require(
                "group",
                "gene_id",
                "gene_symbol",
                "chrom",
                "strand",
                "site_id",
                "position",
                "site_rank",
                "control_pau",
                "treated_pau",
                "delta_pau"
        );

        // SC_ARCHITECTURE_EXPORT_REPAIR: architecture is not a mechanism call.
        Map<String, Span> spans = spans(sites);
        Map<String, Architecture> architectures = loadArchitectures(outDir);
        Map<String, FamilyScope> scopes = loadFamilyScopes(sites, args);
        double fdrThreshold = Double.parseDouble(arg(args, "--fdr", "0.05"));
        double minTvd = Double.parseDouble(arg(args, "--min-tvd",
                arg(args, "--min-delta", "0.10")));
        Map<String, String> mechanisms = new LinkedHashMap<String, String>();

        List<String[]> apaRows = new ArrayList<String[]>();
        List<String[]> eventRows = new ArrayList<String[]>();
        List<String[]> siteRows = new ArrayList<String[]>();

        for (String[] row : genes.rows) {
            String group = genes.get(row, "group");
            String geneId = genes.get(row, "gene_id");
            Span span = spans.get(key(group, geneId));
            if (span == null) {
                throw new IllegalStateException(
                        "Missing canonical site span for "
                                + group + "/" + geneId
                );
            }

            String k = key(group, geneId);
            Architecture architecture = architectures.get(k);
            if (architecture == null) {
                if (!architectures.isEmpty()) {
                    throw new IOException("Missing architecture annotation for " + k);
                }
                architecture = new Architecture("UNRESOLVED", "UNRESOLVED");
            }
            String mechanism = supportedMechanism(architecture, scopes.get(k));
            mechanisms.put(k, mechanism);
            boolean tutr = "TUTR".equals(mechanism);
            // A one-to-one ALE PAS/family mapping makes PAS redistribution
            // equivalent to terminal-family redistribution. Otherwise the
            // full gene distribution is not a mechanism-specific test.
            // One distribution hypothesis for every eligible gene, regardless of
            // architecture. Welch is not a second source of formal support.
            Evidence evidence = distributionEvidence(genes,row);
            Evidence eventEvidence = evidence;
            boolean observed = parse(genes.get(row, "apd")) >= minTvd;
            boolean mechanismChanged = !"none".equals(mechanism)
                    && eventEvidence.valid && eventEvidence.q <= fdrThreshold && observed;
            String direction = !evidence.valid ? "not_tested"
                    : !observed ? "stable"
                    : tutr ? genes.get(row, "apa_direction") : "redistribution";
            String eventDirection = !eventEvidence.valid ? "not_tested"
                    : !observed ? "stable"
                    : tutr ? genes.get(row, "apa_direction") : "redistribution";
            boolean candidate = evidence.valid && evidence.q <= fdrThreshold && observed;
            String primary = !evidence.valid ? "not_tested"
                    : !candidate ? "none"
                    : mechanismChanged ? mechanism : "unresolved";

            apaRows.add(new String[]{
                    group,
                    genes.get(row, "chrom"),
                    Long.toString(span.start),
                    Long.toString(span.end),
                    genes.get(row, "strand"),
                    geneId,
                    genes.get(row, "gene_symbol"),
                    "NA",
                    architecture.name,
                    direction,
                    primary,
                    primary,
                    genes.get(row, "n_sites"),
                    genes.get(row, "apd"),
                    evidence.pvalue,
                    evidence.fdr,
            });

            // No fabricated events for MIXED, unresolved or ambiguous mappings.
            if (!"none".equals(mechanism)) {
                eventRows.add(new String[]{
                        group,
                        genes.get(row, "chrom"),
                        Long.toString(span.start),
                        Long.toString(span.end),
                        genes.get(row, "strand"),
                        geneId,
                        genes.get(row, "gene_symbol"),
                        "NA",
                        eventId(group, geneId, mechanism),
                        mechanism,
                        genes.get(row, "n_sites"),
                        eventDirection,
                        genes.get(row, "apd"),
                        eventEvidence.pvalue,
                        eventEvidence.fdr,
                });
            }
        }

        for (String[] row : sites.rows) {
            String group = sites.get(row, "group");
            String geneId = sites.get(row, "gene_id");
            String mechanism = mechanisms.get(key(group, geneId));
            if (mechanism == null) {
                throw new IOException("Site has no canonical gene: " + geneId);
            }
            siteRows.add(new String[]{
                    group,
                    sites.get(row, "chrom"),
                    sites.get(row, "position"),
                    sites.get(row, "strand"),
                    geneId,
                    sites.get(row, "gene_symbol"),
                    "none".equals(mechanism) ? "NA" : eventId(group, geneId, mechanism),
                    mechanism,
                    sites.get(row, "site_id"),
                    sites.get(row, "site_rank"),
                    sites.get(row, "control_pau"),
                    sites.get(row, "treated_pau"),
                    sites.get(row, "delta_pau"),
                    "NA",
                    "NA",
            });
        }

        writeTsv(outDir.resolve("apa.tsv"), APA_COLUMNS, apaRows);
        writeTsv(
                outDir.resolve("apa_events.tsv"),
                EVENT_COLUMNS,
                eventRows
        );
        writeTsv(
                outDir.resolve("apa_sites.tsv"),
                SITE_COLUMNS,
                siteRows
        );

        Path details = outDir.resolve("details");
        Files.createDirectories(details);

        // Preserve every generated native compare output once in details/.
        // Explicit names only: never move arbitrary user input files.
        for (String name : new String[]{
                ScApaUsageHarmonizer.GENE_OUTPUT, ScApaUsageHarmonizer.SITE_OUTPUT,
                "all_results.tsv", "all_results.with_architecture.tsv",
                "unified_results.tsv", "unified_results.with_architecture.tsv",
                "lengthening.tsv", "shortening.tsv", "complex_switches.tsv",
                "observed_replicated_events.tsv", "observed_replicated_events.with_architecture.tsv",
                "observed_unreplicated_events.tsv", "observed_unreplicated_events.with_architecture.tsv",
                "celltype_enriched_events.tsv", "celltype_summary.tsv",
                "condition_x_group_interactions.tsv", "classification_matrix.tsv",
                "delta_utr_index_matrix.tsv", "js_divergence_matrix.tsv",
                "specificity_class_matrix.tsv", "specificity_score_matrix.tsv"
        }) {
            Path source = outDir.resolve(name);
            if (Files.isRegularFile(source)) {
                Files.move(source, details.resolve(name), StandardCopyOption.REPLACE_EXISTING);
            }
        }

        Path existingRunInfo = outDir.resolve("run_info.txt");
        if (Files.isRegularFile(existingRunInfo)
                && !isCanonicalRunInfo(existingRunInfo)) {
            copyIfPresent(
                    existingRunInfo,
                    details.resolve("sc3utr_run_info.txt")
            );
        }

        LinkedHashMap<String, String> info =
                new LinkedHashMap<String, String>();

        info.put("apaura_version", Citation.VERSION);
        info.put("output_schema_variant", "single-cell-grouped");
        info.put("mode", "sc");
        info.put("analysis", "compare");
        info.put("reporting_revision", "mechanisms-layout-1");
        info.put("sites", arg(args, "--sites", "NA"));
        info.put("samples", arg(args, "--samples", "NA"));
        info.put("counts", arg(args, "--counts", "NA"));
        info.put("cells", arg(args, "--cells", "NA"));
        info.put("control", arg(args, "--control", "NA"));
        info.put("case", arg(args, "--treated", "NA"));
        info.put(
                "group_by",
                firstNonNull(
                        argOrNull(args, "--group-by"),
                        argOrNull(args, "--group-column"),
                        "cell_type"
                )
        );
        info.put(
                "coordinate_system",
                "positions copied unchanged from the single-cell --sites table; "
                        + "start/end are the analyzed PAS span"
        );
        info.put("mechanism_scope", "TUTR when all PAS map to one high-confidence terminal family; "
                + "ALE redistribution when PAS and families map one-to-one; "
                + "MIXED/unresolved genes have gene-level usage only, no mechanism-specific events");
        info.put("architecture_source", "details/all_results.with_architecture.tsv; "
                + "missing architecture sidecars imply UNRESOLVED");
        info.put("site_mechanism_unassigned", "none; event_id=NA; PAU retained");
        info.put(
                "min_sample_count",
                arg(args, "--min-sample-count", "5")
        );

        String legacyMinDelta = arg(args, "--min-delta", "0.10");
        info.put(
                "effect_threshold",
                arg(args, "--min-tvd", legacyMinDelta)
        );
        info.put(
                "wpi_threshold",
                arg(args, "--wpi-threshold", legacyMinDelta)
        );
        info.put("fdr_threshold", arg(args, "--fdr", "0.05"));
        info.put(
                "effect_size",
                "APD_total_variation_distance_from_existing_apaura_usage"
        );
        String geneTest = arg(args, "--gene-test", "js-permutation");
        info.put("gene_test", geneTest);
        info.put("statistical_validation", "PROVISIONAL: " + ("ql-dm".equals(geneTest)
                ? "sample-pseudobulk QL-DM calibration not established; nominal model-based p-values; "
                : "exchangeability required; ") + "interaction/context tests remain uncalibrated");
        info.put(
                "canonical_pvalue_fdr",
                 "all eligible genes: replicated " + ("ql-dm".equals(geneTest) ? io.sc3utr.analysis.ComparisonEngine.QL_TEST : "SAMPLE_LABEL_PERMUTATION_JS") + " with BH within group; "
                        + "Welch directional statistics are diagnostic only; "
                        + "TUTR and one-to-one ALE events use the corresponding gene test; otherwise NA; "
                        + "no minimum-q selection, no pooled fallback, no patient blocking"
        );
        info.put(
                "classification",
                "gene direction describes observed effects when the selected test is available; "
                        + "TUTR event direction describes observed effects under the corresponding selected test; "
                        + "changed_mechanisms requires eligible event FDR and APD thresholds; "
                        + "not_tested means no eligible canonical test; unresolved means supported gene without resolvable qualifying mechanism; original native results remain in details/apaura_usage.tsv"
        );
        info.put(
                "site_statistics",
                "not provided by the existing single-cell harmonizer; "
                        + "apa_sites.tsv pvalue/fdr are NA"
        );
        info.put(
                "legacy_outputs",
                "preserved once in details/; top level is apa.tsv, apa_events.tsv, apa_sites.tsv, run_info.txt"
        );

        CanonicalOutputWriter.writeRunInfo(
                outDir.resolve("run_info.txt").toFile(),
                info
        );
    }

    private static final class Architecture {
        final String name;
        final String confidence;
        Architecture(String name, String confidence) {
            if (!"TUTR".equals(name) && !"ALE".equals(name)
                    && !"MIXED".equals(name) && !"SINGLE_PAS".equals(name)
                    && !"UNRESOLVED".equals(name)) {
                throw new IllegalArgumentException("Unknown single-cell architecture: " + name);
            }
            this.name = name;
            this.confidence = confidence;
        }
    }

    private static final class FamilyScope {
        final Set<String> families = new HashSet<String>();
        int siteCount;
        boolean complete = true;
    }

    private static Map<String, Architecture> loadArchitectures(Path outDir) throws IOException {
        Map<String, Architecture> result = new LinkedHashMap<String, Architecture>();
        Path path = outDir.resolve("all_results.with_architecture.tsv");
        if (!Files.isRegularFile(path)) return result;
        Table table = Table.read(path);
        table.require("group", "gene_id", "apa_architecture", "architecture_confidence");
        for (String[] row : table.rows) {
            String k = key(table.get(row, "group"), table.get(row, "gene_id"));
            Architecture a = new Architecture(table.get(row, "apa_architecture"),
                    table.get(row, "architecture_confidence"));
            if (result.put(k, a) != null) throw new IOException("Duplicate architecture: " + k);
        }
        return result;
    }

    private static Map<String, FamilyScope> loadFamilyScopes(Table sites, String[] args) throws IOException {
        Map<String, String> families = new LinkedHashMap<String, String>();
        String input = argOrNull(args, "--sites");
        if (input != null) {
            String prefix = input.endsWith(".tsv") ? input.substring(0, input.length()-4) : input;
            Path path = java.nio.file.Paths.get(prefix + ".site_architecture.tsv");
            if (Files.isRegularFile(path)) {
                Table t = Table.read(path);
                t.require("gene_id", "site_id", "terminal_exon_family_n", "terminal_exon_families");
                Set<String> seen = new HashSet<String>();
                for (String[] row : t.rows) {
                    String k = key(t.get(row, "gene_id"), t.get(row, "site_id"));
                    if (!seen.add(k)) throw new IOException("Duplicate site architecture: " + k);
                    String family = t.get(row, "terminal_exon_families");
                    if ("1".equals(t.get(row, "terminal_exon_family_n"))
                            && !family.isEmpty() && !"NA".equalsIgnoreCase(family)
                            && !".".equals(family) && !family.contains(";")) {
                        families.put(k, family);
                    }
                }
            }
        }
        Map<String, FamilyScope> result = new LinkedHashMap<String, FamilyScope>();
        Set<String> seen = new HashSet<String>();
        for (String[] row : sites.rows) {
            String group = sites.get(row, "group");
            String gene = sites.get(row, "gene_id");
            String site = sites.get(row, "site_id");
            String k = key(group, gene);
            if (!seen.add(k + "\t" + site)) throw new IOException("Duplicate canonical PAS: " + site);
            FamilyScope scope = result.get(k);
            if (scope == null) {
                scope = new FamilyScope();
                result.put(k, scope);
            }
            scope.siteCount++;
            String family = families.get(key(gene, site));
            if (family == null) scope.complete = false;
            else scope.families.add(family);
        }
        return result;
    }

    private static String supportedMechanism(Architecture a, FamilyScope scope) {
        if (!"HIGH".equals(a.confidence) || scope == null || !scope.complete || scope.siteCount < 2) {
            return "none";
        }
        if ("TUTR".equals(a.name) && scope.families.size() == 1) return "TUTR";
        if ("ALE".equals(a.name) && scope.families.size() == scope.siteCount) return "ALE";
        return "none";
    }

    private static Evidence distributionEvidence(Table t, String[] row) {
        if (!"REPLICATED_DIFFERENTIAL".equals(t.get(row, "analysis_mode"))
                || (!"SAMPLE_LABEL_PERMUTATION_JS".equals(t.get(row, "distribution_test"))
                && !io.sc3utr.analysis.ComparisonEngine.QL_TEST.equals(t.get(row, "distribution_test")))) {
            return Evidence.na();
        }
        return Evidence.of(t.get(row, "distribution_pvalue"), t.get(row, "distribution_qvalue"));
    }

    private static Map<String, Span> spans(Table sites) {
        Map<String, Span> result =
                new LinkedHashMap<String, Span>();

        for (String[] row : sites.rows) {
            String group = sites.get(row, "group");
            String geneId = sites.get(row, "gene_id");
            long position = Long.parseLong(
                    sites.get(row, "position")
            );

            String key = key(group, geneId);
            Span span = result.get(key);
            if (span == null) {
                span = new Span(position);
                result.put(key, span);
            } else {
                span.include(position);
            }
        }

        return result;
    }

    private static String key(String group, String geneId) {
        return group + "\t" + geneId;
    }

    private static String eventId(String group, String geneId, String mechanism) {
        return group + "|" + geneId + "|" + mechanism;
    }

    private static void writeTsv(
            Path path,
            String[] header,
            List<String[]> rows
    ) throws IOException {
        try (BufferedWriter writer = Files.newBufferedWriter(
                path,
                StandardCharsets.UTF_8
        )) {
            writer.write(join(header));
            writer.newLine();

            for (String[] row : rows) {
                if (row.length != header.length) {
                    throw new IllegalStateException(
                            "Canonical single-cell row has "
                                    + row.length
                                    + " fields; expected "
                                    + header.length
                    );
                }

                writer.write(join(row));
                writer.newLine();
            }
        }
    }

    private static String join(String[] values) {
        StringBuilder builder = new StringBuilder();

        for (int index = 0; index < values.length; index++) {
            if (index > 0) {
                builder.append('\t');
            }
            builder.append(clean(values[index]));
        }

        return builder.toString();
    }

    private static String clean(String value) {
        if (value == null || value.isEmpty()) {
            return "NA";
        }

        return value
                .replace('\t', ' ')
                .replace('\n', ' ')
                .replace('\r', ' ');
    }

    private static void copyIfPresent(
            Path source,
            Path destination
    ) throws IOException {
        if (!Files.isRegularFile(source)) {
            return;
        }

        Files.copy(
                source,
                destination,
                StandardCopyOption.REPLACE_EXISTING
        );
    }

    private static boolean isCanonicalRunInfo(
            Path path
    ) throws IOException {
        List<String> lines = Files.readAllLines(
                path,
                StandardCharsets.UTF_8
        );

        return !lines.isEmpty()
                && lines.get(0).startsWith(
                        "output_schema_version="
                );
    }

    private static String arg(
            String[] args,
            String key,
            String defaultValue
    ) {
        String value = argOrNull(args, key);
        return value == null ? defaultValue : value;
    }

    private static String argOrNull(
            String[] args,
            String key
    ) {
        for (int index = 0; index < args.length; index++) {
            if (!key.equals(args[index])) {
                continue;
            }

            if (index + 1 < args.length
                    && !args[index + 1].startsWith("--")) {
                return args[index + 1];
            }

            return null;
        }

        return null;
    }

    private static String firstNonNull(
            String first,
            String second,
            String fallback
    ) {
        if (first != null) {
            return first;
        }
        if (second != null) {
            return second;
        }
        return fallback;
    }

    private static final class Span {
        long start;
        long end;

        Span(long position) {
            start = position;
            end = position;
        }

        void include(long position) {
            start = Math.min(start, position);
            end = Math.max(end, position);
        }
    }

    private static final class Evidence {
        final boolean valid;
        final String pvalue;
        final String fdr;
        final double q;

        Evidence(
                boolean valid,
                String pvalue,
                String fdr,
                double q
        ) {
            this.valid = valid;
            this.pvalue = pvalue;
            this.fdr = fdr;
            this.q = q;
        }

        static Evidence of(String pvalue, String fdr) {
            double p = parse(pvalue);
            double q = parse(fdr);

            if (!Double.isFinite(p) || !Double.isFinite(q)) {
                return na();
            }

            return new Evidence(
                    true,
                    format(p),
                    format(q),
                    q
            );
        }

        static Evidence na() {
            return new Evidence(
                    false,
                    "NA",
                    "NA",
                    Double.NaN
            );
        }
    }

    private static double parse(String value) {
        if (value == null
                || value.isEmpty()
                || "NA".equalsIgnoreCase(value)
                || "NaN".equalsIgnoreCase(value)) {
            return Double.NaN;
        }

        return Double.parseDouble(value);
    }

    private static String format(double value) {
        if (!Double.isFinite(value)) {
            return "NA";
        }

        return String.format(
                Locale.ROOT,
                "%.10g",
                value
        );
    }

    private static final class Table {
        final Map<String, Integer> index =
                new LinkedHashMap<String, Integer>();
        final List<String[]> rows =
                new ArrayList<String[]>();

        static Table read(Path path) throws IOException {
            List<String> lines = Files.readAllLines(
                    path,
                    StandardCharsets.UTF_8
            );

            if (lines.isEmpty()) {
                throw new IOException(
                        "Empty TSV file: " + path
                );
            }

            Table table = new Table();
            String[] header = lines.get(0).split("\\t", -1);

            for (int index = 0; index < header.length; index++) {
                table.index.put(header[index], index);
            }

            for (int line = 1; line < lines.size(); line++) {
                if (lines.get(line).trim().isEmpty()) {
                    continue;
                }

                String[] row = lines.get(line).split("\\t", -1);
                if (row.length != header.length) {
                    throw new IOException(
                            "Malformed TSV row in "
                                    + path
                                    + " at line "
                                    + (line + 1)
                    );
                }

                table.rows.add(row);
            }

            return table;
        }

        void require(String... columns) {
            for (String column : columns) {
                if (!index.containsKey(column)) {
                    throw new IllegalArgumentException(
                            "Missing required column: " + column
                    );
                }
            }
        }

        String get(String[] row, String column) {
            Integer position = index.get(column);
            if (position == null) {
                throw new IllegalArgumentException(
                        "Missing column: " + column
                );
            }

            return row[position];
        }
    }
}
