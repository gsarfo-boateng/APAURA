package org.apaura.output;

import org.apaura.analysis.ArchitectureAnalysis;
import org.apaura.analysis.DifferentialApa;
import org.apaura.model.SiteCluster;
import org.apaura.util.Citation;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/**
 * Presentation-only adapter for the existing direct-RNA / IsoQuant APA model.
 *
 * <p>This class does not perform statistical tests or alter APA classification.
 * It maps already-computed DifferentialApa and ArchitectureAnalysis values into
 * the canonical APAURA output schema.</p>
 */
public final class LongReadCanonicalAdapter {

    private static final String[] EVENT_MECHANISMS = {
            "TUTR",
            "ALE",
            "IPA",
            "internal_exon"
    };

    private LongReadCanonicalAdapter() {
    }

    public static void write(
            File outputDirectory,
            String sampleSheet,
            String gtf,
            String inputFormat,
            String control,
            String caseCondition,
            int clusterDistance,
            String clusterRepresentative,
            int minGeneReads,
            int minSiteReads,
            double minPau,
            double minDeltaPau,
            double fdr,
            double wpiThreshold,
            double internalExonThreshold,
            double aleThreshold,
            double ipaThreshold,
            double tutrThreshold,
            List<SiteCluster> retainedSites,
            DifferentialApa.Results differential,
            Map<String, ArchitectureAnalysis.Metrics> architecture
    ) throws IOException {
        write(
                outputDirectory,
                sampleSheet,
                gtf,
                inputFormat,
                control,
                caseCondition,
                clusterDistance,
                clusterRepresentative,
                minGeneReads,
                minSiteReads,
                minPau,
                minDeltaPau,
                fdr,
                wpiThreshold,
                internalExonThreshold,
                aleThreshold,
                ipaThreshold,
                tutrThreshold,
                retainedSites,
                differential,
                architecture,
                "ks", "ks", -1, -1
        );
    }

    public static void write(
            File outputDirectory,
            String sampleSheet,
            String gtf,
            String inputFormat,
            String control,
            String caseCondition,
            int clusterDistance,
            String clusterRepresentative,
            int minGeneReads,
            int minSiteReads,
            double minPau,
            double minDeltaPau,
            double fdr,
            double wpiThreshold,
            double internalExonThreshold,
            double aleThreshold,
            double ipaThreshold,
            double tutrThreshold,
            List<SiteCluster> retainedSites,
            DifferentialApa.Results differential,
            Map<String, ArchitectureAnalysis.Metrics> architecture,
            String geneTest,
            String requestedGeneTest,
            int nControl,
            int nCase
    ) throws IOException {
        boolean threePrimeSeq = inputFormat != null
                && inputFormat.toLowerCase(Locale.ROOT).startsWith("3seq:");
        // The beta-binomial site LRT is liberal at small n (null rejection
        // 0.08-0.20 at nominal 0.05 for 2-5 replicates). Outside dm-permutation
        // its p/FDR and the calls gated on them stay in details/ only.
        boolean siteLrtDiagnosticOnly = !"dm-permutation".equals(geneTest);

        Map<String, List<SiteCluster>> sitesByGene = groupSites(retainedSites);
        Map<String, List<DifferentialApa.SiteResult>> testsByGene =
                groupTests(differential.sites);

        List<Map<String, String>> apaRows =
                new ArrayList<Map<String, String>>();
        List<Map<String, String>> eventRows =
                new ArrayList<Map<String, String>>();
        List<Map<String, String>> siteRows =
                new ArrayList<Map<String, String>>();

        for (DifferentialApa.GeneResult gene : differential.genes) {
            List<SiteCluster> geneSites = sitesByGene.get(gene.geneId);
            if (geneSites == null || geneSites.isEmpty()) {
                continue;
            }

            List<DifferentialApa.SiteResult> geneTests =
                    testsByGene.get(gene.geneId);
            if (geneTests == null) {
                geneTests =
                        new ArrayList<DifferentialApa.SiteResult>();
            }

            ArchitectureAnalysis.Metrics metrics =
                    architecture.get(gene.geneId);

            apaRows.add(geneRow(
                    gene,
                    geneSites,
                    geneTests,
                    metrics,
                    threePrimeSeq,
                    geneTest,
                    siteLrtDiagnosticOnly,
                    fdr, minDeltaPau, internalExonThreshold, aleThreshold, ipaThreshold, tutrThreshold
            ));

            for (String mechanism : EVENT_MECHANISMS) {
                List<SiteCluster> mechanismSites =
                        mechanismSites(geneSites, mechanism);

                if (mechanismSites.isEmpty()) {
                    continue;
                }

                eventRows.add(eventRow(
                        gene,
                        metrics,
                        mechanism,
                        mechanismSites,
                        geneTests,
                        siteLrtDiagnosticOnly
                ));
            }
        }

        for (DifferentialApa.SiteResult result : differential.sites) {
            siteRows.add(siteRow(result, siteLrtDiagnosticOnly));
        }

        CanonicalOutputWriter.writeApa(
                new File(outputDirectory, "apa.tsv"),
                apaRows
        );
        CanonicalOutputWriter.writeEvents(
                new File(outputDirectory, "apa_events.tsv"),
                eventRows
        );
        CanonicalOutputWriter.writeSites(
                new File(outputDirectory, "apa_sites.tsv"),
                siteRows
        );

        LinkedHashMap<String, String> info =
                new LinkedHashMap<String, String>();

        info.put("apaura_version", Citation.VERSION);
        info.put(
                "mode",
                inputFormat != null
                        && inputFormat.toLowerCase(Locale.ROOT).startsWith("3seq:")
                        ? "run-3seq"
                        : ("isoquant".equalsIgnoreCase(inputFormat)
                                ? "run-isoquant"
                                : "run-direct")
        );
        info.put("input_format", inputFormat);
        info.put("sample_sheet", sampleSheet);
        info.put("annotation", gtf);
        info.put("control", control);
        info.put("case", caseCondition);
        info.put(
                "coordinate_system",
                "1-based genomic positions; start/end are analyzed PAS span, inclusive"
        );
        info.put("cluster_distance", Integer.toString(clusterDistance));
        info.put("cluster_strategy", org.apaura.analysis.SiteClusterer.STRATEGY);
        info.put("cluster_max_span_nt", Long.toString(2L * clusterDistance));
        info.put("cluster_representative", clusterRepresentative);
        info.put(
                "min_gene_reads_per_condition",
                Integer.toString(minGeneReads)
        );
        info.put(
                "min_site_reads_pooled",
                Integer.toString(minSiteReads)
        );
        info.put("min_pau_pooled", fmt(minPau));
        info.put("min_delta_pau", fmt(minDeltaPau));
        info.put("fdr_threshold", fmt(fdr));
        info.put("wpi_threshold", fmt(wpiThreshold));
        info.put(
                "min_internal_exon_delta",
                fmt(internalExonThreshold)
        );
        info.put("min_ale_switch", fmt(aleThreshold));
        info.put("min_ipa_delta", fmt(ipaThreshold));
        info.put("min_tutr_shift", fmt(tutrThreshold));
        info.put(
                "apa_summary_primary_mechanism",
                "among changed mechanisms: smallest mechanism FDR, "
                        + "then smallest mechanism p-value, "
                        + "then existing deterministic mechanism order"
        );
        info.put("gene_test", threePrimeSeq && "ks".equals(geneTest) ? "moderated-dm" : geneTest);
        info.put("gene_test_requested", requestedGeneTest);
        info.put("n_control_samples", nControl < 0 ? "NA" : Integer.toString(nControl));
        info.put("n_case_samples", nCase < 0 ? "NA" : Integer.toString(nCase));
        info.put("gene_test_selection", "auto".equals(requestedGeneTest)
                ? "QL-DM when both conditions have >=2 samples; otherwise APD permutation (descriptive, not tested)"
                : "explicit method");
        info.put("apa_summary_number_sites", "all retained PAS assigned to the gene");
        info.put("apa_summary_effect_size", "equal-weight mean sample PAU on retained PAS, APD total variation distance");
        info.put("details_gene_effect_size", "overall gene APD_total_variation_distance");
        info.put("details_gene_pvalue", "NA for pooled ECDF, descriptive only");
        info.put("details_gene_fdr", "NA for pooled ECDF, descriptive only");
        info.put("gene_candidate_rule", "finite gene FDR <= fdr_threshold AND APD >= min_delta_pau, independent of changed_mechanisms");
        info.put("gene_replicate_aware", Boolean.toString(threePrimeSeq || !"ks".equals(geneTest)));
        info.put("missing_statistics", "NA when ineligible or unavailable. No fallback to another test.");
        if ("permutation".equals(geneTest)) {
            info.put("apa_summary_statistics_version", "4-permutation-reference");
            info.put("apa_summary_pvalue", "biological-sample label permutation of APD on retained PAS");
            info.put("apa_summary_fdr", "BH over eligible gene permutation tests, including limited resolution");
            info.put("gene_statistical_method", "exact up to 20000 label assignments, otherwise 9999 draws with plus-one p");
            info.put("gene_statistical_scope", "independent exchangeable sample vectors required. No pairing, blocking or unequal-noise correction.");
            info.put("gene_test_eligibility", ">=2 samples per group, all covered, >=2 active PAS and prefilter depth passes under every allocation");
            info.put("gene_test_diagnostics", "details/gene_permutation.tsv");
            info.put("permutation_seed", "20261213 plus stable gene ID hash");
            info.put("permutation_resolution", "minimum exact symmetric p is 1/3 for 2v2 and 0.1 for 3v3. See minimum_p_bound and status in diagnostics.");
        } else if ("common-dm".equals(geneTest)) {
            info.put("apa_summary_statistics_version", "3-experimental");
            info.put("apa_summary_pvalue", "common-precision Dirichlet-multinomial asymptotic LRT");
            info.put("apa_summary_fdr", "BH across valid common-precision gene tests");
            info.put("gene_statistical_method", "common precision estimated from gene PAS count matrices, moderated-fit eligibility retained");
            info.put("gene_test_eligibility", "at least two PAS, two nonzero samples per condition, valid moderated and common fits");
            info.put("gene_statistical_scope", "experimental, excess false positives observed in simulations");
            info.put("gene_test_diagnostics", "details/gene_dm.tsv");
        } else if ("ql-dm".equals(geneTest)) {
            info.put("apa_summary_statistics_version", "ql-dm");
            info.put("apa_summary_pvalue", "quasi-likelihood F test: DM likelihood ratio at the common precision divided by an empirical-Bayes Pearson dispersion, F(K-1, d0+d)");
            info.put("apa_summary_fdr", "BH across gene-level quasi-likelihood DM tests");
            info.put("gene_statistical_method", "quasi-likelihood DM F test (limma-style scaled-F prior on Pearson dispersions)");
            info.put("gene_statistical_scope", "provisional; simulation evidence supports similar-variability designs with >=3 biological samples per condition; FDR can exceed nominal under unequal dispersion; long-read calibration not established");
            info.put("gene_test_eligibility", "at least two retained PAS and two nonzero biological samples per condition; fewer than three informative samples per condition have limited validation and power");
            info.put("gene_test_diagnostics", threePrimeSeq ? "details/three_seq_ql.tsv" : "details/gene_ql.tsv");
        } else if (threePrimeSeq && !"dm-permutation".equals(geneTest)) {
            info.put("apa_summary_statistics_version", "moderated-dm-experimental");
            info.put("apa_summary_pvalue", "gene-level moderated Dirichlet-multinomial likelihood-ratio p-value");
            info.put("apa_summary_fdr", "BH across gene-level moderated Dirichlet-multinomial tests");
            info.put("gene_statistical_method", "moderated DM asymptotic LRT");
            info.put("gene_statistical_scope", "experimental, excess false positives observed in simulations");
            info.put("gene_test_diagnostics", "details/three_seq_dm.tsv");
        } else if ("ks".equals(geneTest)) {
            info.put("apa_summary_statistics_version", "2");
            info.put("apa_summary_pvalue", "NA for descriptive ks");
            info.put("apa_summary_fdr", "NA for descriptive ks");
            info.put("gene_statistical_method", "descriptive pooled ECDF");
            info.put("gene_statistical_scope", "descriptive only");
            info.put("gene_test_eligibility", "no formal inference for ks");
        }

        info.put("statistical_validation", "PROVISIONAL; independent genome-wide and biological validation pending");
        if (siteLrtDiagnosticOnly) {
            info.put("reporting_revision", "mechanisms-layout-1");
            info.put("apa_summary_primary_mechanism", "dominant observed qualifying mechanism by gene-wide usage-weighted score; tied scores multiple; unavailable score unresolved");
            info.put("primary_mechanism_score", "IPA/internal_exon absolute compartment PAU change; ALE common terminal PAU mass times branch-composition TV; TUTR sum of common branch PAU mass times within-branch TV; computed from mean gene PAS usage; descriptive, not additive");
            info.put("event_pvalue_semantics", "NA in canonical tables");
            info.put("event_fdr_semantics", "NA in canonical tables");
            info.put("site_fdr", "NA in canonical tables");
            info.put("site_statistical_scope", "beta-binomial site LRT is diagnostic only (liberal at small n): canonical site and event pvalue/fdr are NA; values in details/apa_sites.tsv and details/apa.tsv");
            info.put("event_statistical_scope", "no calibrated event-level test in this route; use --gene-test dm-permutation for permutation-calibrated mechanism tests");
            info.put("changed_mechanisms_semantics", "observed mechanism effects and directions passing their configured thresholds in genes passing the gene candidate rule; not independent mechanism significance; none, unresolved, not_tested are distinct; legacy beta-binomial-gated calls remain in details/apa.tsv");
            info.put("classification_support", "canonical calls rest on the gene test only; apa_direction and effect sizes are descriptive thresholds, not tests");
        }
        if ("dm-permutation".equals(geneTest)) {
            info.put("gene_test", "dm-permutation");
            info.put("event_pvalue_semantics", "mechanism-specific permutation test, TUTR adjusted across planned branches");
            info.put("event_fdr_semantics", "BH across eligible gene-mechanism hypotheses");
            info.put("site_fdr", "BH across eligible PAS");
            info.put("apa_summary_statistics_version", "exchangeable-dm-score-reference");
            info.put("apa_summary_pvalue", "DM score calibrated by biological-sample label permutation");
            info.put("apa_summary_fdr", "Benjamini-Hochberg within gene family");
            info.put("gene_statistical_scope", "requires exchangeable sample vectors; no unequal-dispersion or patient-blocking guarantee");
            info.put("gene_statistical_method", "pooled fixed-grid regularized precision; label-blind score scaling; exact <=20000, otherwise 9999 draws plus one");
            info.put("gene_test_eligibility", "all selected samples covered; label-invariant depth filter; two active features and two replicates per condition");
            info.put("gene_test_diagnostics", "details/exchangeable_dm_statistics.tsv; historical DM/BB retained as provisional diagnostics");
            info.put("apa_summary_number_sites", "all retained PAS");
            info.put("apa_summary_effect_size", "equal-weight sample mean retained-PAS APD");
            info.put("gene_candidate_rule", "gene BH <= threshold and APD >= min_delta_pau, independent of mechanism calls");
            info.put("event_statistical_scope", "conditional TUTR branch Bonferroni omnibus, conditional ALE family counts, IPA/internal exon vs rest; BH across gene-mechanism hypotheses");
            info.put("site_statistical_scope", "marginal beta-binomial score using shared gene precision; prefilter denominator; BH across PAS");
            info.put("changed_mechanisms_semantics", "independent mechanism family BH and mechanism effect threshold; not a gene-level FDR call");
            info.put("classification_support", "gene calls and mechanism calls use distinct declared hypothesis families");
            info.put("missing_statistics", "NA when ineligible; no asymptotic fallback");
        }
        info.put("apa_change_semantics", "apa_change in details/apa.tsv and details/apa_architecture.tsv follows gene_candidate_rule in every route (no gene FDR means no); site-derived mechanism calls are reported separately in changed_mechanisms");
        CanonicalOutputWriter.writeRunInfo(
                new File(outputDirectory, "run_info.txt"),
                info
        );
    }

    private static Map<String, String> geneRow(
            DifferentialApa.GeneResult gene,
            List<SiteCluster> sites,
            List<DifferentialApa.SiteResult> tests,
            ArchitectureAnalysis.Metrics metrics,
            boolean threePrimeSeq,
            String geneTest,
            boolean siteLrtDiagnosticOnly,
            double fdr, double minDeltaPau, double internalExonThreshold,
            double aleThreshold, double ipaThreshold, double tutrThreshold
    ) {
        Map<String, String> row =
                new LinkedHashMap<String, String>();

        String[] span = span(sites);
        SiteCluster first = sites.get(0);
        String primary = siteLrtDiagnosticOnly ? "not_tested" : primaryMechanism(gene, tests);

        row.put("chrom", first.chrom);
        row.put("start", span[0]);
        row.put("end", span[1]);
        row.put("strand", Character.toString(first.strand.symbol()));
        row.put("gene_id", gene.geneId);
        row.put("gene_name", gene.geneName);
        row.put("biotype", gene.biotype);
        row.put("apa_architecture", gene.apaType);
        row.put("apa_change", gene.apaChange ? "yes" : "no");
        row.put("apa_direction", gene.apaDirection);
        row.put("changed_mechanisms", siteLrtDiagnosticOnly ? "not_tested" : gene.changedMechanisms);
        row.put("primary_mechanism", primary);

        // Gene-level statistics are independent of mechanism significance.
        if ("ql-dm".equals(geneTest) || "dm-permutation".equals(geneTest) || (!threePrimeSeq && ("common-dm".equals(geneTest) || "permutation".equals(geneTest)))) {
            boolean tested = gene.nSites >= 2
                    && Double.isFinite(gene.compositionPvalue)
                    && Double.isFinite(gene.compositionFdr);
            row.put("number_sites", Integer.toString(gene.nSites));
            row.put("effect_size", fmt(gene.apd));
            row.put("pvalue", tested ? fmt(gene.compositionPvalue) : "NA");
            row.put("fdr", tested ? fmt(gene.compositionFdr) : "NA");
        } else if (!threePrimeSeq) {
            boolean tested = gene.nSites >= 2
                    && gene.ksMaxDiffAt0 >= 0
                    && Double.isFinite(gene.ksPvalue)
                    && Double.isFinite(gene.ksFdr);

            row.put("number_sites", Integer.toString(gene.nSites));
            row.put("effect_size", fmt(gene.apd));
            row.put("pvalue", tested ? fmt(gene.ksPvalue) : "NA");
            row.put("fdr", tested ? fmt(gene.ksFdr) : "NA");

        // Protocol-aware 3'-seq: retain effects even when DM cannot be fitted.
        } else {
            boolean tested = gene.nSites >= 2
                    && Double.isFinite(gene.compositionPvalue)
                    && Double.isFinite(gene.compositionFdr);
            row.put("number_sites", Integer.toString(gene.nSites));
            row.put("effect_size", fmt(gene.apd));
            row.put("pvalue", tested ? fmt(gene.compositionPvalue) : "NA");
            row.put("fdr", tested ? fmt(gene.compositionFdr) : "NA");
        }
        if (siteLrtDiagnosticOnly) {
            // The gene-level test is the only inferential gate. Never use legacy site q-values.
            boolean eligible = !"NA".equals(row.get("pvalue")) && !"NA".equals(row.get("fdr"));
            boolean candidate = eligible && Double.isFinite(gene.compositionFdr)
                    && gene.compositionFdr <= fdr && Double.isFinite(gene.apd)
                    && gene.apd >= minDeltaPau;
            ObservedMechanisms.Labels labels = ObservedMechanisms.classify(
                    eligible, candidate, gene, metrics, sites, tests,
                    internalExonThreshold, aleThreshold, ipaThreshold, tutrThreshold);
            row.put("changed_mechanisms", labels.changed);
            row.put("primary_mechanism", labels.primary);
        }
        return row;
    }

    private static Map<String, String> eventRow(
            DifferentialApa.GeneResult gene,
            ArchitectureAnalysis.Metrics metrics,
            String mechanism,
            List<SiteCluster> sites,
            List<DifferentialApa.SiteResult> tests,
            boolean siteLrtDiagnosticOnly
    ) {
        Map<String, String> row =
                new LinkedHashMap<String, String>();

        String[] span = span(sites);
        SiteCluster first = sites.get(0);

        row.put("chrom", first.chrom);
        row.put("start", span[0]);
        row.put("end", span[1]);
        row.put("strand", Character.toString(first.strand.symbol()));
        row.put("gene_id", gene.geneId);
        row.put("gene_name", gene.geneName);
        row.put("biotype", gene.biotype);
        row.put("event_id", gene.geneId + "|" + mechanism);
        row.put("mechanism", mechanism);
        row.put("number_sites", Integer.toString(sites.size()));
        row.put("apa_direction", mechanismDirection(gene, mechanism));
        row.put("effect_size", fmt(mechanismEffect(gene, metrics, mechanism)));
        if (siteLrtDiagnosticOnly && !gene.independentMechanismInference) {
            row.put("pvalue", "NA");
            row.put("fdr", "NA");
            row.put("status", "diagnostic_only");
            return row;
        }
        row.put(
                "pvalue",
                fmt(gene.independentMechanismInference ? gene.mechanismPvalues.getOrDefault(mechanism,Double.NaN) : minSiteStatistic(tests, mechanism, false))
        );
        row.put(
                "fdr",
                fmt(gene.independentMechanismInference ? gene.mechanismFdrs.getOrDefault(mechanism,Double.NaN) : minSiteStatistic(tests, mechanism, true))
        );
        row.put("status", gene.independentMechanismInference ? gene.mechanismStatuses.getOrDefault(mechanism,"not_tested") : mechanismStatus(tests, mechanism));

        return row;
    }

    private static Map<String, String> siteRow(
            DifferentialApa.SiteResult result,
            boolean siteLrtDiagnosticOnly
    ) {
        Map<String, String> row =
                new LinkedHashMap<String, String>();

        SiteCluster site = result.site;
        String mechanism = canonicalSiteMechanism(site);
        String eventId = canonicalSiteEventId(
                site.geneId,
                mechanism
        );

        row.put("chrom", site.chrom);
        row.put(
                "position",
                Integer.toString(site.representativePos0 + 1)
        );
        row.put("strand", Character.toString(site.strand.symbol()));
        row.put("gene_id", site.geneId);
        row.put("gene_name", site.geneName);
        row.put("event_id", eventId);
        row.put("mechanism", mechanism);
        row.put("feature_id", site.id);
        row.put("feature_rank", Integer.toString(site.siteRank));
        row.put("control_usage", fmt(result.controlPau));
        row.put("case_usage", fmt(result.casePau));
        row.put("delta_usage", fmt(result.delta));
        row.put("pvalue", siteLrtDiagnosticOnly ? "NA" : fmt(result.p));
        row.put("fdr", siteLrtDiagnosticOnly ? "NA" : fmt(result.q));
        row.put("status", siteLrtDiagnosticOnly ? "diagnostic_only" : result.status);

        return row;
    }

    private static Map<String, List<SiteCluster>> groupSites(
            List<SiteCluster> sites
    ) {
        Map<String, List<SiteCluster>> grouped =
                new LinkedHashMap<String, List<SiteCluster>>();

        for (SiteCluster site : sites) {
            if (".".equals(site.geneId)) {
                continue;
            }

            List<SiteCluster> values = grouped.get(site.geneId);
            if (values == null) {
                values = new ArrayList<SiteCluster>();
                grouped.put(site.geneId, values);
            }
            values.add(site);
        }

        return grouped;
    }

    private static Map<String, List<DifferentialApa.SiteResult>> groupTests(
            List<DifferentialApa.SiteResult> tests
    ) {
        Map<String, List<DifferentialApa.SiteResult>> grouped =
                new LinkedHashMap<String, List<DifferentialApa.SiteResult>>();

        for (DifferentialApa.SiteResult test : tests) {
            String geneId = test.site.geneId;
            List<DifferentialApa.SiteResult> values =
                    grouped.get(geneId);

            if (values == null) {
                values =
                        new ArrayList<DifferentialApa.SiteResult>();
                grouped.put(geneId, values);
            }

            values.add(test);
        }

        return grouped;
    }

    private static String canonicalSiteMechanism(
            SiteCluster site
    ) {
        String role = site.architectureRole;

        if (role == null || role.trim().isEmpty()) {
            return "other";
        }

        return role;
    }

    private static String canonicalSiteEventId(
            String geneId,
            String mechanism
    ) {
        for (String eventMechanism : EVENT_MECHANISMS) {
            if (eventMechanism.equals(mechanism)) {
                return geneId + "|" + mechanism;
            }
        }

        /*
         * ALE+TUTR contributes internally to both ALE and TUTR event
         * summaries, but represents one physical PAS in apa_sites.tsv.
         * Non-event roles likewise do not receive synthetic event IDs.
         */
        return "NA";
    }

    private static List<SiteCluster> mechanismSites(
            List<SiteCluster> sites,
            String mechanism
    ) {
        List<SiteCluster> result =
                new ArrayList<SiteCluster>();

        for (SiteCluster site : sites) {
            if (belongsToMechanism(site, mechanism)) {
                result.add(site);
            }
        }

        return result;
    }

    private static List<String> siteMechanisms(
            SiteCluster site
    ) {
        List<String> result = new ArrayList<String>();
        String role = site.architectureRole;

        if ("ALE+TUTR".equals(role)) {
            result.add("ALE");
            result.add("TUTR");
        } else if ("ALE".equals(role)) {
            result.add("ALE");
        } else if ("TUTR".equals(role)) {
            result.add("TUTR");
        } else if ("IPA".equals(role)) {
            result.add("IPA");
        } else if ("internal_exon".equals(role)) {
            result.add("internal_exon");
        } else if ("terminal".equals(role)) {
            result.add("terminal");
        } else if ("downstream".equals(role)) {
            result.add("downstream");
        } else {
            result.add("other");
        }

        return result;
    }

    private static boolean belongsToMechanism(
            SiteCluster site,
            String mechanism
    ) {
        String role = site.architectureRole;

        if ("TUTR".equals(mechanism)) {
            return "TUTR".equals(role)
                    || "ALE+TUTR".equals(role);
        }

        if ("ALE".equals(mechanism)) {
            return "ALE".equals(role)
                    || "ALE+TUTR".equals(role);
        }

        return mechanism.equals(role);
    }

    private static String primaryMechanism(
            DifferentialApa.GeneResult gene,
            List<DifferentialApa.SiteResult> tests
    ) {
        if (gene.changedMechanisms == null
                || "none".equals(gene.changedMechanisms)
                || gene.changedMechanisms.trim().isEmpty()) {
            return "none";
        }

        String[] mechanisms = gene.changedMechanisms.split("\\+");
        String best = mechanisms[0];
        double bestFdr = mechanismFdr(gene, best);
        double bestP = gene.independentMechanismInference ? gene.mechanismPvalues.getOrDefault(best,Double.NaN) : minSiteStatistic(
                tests,
                best,
                false
        );

        for (int index = 1; index < mechanisms.length; index++) {
            String candidate = mechanisms[index];
            double candidateFdr =
                    mechanismFdr(gene, candidate);
            double candidateP = gene.independentMechanismInference ? gene.mechanismPvalues.getOrDefault(candidate,Double.NaN) : minSiteStatistic(
                    tests,
                    candidate,
                    false
            );

            if (betterPrimary(
                    candidateFdr,
                    candidateP,
                    bestFdr,
                    bestP
            )) {
                best = candidate;
                bestFdr = candidateFdr;
                bestP = candidateP;
            }
        }

        return best;
    }

    private static boolean betterPrimary(
            double candidateFdr,
            double candidateP,
            double bestFdr,
            double bestP
    ) {
        if (finiteLess(candidateFdr, bestFdr)) {
            return true;
        }

        boolean fdrTie =
                (Double.isFinite(candidateFdr)
                        && Double.isFinite(bestFdr)
                        && Double.compare(candidateFdr, bestFdr) == 0)
                || (!Double.isFinite(candidateFdr)
                        && !Double.isFinite(bestFdr));

        return fdrTie && finiteLess(candidateP, bestP);
    }

    private static void requireSameFiniteFdr(
            String geneId,
            String mechanism,
            double classifiedFdr,
            double emittedFdr
    ) {
        if (!Double.isFinite(classifiedFdr)
                && !Double.isFinite(emittedFdr)) {
            return;
        }

        if (!Double.isFinite(classifiedFdr)
                || !Double.isFinite(emittedFdr)
                || Math.abs(classifiedFdr - emittedFdr) > 1.0e-12) {
            throw new IllegalStateException(
                    "Primary-mechanism FDR mismatch for "
                            + geneId
                            + " / "
                            + mechanism
                            + ": classifier="
                            + fmt(classifiedFdr)
                            + ", canonical="
                            + fmt(emittedFdr)
            );
        }
    }

    private static boolean finiteLess(
            double left,
            double right
    ) {
        if (Double.isFinite(left) && !Double.isFinite(right)) {
            return true;
        }

        return Double.isFinite(left)
                && Double.isFinite(right)
                && left < right;
    }

    private static boolean containsMechanism(
            String changedMechanisms,
            String mechanism
    ) {
        if (changedMechanisms == null
                || "none".equals(changedMechanisms)) {
            return false;
        }

        for (String value : changedMechanisms.split("\\+")) {
            if (mechanism.equals(value)) {
                return true;
            }
        }

        return false;
    }

    private static String mechanismDirection(
            DifferentialApa.GeneResult gene,
            String mechanism
    ) {
        if ("TUTR".equals(mechanism)) {
            return gene.tutrDirection;
        }
        if ("ALE".equals(mechanism)) {
            return gene.aleDirection;
        }
        if ("IPA".equals(mechanism)) {
            return gene.ipaDirection;
        }
        if ("internal_exon".equals(mechanism)) {
            return gene.internalExonDirection;
        }
        return "not_applicable";
    }

    private static double mechanismEffect(
            DifferentialApa.GeneResult gene,
            ArchitectureAnalysis.Metrics metrics,
            String mechanism
    ) {
        if ("TUTR".equals(mechanism)) {
            return gene.tutrShiftMagnitude;
        }

        if ("ALE".equals(mechanism)) {
            return gene.aleSwitchIndex;
        }

        if ("IPA".equals(mechanism)) {
            return Math.abs(gene.deltaIpaUsage);
        }

        if ("internal_exon".equals(mechanism)
                && metrics != null) {
            return Math.abs(metrics.deltaInternalUsage);
        }

        return Double.NaN;
    }

    private static double mechanismFdr(
            DifferentialApa.GeneResult gene,
            String mechanism
    ) {
        if ("TUTR".equals(mechanism)) {
            return gene.tutrMinFdr;
        }
        if ("ALE".equals(mechanism)) {
            return gene.aleMinFdr;
        }
        if ("IPA".equals(mechanism)) {
            return gene.ipaMinFdr;
        }
        if ("internal_exon".equals(mechanism)) {
            return gene.internalExonMinFdr;
        }
        return Double.NaN;
    }

    private static double minSiteStatistic(
            List<DifferentialApa.SiteResult> tests,
            String mechanism,
            boolean fdr
    ) {
        double minimum = Double.NaN;

        for (DifferentialApa.SiteResult test : tests) {
            if (!belongsToMechanism(test.site, mechanism)) {
                continue;
            }

            double value = fdr ? test.q : test.p;

            if (!Double.isFinite(value)) {
                continue;
            }

            if (!Double.isFinite(minimum) || value < minimum) {
                minimum = value;
            }
        }

        return minimum;
    }

    private static String mechanismStatus(
            List<DifferentialApa.SiteResult> tests,
            String mechanism
    ) {
        String fallback = "not_tested";

        for (DifferentialApa.SiteResult test : tests) {
            if (!belongsToMechanism(test.site, mechanism)) {
                continue;
            }

            if ("ok".equals(test.status)) {
                return "ok";
            }

            if ("insufficient_replicate_support".equals(test.status)) {
                fallback = "insufficient_replicate_support";
            } else if ("not_tested".equals(fallback)
                    && test.status != null
                    && !test.status.trim().isEmpty()) {
                fallback = test.status;
            }
        }

        return fallback;
    }

    private static String[] span(
            List<SiteCluster> sites
    ) {
        if (sites == null || sites.isEmpty()) {
            return new String[]{"NA", "NA"};
        }

        int minimum = Integer.MAX_VALUE;
        int maximum = Integer.MIN_VALUE;

        for (SiteCluster site : sites) {
            int position1 = site.representativePos0 + 1;
            minimum = Math.min(minimum, position1);
            maximum = Math.max(maximum, position1);
        }

        return new String[]{
                Integer.toString(minimum),
                Integer.toString(maximum)
        };
    }

    private static String fmt(double value) {
        if (!Double.isFinite(value)) {
            return "NA";
        }

        return String.format(
                Locale.ROOT,
                "%.10g",
                value
        );
    }
}
