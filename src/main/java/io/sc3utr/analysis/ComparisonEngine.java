// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.analysis;

import io.sc3utr.model.*;
import io.sc3utr.stats.StatMath;
import org.apaura.stats.ModeratedDirichletMultinomial;
import org.apaura.stats.QuasiDirichletMultinomial;

import java.util.*;

/** Differential 3' end remodeling engine with biological-sample replication and cell-context normalization. */
public final class ComparisonEngine {
    public static final class Key {
        private final String sample, group, gene;
        public Key(String sample,String group,String gene){this.sample=sample;this.group=group;this.gene=gene;}
        public String sample(){return sample;} public String group(){return group;} public String gene(){return gene;}
        @Override public boolean equals(Object o){if(this==o)return true;if(!(o instanceof Key))return false;Key k=(Key)o;return Objects.equals(sample,k.sample)&&Objects.equals(group,k.group)&&Objects.equals(gene,k.gene);}
        @Override public int hashCode(){return Objects.hash(sample,group,gene);}
    }

    private final Map<String, GeneSites> genes;
    private final Map<Key, Map<String, Long>> counts;
    private final Map<String, SampleInfo> samples;
    private final String control;
    private final String treated;
    private final long minSampleCount;
    private final long minConditionCount;
    private final double minDelta;
    private final double minJsd;
    private final double fdr;
    private final int distributionPermutations;
    private final boolean quasi;
    public static final String QL_TEST = "SAMPLE_PSEUDOBULK_QL_DM_EXPERIMENTAL";
    private static final String QL_PENDING = "SAMPLE_PSEUDOBULK_QL_DM_PENDING";

    public ComparisonEngine(
            Map<String, GeneSites> genes,
            Map<Key, Map<String, Long>> counts,
            Map<String, SampleInfo> samples,
            String control,
            String treated,
            long minSampleCount,
            long minConditionCount,
            double minDelta,
            double minJsd,
            double fdr,
            int distributionPermutations
    ) {
        this(genes, counts, samples, control, treated, minSampleCount, minConditionCount,
                minDelta, minJsd, fdr, distributionPermutations, false);
    }

    public ComparisonEngine(
            Map<String, GeneSites> genes, Map<Key, Map<String, Long>> counts,
            Map<String, SampleInfo> samples, String control, String treated,
            long minSampleCount, long minConditionCount, double minDelta,
            double minJsd, double fdr, int distributionPermutations, boolean quasi
    ) {
        this.quasi = quasi;
        this.genes = genes;
        this.counts = counts;
        this.samples = samples;
        this.control = control;
        this.treated = treated;
        this.minSampleCount = minSampleCount;
        this.minConditionCount = minConditionCount;
        this.minDelta = minDelta;
        this.minJsd = minJsd;
        this.fdr = fdr;
        this.distributionPermutations = distributionPermutations;
    }

    public List<Result> run() {
        Set<String> groups = new TreeSet<>();
        for (Key k : counts.keySet()) groups.add(k.group());
        List<Result> results = new ArrayList<>();

        for (String group : groups) {
            List<Result> groupResults = new ArrayList<>();
            for (GeneSites gene : genes.values()) {
                if (gene.nSites() < 2) continue;
                groupResults.add(analyze(group, gene));
            }
            if (quasi) applyQl(groupResults);
            applyFdr(groupResults);
            for (Result r : groupResults) classify(r);
            results.addAll(groupResults);
        }

        applyContextNormalization(results, groups);
        applyContextFdr(results);
        for (Result r : results) classifySpecificity(r);

        results.sort(Comparator.comparing((Result r) -> r.group)
                .thenComparing(r -> r.gene.geneSymbol())
                .thenComparing(r -> r.gene.geneId()));
        return results;
    }

    private Result analyze(String group, GeneSites gene) {
        Result r = new Result();
        r.group = group;
        r.gene = gene;

        List<Double> controlIndices = new ArrayList<>();
        List<Double> treatedIndices = new ArrayList<>();
        List<double[]> controlDistributions = new ArrayList<>();
        List<double[]> treatedDistributions = new ArrayList<>();
        List<Long> selectedDepths = new ArrayList<>();
        boolean completeSampleEvidence = true;
        long[] pooledControl = new long[gene.nSites()];
        long[] pooledTreated = new long[gene.nSites()];

        long controlProx = 0, controlDist = 0, treatedProx = 0, treatedDist = 0;

        for (SampleInfo sample : samples.values()) {
            if (!sample.condition().equals(control) && !sample.condition().equals(treated)) continue;
            Map<String, Long> sc = counts.getOrDefault(new Key(sample.sampleId(), group, gene.geneId()), Collections.emptyMap());
            long total = total(sc);
            selectedDepths.add(total);
            completeSampleEvidence &= total > 0 && total >= minSampleCount;
            boolean isControl = sample.condition().equals(control);
            if (isControl) r.controlTotal += total; else r.treatedTotal += total;

            long[] vector = new long[gene.nSites()];
            for (int i = 0; i < gene.nSites(); i++) {
                String site = gene.orderedSites().get(i).siteId();
                long c = sc.getOrDefault(site, 0L);
                vector[i] = c;
                if (isControl) pooledControl[i] += c; else pooledTreated[i] += c;
            }

            long prox = sc.getOrDefault(gene.proximalSiteId(), 0L);
            long dist = sc.getOrDefault(gene.distalSiteId(), 0L);
            if (isControl) { controlProx += prox; controlDist += dist; }
            else { treatedProx += prox; treatedDist += dist; }

            if (total >= minSampleCount) {
                double idx = utrIndex(gene, sc, total);
                double[] props = proportions(vector);
                if (isControl) {
                    controlIndices.add(idx); controlDistributions.add(props); r.nControlSamples++;
                } else {
                    treatedIndices.add(idx); treatedDistributions.add(props); r.nTreatedSamples++;
                }
            }
        }

        boolean replicated = controlIndices.size() >= 2 && treatedIndices.size() >= 2;
        r.analysisMode = replicated ? "REPLICATED_DIFFERENTIAL" : "UNREPLICATED_OBSERVED_SHIFT";
        r.controlUtrIndex = StatMath.mean(controlIndices);
        r.treatedUtrIndex = StatMath.mean(treatedIndices);
        if (Double.isFinite(r.controlUtrIndex) && Double.isFinite(r.treatedUtrIndex))
            r.deltaUtrIndex = r.treatedUtrIndex - r.controlUtrIndex;

        if (gene.nSites() == 2) {
            r.controlDui = ratio(controlDist, controlProx + controlDist);
            r.treatedDui = ratio(treatedDist, treatedProx + treatedDist);
            if (Double.isFinite(r.controlDui) && Double.isFinite(r.treatedDui)) r.deltaDui = r.treatedDui - r.controlDui;
        }

        double[] pc = proportions(pooledControl);
        double[] pt = proportions(pooledTreated);
        r.controlEntropy = StatMath.normalizedEntropy(pc);
        r.treatedEntropy = StatMath.normalizedEntropy(pt);
        if (Double.isFinite(r.controlEntropy) && Double.isFinite(r.treatedEntropy)) r.deltaEntropy = r.treatedEntropy - r.controlEntropy;
        r.jsDivergence = StatMath.jensenShannon(pc, pt);
        int cDom = dominantIndex(pooledControl);
        int tDom = dominantIndex(pooledTreated);
        if (cDom >= 0) r.controlDominantSite = gene.orderedSites().get(cDom).siteId();
        if (tDom >= 0) r.treatedDominantSite = gene.orderedSites().get(tDom).siteId();
        r.dominantSiteSwitch = cDom >= 0 && tDom >= 0 && cDom != tDom;

        // One predeclared distribution test for every replicated gene, including
        // two-PAS genes. Welch remains a directional diagnostic only.
        Collections.sort(selectedDepths);
        long minPossibleDepth = 0;
        for (int i=0;i<Math.min(controlIndices.size(),treatedIndices.size());i++)
            minPossibleDepth = Math.addExact(minPossibleDepth,selectedDepths.get(i));
        if (quasi) {
            r.distributionTest = replicated && completeSampleEvidence && minPossibleDepth >= minConditionCount
                    ? QL_PENDING : "SAMPLE_PSEUDOBULK_QL_DM_INELIGIBLE_COVERAGE_OR_REPLICATION";
        } else if (replicated && completeSampleEvidence && minPossibleDepth >= minConditionCount) {
            long seed = 0x5C3A7L ^ gene.geneId().hashCode() ^ ((long) group.hashCode() << 32);
            r.distributionPvalue = StatMath.permutationJsPvalue(
                    controlDistributions, treatedDistributions, distributionPermutations, seed);
            r.distributionTest = StatMath.jsPermutationResolutionLimited(
                    controlDistributions.size(), treatedDistributions.size(), fdr, distributionPermutations)
                    ? "SAMPLE_LABEL_PERMUTATION_JS_RESOLUTION_LIMITED"
                    : "SAMPLE_LABEL_PERMUTATION_JS";
        } else if (replicated) {
            r.distributionTest = "SAMPLE_LABEL_PERMUTATION_JS_INELIGIBLE_COVERAGE";
            r.distributionPvalue = Double.NaN;
        } else if (gene.nSites() == 2) {
            r.distributionPvalue = StatMath.fisherExactTwoSided(controlProx, controlDist, treatedProx, treatedDist);
            r.distributionTest = "FISHER_POOLED_DESCRIPTIVE";
        } else {
            r.distributionPvalue = StatMath.chiSquare2xK(pooledControl, pooledTreated);
            r.distributionTest = "CHI_SQUARE_POOLED_DESCRIPTIVE";
        }

        if (r.controlTotal < minConditionCount || r.treatedTotal < minConditionCount) {
            r.test = "LOW_COVERAGE";
            return r;
        }

        if (replicated) {
            r.pvalue = StatMath.welchTTestTwoSided(controlIndices, treatedIndices);
            r.test = "WELCH_T_SAMPLE_UTR_INDEX_DIAGNOSTIC";
        } else {
            // Report an exploratory count-level p-value, but classification will use OBSERVED_* terminology.
            r.pvalue = quasi
                    ? (gene.nSites() == 2
                        ? StatMath.fisherExactTwoSided(controlProx, controlDist, treatedProx, treatedDist)
                        : StatMath.chiSquare2xK(pooledControl, pooledTreated))
                    : r.distributionPvalue;
            r.test = gene.nSites() == 2 ? "FISHER_POOLED_EXPLORATORY" : "CHI_SQUARE_POOLED_EXPLORATORY";
        }
        return r;
    }

    /** Fit one common-precision QL prior per group, on raw PAS UMI pseudobulks.
     * No cell is an independent replicate and no pooled fallback is permitted. */
    private void applyQl(List<Result> rs) {
        List<ModeratedDirichletMultinomial.Event> events = new ArrayList<>();
        Map<String, Result> byId = new LinkedHashMap<>();
        for (Result r : rs) {
            if (!QL_PENDING.equals(r.distributionTest)) continue;
            List<int[]> vectors = new ArrayList<>();
            List<Integer> labels = new ArrayList<>();
            try {
                for (SampleInfo sample : samples.values()) {
                    if (!sample.condition().equals(control) && !sample.condition().equals(treated)) continue;
                    Map<String, Long> sc = counts.getOrDefault(
                            new Key(sample.sampleId(), r.group, r.gene.geneId()), Collections.emptyMap());
                    int[] vector = new int[r.gene.nSites()];
                    int depth = 0;
                    for (int i = 0; i < vector.length; i++) {
                        vector[i] = Math.toIntExact(sc.getOrDefault(r.gene.orderedSites().get(i).siteId(), 0L));
                        depth = Math.addExact(depth, vector[i]);
                    }
                    vectors.add(vector);
                    labels.add(sample.condition().equals(control) ? 0 : 1);
                }
            } catch (ArithmeticException overflow) {
                r.distributionTest = "SAMPLE_PSEUDOBULK_QL_DM_COUNT_OVERFLOW";
                continue;
            }
            int[] groupLabels = new int[labels.size()];
            for (int i = 0; i < labels.size(); i++) groupLabels[i] = labels.get(i);
            String id = r.gene.geneId();
            byId.put(id, r);
            events.add(new ModeratedDirichletMultinomial.Event(id,
                    vectors.toArray(new int[vectors.size()][]), groupLabels));
        }
        QuasiDirichletMultinomial.BatchResult batch = QuasiDirichletMultinomial.test(
                events, QuasiDirichletMultinomial.Working.COMMON);
        for (QuasiDirichletMultinomial.Result fit : batch.results) {
            Result r = byId.get(fit.id);
            if (fit.converged && Double.isFinite(fit.pvalue)) {
                r.distributionPvalue = fit.pvalue;
                r.distributionTest = QL_TEST;
            } else r.distributionTest = "SAMPLE_PSEUDOBULK_QL_DM_FAILED";
        }
    }

    private void applyFdr(List<Result> rs) {
        // One gene family per reported group; no union of separate BH decisions.
        // BH within each group, as in every other APAURA route.
        double[] p = new double[rs.size()]; Arrays.fill(p,Double.NaN);
        for (int i=0;i<rs.size();i++) {
            Result r=rs.get(i);
            if ("REPLICATED_DIFFERENTIAL".equals(r.analysisMode) && !"LOW_COVERAGE".equals(r.test)
                    && ("SAMPLE_LABEL_PERMUTATION_JS".equals(r.distributionTest)
                    || "SAMPLE_LABEL_PERMUTATION_JS_RESOLUTION_LIMITED".equals(r.distributionTest)
                    || QL_TEST.equals(r.distributionTest)))
                p[i]=r.distributionPvalue;
        }
        double[] q = org.apaura.stats.MultipleTesting.bh(p);
        for (int i=0;i<rs.size();i++) {
            rs.get(i).qvalue=Double.NaN;
            rs.get(i).distributionQvalue=q[i];
        }
    }

    private void classify(Result r) {
        if (r.controlTotal < minConditionCount || r.treatedTotal < minConditionCount || !Double.isFinite(r.deltaUtrIndex)) {
            r.classification = "LOW_COVERAGE";
            return;
        }

        if (r.analysisMode.equals("REPLICATED_DIFFERENTIAL")) {
            boolean support = ("SAMPLE_LABEL_PERMUTATION_JS".equals(r.distributionTest) || QL_TEST.equals(r.distributionTest)) && Double.isFinite(r.distributionQvalue) && r.distributionQvalue <= fdr;
            if (support && r.deltaUtrIndex >= minDelta) {
                r.classification = "LENGTHENING";
            } else if (support && r.deltaUtrIndex <= -minDelta) {
                r.classification = "SHORTENING";
            } else if (r.gene.nSites() > 2 && support
                    && Double.isFinite(r.jsDivergence) && r.jsDivergence >= minJsd && Math.abs(r.deltaUtrIndex) < minDelta) {
                r.classification = "COMPLEX_SWITCH";
            } else if (r.gene.nSites() > 2 && Double.isFinite(r.jsDivergence) && r.jsDivergence >= minJsd
                    && r.dominantSiteSwitch && Math.abs(r.deltaUtrIndex) < minDelta) {
                // Strong pattern-level evidence, but replicate-level permutation significance may be
                // underpowered when very few biological samples exist. Keep it explicitly as a candidate.
                r.classification = "COMPLEX_SWITCH_CANDIDATE";
            } else {
                // Failure to reject is not evidence of stability.
                if (r.deltaUtrIndex >= minDelta) r.classification = "OBSERVED_LENGTHENING";
                else if (r.deltaUtrIndex <= -minDelta) r.classification = "OBSERVED_SHORTENING";
                else if (r.gene.nSites() > 2 && Double.isFinite(r.jsDivergence) && r.jsDivergence >= minJsd)
                    r.classification = "OBSERVED_COMPLEX_SWITCH";
                else r.classification = "NO_MAJOR_OBSERVED_SHIFT";
            }
        } else {
            if (r.deltaUtrIndex >= minDelta) r.classification = "OBSERVED_LENGTHENING";
            else if (r.deltaUtrIndex <= -minDelta) r.classification = "OBSERVED_SHORTENING";
            else if (r.gene.nSites() > 2 && Double.isFinite(r.jsDivergence) && r.jsDivergence >= minJsd)
                r.classification = "OBSERVED_COMPLEX_SWITCH";
            else r.classification = "NO_MAJOR_OBSERVED_SHIFT";
        }
    }

    /**
     * Distinctive sc3UTR feature: for each sample, subtract the median UTR index of all
     * other annotated groups from the target group's index, then compare that contrast
     * between conditions. This asks whether remodeling is enriched in one cell context,
     * rather than relying on "significant here, nonsignificant there" logic.
     */
    private void applyContextNormalization(List<Result> results, Set<String> groups) {
        if (groups.size() < 2) return;
        Map<String, Map<String, Result>> byGene = new HashMap<>();
        for (Result r : results) byGene.computeIfAbsent(r.gene.geneId(), k -> new HashMap<>()).put(r.group, r);

        for (Result r : results) {
            Map<String, Result> sameGene = byGene.get(r.gene.geneId());
            List<Double> otherEffects = new ArrayList<>();
            for (Result o : sameGene.values()) {
                if (!o.group.equals(r.group) && Double.isFinite(o.deltaUtrIndex)) otherEffects.add(Math.abs(o.deltaUtrIndex));
            }
            if (!otherEffects.isEmpty() && Double.isFinite(r.deltaUtrIndex))
                r.specificityScore = Math.abs(r.deltaUtrIndex) - StatMath.median(otherEffects);

            List<Double> c = new ArrayList<>();
            List<Double> t = new ArrayList<>();
            for (SampleInfo sample : samples.values()) {
                if (!sample.condition().equals(control) && !sample.condition().equals(treated)) continue;
                double target = sampleIndex(sample.sampleId(), r.group, r.gene);
                if (!Double.isFinite(target)) continue;
                List<Double> bg = new ArrayList<>();
                for (String otherGroup : groups) {
                    if (otherGroup.equals(r.group)) continue;
                    double x = sampleIndex(sample.sampleId(), otherGroup, r.gene);
                    if (Double.isFinite(x)) bg.add(x);
                }
                double background = StatMath.median(bg);
                if (!Double.isFinite(background)) continue;
                double contrast = target - background;
                if (sample.condition().equals(control)) c.add(contrast); else t.add(contrast);
            }
            if (!c.isEmpty() && !t.isEmpty()) r.contextDelta = StatMath.mean(t) - StatMath.mean(c);
            if (c.size() >= 2 && t.size() >= 2) r.contextPvalue = StatMath.welchTTestTwoSided(c, t);
        }
    }

    private void applyContextFdr(List<Result> results) {
        // Uncalibrated within-sample Welch context contrasts are diagnostic.
        for(Result r:results)r.contextQvalue=Double.NaN;
    }

    private void classifySpecificity(Result r) {
        if (!Double.isFinite(r.contextDelta) || !Double.isFinite(r.specificityScore)) {
            r.specificityClass = "NOT_EVALUATED";
            return;
        }
        boolean contextDirectionMatches = !Double.isFinite(r.deltaUtrIndex) || Math.signum(r.contextDelta) == Math.signum(r.deltaUtrIndex);
        if (r.analysisMode.equals("REPLICATED_DIFFERENTIAL")) {
            if (r.classification.equals("LENGTHENING") && Double.isFinite(r.contextQvalue) && r.contextQvalue <= fdr
                    && r.contextDelta >= minDelta / 2.0 && r.specificityScore >= minDelta / 2.0) {
                r.specificityClass = "CELLTYPE_ENRICHED_LENGTHENING";
            } else if (r.classification.equals("SHORTENING") && Double.isFinite(r.contextQvalue) && r.contextQvalue <= fdr
                    && r.contextDelta <= -minDelta / 2.0 && r.specificityScore >= minDelta / 2.0) {
                r.specificityClass = "CELLTYPE_ENRICHED_SHORTENING";
            } else if (r.classification.equals("LENGTHENING") || r.classification.equals("SHORTENING")) {
                r.specificityClass = "SHARED_OR_NON_SPECIFIC_DIFFERENTIAL";
            } else {
                r.specificityClass = "NO_DIRECTIONAL_SPECIFICITY";
            }
        } else {
            if ((r.classification.equals("OBSERVED_LENGTHENING") || r.classification.equals("OBSERVED_SHORTENING"))
                    && contextDirectionMatches && r.specificityScore >= minDelta / 2.0) {
                r.specificityClass = r.classification.equals("OBSERVED_LENGTHENING")
                        ? "OBSERVED_CELLTYPE_ENRICHED_LENGTHENING" : "OBSERVED_CELLTYPE_ENRICHED_SHORTENING";
            } else {
                r.specificityClass = "OBSERVED_NON_SPECIFIC_OR_UNCERTAIN";
            }
        }
    }

    private double sampleIndex(String sampleId, String group, GeneSites gene) {
        Map<String, Long> sc = counts.getOrDefault(new Key(sampleId, group, gene.geneId()), Collections.emptyMap());
        long n = total(sc);
        return n >= minSampleCount ? utrIndex(gene, sc, n) : Double.NaN;
    }

    private double utrIndex(GeneSites gene, Map<String, Long> siteCounts, long total) {
        if (total <= 0) return Double.NaN;
        double weighted = 0.0;
        for (PolyASite site : gene.orderedSites())
            weighted += siteCounts.getOrDefault(site.siteId(), 0L) * gene.relativePosition(site.siteId());
        return weighted / total;
    }

    private static long total(Map<String, Long> m) {
        long n = 0; for (long v : m.values()) n += v; return n;
    }
    private static double ratio(long numerator, long denominator) {
        return denominator == 0 ? Double.NaN : numerator / (double) denominator;
    }
    private static double[] proportions(long[] counts) {
        double sum = 0; for (long x : counts) sum += x;
        double[] p = new double[counts.length];
        if (sum <= 0) { Arrays.fill(p, Double.NaN); return p; }
        for (int i = 0; i < counts.length; i++) p[i] = counts[i] / sum;
        return p;
    }
    private static int dominantIndex(long[] x) {
        long max = 0; int idx = -1;
        for (int i = 0; i < x.length; i++) if (x[i] > max) { max = x[i]; idx = i; }
        return idx;
    }
}
