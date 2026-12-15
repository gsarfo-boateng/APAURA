// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.analysis;

import io.sc3utr.model.*;
import io.sc3utr.stats.StatMath;

import java.util.*;

/**
 * Reference-mode analysis. It quantifies where an observed group lies within the
 * annotated PAS/3' end space, without claiming that a biological change occurred.
 */
public final class ReferenceEngine {
    private final Map<String, GeneSites> genes;
    private final Map<ComparisonEngine.Key, Map<String, Long>> counts;
    private final long minCount;
    private final double proximalThreshold;
    private final double distalThreshold;
    private final double entropyThreshold;
    private final double dominantThreshold;
    private final double contextDeltaThreshold;

    public ReferenceEngine(
            Map<String, GeneSites> genes,
            Map<ComparisonEngine.Key, Map<String, Long>> counts,
            long minCount,
            double proximalThreshold,
            double distalThreshold,
            double entropyThreshold,
            double dominantThreshold,
            double contextDeltaThreshold) {
        this.genes = genes;
        this.counts = counts;
        this.minCount = minCount;
        this.proximalThreshold = proximalThreshold;
        this.distalThreshold = distalThreshold;
        this.entropyThreshold = entropyThreshold;
        this.dominantThreshold = dominantThreshold;
        this.contextDeltaThreshold = contextDeltaThreshold;
    }

    public List<ReferenceResult> run() {
        Set<String> groups = new TreeSet<>();
        for (ComparisonEngine.Key k : counts.keySet()) groups.add(k.group());
        List<ReferenceResult> out = new ArrayList<>();
        for (String group : groups) {
            for (GeneSites gene : genes.values()) out.add(analyze(group, gene));
        }
        applyReferenceContext(out);
        out.sort(Comparator.comparing((ReferenceResult r) -> r.group)
                .thenComparing(r -> r.gene.geneSymbol())
                .thenComparing(r -> r.gene.geneId()));
        return out;
    }

    private ReferenceResult analyze(String group, GeneSites gene) {
        ReferenceResult r = new ReferenceResult();
        r.group = group;
        r.gene = gene;
        long[] pooled = new long[gene.nSites()];

        for (Map.Entry<ComparisonEngine.Key, Map<String, Long>> e : counts.entrySet()) {
            ComparisonEngine.Key k = e.getKey();
            if (!k.group().equals(group) || !k.gene().equals(gene.geneId())) continue;
            Map<String, Long> c = e.getValue();
            for (int i = 0; i < gene.nSites(); i++) {
                pooled[i] += c.getOrDefault(gene.orderedSites().get(i).siteId(), 0L);
            }
        }
        for (long x : pooled) r.total += x;
        if (r.total < minCount) {
            r.classification = "LOW_COVERAGE";
            return r;
        }
        if (gene.nSites() == 1) {
            r.utrIndex = 0.0;
            r.referenceDeviation = 0.0;
            r.proximalFraction = 1.0;
            r.distalFraction = 1.0;
            r.normalizedEntropy = 0.0;
            r.dominantSite = gene.orderedSites().get(0).siteId();
            r.dominantRank = 1;
            r.dominantFraction = 1.0;
            r.classification = "SINGLE_ANNOTATED_END";
            return r;
        }

        double[] p = new double[pooled.length];
        double weighted = 0.0;
        long max = -1;
        int maxIndex = -1;
        for (int i = 0; i < pooled.length; i++) {
            p[i] = pooled[i] / (double) r.total;
            PolyASite site = gene.orderedSites().get(i);
            weighted += p[i] * gene.relativePosition(site.siteId());
            if (pooled[i] > max) { max = pooled[i]; maxIndex = i; }
        }
        r.utrIndex = weighted;
        r.referenceDeviation = 2.0 * weighted - 1.0;
        r.proximalFraction = p[0];
        r.distalFraction = p[p.length - 1];
        r.normalizedEntropy = StatMath.normalizedEntropy(p);
        r.dominantSite = gene.orderedSites().get(maxIndex).siteId();
        r.dominantRank = maxIndex + 1;
        r.dominantFraction = p[maxIndex];

        boolean internalDominant = maxIndex > 0 && maxIndex < p.length - 1 && r.dominantFraction >= dominantThreshold;
        if (internalDominant) r.classification = "INTERNAL_DOMINANT";
        else if (gene.nSites() >= 3 && r.normalizedEntropy >= entropyThreshold) r.classification = "DIVERSE_USAGE";
        else if (r.utrIndex <= proximalThreshold) r.classification = "PROXIMAL_BIASED";
        else if (r.utrIndex >= distalThreshold) r.classification = "DISTAL_BIASED";
        else r.classification = "INTERMEDIATE_USAGE";
        return r;
    }

    private void applyReferenceContext(List<ReferenceResult> results) {
        Map<String, List<ReferenceResult>> byGene = new HashMap<>();
        for (ReferenceResult r : results) byGene.computeIfAbsent(r.gene.geneId(), k -> new ArrayList<>()).add(r);
        for (List<ReferenceResult> rs : byGene.values()) {
            if (rs.size() < 2) continue;
            for (ReferenceResult r : rs) {
                List<Double> others = new ArrayList<>();
                for (ReferenceResult o : rs) {
                    if (o == r || !Double.isFinite(o.utrIndex) || o.classification.equals("LOW_COVERAGE")) continue;
                    others.add(o.utrIndex);
                }
                double background = StatMath.median(others);
                if (!Double.isFinite(r.utrIndex) || !Double.isFinite(background)) continue;
                r.contextReferenceDelta = r.utrIndex - background;
                if (r.contextReferenceDelta >= contextDeltaThreshold) r.contextReferenceClass = "RELATIVE_DISTAL";
                else if (r.contextReferenceDelta <= -contextDeltaThreshold) r.contextReferenceClass = "RELATIVE_PROXIMAL";
                else r.contextReferenceClass = "CONTEXT_SIMILAR";
            }
        }
    }

}
