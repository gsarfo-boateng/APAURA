package org.apaura.analysis;

import org.apaura.model.EndKey;
import org.apaura.model.Sample;
import org.apaura.model.SiteCluster;
import org.apaura.model.Strand;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;

/** Clusters nearby transcript-end coordinates into candidate poly(A) sites. */
public final class SiteClusterer {
    public static final String STRATEGY = "pooled_peak_radius_v1";

    private SiteClusterer() {
    }

    private static final class PoolPoint {
        final EndKey key;
        int count;

        PoolPoint(EndKey key, int count) {
            this.key = key;
            this.count = count;
        }
    }

    public static List<SiteCluster> cluster(
            List<Sample> samples,
            Map<String, Map<EndKey, Integer>> perSample,
            int distance
    ) {
        return cluster(samples, perSample, distance, "mode");
    }

    /**
     * Clusters coordinates separately by chromosome and strand. Within each
     * connected component, select peak anchors by descending pooled support
     * (ties: smaller genomic coordinate), suppressing new anchors within
     * distance of an existing anchor. Assign every endpoint to its nearest
     * anchor (ties: smaller coordinate). Distance is a radius in nucleotides;
     * the resulting observed cluster span cannot exceed twice the radius.
     * Representative modes are "mode" (highest pooled support) and
     * "median" (weighted median coordinate).
     */
    public static List<SiteCluster> cluster(
            List<Sample> samples,
            Map<String, Map<EndKey, Integer>> perSample,
            int distance,
            String representativeMode
    ) {
        if (distance < 0) {
            throw new IllegalArgumentException("PAS clustering radius must be non-negative");
        }
        List<PoolPoint> pooledPoints = poolCoordinates(samples, perSample);
        Collections.sort(pooledPoints, new Comparator<PoolPoint>() {
            @Override
            public int compare(PoolPoint left, PoolPoint right) {
                return left.key.compareTo(right.key);
            }
        });

        List<SiteCluster> clusters = new ArrayList<SiteCluster>();
        int serial = 1;
        int startIndex = 0;

        while (startIndex < pooledPoints.size()) {
            int endIndex = findClusterEnd(pooledPoints, startIndex, distance);
            List<PoolPoint> component = pooledPoints.subList(startIndex, endIndex);
            for (List<PoolPoint> group : partitionByPeaks(component, distance)) {
                int representative = chooseRepresentative(group, representativeMode);
                PoolPoint first = group.get(0);
                PoolPoint last = group.get(group.size() - 1);
                SiteCluster cluster = new SiteCluster(
                        String.format(Locale.ROOT, "PAS%07d", serial++),
                        first.key.chrom,
                        first.key.strand,
                        first.key.pos0,
                        last.key.pos0,
                        representative
                );
                addSampleCounts(cluster, samples, perSample, group);
                clusters.add(cluster);
            }
            startIndex = endIndex;
        }

        return clusters;
    }

    private static List<PoolPoint> poolCoordinates(
            List<Sample> samples,
            Map<String, Map<EndKey, Integer>> perSample
    ) {
        Map<EndKey, Integer> pooledCounts = new HashMap<EndKey, Integer>();

        for (Sample sample : samples) {
            Map<EndKey, Integer> sampleCounts = perSample.get(sample.name);
            if (sampleCounts == null) {
                continue;
            }

            for (Map.Entry<EndKey, Integer> entry : sampleCounts.entrySet()) {
                Integer previous = pooledCounts.get(entry.getKey());
                pooledCounts.put(
                        entry.getKey(),
                        (previous == null ? 0 : previous) + entry.getValue()
                );
            }
        }

        List<PoolPoint> points = new ArrayList<PoolPoint>();
        for (Map.Entry<EndKey, Integer> entry : pooledCounts.entrySet()) {
            points.add(new PoolPoint(entry.getKey(), entry.getValue()));
        }
        return points;
    }

    private static int findClusterEnd(
            List<PoolPoint> points,
            int startIndex,
            int distance
    ) {
        PoolPoint first = points.get(startIndex);
        String chromosome = first.key.chrom;
        Strand strand = first.key.strand;
        int previousPosition = first.key.pos0;
        int endIndex = startIndex + 1;

        while (endIndex < points.size()) {
            PoolPoint current = points.get(endIndex);
            if (!current.key.chrom.equals(chromosome)
                    || current.key.strand != strand
                    || (long) current.key.pos0 - previousPosition > distance) {
                break;
            }

            previousPosition = current.key.pos0;
            endIndex++;
        }
        return endIndex;
    }

    private static List<List<PoolPoint>> partitionByPeaks(
            List<PoolPoint> points, int radius
    ) {
        // Fast path: any anchor can cover a component whose entire span is <= radius.
        if ((long) points.get(points.size() - 1).key.pos0 - points.get(0).key.pos0 <= radius) {
            return Collections.singletonList(points);
        }
        List<PoolPoint> ranked = new ArrayList<PoolPoint>(points);
        Collections.sort(ranked, new Comparator<PoolPoint>() {
            @Override
            public int compare(PoolPoint a, PoolPoint b) {
                int support = Integer.compare(b.count, a.count);
                return support != 0 ? support : Integer.compare(a.key.pos0, b.key.pos0);
            }
        });
        TreeMap<Integer, List<PoolPoint>> anchors = new TreeMap<Integer, List<PoolPoint>>();
        for (PoolPoint point : ranked) {
            int pos = point.key.pos0;
            Integer nearest = nearestAnchor(anchors, pos);
            if (nearest == null || Math.abs((long) pos - nearest) > radius) {
                anchors.put(pos, new ArrayList<PoolPoint>());
            }
        }
        // Assign only after all anchors are selected. Every point is within radius
        // of at least one anchor; nearest-anchor cells are contiguous on the genome.
        for (PoolPoint point : points) {
            Integer nearest = nearestAnchor(anchors, point.key.pos0);
            if (nearest == null || Math.abs((long) point.key.pos0 - nearest) > radius) {
                throw new IllegalStateException("Endpoint outside selected peak radius");
            }
            anchors.get(nearest).add(point);
        }
        return new ArrayList<List<PoolPoint>>(anchors.values());
    }

    private static Integer nearestAnchor(TreeMap<Integer, List<PoolPoint>> anchors, int pos) {
        Integer left = anchors.floorKey(pos);
        Integer right = anchors.ceilingKey(pos);
        if (left == null) return right;
        if (right == null) return left;
        return (long) pos - left <= (long) right - pos ? left : right;
    }

    private static int chooseRepresentative(
            List<PoolPoint> group,
            String representativeMode
    ) {
        if ("median".equalsIgnoreCase(representativeMode)
                || "weighted-median".equalsIgnoreCase(representativeMode)) {
            return weightedMedian(group);
        }
        if ("mode".equalsIgnoreCase(representativeMode)
                || "peak".equalsIgnoreCase(representativeMode)) {
            return mode(group);
        }
        throw new IllegalArgumentException(
                "Unknown cluster representative mode: "
                        + representativeMode
                        + " (use mode or median)"
        );
    }

    private static void addSampleCounts(
            SiteCluster cluster,
            List<Sample> samples,
            Map<String, Map<EndKey, Integer>> perSample,
            List<PoolPoint> group
    ) {
        for (Sample sample : samples) {
            int count = 0;
            Map<EndKey, Integer> sampleCounts = perSample.get(sample.name);
            if (sampleCounts != null) {
                for (PoolPoint point : group) {
                    Integer value = sampleCounts.get(point.key);
                    if (value != null) {
                        count += value;
                    }
                }
            }
            cluster.counts.put(sample.name, count);
        }
    }

    private static int weightedMedian(List<PoolPoint> group) {
        int total = 0;
        for (PoolPoint point : group) {
            total += point.count;
        }

        int halfway = (total + 1) / 2;
        int cumulative = 0;
        for (PoolPoint point : group) {
            cumulative += point.count;
            if (cumulative >= halfway) {
                return point.key.pos0;
            }
        }
        return group.get(0).key.pos0;
    }

    private static int mode(List<PoolPoint> group) {
        PoolPoint best = group.get(0);
        for (PoolPoint point : group) {
            if (point.count > best.count
                    || (point.count == best.count && point.key.pos0 < best.key.pos0)) {
                best = point;
            }
        }
        return best.key.pos0;
    }
}
