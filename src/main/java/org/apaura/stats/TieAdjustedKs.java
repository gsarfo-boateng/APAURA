package org.apaura.stats;

import java.util.Map;
import java.util.TreeSet;

/**
 * Two-sample ECDF maximum-distance statistic for discrete PAS coordinates.
 * Descriptive pooled endpoint ECDF only; z and pvalue are deliberately NA.
 */
public final class TieAdjustedKs {
    private TieAdjustedKs() {
    }

    public static final class Result {
        public final double d;
        public final double signedD;
        public final int maxDiffAt0;
        public final double z;
        public final double pvalue;

        Result(
                double distance,
                double signedDistance,
                int maxDifferencePosition0,
                double zScore,
                double pValue
        ) {
            this.d = distance;
            this.signedD = signedDistance;
            this.maxDiffAt0 = maxDifferencePosition0;
            this.z = zScore;
            this.pvalue = pValue;
        }
    }

    /** Counts are keyed by genomic 0-based PAS coordinate. */
    public static Result test(
            Map<Integer, Integer> controlCounts,
            Map<Integer, Integer> caseCounts
    ) {
        TreeSet<Integer> positions = new TreeSet<Integer>();
        positions.addAll(controlCounts.keySet());
        positions.addAll(caseCounts.keySet());

        long controlTotal = sumPositiveCounts(controlCounts);
        long caseTotal = sumPositiveCounts(caseCounts);

        if (controlTotal <= 0 || caseTotal <= 0 || positions.isEmpty()) {
            return new Result(Double.NaN, Double.NaN, -1, Double.NaN, Double.NaN);
        }

        long cumulativeControl = 0;
        long cumulativeCase = 0;
        double maximumAbsoluteDifference = -1.0;
        double signedDifferenceAtMaximum = 0.0;
        int maximumDifferencePosition = -1;

        for (int position : positions) {
            int controlAtPosition = get(controlCounts, position);
            int caseAtPosition = get(caseCounts, position);
            cumulativeControl += controlAtPosition;
            cumulativeCase += caseAtPosition;

            double ecdfDifference =
                    ((double) cumulativeControl / controlTotal)
                            - ((double) cumulativeCase / caseTotal);
            double absoluteDifference = Math.abs(ecdfDifference);

            if (absoluteDifference > maximumAbsoluteDifference) {
                maximumAbsoluteDifference = absoluteDifference;
                signedDifferenceAtMaximum = ecdfDifference;
                maximumDifferencePosition = position;
            }

        }


        return new Result(
                Math.max(0.0, maximumAbsoluteDifference),
                signedDifferenceAtMaximum,
                maximumDifferencePosition,
                Double.NaN,
                Double.NaN
        );
    }

    private static int get(Map<Integer, Integer> counts, int position) {
        Integer value = counts.get(position);
        return value == null ? 0 : value;
    }

    private static long sumPositiveCounts(Map<Integer, Integer> counts) {
        long total = 0;
        for (Integer value : counts.values()) {
            if (value != null && value > 0) {
                total += value;
            }
        }
        return total;
    }
}
