package org.apaura.stats;

import java.util.Arrays;
import java.util.Comparator;

/** Multiple-testing correction utilities. */
public final class MultipleTesting {
    private MultipleTesting() {
    }

    /** Benjamini-Hochberg false-discovery-rate correction. */
    public static double[] bh(final double[] pValues) {
        java.util.List<Integer> valid = new java.util.ArrayList<Integer>();
        for (int i = 0; i < pValues.length; i++) {
            double p = pValues[i];
            if (Double.isNaN(p)) continue;
            if (!Double.isFinite(p) || p < 0.0 || p > 1.0)
                throw new IllegalArgumentException("Invalid p-value at index " + i + ": " + p);
            valid.add(i);
        }
        Integer[] order = valid.toArray(new Integer[valid.size()]);

        Arrays.sort(order, new Comparator<Integer>() {
            @Override
            public int compare(Integer left, Integer right) {
                return Double.compare(pValues[left], pValues[right]);
            }
        });

        double[] qValues = new double[pValues.length];
        Arrays.fill(qValues, Double.NaN);
        double runningMinimum = 1.0;

        for (int rankIndex = order.length - 1; rankIndex >= 0; rankIndex--) {
            int originalIndex = order[rankIndex];
            double adjusted = pValues[originalIndex] * order.length / (rankIndex + 1.0);
            runningMinimum = Math.min(runningMinimum, adjusted);
            qValues[originalIndex] = Math.min(1.0, runningMinimum);
        }

        return qValues;
    }
}
