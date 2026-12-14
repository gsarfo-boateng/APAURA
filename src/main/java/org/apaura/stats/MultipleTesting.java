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

    /** BH in natural-log space, preserving probabilities below double underflow. */
    public static double[] bhLog(final double[] logP) {
        java.util.List<Integer> valid = new java.util.ArrayList<Integer>();
        for(int i=0;i<logP.length;i++) {
            if(Double.isNaN(logP[i])) continue;
            if(logP[i]>0 || logP[i]==Double.POSITIVE_INFINITY) throw new IllegalArgumentException("Invalid log p-value");
            valid.add(i);
        }
        valid.sort((a,b)->Double.compare(logP[a],logP[b]));
        double[] out=new double[logP.length];Arrays.fill(out,Double.NaN);
        double running=0;
        for(int i=valid.size()-1;i>=0;i--){int j=valid.get(i);running=Math.min(running,logP[j]+Math.log(valid.size())-Math.log(i+1.0));out[j]=running;}
        return out;
    }

    /** Benjamini-Yekutieli: FDR control under arbitrary dependence if each input p is valid. */
    public static double[] by(double[] p) {
        double[] q=bh(p);int n=0;for(double x:p)if(Double.isFinite(x))n++;
        double h=0;for(int i=1;i<=n;i++)h+=1.0/i;
        for(int i=0;i<q.length;i++)if(Double.isFinite(q[i]))q[i]=Math.min(1.0,q[i]*h);
        return q;
    }
}
