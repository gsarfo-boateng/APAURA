// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.analysis;

import io.sc3utr.model.GeneSites;

public final class Result {
    public String group;
    public GeneSites gene;
    public String analysisMode = "NA";
    public int nControlSamples;
    public int nTreatedSamples;
    public long controlTotal;
    public long treatedTotal;

    public double controlDui = Double.NaN;
    public double treatedDui = Double.NaN;
    public double deltaDui = Double.NaN;

    public double controlUtrIndex = Double.NaN;
    public double treatedUtrIndex = Double.NaN;
    public double deltaUtrIndex = Double.NaN;

    public double controlEntropy = Double.NaN;
    public double treatedEntropy = Double.NaN;
    public double deltaEntropy = Double.NaN;
    public double jsDivergence = Double.NaN;
    public String controlDominantSite = "NA";
    public String treatedDominantSite = "NA";
    public boolean dominantSiteSwitch = false;

    public double pvalue = Double.NaN;
    public double qvalue = Double.NaN;
    public double distributionPvalue = Double.NaN;
    public double distributionQvalue = Double.NaN;
    public String test = "NA";
    public String distributionTest = "NA";
    public String classification = "LOW_COVERAGE";

    // Within-sample cell-context normalization: target group minus median of other groups.
    public double contextDelta = Double.NaN;
    public double specificityScore = Double.NaN;
    public double contextPvalue = Double.NaN;
    public double contextQvalue = Double.NaN;
    public String specificityClass = "NOT_EVALUATED";
}
