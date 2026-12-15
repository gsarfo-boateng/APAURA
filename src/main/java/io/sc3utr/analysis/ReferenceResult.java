// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.analysis;

import io.sc3utr.model.GeneSites;

/** Descriptive single-dataset/reference-mode result. No temporal change is implied. */
public final class ReferenceResult {
    public String group;
    public GeneSites gene;
    public long total;
    public double proximalFraction = Double.NaN;
    public double distalFraction = Double.NaN;
    public double utrIndex = Double.NaN;
    public double referenceDeviation = Double.NaN; // -1 proximal to +1 distal
    public double normalizedEntropy = Double.NaN;
    public String dominantSite = "NA";
    public int dominantRank = -1; // 1-based proximal->distal
    public double dominantFraction = Double.NaN;
    public String classification = "LOW_COVERAGE";
    public double contextReferenceDelta = Double.NaN; // group UTR index minus median of other groups
    public String contextReferenceClass = "NOT_EVALUATED";
}
