// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.analysis;
import io.sc3utr.model.GeneSites;
public final class InteractionResult{public GeneSites gene;public String group1,group2;public int nControlPairs,nTreatedPairs;public double group1Control=Double.NaN,group1Treated=Double.NaN,group1Delta=Double.NaN,group2Control=Double.NaN,group2Treated=Double.NaN,group2Delta=Double.NaN,controlGroupDifference=Double.NaN,treatedGroupDifference=Double.NaN,interactionEffect=Double.NaN,pvalue=Double.NaN,qvalue=Double.NaN;public String test="NA",analysisMode="NA",classification="NOT_EVALUATED";}
