// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.model;
import java.util.Objects;
public final class SampleInfo {
    private final String sampleId, condition;
    public SampleInfo(String sampleId,String condition){this.sampleId=sampleId;this.condition=condition;}
    public String sampleId(){return sampleId;}
    public String condition(){return condition;}
    @Override public boolean equals(Object o){if(this==o)return true;if(!(o instanceof SampleInfo))return false;SampleInfo x=(SampleInfo)o;return Objects.equals(sampleId,x.sampleId)&&Objects.equals(condition,x.condition);}
    @Override public int hashCode(){return Objects.hash(sampleId,condition);}
}
