// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.io;
import java.util.*;
public final class GroupingSpec{
    private final List<String>columns;private final String separator;private final boolean labelColumns;
    public GroupingSpec(String csv,String separator,boolean labelColumns){
        if(csv==null||csv.trim().isEmpty())csv="cell_type";
        columns=new ArrayList<String>();
        for(String s:csv.split(",")){s=s.trim();if(!s.isEmpty())columns.add(s);}
        if(columns.isEmpty())throw new IllegalArgumentException("--group-by must contain at least one metadata column");
        this.separator=separator==null?"::":separator;this.labelColumns=labelColumns;
    }
    public List<String>columns(){return columns;}public String displayName(){return String.join(",",columns);}
    public String group(TsvTable t,String[]row){List<String>p=new ArrayList<String>();for(String c:columns){String v=t.get(row,c);if(v==null||v.trim().isEmpty())v="UNANNOTATED";p.add(labelColumns?c+"="+v:v);}return String.join(separator,p);}
}
