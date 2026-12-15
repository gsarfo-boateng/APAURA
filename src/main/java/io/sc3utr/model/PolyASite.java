// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.model;

import java.util.*;

public final class PolyASite {
    private final String siteId;
    private final String geneId;
    private final String geneSymbol;
    private final String chrom;
    private final long position;
    private final char strand;
    private final String sources;
    private final int sourceCount;
    private final String memberSites;

    public PolyASite(String siteId,String geneId,String geneSymbol,String chrom,long position,char strand) {
        this(siteId,geneId,geneSymbol,chrom,position,strand,"UNKNOWN",1,siteId);
    }

    public PolyASite(String siteId,String geneId,String geneSymbol,String chrom,long position,char strand,
                     String sources,int sourceCount,String memberSites) {
        if(siteId==null||siteId.trim().isEmpty())throw new IllegalArgumentException("site_id cannot be blank");
        if(geneId==null||geneId.trim().isEmpty())throw new IllegalArgumentException("gene_id cannot be blank");
        if(chrom==null||chrom.trim().isEmpty())throw new IllegalArgumentException("chrom cannot be blank for "+siteId);
        if(strand!='+'&&strand!='-')throw new IllegalArgumentException("strand must be + or - for site "+siteId);
        if(geneSymbol==null||geneSymbol.trim().isEmpty())geneSymbol=geneId;
        if(sources==null||sources.trim().isEmpty())sources="UNKNOWN";
        if(sourceCount<1)sourceCount=Math.max(1,new LinkedHashSet<String>(Arrays.asList(sources.split(","))).size());
        if(memberSites==null||memberSites.trim().isEmpty())memberSites=siteId;
        this.siteId=siteId; this.geneId=geneId; this.geneSymbol=geneSymbol; this.chrom=chrom;
        this.position=position; this.strand=strand; this.sources=sources; this.sourceCount=sourceCount; this.memberSites=memberSites;
    }
    public String siteId(){return siteId;}
    public String geneId(){return geneId;}
    public String geneSymbol(){return geneSymbol;}
    public String chrom(){return chrom;}
    public long position(){return position;}
    public char strand(){return strand;}
    public String sources(){return sources;}
    public int sourceCount(){return sourceCount;}
    public String memberSites(){return memberSites;}

    @Override public boolean equals(Object o){
        if(this==o)return true; if(!(o instanceof PolyASite))return false; PolyASite p=(PolyASite)o;
        return position==p.position&&strand==p.strand&&sourceCount==p.sourceCount&&siteId.equals(p.siteId)&&geneId.equals(p.geneId)&&geneSymbol.equals(p.geneSymbol)&&chrom.equals(p.chrom)&&sources.equals(p.sources)&&memberSites.equals(p.memberSites);
    }
    @Override public int hashCode(){return Objects.hash(siteId,geneId,geneSymbol,chrom,position,strand,sources,sourceCount,memberSites);}
}
