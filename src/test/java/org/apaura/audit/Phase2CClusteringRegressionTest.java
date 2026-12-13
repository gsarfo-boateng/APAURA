package org.apaura.audit;

import org.apaura.analysis.SiteClusterer;
import org.apaura.model.EndKey;
import org.apaura.model.Sample;
import org.apaura.model.SiteCluster;
import org.apaura.model.Strand;
import org.junit.jupiter.api.Test;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class Phase2CClusteringRegressionTest {
    private static final Sample C = new Sample("C", "control", "C.bam");
    private static final Sample T = new Sample("T", "treated", "T.bam");
    private static Map<EndKey,Integer> ends(int... pairs) {
        Map<EndKey,Integer> m=new LinkedHashMap<>();
        for(int i=0;i<pairs.length;i+=2)
            m.put(new EndKey("chr1",pairs[i],Strand.PLUS),pairs[i+1]);
        return m;
    }
    private static Map<String,Map<EndKey,Integer>> input(Map<EndKey,Integer> c,Map<EndKey,Integer> t) {
        Map<String,Map<EndKey,Integer>> m=new LinkedHashMap<>();
        m.put("C",c); m.put("T",t); return m;
    }
    private static List<SiteCluster> cluster(Map<EndKey,Integer> c,Map<EndKey,Integer> t,int d,String mode) {
        return SiteClusterer.cluster(Arrays.asList(C,T),input(c,t),d,mode);
    }
    private static SiteCluster at(List<SiteCluster> sites,int pos) {
        for(SiteCluster s:sites) if(s.representativePos0==pos) return s;
        fail("Missing representative PAS at "+pos); return null;
    }
    private static void conserve(List<SiteCluster> sites,Map<EndKey,Integer> c,Map<EndKey,Integer> t) {
        long a=0,b=0; for(SiteCluster s:sites){a+=s.counts.get("C");b+=s.counts.get("T");}
        assertEquals(c.values().stream().mapToLong(Integer::longValue).sum(),a);
        assertEquals(t.values().stream().mapToLong(Integer::longValue).sum(),b);
    }
    private static void bounded(List<SiteCluster> sites,int radius) {
        for(SiteCluster s:sites) assertTrue((long)s.endPos0-s.startPos0<=2L*radius,"Unbounded span: "+s.startPos0+"-"+s.endPos0);
    }
    @Test void bridgingEndsDoNotMergeDistantPeaks() {
        Map<EndKey,Integer> c=ends(100,60,200,60),t=ends(100,60,114,1,128,1,142,1,156,1,170,1,184,1,200,60);
        List<SiteCluster> s=cluster(c,t,20,"mode");
        assertEquals(60,at(s,100).counts.get("C").intValue());
        assertEquals(60,at(s,200).counts.get("C").intValue());
        bounded(s,20); conserve(s,c,t);
    }
    @Test void longChainHasBoundedSpan() {
        Map<EndKey,Integer> c=ends(100,5,110,5,120,5,130,5,140,5,150,5,160,5);
        List<SiteCluster> s=cluster(c,ends(),10,"mode");
        bounded(s,10); conserve(s,c,ends());
    }
    @Test void nearestPeakReceivesShoulderReads() {
        Map<EndKey,Integer> c=ends(100,100,125,90),t=ends(116,7,109,3);
        List<SiteCluster> s=cluster(c,t,20,"mode");
        assertEquals(2,s.size());
        assertEquals(3,at(s,100).counts.get("T").intValue());
        assertEquals(7,at(s,125).counts.get("T").intValue());
        conserve(s,c,t);
    }
    @Test void negativeDistanceRejected() {
        assertThrows(IllegalArgumentException.class,()->cluster(ends(100,5),ends(),-1,"mode"));
    }
    @Test void separatedSupportedPeaksRemainDistinct() {
        // Both peaks > radius apart despite one bridging coordinate.
        Map<EndKey,Integer> c=ends(100,80,130,70),t=ends(115,1);
        List<SiteCluster> s=cluster(c,t,20,"mode");
        assertEquals(2,s.size());
        assertEquals(1,at(s,100).counts.get("T").intValue()); // equidistant -> lower anchor
        assertEquals(0,at(s,130).counts.get("T").intValue());
    }
    @Test void positiveControlCleavageMicroheterogeneity() {
        Map<EndKey,Integer> c=ends(100,2,110,50,120,4),t=ends(109,3,111,5);
        List<SiteCluster> s=cluster(c,t,10,"mode");
        assertEquals(1,s.size()); assertEquals(110,s.get(0).representativePos0);
        assertEquals(100,s.get(0).startPos0); assertEquals(120,s.get(0).endPos0);
        conserve(s,c,t);
    }
    @Test void positiveControlWeightedMedian() {
        Map<EndKey,Integer> c=ends(100,4,101,3,102,3);
        assertEquals(101,cluster(c,ends(),2,"median").get(0).representativePos0);
        assertEquals(100,cluster(c,ends(),2,"mode").get(0).representativePos0);
    }
    @Test void positiveControlChromosomeAndStrandIsolation() {
        Map<EndKey,Integer> c=ends(100,7);
        c.put(new EndKey("chr1",100,Strand.MINUS),8);
        c.put(new EndKey("chr2",100,Strand.PLUS),9);
        List<SiteCluster> s=cluster(c,ends(),20,"mode");
        assertEquals(3,s.size()); conserve(s,c,ends());
    }
    @Test void positiveControlZeroRadius() {
        List<SiteCluster> s=cluster(ends(100,3,101,5),ends(100,4),0,"mode");
        assertEquals(2,s.size()); assertEquals(7,at(s,100).totalCount());
        assertEquals(5,at(s,101).totalCount()); bounded(s,0);
    }
    @Test void positiveControlInclusiveRadius() {
        List<SiteCluster> s=cluster(ends(100,30,120,4),ends(),20,"mode");
        assertEquals(1,s.size()); assertEquals(100,s.get(0).representativePos0);
    }
    @Test void positiveControlDeterminismAndCountConservation() {
        Map<EndKey,Integer> c=ends(130,10,115,1,100,10,180,4),t=ends(130,5,100,5,115,2);
        List<SiteCluster> a=SiteClusterer.cluster(Arrays.asList(C,T),input(c,t),20,"mode");
        List<SiteCluster> b=SiteClusterer.cluster(Arrays.asList(T,C),input(new HashMap<>(c),new HashMap<>(t)),20,"mode");
        assertEquals(a.size(),b.size());
        for(int i=0;i<a.size();i++) {
            SiteCluster x=a.get(i),y=b.get(i);
            assertEquals(x.id,y.id); assertEquals(x.representativePos0,y.representativePos0);
            assertEquals(x.startPos0,y.startPos0); assertEquals(x.endPos0,y.endPos0);
            assertEquals(x.counts,y.counts);
        }
        conserve(a,c,t); conserve(b,c,t);
    }
    @Test void positiveControlEmptyInput() {
        assertTrue(cluster(ends(),ends(),20,"mode").isEmpty());
    }
}
