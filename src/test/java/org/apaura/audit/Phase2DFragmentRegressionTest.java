package org.apaura.audit;

import org.apaura.analysis.*;
import org.apaura.model.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;
import static org.junit.jupiter.api.Assumptions.assumeTrue;

class Phase2DFragmentRegressionTest {
    @TempDir Path tmp;
    private static Boolean samtools;
    /** Paired-end input is collated by samtools; skip, do not error, where it is absent. */
    private static void assumeSamtools() {
        if (samtools == null) {
            try {
                Process p = new ProcessBuilder("samtools", "--version").redirectErrorStream(true).start();
                while (p.getInputStream().read() >= 0) { }
                samtools = p.waitFor() == 0;
            } catch (Exception e) {
                samtools = false;
            }
        }
        assumeTrue(samtools, "samtools not on PATH: paired-end collation test skipped");
    }
    @Test void customSamtoolsExecutableIsUsed() throws Exception {
        String missing = tmp.resolve("no-such-samtools").toString();
        ShortReadPipeline.setSamtoolsExecutable(missing);
        try {
            IOException e = assertThrows(IOException.class, () -> q("forward", r1("pair",100), r2("pair",105)));
            assertTrue(e.getMessage().contains(missing), e.getMessage());
        } finally {
            ShortReadPipeline.setSamtoolsExecutable("samtools");
        }
    }
    private static String read(String name,int flag,String chr,int pos,int mapq) {
        return name+"\t"+flag+"\t"+chr+"\t"+(pos+1)+"\t"+mapq+"\t10M\t"+((flag&1)==0?"*":"=")+"\t"+((flag&1)==0?0:pos+1)+"\t0\tAAAAAAAAAA\tIIIIIIIIII\n";
    }
    private String sam(String... records) throws IOException {
        Path p=tmp.resolve("reads.sam");
        Files.write(p,("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n"+String.join("",records)).getBytes(StandardCharsets.UTF_8));
        return p.toString();
    }
    private ShortReadGroup group(Strand strand) {
        return new ShortReadGroup("G|TUTR","G","G","protein_coding","chr1",strand,"test",100,
            Arrays.asList(new ShortReadSite("P1",199,1,0),new ShortReadSite("P2",299,2,1)),
            Arrays.asList(new CoverageSegment(0,100,200,"common"),new CoverageSegment(1,200,300,"distal")));
    }
    private ShortReadQuantification q(String lib,String... records) throws Exception {
        return ShortReadQuantifier.quantify(sam(records),Collections.singletonList(group(Strand.PLUS)),10,false,lib).get(0);
    }
    private static String r1(String id,int p){return read(id,99,"chr1",p,60);}
    private static String r2(String id,int p){return read(id,147,"chr1",p,60);}
    @Test void overlappingMates() throws Exception {
        assumeSamtools();
        ShortReadQuantification x=q("forward",r1("pair",100),r2("pair",105));
        assertEquals(15,x.alignedBases[0]); assertEquals(1,x.commonEvidenceReads);
        assertEquals(1,Arrays.stream(x.pseudoCounts).sum());
    }
    @Test void nonoverlappingMates() throws Exception {
        assumeSamtools();
        ShortReadQuantification x=q("forward",r1("pair",100),r2("pair",140));
        assertEquals(20,x.alignedBases[0]); assertEquals(1,x.commonEvidenceReads);
    }
    @Test void reverseLibraryPair() throws Exception {
        assumeSamtools();
        ShortReadQuantification x=q("reverse",read("p",83,"chr1",105,60),read("p",163,"chr1",100,60));
        assertEquals(15,x.alignedBases[0]); assertEquals(1,x.commonEvidenceReads);
    }
    @Test void interleavedPairs() throws Exception {
        assumeSamtools();
        ShortReadQuantification x=q("forward",r1("a",100),r1("b",110),r2("a",150),r2("b",160));
        assertEquals(40,x.alignedBases[0]); assertEquals(2,x.commonEvidenceReads);
    }
    private ShortReadAle.Group ale() {
        TranscriptModel t1=new TranscriptModel("A","G","G","protein_coding","chr1",Strand.PLUS);
        TranscriptModel t2=new TranscriptModel("B","G","G","protein_coding","chr1",Strand.PLUS);
        t1.addExon(0,50); t1.addExon(100,200); t1.addCds(0,40);
        t2.addExon(0,50); t2.addExon(300,400); t2.addCds(0,40);
        List<ShortReadAle.Group> groups=ShortReadAle.build(Arrays.asList(t1,t2),5,0,10);
        assertEquals(1,groups.size()); assertEquals(2,groups.get(0).branches.size());
        return groups.get(0);
    }
    @Test void ambiguousAlePair() throws Exception {
        assumeSamtools();
        ShortReadQuantifier.CombinedResult x=ShortReadQuantifier.quantifyWithIpaAndAle(sam(r1("p",110),r2("p",310)),Collections.emptyList(),Collections.emptyList(),Collections.singletonList(ale()),10,false,"forward");
        assertArrayEquals(new int[]{0,0},x.ale.get(0).branchReads);
    }
    @Test void ipaPairCountsOnce() throws Exception {
        assumeSamtools();
        TranscriptModel full=new TranscriptModel("full","G","G","protein_coding","chr1",Strand.PLUS);
        full.addExon(100,200); full.addExon(500,600);
        TranscriptModel ipa=new TranscriptModel("ipa","G","G","protein_coding","chr1",Strand.PLUS);
        ipa.addExon(100,350);
        List<ShortReadIpa.Group> groups=ShortReadIpa.build(Arrays.asList(full,ipa),24,100,30);
        assertEquals(1,groups.size());
        ShortReadQuantifier.CombinedResult x=ShortReadQuantifier.quantifyWithIpa(sam(r1("p",260),r2("p",265)),Collections.emptyList(),groups,10,false,"forward");
        assertEquals(1,x.ipa.get(0).ipaSpecificReads);
    }
    @Test void duplicatePrimaryMate() throws Exception {
        assertThrows(IOException.class,()->q("forward",r1("p",100),r1("p",110),r2("p",120)));
    }
    @Test void discordantChromosomes() throws Exception {
        assumeSamtools();
        // Valid SAM interchromosomal mate references; no molecule assigned.
        String a=r1("p",110).replace("\t=\t","\tchr2\t");
        String b=read("p",145,"chr2",110,60).replace("\t=\t","\tchr1\t");
        assertEquals(0,q("forward",a,b).commonEvidenceReads);
    }
    @Test void mixedLayouts() throws Exception {
        assertThrows(IOException.class,()->q("forward",read("single",0,"chr1",100,60),r1("p",110),r2("p",115)));
    }
    @Test void onlySecondMateOverlaps() throws Exception {
        assumeSamtools();
        ShortReadQuantification x=q("forward",r1("p",20),r2("p",100));
        assertEquals(10,x.alignedBases[0]); assertEquals(1,x.commonEvidenceReads);
    }
    @Test void oneFilteredMate() throws Exception {
        assumeSamtools();
        ShortReadQuantification x=q("forward",read("p",99,"chr1",100,0),r2("p",110));
        assertEquals(10,x.alignedBases[0]); assertEquals(1,x.commonEvidenceReads);
    }
    @Test void singleEndUnchanged() throws Exception {
        ShortReadQuantification x=q("forward",read("a",0,"chr1",100,60),read("b",0,"chr1",105,60));
        assertEquals(20,x.alignedBases[0]); assertEquals(2,x.commonEvidenceReads);
    }
    @Test void noCoverageAcrossMateGap() throws Exception {
        assumeSamtools();
        ShortReadQuantification x=q("forward",r1("p",90),r2("p",300));
        assertArrayEquals(new long[]{0,0},x.alignedBases);
        assertEquals(0,x.commonEvidenceReads);
    }
}
