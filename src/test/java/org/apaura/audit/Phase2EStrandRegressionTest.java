package org.apaura.audit;

import org.apaura.analysis.*;
import org.apaura.annotation.TranscriptAnnotation;
import org.apaura.model.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class Phase2EStrandRegressionTest {
    @TempDir Path tmp;
    Path write(String name,String data) throws IOException {
        Path p=tmp.resolve(name); Files.write(p,data.getBytes(StandardCharsets.UTF_8)); return p;
    }
    String sam(String name,String chr,int flag,int pos) throws IOException {
        return write(name,"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:"+chr+"\tLN:1000\n"+
            "r1\t"+flag+"\t"+chr+"\t"+(pos+1)+"\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n").toString();
    }
    String gtf() throws IOException {
        return write("a.gtf","chr1\ttest\texon\t101\t400\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\";\n").toString();
    }
    interface Action {void run() throws Exception;}
    String log(Action action) throws Exception {
        PrintStream prev=System.err; ByteArrayOutputStream b=new ByteArrayOutputStream();
        try(PrintStream stream=new PrintStream(b,true,"UTF-8")) {System.setErr(stream);action.run();}
        finally {System.setErr(prev);}
        return b.toString("UTF-8");
    }
    void direct(String chr0,String chr1,int flag) throws Exception {
        sam("c.sam",chr0,flag,150);sam("t.sam",chr1,flag,250);
        Path sheet=write("samples.tsv","sample\tcondition\tpath\nC\tCTRL\tc.sam\nT\tCASE\tt.sam\n");
        DirectApaPipeline.run(sheet.toString(),gtf(),tmp.resolve("out").toString(),"CTRL","CASE",0,false,"alignment",0,0,1,.1,.05,.1,"bam","mode",1,1,0,.1,.1,.1,.1);
    }
    @Test void invalidDirectStrand() throws Exception {
        String sam=sam("x.sam","chr1",0,100);
        assertThrows(IllegalArgumentException.class,()->EndExtractor.extract(sam,0,false,"flpi"));
    }
    @Test void invalidIsoQuantStrand() throws Exception {
        String bed=write("a.corrected_reads.bed","chr1\t100\t110\tr1\t0\t+\n").toString();
        assertThrows(IllegalArgumentException.class,()->IsoQuantEndExtractor.extract(bed,"flpi"));
    }
    @Test void emptyShortReadAnnotation() throws Exception {
        String path=write("empty.gtf","# no transcripts\n").toString();
        assertThrows(IOException.class,()->TranscriptAnnotation.load(path));
    }
    @Test void noSharedChromosome() throws Exception {
        IOException e=assertThrows(IOException.class,()->direct("1","1",0));
        assertTrue(e.getMessage().contains("No shared chromosome"));
    }
    @Test void oneSampleChromosomeMismatch() throws Exception {
        IOException e=assertThrows(IOException.class,()->direct("chr1","1",0));
        assertTrue(e.getMessage().contains("sample=T"));
    }
    @Test void oppositeDirectWarning() throws Exception {
        String s=log(()->direct("chr1","chr1",16));
        assertTrue(s.contains("WARNING: low PAS annotation assignment"),s);
    }
    ShortReadQuantification shortRead(String chr,int flag,String lib) throws Exception {
        ShortReadGroup g=new ShortReadGroup("G|TUTR","G","G","protein_coding","chr1",Strand.PLUS,"test",100,
            Arrays.asList(new ShortReadSite("P1",199,1,0),new ShortReadSite("P2",299,2,1)),
            Arrays.asList(new CoverageSegment(0,100,200,"common"),new CoverageSegment(1,200,300,"distal")));
        return ShortReadQuantifier.quantify(sam("short.sam",chr,flag,120),Collections.singletonList(g),0,false,lib).get(0);
    }
    @Test void wrongShortReadLibraryWarning() throws Exception {
        String s=log(()->assertEquals(0,shortRead("chr1",0,"reverse").commonEvidenceReads));
        assertTrue(s.contains("WARNING: low strand concordance"),s);
    }
    @Test void noShortReadTargetOverlapWarning() throws Exception {
        String s=log(()->assertEquals(0,shortRead("1",0,"forward").commonEvidenceReads));
        assertTrue(s.contains("WARNING: no usable fragments overlap APA target windows"),s);
    }
    void endpoint(String path,String protocol,String mode,int pos,Strand strand) throws Exception {
        Map<EndKey,Integer> m=EndExtractor.extract(path,0,false,mode,ProtocolRegistry.get(protocol));
        assertEquals(Collections.singletonMap(new EndKey("chr1",pos,strand),1),m);
    }
    @Test void existingPresetGeometryBothStrands() throws Exception {
        String plus=sam("plus.sam","chr1",0,100),minus=sam("minus.sam","chr1",16,100);
        for(String protocol:ProtocolRegistry.names()) {
            boolean rev=protocol.equals("quantseq-rev");
            endpoint(plus,protocol,"alignment",rev?100:109,rev?Strand.MINUS:Strand.PLUS);
            endpoint(minus,protocol,"alignment",rev?109:100,rev?Strand.PLUS:Strand.MINUS);
        }
    }
    @Test void explicitFlipAndLegacyAutoGeometry() throws Exception {
        String plus=sam("plus.sam","chr1",0,100);
        endpoint(plus,"generic","auto",109,Strand.PLUS);
        endpoint(plus,"generic","flip",100,Strand.MINUS);
        endpoint(plus,"quantseq-rev","flip",100,Strand.PLUS);
    }
    @Test void correctShortReadLibraryUnchanged() throws Exception {
        String s=log(()->assertEquals(1,shortRead("chr1",0,"forward").commonEvidenceReads));
        assertFalse(s.contains("WARNING: low strand concordance"),s);
    }
}
