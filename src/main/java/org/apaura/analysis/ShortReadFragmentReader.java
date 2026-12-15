package org.apaura.analysis;

import org.apaura.io.AlignmentReader;
import org.apaura.io.AlignmentReaderFactory;
import org.apaura.io.AlignmentRecord;
import org.apaura.model.Interval;
import org.apaura.model.Strand;

import java.io.Closeable;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.DirectoryStream;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;

/** Streaming, QNAME-grouped short-read evidence; never invents coverage across mate gaps. */
final class ShortReadFragmentReader implements Closeable {
    static final class Fragment {
        final String chrom;
        final Strand strand;
        final List<AlignmentRecord> mates;
        final List<Interval> blocks;
        Fragment(String chrom, Strand strand, List<AlignmentRecord> mates) {
            this.chrom=chrom; this.strand=strand; this.mates=mates;
            List<Interval> ordered=new ArrayList<Interval>();
            for (AlignmentRecord r:mates) ordered.addAll(r.alignedBlocks);
            Collections.sort(ordered, Comparator.comparingInt((Interval x)->x.start0).thenComparingInt(x->x.end0));
            blocks=new ArrayList<Interval>();
            for (Interval x:ordered) {
                if (x.end0<=x.start0) continue;
                if (!blocks.isEmpty() && x.start0<=blocks.get(blocks.size()-1).end0) {
                    Interval last=blocks.remove(blocks.size()-1);
                    blocks.add(new Interval(last.start0,Math.max(last.end0,x.end0)));
                } else blocks.add(x);
            }
        }
    }
    private final AlignmentReader reader;
    private final Path temporary;
    private final boolean paired;
    private final int minMapq;
    private final boolean keepDuplicates;
    private final String library;
    private final String source;
    private AlignmentRecord pending;
    private long templates, emitted, oneUsableMate, discordant, noUsable;

    private ShortReadFragmentReader(AlignmentReader reader, Path temporary, boolean paired,
                                    int minMapq, boolean keepDuplicates, String library, String source) {
        this.reader=reader;this.temporary=temporary;this.paired=paired;this.minMapq=minMapq;
        this.keepDuplicates=keepDuplicates;this.library=library;this.source=source;
    }
    private static volatile String samtoolsExecutable = "samtools";
    /** samtools used to collate paired-end input by QNAME; set from short-read --samtools. */
    static void setSamtoolsExecutable(String executable) {
        if (executable == null || executable.trim().isEmpty()) throw new IllegalArgumentException("--samtools must name an executable");
        samtoolsExecutable = executable;
    }
    static String samtoolsExecutable() { return samtoolsExecutable; }
    static ShortReadFragmentReader open(String path,int minMapq,boolean keepDuplicates,String library) throws IOException {
        String mode=library==null?"unstranded":library.toLowerCase(Locale.ROOT);
        if (!(mode.equals("unstranded")||mode.equals("forward")||mode.equals("secondstrand")||mode.equals("fr-secondstrand")||mode.equals("reverse")||mode.equals("firststrand")||mode.equals("fr-firststrand")))
            throw new IllegalArgumentException("Unknown --library mode: "+library);
        // Inspect the first primary record only; mixed layouts are rejected when encountered.
        boolean paired=false;
        try (AlignmentReader probe=AlignmentReaderFactory.open(path)) {
            AlignmentRecord r;
            while ((r=probe.next())!=null) {
                if (!r.isSecondary()&&!r.isSupplementary()) {paired=r.isPaired();break;}
            }
        }
        if (!paired) return new ShortReadFragmentReader(AlignmentReaderFactory.open(path),null,false,minMapq,keepDuplicates,mode,path);
        Path dir=Files.createTempDirectory("apaura-fragments-");
        Path bam=dir.resolve("collated.bam");
        try {
            System.err.println("[APAURA] paired-end input: collating QNAME using samtools: "+path+" temp="+dir);
            Process process;
            try {
                process=new ProcessBuilder(samtoolsExecutable,"collate","-o",bam.toString(),
                    new java.io.File(path).getAbsolutePath(),dir.resolve("spill").toString())
                    .inheritIO().start();
            } catch (IOException e) {
                throw new IOException("Paired-end short-read analysis requires samtools collate ("+samtoolsExecutable+"; set --samtools FILE): "+path,e);
            }
            try {
                if (process.waitFor()!=0) throw new IOException("samtools collate failed: "+path);
            } catch (InterruptedException e) {
                process.destroyForcibly();Thread.currentThread().interrupt();throw new IOException("Interrupted collating "+path,e);
            }
            return new ShortReadFragmentReader(AlignmentReaderFactory.open(bam.toString()),dir,true,minMapq,keepDuplicates,mode,path);
        } catch (IOException|RuntimeException e) {
            try {cleanup(dir);} catch(IOException clean){e.addSuppressed(clean);}
            throw e;
        }
    }
    private AlignmentRecord primary() throws IOException {
        AlignmentRecord r;
        while ((r=reader.next())!=null) {
            if (r.isSecondary()||r.isSupplementary()) continue;
            if (r.isPaired()!=paired) throw new IOException("Mixed paired/single-end primary records: "+source);
            return r;
        }
        return null;
    }
    Fragment next() throws IOException {
        while (true) {
            AlignmentRecord r=pending==null?primary():pending;
            pending=null;
            if (r==null) return null;
            templates++;
            List<AlignmentRecord> raw=new ArrayList<AlignmentRecord>(2);
            raw.add(r);
            if (paired) {
                if (r.readName==null||r.readName.isEmpty()||r.readName.equals("*")) throw new IOException("Missing paired read QNAME: "+source);
                AlignmentRecord n;
                while ((n=primary())!=null) {
                    if (!r.readName.equals(n.readName)) {pending=n;break;}
                    raw.add(n);
                    if (raw.size()>2) throw new IOException("More than two primary records for QNAME "+r.readName+" in "+source);
                }
                boolean first=false,second=false;
                for (AlignmentRecord a:raw) {
                    if (a.isFirstOfPair()==a.isSecondOfPair() || (a.isFirstOfPair()&&first) || (a.isSecondOfPair()&&second))
                        throw new IOException("Ambiguous primary mate flags for QNAME "+r.readName+" in "+source);
                    first|=a.isFirstOfPair();second|=a.isSecondOfPair();
                }
            }
            List<AlignmentRecord> usable=new ArrayList<AlignmentRecord>(2);
            for(AlignmentRecord a:raw) if(usable(a)) usable.add(a);
            if(usable.isEmpty()){noUsable++;continue;}
            AlignmentRecord a=usable.get(0);
            Strand strand=strand(a);
            if(usable.size()==2) {
                AlignmentRecord b=usable.get(1);
                if(!a.referenceName.equals(b.referenceName)||strand!=strand(b)){discordant++;continue;}
            } else if(paired) oneUsableMate++;
            emitted++;
            return new Fragment(a.referenceName,strand,usable);
        }
    }
    private boolean usable(AlignmentRecord a) {
        return !a.isUnmapped()&&!a.isQcFail()&&a.mapq>=minMapq&&(keepDuplicates||!a.isDuplicate())&&!a.alignedBlocks.isEmpty();
    }
    private Strand strand(AlignmentRecord a) {
        if(library.equals("unstranded"))return Strand.UNKNOWN;
        Strand s=a.alignmentStrand();
        boolean forward=library.equals("forward")||library.equals("secondstrand")||library.equals("fr-secondstrand");
        boolean second=a.isPaired()&&a.isSecondOfPair();
        return forward==second?s.flip():s;
    }
    private static void cleanup(Path dir) throws IOException {
        try(DirectoryStream<Path> paths=Files.newDirectoryStream(dir)) {
            for(Path p:paths) Files.deleteIfExists(p);
        }
        Files.deleteIfExists(dir);
    }
    @Override public void close() throws IOException {
        try {reader.close();} finally {if(temporary!=null)cleanup(temporary);}
        System.err.println("[APAURA] fragment input="+source+" layout="+(paired?"paired":"single")+" templates="+templates+" usable_fragments="+emitted+" one_usable_mate="+oneUsableMate+" discordant="+discordant+" no_usable="+noUsable);
    }
}
