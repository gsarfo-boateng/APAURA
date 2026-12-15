// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.cli;

import io.sc3utr.io.InputLoader;
import io.sc3utr.model.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Reconstructed from archived core 0.9.4 bytecode; not original source. */
public final class QuantifyCommand {
    private static final class K {
        final String sample, barcode, site;
        K(String sample,String barcode,String site){this.sample=sample;this.barcode=barcode;this.site=site;}
        String sample(){return sample;}
        String barcode(){return barcode;}
        String site(){return site;}
        @Override public boolean equals(Object o){if(this==o)return true;if(!(o instanceof K))return false;K k=(K)o;return Objects.equals(sample,k.sample)&&Objects.equals(barcode,k.barcode)&&Objects.equals(site,k.site);}
        @Override public int hashCode(){return Objects.hash(sample,barcode,site);}
    }
    private static final class Assignment {
        final PolyASite site;
        final long distance;
        final boolean ambiguous;
        Assignment(PolyASite site,long distance,boolean ambiguous){this.site=site;this.distance=distance;this.ambiguous=ambiguous;}
    }
    private static final class XfGene {
        final String gene;
        final boolean allowGenomicFallback, intergenic, rejected;
        XfGene(String gene,boolean allowGenomicFallback,boolean intergenic,boolean rejected){this.gene=gene;this.allowGenomicFallback=allowGenomicFallback;this.intergenic=intergenic;this.rejected=rejected;}
    }
    // A null first assignment marks a group already excluded for conflicting PAS evidence.
    private static final class MoleculeEvidence {
        K first;
        long observations=1;
        MoleculeEvidence(K first){this.first=first;}
    }
    public void run(String[] argv) throws Exception {
        Args a=new Args(argv);
        if(a.has("--help")){
            System.out.println("sc3utr quantify --sites sites.tsv --alignment sample.sam|bam|cram --sample-id ID --out counts.tsv [--barcode-tag CB --umi-tag UB --gene-tag GX|XF|NONE --gene-tag-mode plain|bd-xf --site-window 50 --three-prime-by gene|read|opposite-read|nearest-end --umi-conflict-policy legacy|discard]");return;
        }
        Map<String,PolyASite> sites=InputLoader.loadSites(Paths.get(a.require("--sites")));
        Map<String,GeneSites> genes=InputLoader.buildGenes(sites.values());
        Map<String,GeneSites> aliases=buildGeneAliasIndex(genes.values());
        Map<String,NavigableMap<Long,List<PolyASite>>> chromIndex=buildChromIndex(sites.values());
        Path out=Paths.get(a.require("--out"));
        String bt=a.get("--barcode-tag","CB"),ut=a.get("--umi-tag","UB"),gt=a.get("--gene-tag","GX");
        String tagMode=a.get("--gene-tag-mode",gt.equalsIgnoreCase("XF")?"bd-xf":"plain").toLowerCase(Locale.ROOT);
        String mode=a.get("--three-prime-by","gene").toLowerCase(Locale.ROOT);
        int win=a.getInt("--site-window",50),mq=a.getInt("--min-mapq",0);
        boolean dedup=!a.get("--dedup","true").equalsIgnoreCase("false");
        String umiPolicy=a.has("--umi-conflict-policy")?a.require("--umi-conflict-policy"):"legacy";
        if(!umiPolicy.equals("legacy")&&!umiPolicy.equals("discard"))throw new IllegalArgumentException("--umi-conflict-policy must be legacy or discard");
        boolean discardConflicts=umiPolicy.equals("discard");
        if(discardConflicts&&(!dedup||bt.equalsIgnoreCase("NONE")||ut.equalsIgnoreCase("NONE")))throw new IllegalArgumentException("discard policy requires deduplication and real barcode and UMI tags");
        boolean noGene=gt.equalsIgnoreCase("NONE");
        if(!mode.equals("gene")&&!mode.equals("read")&&!mode.equals("opposite-read")&&!mode.equals("nearest-end"))throw new IllegalArgumentException("--three-prime-by must be gene, read, opposite-read, or nearest-end");
        if(!tagMode.equals("plain")&&!tagMode.equals("bd-xf"))throw new IllegalArgumentException("--gene-tag-mode must be plain or bd-xf");
        List<String[]> jobs=new ArrayList<>();
        if(a.has("--manifest")){
            BufferedReader br=Files.newBufferedReader(Paths.get(a.require("--manifest")));
            try{
                String[] h=br.readLine().split("\t");int si=idx(h,"sample_id"),ai=idx(h,"alignment");String l;
                while((l=br.readLine())!=null){if(!l.trim().isEmpty()){String[] f=l.split("\t",-1);jobs.add(new String[]{f[si],f[ai]});}}
            }finally{br.close();}
        }else jobs.add(new String[]{a.require("--sample-id"),a.require("--alignment")});
        Map<K,Long> counts=new HashMap<>();Set<String> mol=dedup&&!discardConflicts?new HashSet<>():null;
        Map<String,MoleculeEvidence> evidence=discardConflicts?new HashMap<>():null;
        long conflictGroups=0,conflictReads=0;
        long reads=0,assigned=0,dups=0,missing=0,missingGene=0,outside=0,ambiguous=0,genomic=0,clean=0,intergenic=0,rejected=0,unknown=0;
        long secondary=0,supplementary=0,ambiguousGene=0;
        for(String[] job:jobs){
            try(AlignmentInput input=open(Paths.get(job[1]),a.get("--samtools","samtools"))){
                BufferedReader br=input.reader;
                String l;
                while((l=br.readLine())!=null){
                    if(l.trim().isEmpty()||l.charAt(0)=='@')continue;
                    reads++;String[] f=l.split("\t",-1);if(f.length<11)continue;
                    int flag=Integer.parseInt(f[1]);
                    if((flag&4)!=0)continue;
                    if((flag&256)!=0){secondary++;continue;}
                    if((flag&2048)!=0){supplementary++;continue;}
                    if(Integer.parseInt(f[4])<mq)continue;
                    Map<String,String> tags=tags(f);
                    String bc=bt.equalsIgnoreCase("NONE")?"ALL":tags.get(bt),umi=ut.equalsIgnoreCase("NONE")?f[0]:tags.get(ut);
                    if((!bt.equalsIgnoreCase("NONE")&&missingMolecularTag(bc))||(!ut.equalsIgnoreCase("NONE")&&missingMolecularTag(umi))){missing++;continue;}
                    long pos=Long.parseLong(f[3]),end=end(pos,f[5]);String chrom=f[2];
                    String raw=noGene?null:tags.get(gt),gene=raw;
                    boolean fallback=noGene||raw==null;
                    if(!noGene&&tagMode.equals("bd-xf")){
                        XfGene xf=parseBdXf(raw);gene=xf.gene;fallback=xf.allowGenomicFallback;
                        if(xf.intergenic)intergenic++;if(xf.rejected)rejected++;
                    }
                    PolyASite near=null;long best=Long.MAX_VALUE;boolean tie=false;
                    if(gene!=null){
                        GeneSites gs;
                        if(gene.indexOf(';')>=0||gene.indexOf(',')>=0){
                            gs=resolveGeneList(gene,aliases);
                            if(gs==null){ambiguousGene++;continue;}
                        }else gs=aliases.get(gene);
                        if(gs!=null&&gs.chrom().equals(chrom)){
                            clean++;Assignment as=assignWithinGene(gs,pos,end,flag,mode,win);
                            near=as.site;best=as.distance;tie=as.ambiguous;
                        }else unknown++;
                    }
                    if(near==null&&fallback){
                        if(raw==null&&!noGene)missingGene++;
                        Assignment as=assignGenomically(chromIndex.get(chrom),pos,end,flag,mode,win);
                        near=as.site;best=as.distance;tie=as.ambiguous;if(near!=null)genomic++;
                    }
                    if(tie){ambiguous++;continue;}
                    if(near==null||best>win){outside++;continue;}
                    String assignedGene=near.geneId();
                    K k=new K(job[0],bc,near.siteId());
                    if(discardConflicts){
                        String mk=job[0]+"\t"+bc+"\t"+assignedGene+"\t"+umi;
                        MoleculeEvidence e=evidence.get(mk);
                        if(e==null){evidence.put(mk,new MoleculeEvidence(k));}
                        else if(e.first==null){conflictReads++;continue;}
                        else if(e.first.site.equals(k.site)){e.observations++;dups++;continue;}
                        else{
                            // Undo the provisional molecule and all duplicates previously attributed to it.
                            long previous=counts.get(e.first);
                            if(previous==1)counts.remove(e.first);else counts.put(e.first,previous-1);
                            assigned--;dups-=e.observations-1;
                            conflictGroups++;conflictReads+=e.observations+1;
                            e.first=null;
                            continue;
                        }
                    }else if(dedup){String mk=job[0]+"\t"+bc+"\t"+assignedGene+"\t"+near.siteId()+"\t"+umi;if(!mol.add(mk)){dups++;continue;}}
                    Long n=counts.get(k);counts.put(k,n==null?1L:n+1L);assigned++;
                }
                input.finish();
            }
        }
        Path parent=out.toAbsolutePath().getParent();if(parent!=null)Files.createDirectories(parent);
        List<K> ks=new ArrayList<>(counts.keySet());
        Collections.sort(ks,new Comparator<K>(){public int compare(K a,K b){int c=a.sample.compareTo(b.sample);if(c!=0)return c;c=a.barcode.compareTo(b.barcode);if(c!=0)return c;return a.site.compareTo(b.site);}});
        BufferedWriter bw=Files.newBufferedWriter(out);
        try{bw.write("sample_id\tbarcode\tsite_id\tcount");bw.newLine();for(K k:ks){bw.write(k.sample+"\t"+k.barcode+"\t"+k.site+"\t"+counts.get(k));bw.newLine();}}finally{bw.close();}
        System.out.printf(Locale.ROOT,"sc3UTR quantify complete.%nReads: %d%nAssigned molecules: %d%nDuplicates: %d%nMissing barcode/UMI: %d%nMissing gene tag: %d%nClean tagged-gene reads: %d%nXF intergenic reads: %d%nXF rejected ambiguous/intronic/antisense reads: %d%nTagged genes not in PAS catalog: %d%nGenomic PAS assignments: %d%nAmbiguous PAS assignments: %d%nOutside catalog/window: %d%nOutput: %s%n",reads,assigned,dups,missing,missingGene,clean,intergenic,rejected,unknown,genomic,ambiguous,outside,out.toAbsolutePath());
        System.out.printf(Locale.ROOT,"Secondary alignments excluded: %d%nSupplementary alignments excluded: %d%nAmbiguous multi-gene tags rejected: %d%n",secondary,supplementary,ambiguousGene);
        if(discardConflicts)System.out.printf(Locale.ROOT,"UMI conflict policy: discard%nConflicting UMI groups excluded: %d%nEligible reads in excluded UMI groups: %d%n",conflictGroups,conflictReads);
    }
    // Missing SAM tag values are not molecular identities; keep platform-specific formats.
    private static boolean missingMolecularTag(String value){
        if(value==null)return true;
        String v=value.trim();
        return v.isEmpty()||v.equals("-")||v.equals("*");
    }
    private static XfGene parseBdXf(String raw){
        if(raw==null||raw.trim().isEmpty())return new XfGene(null,true,false,false);
        String s=raw.trim();if(s.equals("__intergenic"))return new XfGene(null,true,true,false);
        if(s.startsWith("__")||s.startsWith("_*")||s.indexOf('[')>=0||s.indexOf(']')>=0)return new XfGene(null,false,false,true);
        return new XfGene(s,false,false,false);
    }
    private static Map<String,GeneSites> buildGeneAliasIndex(Collection<GeneSites> genes){
        Map<String,GeneSites> m=new HashMap<>();Set<String> bad=new HashSet<>();
        for(GeneSites g:genes){putAlias(m,bad,g.geneId(),g);putAlias(m,bad,g.geneSymbol(),g);String id=g.geneId();int i=id.indexOf('.');if(i>0)putAlias(m,bad,id.substring(0,i),g);}
        for(String alias:bad)m.remove(alias);return m;
    }
    private static void putAlias(Map<String,GeneSites> m,Set<String> bad,String alias,GeneSites g){
        if(alias==null||alias.trim().isEmpty()||bad.contains(alias))return;
        GeneSites old=m.get(alias);if(old==null)m.put(alias,g);else if(!old.geneId().equals(g.geneId()))bad.add(alias);
    }
    private static Assignment assignWithinGene(GeneSites gs,long pos,long end,int flag,String mode,int win){
        PolyASite near=null;long best=Long.MAX_VALUE;boolean tie=false;
        for(PolyASite s:gs.orderedSites()){long d=distanceForSite(s,pos,end,flag,mode);if(d<best){best=d;near=s;tie=false;}else if(d==best&&near!=null&&!near.siteId().equals(s.siteId()))tie=true;}
        if(best>win)return new Assignment(null,best,false);return new Assignment(near,best,tie);
    }
    private static Assignment assignGenomically(NavigableMap<Long,List<PolyASite>> index,long pos,long end,int flag,String mode,int win){
        if(index==null||index.isEmpty())return new Assignment(null,Long.MAX_VALUE,false);
        long lo=Math.min(pos,end)-win,hi=Math.max(pos,end)+win;
        NavigableMap<Long,List<PolyASite>> range=index.subMap(lo,true,hi,true);
        PolyASite near=null;long best=Long.MAX_VALUE;boolean tie=false;
        for(List<PolyASite> xs:range.values())for(PolyASite s:xs){long d=distanceForSite(s,pos,end,flag,mode);if(d>win)continue;if(d<best){best=d;near=s;tie=false;}else if(d==best&&near!=null&&!near.siteId().equals(s.siteId()))tie=true;}
        return new Assignment(near,best,tie);
    }
    private static long distanceForSite(PolyASite s,long pos,long end,int flag,String mode){
        long three;if(mode.equals("read"))three=(flag&16)!=0?pos:end;
        else if(mode.equals("opposite-read"))three=(flag&16)!=0?end:pos;
        else if(mode.equals("nearest-end"))return Math.min(Math.abs(s.position()-pos),Math.abs(s.position()-end));
        else three=s.strand()=='+'?end:pos;
        return Math.abs(s.position()-three);
    }
    private static Map<String,NavigableMap<Long,List<PolyASite>>> buildChromIndex(Collection<PolyASite> sites){
        Map<String,NavigableMap<Long,List<PolyASite>>> m=new HashMap<>();
        for(PolyASite s:sites){NavigableMap<Long,List<PolyASite>> idx=m.get(s.chrom());if(idx==null){idx=new TreeMap<>();m.put(s.chrom(),idx);}List<PolyASite> xs=idx.get(s.position());if(xs==null){xs=new ArrayList<>();idx.put(s.position(),xs);}xs.add(s);}return m;
    }
    // Keep the child process alive until its complete exit status is checked.
    private static final class AlignmentInput implements AutoCloseable {
        final BufferedReader reader;
        final Process process;
        final Path path;
        AlignmentInput(BufferedReader reader, Process process, Path path) {
            this.reader=reader; this.process=process; this.path=path;
        }
        void finish() throws IOException, InterruptedException {
            if(process==null)return;
            final int status;
            try { status=process.waitFor(); }
            catch(InterruptedException e){Thread.currentThread().interrupt();throw e;}
            if(status!=0)throw new IOException("samtools exited with status "+status+" for "+path);
        }
        @Override public void close() throws IOException {
            try { reader.close(); }
            finally { if(process!=null&&process.isAlive())process.destroyForcibly(); }
        }
    }
    private static AlignmentInput open(Path p,String st)throws IOException {
        String n=p.getFileName().toString().toLowerCase(Locale.ROOT);
        if(n.endsWith(".sam"))return new AlignmentInput(Files.newBufferedReader(p),null,p);
        Process pr=new ProcessBuilder(st,"view","-h",p.toString()).redirectError(ProcessBuilder.Redirect.INHERIT).start();
        return new AlignmentInput(new BufferedReader(new InputStreamReader(pr.getInputStream())),pr,p);
    }
    private static Map<String,String> tags(String[] f){Map<String,String> m=new HashMap<>();for(int i=11;i<f.length;i++){String[] x=f[i].split(":",3);if(x.length==3)m.put(x[0],x[2]);}return m;}
    // Multiple tokens may denote aliases of one gene, but never choose the first of conflicting genes.
    private static GeneSites resolveGeneList(String raw,Map<String,GeneSites> aliases){
        GeneSites resolved=null;
        for(String token:raw.split("[;,]",-1)){
            GeneSites candidate=aliases.get(token.trim());
            if(candidate==null)return null;
            if(resolved!=null&&!resolved.geneId().equals(candidate.geneId()))return null;
            resolved=candidate;
        }
        return resolved;
    }
    private static long end(long p,String c){long len=0,num=0;for(char x:c.toCharArray()){if(Character.isDigit(x)){num=num*10+x-'0';continue;}if("MDN=X".indexOf(x)>=0)len+=num;num=0;}return len==0?p:p+len-1;}
    private static int idx(String[] h,String n){for(int i=0;i<h.length;i++)if(h[i].equals(n))return i;throw new IllegalArgumentException("Manifest missing "+n);}
}
