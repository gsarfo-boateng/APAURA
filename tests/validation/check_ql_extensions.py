#!/usr/bin/env python3
"""End-to-end screen: fragments from annotated isoforms and sample PAS UMIs.

This is a limited simulation, not proof of FDR control. For short-read, aligned
single-end fragments are drawn from exonic segments of the generating isoform,
excluding junction-spanning reads; APAURA must derive coverage and pseudo-counts.
For SC, count observations are biological-sample pseudobulks (no cell replication).
"""
import argparse
import csv
import math
import random
import subprocess
from pathlib import Path

def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(path, header, rows):
    with path.open("w") as f:
        w=csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header); w.writerows(rows)

def number(v):
    try: return float(v)
    except (ValueError, TypeError): return math.nan

def bh(ps):
    ordered=sorted((p,i) for i,p in enumerate(ps) if math.isfinite(p))
    result=[math.nan]*len(ps)
    last=1.0
    for k in range(len(ordered),0,-1):
        p,i=ordered[k-1]; last=min(last,p*len(ordered)/k); result[i]=last
    return result

def same(a,b):
    return (math.isnan(a) and math.isnan(b)) or math.isclose(a,b,rel_tol=3e-5,abs_tol=1e-10)

def check_bh(rows,pcol,qcol,unavailable_one=False):
    ps=[number(r[pcol]) for r in rows]
    expected=bh([p if math.isfinite(p) else 1.0 for p in ps] if unavailable_one else ps)
    for r,p,q in zip(rows,ps,expected):
        assert same(number(r[qcol]), q if math.isfinite(p) else math.nan), (r,q)

def invoke(cmd, args, log):
    with log.open("w") as f:
        subprocess.run(cmd+list(map(str,args)), stdout=f, stderr=subprocess.STDOUT, check=True)

def simulate(root, n, unequal, batch, genes):
    rng=random.Random(301823+10000*batch+100*n+int(unequal))
    root.mkdir()
    gtf=[]; truth={}; mechanisms={}; layouts={}; sites=[]
    for i in range(genes):
        gene=f"G{i:05d}"; kind=("TUTR","ALE","IPA")[i%3]; base=i*1400+101
        # Independent null/alternative genes; balanced within families.
        alt=(i//3)%5==0
        p=rng.uniform(.25,.75)
        shift=(.32 if p<.5 else -.32) if alt else 0.0
        truth[gene]=alt; mechanisms[gene]=kind
        common=(base,base+199)
        A=(base+200,base+399) if kind=="IPA" else (base+400,base+599)
        B=(base+700,base+899)
        if kind=="TUTR":
            isoforms=[[common],[common,(base+200,base+399)]]
            annotations=[[common],[(base,base+399)]]
        elif kind=="ALE":
            isoforms=[[common,A],[common,B]]; annotations=isoforms
        else:
            isoforms=[[common,A],[common,B]]; annotations=[[(base,base+399)],[common,B]]
        layouts[gene]=(p,shift,isoforms)
        for j,exons in enumerate(annotations):
            attr=f'gene_id "{gene}"; transcript_id "{gene}_{j}"; gene_name "{gene}"; gene_type "protein_coding"; transcript_type "protein_coding";'
            for st,en in exons: gtf.append(f"chr1\tsim\texon\t{st}\t{en}\t.\t+\t.\t{attr}")
            gtf.append(f"chr1\tsim\tCDS\t{base}\t{base+29}\t.\t+\t0\t{attr}")
        for j,exons in enumerate(isoforms):
            sites.append([f"{gene}_PAS{j+1}",gene,gene,"chr1",exons[-1][1],"+","SIM",1,f"{gene}_PAS{j+1}",1])
    (root/"annotation.gtf").write_text("\n".join(gtf)+"\n")
    write(root/"sites.tsv",["site_id","gene_id","gene_symbol","chrom","position","strand","sources","source_count","member_sites","annotation_transcript_support"],sites)
    write(root/"truth.tsv",["gene_id","mechanism","changed"],[(g,mechanisms[g],int(truth[g])) for g in truth])
    samples=[]; sample_rows=[]; sc_rows=[]
    for arm in (0,1):
        for j in range(n):
            sample=f"{'T' if arm else 'C'}{j+1}"; condition="treated" if arm else "control"
            sam=root/(sample+".sam"); samples.append((sample,condition,sam))
            sample_rows.append((sample,condition))
            with sam.open("w") as f:
                f.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{genes*1400+1500}\n")
                read=0
                for gene,(p,shift,isoforms) in layouts.items():
                    mean=p+arm*shift
                    # Fourfold lower precision in the treated arm for stress test.
                    precision=12 if unequal and arm else 48
                    proportion=rng.betavariate(mean*precision,(1-mean)*precision)
                    depth=180 if not unequal or not arm else 90
                    # Fragment probability accounts for effective number of allowed starts
                    # in each isoform. All reads are 50 nt within one exon segment.
                    weights=[(1-proportion)*sum(en-st-48 for st,en in isoforms[0]),
                             proportion*sum(en-st-48 for st,en in isoforms[1])]
                    reads=[]
                    for _ in range(depth):
                        pick=int(rng.random() < weights[1]/sum(weights))
                        exons=isoforms[pick]; st,en=rng.choice(exons)
                        reads.append(rng.randint(st,en-49))
                    for pos in sorted(reads):
                        read+=1
                        f.write(f"r{read}\t0\tchr1\t{pos}\t60\t50M\t*\t0\t0\t"+("A"*50)+"\t"+("I"*50)+"\n")
                    # Independent count observations, with same biological design; two
                    # groups to verify separate BH families. ALT is null for all genes.
                    for group in ("ALL","ALT"):
                        m=mean if group=="ALL" else p
                        prob=rng.betavariate(m*precision,(1-m)*precision)
                        total=100 if not unequal or not arm else 50
                        distal=sum(rng.random()<prob for _ in range(total))
                        sc_rows.extend([(sample,group,f"{gene}_PAS1",total-distal),(sample,group,f"{gene}_PAS2",distal)])
    write(root/"sr_samples.tsv",["sample","condition","bam"],samples)
    write(root/"sc_samples.tsv",["sample_id","condition"],sample_rows)
    write(root/"sc_counts.tsv",["sample_id","group","site_id","count"],sc_rows)
    return truth, mechanisms

def metrics(rows, truth, mechanism, pcol, qcol, **info):
    p=[(number(r[pcol]),number(r[qcol]),truth[r["gene_id"]]) for r in rows
       if r["gene_id"] in truth and (mechanism is None or r.get("event_type")==mechanism)]
    finite=[(a,b,t) for a,b,t in p if math.isfinite(a)]
    null=sum(not t for a,b,t in finite); alt=sum(t for a,b,t in finite)
    fp=sum(a<=.05 and not t for a,b,t in finite); rawtp=sum(a<=.05 and t for a,b,t in finite)
    called=[t for a,b,t in finite if b<=.05]; false=sum(not t for t in called)
    return dict(**info, mechanism=mechanism or "gene", records=len(p), tested=len(finite), null_tested=null,
        alt_tested=alt, raw_false=fp, raw_FPR=fp/null if null else "NA", raw_power=rawtp/alt if alt else "NA",
        called=len(called), false_calls=false, FDP=false/len(called) if called else "NA",
        BH_power=sum(called)/alt if alt else "NA")

def check_case(cmd, root, n, unequal, batch, genes):
    truth, mech=simulate(root,n,unequal,batch,genes)
    stats=[]; outputs={}
    for method in ("moderated-dm","ql-dm"):
        out=root/("sr_"+method); outputs[method]=out
        invoke(cmd,["short-read","--samples",root/"sr_samples.tsv","--gtf",root/"annotation.gtf",
            "--control","control","--case","treated","--gene-test",method,
            *(["--min-informative-replicates",2] if method=="moderated-dm" else []),
            "--min-sample-evidence",10,"--write-diagnostics","--write-per-sample","--out",out],root/("sr_"+method+".log"))
        rows=table(out/"details/apa_events_full.tsv"); gene=table(out/"details/gene_statistics.tsv")
        assert {r["event_type"] for r in rows} >= {"TUTR","ALE","IPA"}, {r["event_type"] for r in rows}
        expected="QL-DM-F-experimental" if method=="ql-dm" else "moderated-DM-LRT"
        valid=[r for r in rows if math.isfinite(number(r["pvalue"]))]
        assert all(r["method"]==expected for r in valid), [(r["method"],r["event_type"]) for r in valid]
        for kind in ("TUTR","ALE","IPA"):
            sub=[r for r in rows if r["event_type"]==kind]
            assert any(math.isfinite(number(r["pvalue"])) for r in sub), (kind,n,method)
            check_bh(sub,"pvalue","fdr")
            stats.append(metrics(rows,truth,kind,"pvalue","fdr",n=n,unequal=int(unequal),batch=batch,mode="short-read",method=method,group="ALL"))
        for r in gene:
            if int(r["tested_events"]):
                assert same(number(r["pvalue"]),min(1,int(r["planned_events"])*number(r["min_event_pvalue"]))),r
        check_bh(gene,"pvalue","fdr",True)
        stats.append(metrics(gene,truth,None,"pvalue","fdr",n=n,unequal=int(unequal),batch=batch,mode="short-read",method=method,group="ALL"))
    # Every count/usage file must agree when inference changes.
    for name in ("pas_coverage.tsv","pas.tsv","pau.tsv","ale_usage.tsv","ipa_usage.tsv"):
        a=outputs["moderated-dm"]/"details"/name; b=outputs["ql-dm"]/"details"/name
        if a.exists() or b.exists(): assert a.read_bytes()==b.read_bytes(),name
    sc={}
    for method in ("js-permutation","ql-dm"):
        out=root/("sc_"+method); sc[method]=out
        invoke(cmd,["sc","compare","--sites",root/"sites.tsv","--samples",root/"sc_samples.tsv",
            "--counts",root/"sc_counts.tsv","--control","control","--treated","treated","--gene-test",method,
            "--no-interactions","--out",out],root/("sc_"+method+".log"))
        rows=table(out/"details/apaura_usage.tsv"); canonical=table(out/"apa.tsv")
        assert len(rows)==genes*2
        c={(r["group"],r["gene_id"]):r for r in canonical}
        for group in ("ALL","ALT"):
            sub=[r for r in rows if r["group"]==group]
            check_bh(sub,"distribution_pvalue","distribution_qvalue")
            for r in sub:
                assert r["primary_qvalue"]=="NA"
                assert r["apa_classification"]!="stable"
                if method=="ql-dm":
                    if math.isfinite(number(r["distribution_pvalue"])):
                        assert r["distribution_test"]=="SAMPLE_PSEUDOBULK_QL_DM_EXPERIMENTAL"
                        assert r["evidence_status"].startswith("provisional_ql_"),r
                        assert same(number(r["distribution_pvalue"]),number(c[(group,r["gene_id"])]["pvalue"]))
                elif n<=3:
                    assert r["formal_support"]=="no"
                    assert c[(group,r["gene_id"])]["fdr"]=="NA"
                    if r["observed_change"]=="yes":
                        assert r["apa_classification"].startswith("observed_"),r
            subtruth=truth if group=="ALL" else {g:False for g in truth}
            stats.append(metrics(sub,subtruth,None,"distribution_pvalue","distribution_qvalue",n=n,unequal=int(unequal),batch=batch,mode="single-cell",method=method,group=group))
    assert (sc["ql-dm"]/"details/apaura_site_usage.tsv").read_bytes()==(sc["js-permutation"]/"details/apaura_site_usage.tsv").read_bytes()
    if n==2 and not unequal and batch==1:
        # An explicitly higher short-read minimum must be respected.
        strict=root/"sr_2v2_min3"
        invoke(cmd,["short-read","--samples",root/"sr_samples.tsv","--gtf",root/"annotation.gtf",
            "--control","control","--case","treated","--gene-test","ql-dm","--min-informative-replicates",3,
            "--out",strict],root/"sr_2v2_min3.log")
        assert all(r["pvalue"]=="NA" and r["fdr"]=="NA" for r in table(strict/"apa.tsv"))
        # A gene absent from one selected sample must not receive a QL p-value.
        missing=root/"sc_missing_counts.tsv"
        write(missing,["sample_id","group","site_id","count"],[(r["sample_id"],r["group"],r["site_id"],r["count"]) for r in table(root/"sc_counts.tsv") if not (r["sample_id"]=="C1" and r["group"]=="ALL" and r["site_id"].startswith("G00000_"))])
        out=root/"sc_missing"
        invoke(cmd,["sc","compare","--sites",root/"sites.tsv","--samples",root/"sc_samples.tsv",
            "--counts",missing,"--control","control","--treated","treated","--gene-test","ql-dm","--no-interactions","--out",out],root/"sc_missing.log")
        record=next(r for r in table(out/"details/apaura_usage.tsv") if r["group"]=="ALL" and r["gene_id"]=="G00000")
        assert record["distribution_pvalue"]=="NA" and record["distribution_qvalue"]=="NA" and record["formal_support"]=="no",record
        # Genuine 1v1: model must not rescue p-values by pooling.
        for mode,fn,samples_path in (("short-read","sr","sr_samples.tsv"),("sc","sc","sc_samples.tsv")):
            src=table(root/samples_path)
            solo=root/(fn+"_1v1_samples.tsv")
            with solo.open("w") as f:
                w=csv.DictWriter(f,fieldnames=list(src[0]),delimiter="\t",lineterminator="\n")
                w.writeheader(); w.writerows(r for r in src if r.get("sample",r.get("sample_id")) in {"C1","T1"})
            out=root/(fn+"_1v1")
            if mode=="short-read":
                args=[mode,"--samples",solo,"--gtf",root/"annotation.gtf","--control","control","--case","treated","--gene-test","ql-dm","--write-diagnostics","--out",out]
            else:
                # Count files must contain only samples listed in the sample sheet.
                counts=root/"sc_1v1_counts.tsv"
                write(counts,["sample_id","group","site_id","count"],[(r["sample_id"],r["group"],r["site_id"],r["count"]) for r in table(root/"sc_counts.tsv") if r["sample_id"] in {"C1","T1"}])
                args=["sc","compare","--sites",root/"sites.tsv","--samples",solo,"--counts",counts,
                      "--control","control","--treated","treated","--gene-test","ql-dm","--no-interactions","--out",out]
            invoke(cmd,args,root/(fn+"_1v1.log"))
            assert all(r["pvalue"]=="NA" and r["fdr"]=="NA" for r in table(out/"apa.tsv"))
            if mode=="sc": assert all(r["distribution_pvalue"]=="NA" for r in table(out/"details/apaura_usage.tsv"))
            else: assert all(r["pvalue"]=="NA" for r in table(out/"details/apa_events_full.tsv"))
    return stats

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--genes",type=int,default=180)
    parser.add_argument("--batches",type=int,default=2)
    parser.add_argument("--start-batch",type=int,default=1)
    parser.add_argument("--designs",default="2,3,6")
    parser.add_argument("--scenarios",choices=["both","equal","unequal"],default="both")
    parser.add_argument("cmd",nargs=argparse.REMAINDER)
    a=parser.parse_args()
    cmd=a.cmd[1:] if a.cmd and a.cmd[0]=="--" else a.cmd
    if not cmd: parser.error("supply command after --, e.g. -- java -jar target/APAURA.jar")
    root=a.out.resolve(); root.mkdir(parents=True,exist_ok=False); rows=[]
    for n in map(int,a.designs.split(",")):
        for unequal in ([False,True] if a.scenarios=="both" else [a.scenarios=="unequal"]):
            for batch in range(a.start_batch,a.start_batch+a.batches):
                print(f"Screen {n}v{n}, unequal depth/dispersion={unequal}, batch={batch}",flush=True)
                rows+=check_case(cmd,root/f"n{n}_u{int(unequal)}_b{batch}",n,unequal,batch,a.genes)
                write(root/"screen.tsv",list(rows[0]),[list(r.values()) for r in rows])
    print(f"PASS: QL extension regression checks; limited calibration screen: {root/'screen.tsv'}")
if __name__=="__main__": main()
