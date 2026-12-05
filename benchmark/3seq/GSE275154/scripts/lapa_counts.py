import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyBigWig
out=Path(sys.argv[1]); lapa=out/'LAPA'
samples=['CTRL_1','CTRL_2','CTRL_3','U1_1','U1_2','U1_3']
cols='chrom start end boundary count strand feature gene_id tpm gene_count usage fracA signal annotated_site'.split()
a=pd.read_csv(lapa/'polyA_clusters.bed',sep='\t',header=None,names=cols,dtype={'chrom':str,'gene_id':str})
a=a[a.gene_id.notna() & ~a.gene_id.isin(['.','NA','None','nan','']) & a.strand.isin(['+','-']) & (a.feature!='intergenic')].copy()
assert len(a)>0 and (a.end>a.start).all()
a['pos0']=a.boundary-(a.strand=='+').astype(int)
key=['chrom','start','end','strand','gene_id']
assert not a.duplicated(key).any(), 'Duplicated native LAPA clusters'
# Native sample BED files censor sites according to condition-specific filters.
# Use unfiltered endpoint BigWigs on the pooled retained LAPA intervals, not zero-filled filtered BED rows.
for sample in samples:
    a[sample]=0
    for strand,suffix in [('+','pos'),('-','neg')]:
        f=lapa/'counts'/f'{sample}_polyA_counts_{suffix}.bw'
        with pyBigWig.open(str(f)) as bw:
            chroms=bw.chroms()
            for i,r in a[a.strand==strand].iterrows():
                if r.chrom not in chroms: continue
                start=max(0,int(r.start)); end=min(int(r.end),chroms[r.chrom])
                if end<=start: continue
                x=bw.stats(r.chrom,start,end,type='sum',exact=True)[0]
                if x is not None:
                    assert x>=0 and abs(x-round(x))<1e-4, (sample,r.chrom,x)
                    a.at[i,sample]=int(round(x))
a['site_id']=['LAPA_'+str(i+1) for i in range(len(a))]
a.to_csv(lapa/'retained_clusters_counts.tsv',sep='\t',index=False)
print('LAPA retained gene-assigned sites',len(a),'genes',a.gene_id.nunique())
