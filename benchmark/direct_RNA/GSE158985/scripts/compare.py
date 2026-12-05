#!/usr/bin/env python3
"""Concordance only, not accuracy: none of the three native catalogs is ground truth."""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(sys.argv[1]); C=OUT/'Comparison'; F=OUT/'Figures'
C.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
S=['WT_1','WT_2','KO_1','KO_2']; KEY=['gene_id','chrom','strand','pos0']; TOOLS=['APAURA','APALORD','LAPA']

def read(p,**kw):
    return pd.read_csv(OUT/p,sep='\t',dtype={'chrom':str,'gene_id':str},**kw)
def write(x,n): x.to_csv(C/n,sep='\t',index=False,na_rep='NA')
def geneid(s): return s.astype(str).str.strip().str.strip('"')
def validate(x,counts=False):
    x=x.copy(); x['gene_id']=geneid(x.gene_id); x['chrom']=x.chrom.astype(str)
    x=x[x.gene_id.str.fullmatch(r'ENSMUSG\d+(?:\.\d+)?') & x.strand.isin(['+','-'])]
    x['pos0']=pd.to_numeric(x.pos0,errors='raise').astype(int)
    assert (x.pos0>=0).all() and not x.duplicated(KEY).any(), 'Invalid or duplicated normalized PAS keys'
    if counts:
        assert np.isfinite(x[S]).all().all() and (x[S]>=0).all().all()
    return x

# Use the exact reference chromosome and gene IDs. Strip version suffix only if needed
# through a unique GTF-derived mapping; never silently collapse different genes.
ref=Path(__import__('os').environ.get('GTF','/Volumes/Extreme_SSD/APAURA_Benchmark/references/mm10_Ensembl84/Mus_musculus.GRCm38.84.filtered.gtf'))
import re
annot={}
with open(ref) as f:
    for line in f:
        if line.startswith('#'): continue
        z=line.rstrip('\n').split('\t')
        if len(z)!=9 or z[2]!='gene': continue
        g=re.search(r'gene_id "([^"]+)"',z[8]); n=re.search(r'gene_name "([^"]+)"',z[8])
        if g: annot[g.group(1)]=(z[0],z[6],n.group(1) if n else g.group(1))
assert annot, 'No GTF gene records'
base_map={}
for g in annot: base_map.setdefault(g.split('.')[0],[]).append(g)
def map_ids(x):
    x=x.copy()
    x['gene_id']=geneid(x.gene_id).map(lambda g:g if g in annot else (base_map.get(g.split('.')[0],[])[0] if len(base_map.get(g.split('.')[0],[]))==1 else np.nan))
    return x.dropna(subset=['gene_id'])
def sites(x,counts=False):
    n=len(x); x=validate(map_ids(x),counts)
    same=np.array([annot[g][0]==c and annot[g][1]==s for g,c,s in zip(x.gene_id,x.chrom,x.strand)])
    x=x.loc[same].copy()
    print('GTF mapped rows',len(x),'of',n)
    return x

a=sites(read('APAURA/details/pas_counts.tsv'),True)
ac=sites(read('APAURA_Common_DM/details/pas_counts.tsv'),True)
assert a[KEY+S].sort_values(KEY).reset_index(drop=True).equals(ac[KEY+S].sort_values(KEY).reset_index(drop=True)), 'APAURA statistical strategy changed PAS counts'
for name in ['apa_events.tsv','apa_sites.tsv']:
    assert (OUT/'APAURA'/name).read_bytes()==(OUT/'APAURA_Common_DM'/name).read_bytes(), name
b=read('APALORD/PAU_by_sample.tsv').rename(columns={'PAS':'position1',**{s+' reads':s for s in S}})
b['pos0']=b.position1-1; b=sites(b,True)
bcat=read('APALORD/PAS.tsv'); bcat['gene_id']=bcat.name.str.split().str[0]; bcat['pos0']=bcat.start
bcat=sites(bcat)
l=sites(read('LAPA/retained_clusters_counts.tsv'),True)
# Exclude any overlapping LAPA interval within a strand from count-based summaries.
# Catalog remains unchanged for PAS discovery concordance.
amb=set()
for _,d in l.sort_values(['chrom','strand','start','end']).groupby(['chrom','strand']):
    active=[]
    for row in d.itertuples():
        active=[r for r in active if r.end>row.start]
        if active: amb.add(row.gene_id); amb.update(r.gene_id for r in active)
        active.append(row)
lquant=l[~l.gene_id.isin(amb)].copy()
counts={'APAURA':a,'APALORD':b,'LAPA':lquant}; catalogs={'APAURA':a,'APALORD':bcat,'LAPA':l}
# Common descriptive effects use per-sample within-retained-site composition, not read pooling.
def metrics(x):
    out=[]; usage=[]
    for g,d in x[x[S].sum(axis=1)>=5].groupby('gene_id',sort=False):
        d=d.sort_values('pos0',ascending=d.strand.iloc[0]=='+')
        v=d[S].to_numpy(float); totals=v.sum(axis=0)
        if len(d)<2 or np.any(totals<5) or len(d.chrom.unique())!=1 or len(d.strand.unique())!=1: continue
        p=v/totals; wt=p[:,:2].mean(axis=1); ko=p[:,2:].mean(axis=1); delta=ko-wt
        w=np.linspace(0,1,len(d)); apd=.5*np.abs(delta).sum(); dwpi=w@delta
        out.append((g,len(d),apd,dwpi,np.min(totals),*totals))
        tmp=d[KEY].copy(); tmp['WT_PAU']=wt;tmp['KO_PAU']=ko;tmp['delta_PAU']=delta
        for i,s in enumerate(S): tmp[s+'_PAU']=p[:,i]
        usage.append(tmp)
    return pd.DataFrame(out,columns=['gene_id','n_sites','APD','delta_WPI','min_sample_total',*[s+'_total' for s in S]]),pd.concat(usage,ignore_index=True) if usage else pd.DataFrame(columns=KEY+['WT_PAU','KO_PAU','delta_PAU'])
M={}; U={}
for t in TOOLS:
    M[t],U[t]=metrics(counts[t]);write(M[t],f'{t}_descriptive_gene_effects.tsv');write(U[t],f'{t}_descriptive_site_usage.tsv')

# Native inference retained without choosing the most favorable p-value or tool.
a_g=map_ids(read('APAURA/apa.tsv')); dm=map_ids(read('APAURA_Common_DM/apa.tsv'))
b_g=map_ids(read('APALORD/APA_gene_table.tsv')); l_g=map_ids(read('LAPA/DEXSeq_genes.tsv'))
for d in [a_g,dm,b_g,l_g]: assert not d.gene_id.duplicated().any()
N={}
for t,d in [('APAURA',a_g),('APAURA_common_DM',dm)]:
    N[t]=d.assign(native_effect=d.effect_size,tested=d.pvalue.notna()&d.fdr.notna()&(d.number_sites>=2),native_call=d.fdr.le(.05)&d.effect_size.ge(.1)&(d.number_sites>=2))[['gene_id','pvalue','fdr','native_effect','tested','native_call']]
N['APALORD']=b_g.assign(fdr=b_g.P_adj,native_effect=b_g.APA_change,tested=b_g.pvalue.notna()&b_g.P_adj.notna()&(b_g.number_of_PAS>=2),native_call=b_g.P_adj.lt(.05)&b_g.APA_change.abs().gt(.1)&(b_g.number_of_PAS>=2))[['gene_id','pvalue','fdr','native_effect','tested','native_call']]
N['LAPA']=l_g.merge(M['LAPA'][['gene_id','APD']],on='gene_id',how='left').assign(native_effect=lambda d:d.APD,tested=lambda d:d.pvalue.notna()&d.fdr.notna(),native_call=lambda d:d.fdr.le(.05)&d.APD.ge(.1))[['gene_id','pvalue','fdr','native_effect','tested','native_call']]
for t in N:
    d=N[t].merge(M['APAURA' if t=='APAURA_common_DM' else t],on='gene_id',how='left')
    d['harmonized_candidate']=d.tested & d.fdr.le(.05)&d.APD.ge(.1)
    d['effect_evaluable']=d.APD.notna()
    d['gene_name']=d.gene_id.map(lambda g:annot[g][2]); N[t]=d; write(d,f'{t}_gene_comparison.tsv')
summary=[]
for t,d in N.items():
    cat=catalogs['APAURA' if t=='APAURA_common_DM' else t]; m=M['APAURA' if t=='APAURA_common_DM' else t]
    summary.append(dict(method=t,catalog_sites=len(cat),catalog_genes=cat.gene_id.nunique(),descriptive_evaluable=len(m),tested=int(d.tested.sum()),fdr_005=int((d.tested&d.fdr.le(.05)).sum()),native_candidates=int(d.native_call.sum()),harmonized_candidates=int(d.harmonized_candidate.sum())))
summary=pd.DataFrame(summary);write(summary,'tool_summary.tsv')

# One-to-one PAS matching within the same exact GTF gene/chromosome/strand.
# Optimal in ordered 1-D: maximize cardinality, then minimize total absolute distance.
def ordered_match(x,y,tol):
    x=np.asarray(x);y=np.asarray(y);n=len(x);m=len(y)
    # DP; sparse sites per gene, iterative to avoid recursion limits.
    score=np.zeros((n+1,m+1),dtype=int); cost=np.zeros((n+1,m+1),dtype=int); back=np.zeros((n+1,m+1),dtype=np.int8)
    for i in range(1,n+1):
        for j in range(1,m+1):
            opts=[(score[i-1,j],cost[i-1,j],1),(score[i,j-1],cost[i,j-1],2)]
            dist=abs(int(x[i-1])-int(y[j-1]))
            if dist<=tol: opts.append((score[i-1,j-1]+1,cost[i-1,j-1]+dist,3))
            a,b,c=max(opts,key=lambda z:(z[0],-z[1],z[2]));score[i,j]=a;cost[i,j]=b;back[i,j]=c
    pairs=[];i=n;j=m
    while i and j:
        k=back[i,j]
        if k==3: pairs.append((int(x[i-1]),int(y[j-1])));i-=1;j-=1
        elif k==1:i-=1
        else:j-=1
    return pairs[::-1]
def match_sites(x,y,tol):
    group=KEY[:3]; yd={k:np.sort(v.pos0.unique()) for k,v in y.groupby(group,sort=False)}; rows=[]
    for k,v in x.groupby(group,sort=False):
        if k in yd:
            for p,q in ordered_match(np.sort(v.pos0.unique()),yd[k],tol):rows.append((*k,p,q,abs(p-q)))
    return pd.DataFrame(rows,columns=group+['pos0_A','pos0_B','distance_bp'])
rows=[]; gene_overlap=[]; gene_union=[]; corr=[]; match_usage=[]
for ta,tb in combinations(TOOLS,2):
    x,y=catalogs[ta],catalogs[tb]
    for tol in [10,20,25,50,100]:
        z=match_sites(x,y,tol);n=len(z)
        rows.append(dict(tool_A=ta,tool_B=tb,tolerance_bp=tol,PAS_A=len(x),PAS_B=len(y),matched=n,fraction_A=n/len(x),fraction_B=n/len(y),Jaccard=n/(len(x)+len(y)-n),median_distance=z.distance_bp.median()))
        if tol==25:
            write(z,f'{ta}_{tb}_matched_PAS_25bp.tsv')
            # Within catalog-matched sites: compare only sites with evaluable sample usage in each tool.
            u=z.merge(U[ta][KEY+['delta_PAU']].rename(columns={'pos0':'pos0_A','delta_PAU':'delta_PAU_A'}),on=KEY[:3]+['pos0_A']).merge(U[tb][KEY+['delta_PAU']].rename(columns={'pos0':'pos0_B','delta_PAU':'delta_PAU_B'}),on=KEY[:3]+['pos0_B'])
            u['tool_A']=ta;u['tool_B']=tb;match_usage.append(u)
    xx=N[ta];yy=N[tb]
    j=xx.merge(yy,on='gene_id',suffixes=('_A','_B'))
    j=j[j.tested_A&j.tested_B&j.effect_evaluable_A&j.effect_evaluable_B].copy(); write(j,f'{ta}_{tb}_joint_gene_universe.tsv')
    for field in ['native_call','harmonized_candidate']:
        aa=j[field+'_A'];bb=j[field+'_B']; overlap=(aa&bb).sum();union=(aa|bb).sum()
        gene_overlap.append(dict(tool_A=ta,tool_B=tb,criterion=field,joint_tested_effect_evaluable=len(j),A=int(aa.sum()),B=int(bb.sum()),intersection=int(overlap),union=int(union),Jaccard=overlap/union if union else np.nan))
    for field in ['APD','delta_WPI']:
        v=j[[field+'_A',field+'_B']].dropna(); rho=spearmanr(v.iloc[:,0],v.iloc[:,1]).statistic if len(v)>2 else np.nan
        corr.append(dict(tool_A=ta,tool_B=tb,measurement=field,n=len(v),spearman_rho=rho))
    # Direction concordance only for mutually non-negligible signed WPI effects.
    d=j[(j.delta_WPI_A.abs()>=.1)&(j.delta_WPI_B.abs()>=.1)]
    corr.append(dict(tool_A=ta,tool_B=tb,measurement='WPI_sign_agreement',n=len(d),spearman_rho=np.mean(np.sign(d.delta_WPI_A)==np.sign(d.delta_WPI_B)) if len(d) else np.nan))
    for v in match_usage[-1:]:
        rho=spearmanr(v.delta_PAU_A,v.delta_PAU_B).statistic if len(v)>2 else np.nan
        corr.append(dict(tool_A=ta,tool_B=tb,measurement='matched_delta_PAU',n=len(v),spearman_rho=rho))
pas=pd.DataFrame(rows); overlap=pd.DataFrame(gene_overlap); cor=pd.DataFrame(corr)
write(pas,'PAS_concordance.tsv');write(overlap,'gene_concordance.tsv');write(cor,'effect_concordance.tsv')
if match_usage: write(pd.concat(match_usage,ignore_index=True),'matched_delta_PAU.tsv')
# Match native PAS-level significance on the same 25-bp discovery matches.
# Use each method's own adjusted p-value; separate gene and PAS families.
sa=read('APAURA/apa_sites.tsv');sa['pos0']=sa.position-1
sb=read('APALORD/PAU_test.tsv');sb['pos0']=sb.PAS-1;sb=sb.rename(columns={'padj':'fdr'})
sl=read('LAPA/DEXSeq_sites.tsv').rename(columns={'padj':'fdr'})
site_stats={}
for t,d in [('APAURA',sa),('APALORD',sb),('LAPA',sl)]:
    site_stats[t]=sites(d)[KEY+['pvalue','fdr']]
site_overlap=[]
for ta,tb in combinations(TOOLS,2):
    z=pd.read_csv(C/f'{ta}_{tb}_matched_PAS_25bp.tsv',sep='\t',dtype={'chrom':str,'gene_id':str})
    z=z.merge(site_stats[ta].rename(columns={'pos0':'pos0_A','pvalue':'pvalue_A','fdr':'fdr_A'}),on=KEY[:3]+['pos0_A']).merge(site_stats[tb].rename(columns={'pos0':'pos0_B','pvalue':'pvalue_B','fdr':'fdr_B'}),on=KEY[:3]+['pos0_B'])
    z=z[np.isfinite(z.fdr_A)&np.isfinite(z.fdr_B)].copy()
    z['A_significant']=z.fdr_A<=.05;z['B_significant']=z.fdr_B<=.05
    both=int((z.A_significant&z.B_significant).sum());union=int((z.A_significant|z.B_significant).sum())
    site_overlap.append(dict(tool_A=ta,tool_B=tb,jointly_tested_matched_PAS=len(z),A_significant=int(z.A_significant.sum()),B_significant=int(z.B_significant.sum()),intersection=both,union=union,Jaccard=both/union if union else np.nan))
    write(z,f'{ta}_{tb}_matched_PAS_statistics.tsv')
site_overlap=pd.DataFrame(site_overlap);write(site_overlap,'PAS_statistical_concordance.tsv')

# Common three-way gene universe and exact overlap pattern (native/harmonized separate).
shared=set.intersection(*(set(N[t].loc[N[t].tested&N[t].effect_evaluable,'gene_id']) for t in TOOLS))
common=pd.DataFrame({'gene_id':sorted(shared)})
for t in TOOLS:
    for field in ['native_call','harmonized_candidate']:
        common[t+'_'+field]=common.gene_id.map(N[t].set_index('gene_id')[field])
write(common,'three_way_tested_gene_universe.tsv')
pat=[]
for field in ['native_call','harmonized_candidate']:
    z=common[[t+'_'+field for t in TOOLS]].copy(); z.columns=TOOLS
    for key,v in z.value_counts().items():
        pat.append(dict(criterion=field,pattern=' + '.join(t for t,yes in zip(TOOLS,key) if yes) or 'None',genes=v))
patterns=pd.DataFrame(pat,columns=['criterion','pattern','genes']);write(patterns,'three_way_overlap.tsv')

# Published Figure 5d / Supplementary Table 22: all six RT-qPCR isoform-switch examples.
pub=pd.DataFrame({'gene_name':['Pi4k2a','Tram1l1','Fbx15','Ptprz1','Kif1b','Rai1'],'published_evidence':['RT-qPCR isoform switch']*6})
# Unique gene-name matching against the same annotation; ambiguous matches are left missing.
name_map={}
for g,(_,_,nm) in annot.items():name_map.setdefault(nm,[]).append(g)
pub['gene_id']=pub.gene_name.map(lambda n:name_map[n][0] if len(name_map.get(n,[]))==1 else np.nan)
for t,d in N.items():
    pub=pub.merge(d[['gene_id','tested','fdr','native_call','APD','delta_WPI']].rename(columns={k:t+'_'+k for k in ['tested','fdr','native_call','APD','delta_WPI']}),on='gene_id',how='left')
pub=pub.merge(a_g[['gene_id','apa_architecture','apa_direction']],on='gene_id',how='left');write(pub,'published_Fig5d_loci.tsv')
# Optional manually verified supplementary Table 19 gene list. No inferred negative set.
plist=OUT/'metadata/published_switch_genes.tsv'
if plist.exists():
    p=pd.read_csv(plist,sep='\t',dtype=str); assert {'gene_id','source'}.issubset(p.columns)
    p=map_ids(p).drop_duplicates('gene_id'); assert len(p)>0
    pub_rows=[]
    for t,d in N.items():
        joint=d[d.gene_id.isin(p.gene_id) & d.tested]
        pub_rows.append(dict(method=t,published_genes=len(p),published_testable=len(joint),native_candidate_overlap=int(joint.native_call.sum()),harmonized_candidate_overlap=int(joint.harmonized_candidate.sum())))
    write(pd.DataFrame(pub_rows),'published_Table19_overlap.tsv')

# Figures use native outputs and explicitly label the different statistical levels.
plt.rcParams.update({'pdf.fonttype':42,'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':180})
def save(fig,name):
    fig.tight_layout();fig.savefig(F/(name+'.pdf'),bbox_inches='tight');fig.savefig(F/(name+'.png'),dpi=300,bbox_inches='tight');plt.close(fig)
colors=['#377EB8','#4DAF4A','#984EA3']
ss=summary[summary.method.isin(TOOLS)].set_index('method').loc[TOOLS]
fig,ax=plt.subplots(figsize=(7,4));ax.bar(TOOLS,ss.catalog_sites,color=colors);ax.set_ylabel('Gene-assigned PAS');ax.set_title('Native PAS discovery');save(fig,'01_PAS_discovery')
fig,ax=plt.subplots(figsize=(7,4))
for (ta,tb),d in pas.groupby(['tool_A','tool_B']):ax.plot(d.tolerance_bp,d.Jaccard,marker='o',label=ta+' / '+tb)
ax.set(xlabel='Matching tolerance (bp)',ylabel='One-to-one PAS Jaccard',ylim=(0,1));ax.legend(frameon=False);save(fig,'02_PAS_concordance')
fig,ax=plt.subplots(figsize=(7,4));x=np.arange(len(TOOLS));ax.bar(x-.18,ss.tested,width=.36,label='Tested');ax.bar(x+.18,ss.harmonized_candidates,width=.36,label='q ≤ 0.05, APD ≥ 0.10');ax.set_xticks(x,TOOLS);ax.set_ylabel('Genes');ax.legend(frameon=False);ax.set_title('Native statistical families (different nulls)');save(fig,'03_gene_tests')
d=patterns[(patterns.criterion=='harmonized_candidate')&(patterns.pattern!='None')].sort_values('genes',ascending=True)
fig,ax=plt.subplots(figsize=(8,4));ax.barh(d.pattern,d.genes,color='#377EB8');ax.set_xlabel('Candidate genes');ax.set_title(f'Three-way jointly evaluable universe (n={len(shared):,})');save(fig,'04_candidate_overlap')
for ta,tb in combinations(TOOLS,2):
    j=pd.read_csv(C/f'{ta}_{tb}_joint_gene_universe.tsv',sep='\t');
    for field in ['APD','delta_WPI']:
        v=j[[field+'_A',field+'_B']].dropna();rho=spearmanr(v.iloc[:,0],v.iloc[:,1]).statistic if len(v)>2 else np.nan
        fig,ax=plt.subplots(figsize=(5,5));ax.scatter(v.iloc[:,0],v.iloc[:,1],s=6,alpha=.25,rasterized=True);lim=(0,1) if field=='APD' else (-1,1);ax.plot(lim,lim,'--',color='gray');ax.set(xlim=lim,ylim=lim,xlabel=f'{ta} {field}',ylabel=f'{tb} {field}',title=f'n={len(v):,}; Spearman ρ={rho:.3f}');save(fig,f'05_{ta}_{tb}_{field}')
for v in match_usage:
    if v.empty:continue
    ta=v.tool_A.iloc[0];tb=v.tool_B.iloc[0];fig,ax=plt.subplots(figsize=(5,5));ax.scatter(v.delta_PAU_A,v.delta_PAU_B,s=7,alpha=.3,rasterized=True);ax.plot([-1,1],[-1,1],'--',color='gray');ax.set(xlabel=ta+' ΔPAU',ylabel=tb+' ΔPAU',xlim=(-1,1),ylim=(-1,1),title=f'PAS matches ≤25 bp (n={len(v):,})');save(fig,f'06_{ta}_{tb}_delta_PAU')
# Locus usage: position by strand, biological replicates separately; sites not matched by rank.
for nm,g in zip(pub.gene_name,pub.gene_id):
    if pd.isna(g):continue
    fig,axes=plt.subplots(1,3,figsize=(12,3.8),sharey=True)
    for t,ax in zip(TOOLS,axes):
        d=U[t][U[t].gene_id==g].sort_values('pos0',ascending=annot[g][1]=='+'); bottom=np.zeros(4)
        for i,r in enumerate(d.itertuples()):
            vals=d.iloc[i][[s+'_PAU' for s in S]].to_numpy(float);ax.bar(S,vals,bottom=bottom,label=str(int(r.pos0)+1));bottom+=vals
        ax.set_title(t);ax.set_ylim(0,1);ax.tick_params(axis='x',rotation=35)
        if len(d):ax.legend(title='PAS (1-based)',fontsize=6,title_fontsize=7,frameon=False,loc='upper center',bbox_to_anchor=(.5,-.32),ncol=2)
        else:ax.text(.5,.5,'Not evaluable',transform=ax.transAxes,ha='center')
    axes[0].set_ylabel('Retained-site PAU');fig.suptitle(nm+' — published isoform-switch locus');save(fig,'07_published_'+nm)
# Runtime/RSS from macOS time. Maximum RSS is recorded command metric, not sum of child processes.
rt=[]
for f in sorted((OUT/'logs').glob('*.log')):
    text=f.read_text(errors='replace');m=re.findall(r'([\d.]+)\s+real\s+[\d.]+\s+user\s+[\d.]+\s+sys',text);rss=re.findall(r'(\d+)\s+maximum resident set size',text)
    if m:rt.append(dict(stage=f.stem,wall_seconds=float(m[-1]),max_RSS_bytes=int(rss[-1]) if rss else np.nan))
runtime=pd.DataFrame(rt,columns=['stage','wall_seconds','max_RSS_bytes']);write(runtime,'runtime.tsv')
if not runtime.empty:
    rr=runtime[runtime.stage.isin(['APAURA','APALORD','LAPA','LAPA_counts','LAPA_DEXSeq']) | runtime.stage.str.startswith('IsoQuant_')];
    fig,ax=plt.subplots(figsize=(8,4));ax.barh(rr.stage,rr.wall_seconds/60);ax.set_xlabel('Wall time (min)');ax.set_title('Recorded pipeline stages (sequential Mac runs)');save(fig,'08_runtime_stages')
# Numeric evidence assembled into a manuscript-supporting markdown report; no claims of accuracy.
def table(d):
    return '| '+' | '.join(d.columns)+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join('NA' if pd.isna(v) else (f'{v:.4g}' if isinstance(v,(float,np.floating)) else str(v)) for v in row)+' |' for row in d.itertuples(index=False,name=None))
report='# Direct RNA benchmark — GSE158985\n\n'+(Path(__file__).parent/'METHODS.md').read_text()+'\n\n## Completed run summary\n\n'+table(summary)+'\n\n## PAS concordance\n\n'+table(pas)+'\n\n## PAS-level statistical concordance\n\n'+table(site_overlap)+'\n\n## Candidate overlap within jointly tested and effect-evaluable genes\n\n'+table(overlap)+'\n\n## Quantitative concordance\n\n'+table(cor)+'\n\n## Published loci\n\n'+table(pub[['gene_name','gene_id','apa_architecture','apa_direction','APAURA_fdr','APALORD_fdr','LAPA_fdr','APAURA_common_DM_fdr']])+'\n\n## Runtime\n\n'+table(runtime)+'\n\nAll p-values and FDRs are model-specific; concordance is not sensitivity, specificity or empirical FDR. See provenance and native tables.\n'
(OUT/'DIRECT_RNA_BENCHMARK_REPORT.md').write_text(report)
print(summary.to_string(index=False));print(overlap.to_string(index=False));print('Report:',OUT/'DIRECT_RNA_BENCHMARK_REPORT.md')
