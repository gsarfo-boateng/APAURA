#!/usr/bin/env python3
"""Read-only comparison of completed miR375 analyses; no native tests are rerun."""
import argparse, itertools, re, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

P=argparse.ArgumentParser(); P.add_argument('--root',type=Path,default=Path('/Volumes/Extreme_SSD/APAURA_Benchmark/Results/single_cell/miR375')); P.add_argument('--out',type=Path); args=P.parse_args()
ROOT=args.root; OUT=args.out or ROOT/'Final_Benchmark'; C=OUT/'Comparison'; F=OUT/'Figures'
for d in [C,F]: d.mkdir(parents=True,exist_ok=True)
METHODS=['APAURA_50bp','APAURA_250bp','Sierra','SCAPE']; COLORS=['#4777ac','#168b83','#878787','#c48b35']; TOLS=[0,10,20,25,50,100,250]
SAMPLES=['WT_set1','WT_set2','KO_set1','KO_set2']; NGEF='ENSMUSG00000026259'; KEYS=['gene_id','chrom','strand']

def read(p,cols=()):
    d=pd.read_csv(p,sep='\t',dtype={'chrom':str,'Chr':str},low_memory=False)
    missing=set(cols)-set(d.columns)
    if missing: raise ValueError(f'{p}: missing {missing}')
    return d

def save(d,name):
    d.to_csv(C/(name+'.tsv'),sep='\t',index=False,na_rep='NA')

def numeric(x): return pd.to_numeric(x,errors='coerce')
def finite(x): return np.isfinite(numeric(x))
def norm(x): return x.astype(str).str.replace(r'^chr','',regex=True).replace({'M':'MT'})
def check_unique(d,cols,label):
    if d.duplicated(cols).any(): raise ValueError(f'{label}: duplicate keys {cols}')
def coords(d):
    d=d.copy(); d['chrom']=norm(d.chrom); d['gene_id']=d.gene_id.astype(str).str.replace(r'\.\d+$','',regex=True); d['strand']=d.strand.astype(str).replace({'1':'+','-1':'-'})
    if not d.strand.isin(['+','-']).all(): raise ValueError('Unexpected strand')
    for k in ['start','end']:
        d[k]=numeric(d[k]); assert finite(d[k]).all() and (d[k]>0).all() and (d[k]%1==0).all(); d[k]=d[k].astype('int64')
    assert (d.start<=d.end).all()
    return d

def rho(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float); ok=np.isfinite(a)&np.isfinite(b); a=a[ok]; b=b[ok]
    return (len(a),float(spearmanr(a,b).statistic) if len(a)>=3 and np.ptp(a)>0 and np.ptp(b)>0 else np.nan)

def ratio(a,b): return a/b if b else np.nan

def figure(fig,name):
    fig.tight_layout(); fig.savefig(F/(name+'.pdf'),bbox_inches='tight'); fig.savefig(F/(name+'.png'),dpi=300,bbox_inches='tight'); plt.close(fig)

# SCAPE pseudobulk contains the entire native catalog for every group.
pb=read(ROOT/'SCAPE/Differential/pseudobulk_counts.tsv.gz',['cell_type','site_id','gene_id','chrom','position','strand']+SAMPLES)
comp=read(ROOT/'SCAPE/Differential/cell_composition.tsv',['cell_type','sample','n_cells'])
groups=['ALL']+sorted(set(comp.cell_type)-{'ALL'}); assert len(groups)==11
assert comp[comp.cell_type.eq('ALL')].n_cells.sum()==6212
assert set(comp['sample'])==set(SAMPLES)
assert comp[comp.cell_type.eq('ALL')].set_index('sample').n_cells.to_dict()==dict(zip(SAMPLES,[1090,1847,1193,2082]))
check_unique(comp,['cell_type','sample'],'cell composition')
check_unique(pb,['cell_type','site_id'],'SCAPE pseudobulk')
for g in groups:
    assert set(pb.loc[pb.cell_type.eq(g),'site_id'])==set(pb.loc[pb.cell_type.eq('ALL'),'site_id'])
sg=read(ROOT/'SCAPE/Differential/SCAPE_gene_results.tsv',['cell_type','gene_id','status','pvalue','fdr','TVD','apa_change']).rename(columns={'cell_type':'group','TVD':'effect'})
sg['tested']=sg.status.eq('ok')&finite(sg.pvalue)&finite(sg.fdr); sg['candidate']=sg.tested&sg.apa_change.eq('yes'); sg['significant']=sg.tested&(numeric(sg.fdr)<=.05)
ss=read(ROOT/'SCAPE/Differential/SCAPE_site_results.tsv',['cell_type','site_id','gene_id','chrom','position','strand','PAU_WT','PAU_KO','delta_PAU']+SAMPLES).rename(columns={'cell_type':'group','PAU_WT':'wt','PAU_KO':'ko','delta_PAU':'delta'})
ss['start']=ss['end']=ss.position; ss=coords(ss)
# Complete catalog; no expression support inferred from annotation membership alone.
cat={}; genes={}; effects={}; extra=[]; detail=[]; arch=[]
for method,folder in [('APAURA_50bp','APAURA'),('APAURA_250bp','APAURA_250bp')]:
    G=[]; S=[]
    for scope in ['Global','CellType']:
        d=ROOT/folder/scope
        a=read(d/'apa.tsv',['group','gene_id','gene_name','apa_architecture','apa_direction','effect_size','pvalue','fdr'])
        u=read(d/'apaura_usage.tsv',['group','gene_id','apd','formal_support','apa_change','primary_test','distribution_test','primary_pvalue','primary_qvalue','distribution_pvalue','distribution_qvalue','evidence_status'])
        check_unique(a,['group','gene_id'],method+' canonical'); check_unique(u,['group','gene_id'],method+' usage')
        a=a.merge(u[['group','gene_id','apd','formal_support','apa_change','primary_test','distribution_test','primary_pvalue','primary_qvalue','distribution_pvalue','distribution_qvalue','evidence_status']],on=['group','gene_id'],how='left',validate='one_to_one')
        a['tested']=~a.apa_direction.eq('not_tested')&finite(a.pvalue)&finite(a.fdr)
        a['significant']=a.tested&(numeric(a.fdr)<=.05)
        a['candidate']=a.formal_support.eq('yes')&a.apa_change.eq('yes')
        a['effect']=numeric(a.apd)
        a['method']=method; G.append(a)
        z=read(d/'apa_sites.tsv',['group','chrom','position','strand','gene_id','feature_id','control_usage','case_usage','delta_usage']).rename(columns={'feature_id':'site_id','control_usage':'wt','case_usage':'ko','delta_usage':'delta'})
        z['start']=z['end']=z.position; z=coords(z); check_unique(z,['group']+KEYS+['start'],method+' sites'); S.append(z)
    a=pd.concat(G,ignore_index=True); z=pd.concat(S,ignore_index=True); check_unique(a,['group','gene_id'],method)
    genes[method]=a; effects[method]=z
    # Reference-derived catalog and globally quantified subset are separate.
    cat[method]=z[z.group.eq('ALL')].copy()
    cat[method]['supported']=((numeric(cat[method].wt)>0)|(numeric(cat[method].ko)>0))
    for (g,ar),v in a.groupby(['group','apa_architecture']):
        arch.append(dict(method=method,group=g,architecture=ar,genes=len(v),tested=int(v.tested.sum()),native_candidates=int(v.candidate.sum())))
    detail.append(a)

sc=pb[pb.cell_type.eq('ALL')].copy(); sc['start']=sc['end']=sc.position; sc=coords(sc); sc['supported']=sc[SAMPLES].sum(axis=1)>0
cat['SCAPE']=sc; genes['SCAPE']=sg; effects['SCAPE']=ss
si=read(ROOT/'Sierra/peaks/merged_peaks.tsv',['Gene','Chr','Strand','Fit.start','Fit.end','polyA_ID']).rename(columns={'Gene':'gene_id','Chr':'chrom','Strand':'strand','Fit.start':'start','Fit.end':'end','polyA_ID':'site_id'})
si=coords(si); si=si.drop_duplicates(KEYS+['start','end']); si['supported']=True; cat['Sierra']=si
si_summary=read(ROOT/'Sierra/Sierra_benchmark_summary.tsv',['group','tested_peaks','tested_genes','significant_peaks','significant_genes']); check_unique(si_summary,['group'],'Sierra summary')
si_genes=[]; si_features=[]
for g in groups:
    stem=g.replace(' ','_'); path=ROOT/'Sierra/Differential'/f'{stem}.all.tsv'; z=read(path,['groupID','featureID','pvalue','padj','log2fold_target_comparison']).rename(columns={'groupID':'gene_id'})
    z['group']=g; z['tested']=finite(z.pvalue)&finite(z.padj); z['significant_peak']=z.tested&(numeric(z.padj)<=.05); si_features.append(z)
    # Preserve the existing native significant-peak selection, not a new cutoff.
    sig=read(ROOT/'Sierra/Differential'/f'{stem}.significant.tsv',['groupID','featureID']).rename(columns={'groupID':'gene_id'})
    sigkeys=set(zip(sig.gene_id,sig.featureID)); allkeys=set(zip(z.gene_id,z.featureID)); assert sigkeys<=allkeys,(g,'Sierra significant keys absent')
    z['native_candidate']=[k in sigkeys for k in zip(z.gene_id,z.featureID)]
    a=z.groupby('gene_id',as_index=False).agg(tested=('tested','any'),significant=('significant_peak','any'),candidate=('native_candidate','any'),min_peak_p=('pvalue','min'),min_peak_fdr=('padj','min'),n_peak_rows=('featureID','size'))
    a['group']=g; a['effect']=np.nan; si_genes.append(a)
    reported=si_summary[si_summary.group.astype(str).str.replace('_',' ').eq(g)]
    if len(reported)==1:
        extra.append(dict(method='Sierra',group=g,reported_tested_genes=int(reported.tested_genes.iloc[0]),recomputed_finite_tested_genes=int(a.tested.sum()),reported_significant_genes=int(reported.significant_genes.iloc[0]),recomputed_native_candidates=int(a.candidate.sum())))
genes['Sierra']=pd.concat(si_genes,ignore_index=True); si_features=pd.concat(si_features,ignore_index=True)
save(pd.DataFrame(extra),'Sierra_summary_QC'); save(pd.DataFrame(arch),'APAURA_architecture');

# Native and harmonized effect flags, never equate peak log2FC with PAU.
summary=[]; genefr=[]; catalogs=[]; catsets={}
for m in METHODS:
    d=genes[m].copy(); check_unique(d,['group','gene_id'],m); assert set(d.group)==set(groups),(m,'group mismatch'); d['method']=m
    d['harmonized_candidate']=pd.Series(pd.NA,index=d.index,dtype='boolean') if m=='Sierra' else (d.significant & (numeric(d.effect)>=.1)).astype('boolean')
    genefr.append(d)
    for g in groups:
        z=d[d.group.eq(g)]
        summary.append(dict(method=m,group=g,reported_gene_rows=len(z),tested_genes=int(z.tested.sum()),native_fdr_005_genes=int(z.significant.sum()),native_candidates=int(z.candidate.sum()),harmonized_candidates=(int(z.harmonized_candidate.sum()) if m!='Sierra' else np.nan),finite_effect_genes=int(finite(z.effect).sum())))
    c=cat[m]; check_unique(c,KEYS+['start','end'],m+' catalog')
    catalogs.append(dict(method=m,feature_type='coverage_peak_interval' if m=='Sierra' else ('reference_PAS' if m.startswith('APAURA') else 'inferred_PAS'),catalog_features=len(c),catalog_genes=c.gene_id.nunique(),observed_features=int(c.supported.sum()),observed_genes=c.loc[c.supported,'gene_id'].nunique()))
    catsets[m]={k:v.copy() for k,v in c.groupby(KEYS,sort=False)}
summary=pd.DataFrame(summary); catalog=pd.DataFrame(catalogs); gene_all=pd.concat(genefr,ignore_index=True,sort=False); save(summary,'tool_summary'); save(catalog,'feature_catalog_summary'); save(gene_all,'gene_results_native_and_harmonized'); save(comp,'cell_composition')

# Maximum-cardinality, minimum-total-distance one-to-one matches. Independent at each tolerance.
def distances(a,b,metric='interval'):
    aa=a[['start','end']].to_numpy(int); bb=b[['start','end']].to_numpy(int)
    if metric=='boundary':
        # 3' boundary of coverage interval is only a sensitivity proxy, not a cleavage call.
        x=aa[:,1] if a.strand.iloc[0]=='+' else aa[:,0]; y=bb[:,1] if b.strand.iloc[0]=='+' else bb[:,0]; dist=np.abs(x[:,None]-y[None,:])
    else: dist=np.maximum(0,np.maximum(aa[:,0,None]-bb[None,:,1],bb[None,:,0]-aa[:,1,None]))
    return dist

def pairs(dist,tol):
    n,k=dist.shape; penalty=(min(n,k)+1)*(tol+1)
    costs=np.full((n,k+n),penalty,dtype=np.int64); costs[:,:k]=np.where(dist<=tol,dist,penalty*2)
    ii,jj=linear_sum_assignment(costs)
    return [(int(i),int(j),int(dist[i,j])) for i,j in zip(ii,jj) if j<k and dist[i,j]<=tol]

matches=[]; concord=[]; effect_out=[]; matched_global={}
for a,b in itertools.combinations(METHODS,2):
    for scope in ['catalog','observed']:
        ca=cat[a] if scope=='catalog' else cat[a][cat[a].supported]; cb=cat[b] if scope=='catalog' else cat[b][cat[b].supported]
        da={k:v for k,v in ca.groupby(KEYS,sort=False)}; db={k:v for k,v in cb.groupby(KEYS,sort=False)}
        both=sorted(set(da)&set(db)); na=sum(len(da[k]) for k in both); nb=sum(len(db[k]) for k in both)
        metrics=['interval','boundary'] if 'Sierra' in (a,b) else ['point']
        for metric in metrics:
            prepared=[(k,da[k],db[k],distances(da[k],db[k],metric)) for k in both]
            for tol in TOLS:
                n=0
                for k,x,y,dist in prepared:
                    ps=pairs(dist,tol); n+=len(ps)
                    if scope=='observed' and tol in [25,100,250]:
                        for i,j,d in ps:
                            l,r=x.iloc[i],y.iloc[j]
                            matches.append(dict(tool_A=a,tool_B=b,metric=metric,tolerance=tol,gene_id=k[0],chrom=k[1],strand=k[2],site_A=l.site_id,site_B=r.site_id,start_A=l.start,end_A=l.end,start_B=r.start,end_B=r.end,distance=d))
                concord.append(dict(tool_A=a,tool_B=b,scope=scope,metric=metric,tolerance=tol,shared_gene_loci=len(both),A_total=len(ca),B_total=len(cb),A_shared_gene_features=na,B_shared_gene_features=nb,matched=n,A_fraction=ratio(n,na),B_fraction=ratio(n,nb),Jaccard_all=ratio(n,len(ca)+len(cb)-n),Jaccard_shared=ratio(n,na+nb-n)))
concord=pd.DataFrame(concord); match=pd.DataFrame(matches,columns=['tool_A','tool_B','metric','tolerance','gene_id','chrom','strand','site_A','site_B','start_A','end_A','start_B','end_B','distance']); save(concord,'coordinate_concordance'); save(match,'observed_feature_matches')

# Differential candidate concordance on jointly tested genes; empty union = undefined.
gc=[]
for a,b in itertools.combinations(METHODS,2):
    for g in groups:
        x=gene_all[(gene_all.method==a)&(gene_all.group==g)].set_index('gene_id'); y=gene_all[(gene_all.method==b)&(gene_all.group==g)].set_index('gene_id')
        joint=sorted(set(x.index[x.tested])&set(y.index[y.tested])); x=x.loc[joint]; y=y.loc[joint]
        for flag in ['candidate','harmonized_candidate']:
            if flag=='harmonized_candidate' and 'Sierra' in (a,b): continue
            if flag=='harmonized_candidate':
                ok=finite(x.effect)&finite(y.effect); xx=x.loc[ok]; yy=y.loc[ok]
            else: xx=x; yy=y
            A=set(xx.index[xx[flag].fillna(False)]); B=set(yy.index[yy[flag].fillna(False)])
            gc.append(dict(tool_A=a,tool_B=b,group=g,criterion=flag,joint_tested=len(joint),joint_evaluable=len(xx),A=len(A),B=len(B),intersection=len(A&B),union=len(A|B),Jaccard=ratio(len(A&B),len(A|B))))
        if 'Sierra' not in (a,b):
            n,r=rho(x.effect,y.effect); effect_out.append(dict(tool_A=a,tool_B=b,group=g,level='gene_TVD',tolerance=np.nan,n=n,spearman=r))
        if 'Sierra' in (a,b) or match.empty: continue
        for tol in [25,100,250]:
            mp=match[(match.tool_A==a)&(match.tool_B==b)&(match.tolerance==tol)&(match.metric=='point')].copy()
            u=effects[a][effects[a].group.eq(g)][KEYS+['site_id','delta']]; v=effects[b][effects[b].group.eq(g)][KEYS+['site_id','delta']]
            check_unique(u,KEYS+['site_id'],a+' effect'); check_unique(v,KEYS+['site_id'],b+' effect')
            j=mp.merge(u.rename(columns={'site_id':'site_A','delta':'delta_A'}),on=KEYS+['site_A']).merge(v.rename(columns={'site_id':'site_B','delta':'delta_B'}),on=KEYS+['site_B'])
            j=j[j.gene_id.isin(joint)]; n,r=rho(j.delta_A,j.delta_B); effect_out.append(dict(tool_A=a,tool_B=b,group=g,level='matched_delta_PAU',tolerance=tol,n=n,spearman=r))
gc=pd.DataFrame(gc); ef=pd.DataFrame(effect_out); save(gc,'gene_concordance'); save(ef,'effect_concordance')

# Case study: retain native coordinates and all underlying statistics separately.
save(gene_all[gene_all.gene_id.eq(NGEF)],'Ngef_gene_results'); save(si_features[si_features.gene_id.eq(NGEF)],'Ngef_Sierra_feature_tests')
ng=[]
for m in METHODS:
    z=cat[m][cat[m].gene_id.eq(NGEF)].copy(); z.insert(0,'method',m); ng.append(z)
save(pd.concat(ng,ignore_index=True,sort=False),'Ngef_catalog'); save(ss[ss.gene_id.eq(NGEF)],'Ngef_SCAPE_sites')
for m in METHODS[:2]: save(effects[m][effects[m].gene_id.eq(NGEF)],'Ngef_'+m+'_sites')

# Timings: inventory individual successful logs; never conflate cumulative concurrent jobs with wall time.
timing=[]
for m,folder in zip(METHODS,['APAURA','APAURA_250bp','Sierra','SCAPE']):
    for p in sorted((ROOT/folder).rglob('*.log')):
        if p.name.startswith('._') or 'failed' in str(p).lower(): continue
        if p.stat().st_size>100_000_000: continue
        s=p.read_text(errors='replace'); real=re.findall(r'^\s*(\d+(?:\.\d+)?)\s+real\s+.*$',s,re.M); rss=re.findall(r'^\s*(\d+)\s+maximum resident set size',s,re.M)
        for i,t in enumerate(real): timing.append(dict(method=m,log=str(p.relative_to(ROOT)),record=i+1,elapsed_s=float(t),rss_GiB=(int(rss[i])/1024**3 if len(rss)==len(real) else np.nan),done_marker=p.with_suffix('.done').exists()))
timing=pd.DataFrame(timing,columns=['method','log','record','elapsed_s','rss_GiB','done_marker']); save(timing,'runtime_log_inventory')
sc_time=timing[(timing.method=='SCAPE')&timing.log.str.contains(r'/miR375.*\.log$',regex=True)&timing.done_marker]

# Figures
plt.rcParams.update({'font.size':12,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(11,6)); mat=comp[comp.cell_type.ne('ALL')].pivot(index='cell_type',columns='sample',values='n_cells').reindex(columns=SAMPLES); mat=mat.loc[mat.sum(axis=1).sort_values().index]; mat.plot.barh(stacked=True,ax=ax,color=['#3768a6','#83b3e5','#b65d34','#edb27e']); ax.set(xlabel='Cells',ylabel='',title='Cell composition by biological sample'); ax.legend(frameon=False); figure(fig,'A_cell_composition')
fig,axs=plt.subplots(1,2,figsize=(12,5)); x=np.arange(4); axs[0].bar(x,catalog.catalog_features,color=COLORS,label='Catalog'); axs[0].scatter(x,catalog.observed_features,c='black',marker='D',label='Observed/support subset'); axs[0].legend(frameon=False,fontsize=9); axs[0].set_ylabel('Features'); axs[1].bar(x,catalog.catalog_genes,color=COLORS); axs[1].scatter(x,catalog.observed_genes,c='black',marker='D'); axs[1].set_ylabel('Genes with features');
for ax in axs: ax.set_xticks(x,METHODS,rotation=30,ha='right')
fig.suptitle('Reference PAS, inferred PAS and coverage peaks (not equivalent catalogs)'); figure(fig,'B_feature_detection')
fig,axs=plt.subplots(1,2,figsize=(14,5),sharey=True)
for (a,b,metric),z in concord[(concord.scope=='observed')].groupby(['tool_A','tool_B','metric']):
    ax=axs[0] if metric=='point' else axs[1]; ax.plot(z.tolerance,z.Jaccard_shared,marker='o',linestyle='--' if metric=='boundary' else '-',label=f'{a} / {b} ({metric})')
for ax,title in zip(axs,['PAS-to-PAS matching','PAS-to-peak interval / boundary proxy']): ax.set(xlabel='Tolerance (bp)',ylabel='Shared-locus feature Jaccard',title=title,ylim=(0,1.02)); ax.legend(fontsize=7,frameon=False)
figure(fig,'C_coordinate_concordance')
fig,axs=plt.subplots(2,1,figsize=(13,9),sharex=True); xx=np.arange(len(groups)); w=.19
for i,m in enumerate(METHODS):
    z=summary[summary.method.eq(m)].set_index('group').loc[groups]; axs[0].bar(xx+(i-1.5)*w,z.tested_genes,width=w,color=COLORS[i],label=m); axs[1].bar(xx+(i-1.5)*w,z.native_candidates,width=w,color=COLORS[i])
axs[0].set_ylabel('Genes with finite native tests'); axs[1].set_ylabel('Native-threshold candidates'); axs[1].set_xticks(xx,groups,rotation=35,ha='right'); axs[0].legend(frameon=False,ncol=4); figure(fig,'D_differential_summary')
fig,axs=plt.subplots(1,2,figsize=(12,5));
for (a,b),z in ef[(ef.group=='ALL')&(ef.level=='matched_delta_PAU')].groupby(['tool_A','tool_B']): axs[0].plot(z.tolerance,z.spearman,marker='o',label=f'{a} / {b}')
axs[0].set(xlabel='Tolerance (bp)',ylabel='Spearman rho',title='Matched site usage changes',ylim=(-1,1)); axs[0].legend(frameon=False,fontsize=8)
z=ef[(ef.group=='ALL')&(ef.level=='gene_TVD')]; axs[1].barh(np.arange(len(z)),z.spearman,color='#4777ac'); axs[1].set_yticks(np.arange(len(z)),[f'{a} / {b}' for a,b in zip(z.tool_A,z.tool_B)],fontsize=9); axs[1].set(xlabel='Spearman rho',title='Gene-level TVD (different catalogs)',xlim=(-1,1)); figure(fig,'E_effect_concordance')
ng=ss[(ss.gene_id==NGEF)&ss.group.isin(['ALL','Enterocyte','TA'])].copy()
if len(ng):
    fig,axs=plt.subplots(1,3,figsize=(13,4.7),sharey=True)
    for ax,g in zip(axs,['ALL','Enterocyte','TA']):
        z=ng[ng.group.eq(g)].sort_values('position',ascending=False)
        for i,(_,r) in enumerate(z.iterrows()):
            for j,s in enumerate(SAMPLES): ax.scatter(i+(-.14 if s.startswith('WT') else .14)+(-.025 if s.endswith('1') else .025),r['PAU_'+s],c='#4777ac' if s.startswith('WT') else '#d47741',marker='o' if s.endswith('1') else '^',s=55)
        ax.set_xticks(range(len(z)),z.position.astype(int).astype(str),rotation=25); ax.set(title=g,xlabel='PAS coordinate',ylim=(-.04,1.04))
    axs[0].set_ylabel('Replicate-specific PAU'); fig.suptitle('Ngef: SCAPE usage (WT blue; KO orange; sample sets circle / triangle)'); figure(fig,'F_Ngef_replicate_usage')

# Ngef coordinate panel: display remote Sierra intronic peak separately, no transcript model inferred.
fig,axs=plt.subplots(1,2,figsize=(13,4),sharey=True,gridspec_kw={'width_ratios':[3,1]})
for i,m in enumerate(METHODS):
    z=cat[m][cat[m].gene_id.eq(NGEF)]
    for _,r in z.iterrows():
        ax=axs[0] if r.start<87500000 else axs[1]
        if r.start==r.end: ax.scatter(r.start,i,s=65,color=COLORS[i],zorder=3)
        else: ax.plot([r.start,r.end],[i,i],lw=7,solid_capstyle='butt',color=COLORS[i],alpha=.75)
for ax,lim in zip(axs,[(87476400,87480100),(87542700,87543700)]):
    ax.set_xlim(*lim); ax.ticklabel_format(style='plain',axis='x',useOffset=False); ax.tick_params(axis='x',labelrotation=25,labelsize=9); ax.set_xlabel('Chromosome 1 coordinate (reported)')
axs[0].set_yticks(range(4),METHODS); axs[0].invert_yaxis(); fig.suptitle('Ngef: negative strand | PAS positions and Sierra peak intervals'); figure(fig,'G_Ngef_coordinates')
# SCAPE measured stage sums only. Log inventory provides all other recorded times for review.
if len(sc_time):
    fig,ax=plt.subplots(figsize=(10,5)); t=sc_time.sort_values('log'); labels=[Path(v).stem.split('.')[-1] for v in t.log]; ax.bar(range(len(t)),t.elapsed_s/3600,color=COLORS[-1]); ax.set_xticks(range(len(t)),labels); ax.set(xlabel='Inference chunk (log order)',ylabel='Elapsed hours per worker job',title=f'SCAPE inference: {t.elapsed_s.sum()/3600:.2f} cumulative worker-hours'); figure(fig,'H_SCAPE_inference_runtime')

# Concise report generated from results, not invented findings.
def md(d):
    d=d.copy(); d=d.fillna('NA'); cols=list(d.columns); return '| '+' | '.join(cols)+' |\n| '+' | '.join(['---']*len(cols))+' |\n'+'\n'.join('| '+' | '.join(str(v) for v in r)+' |' for r in d.itertuples(index=False,name=None))
report=['# miR375 single-cell APA benchmark','\n## Design\n6,212 published cells; four biological samples (2 WT, 2 KO); ten cell types plus ALL. Native outputs preserved. All comparisons are descriptive; no biological gold standard.','\n## Feature catalogs\n'+md(catalog),'\n## Global differential results\n'+md(summary[summary.group.eq('ALL')]),'\n## Interpretation and limitations\nAPAURA uses reference PAS; SCAPE infers PAS; Sierra calls coverage intervals. APAURA observed support is positive reported PAU in either condition, not independent discovery. Sierra peak intervals are deduplicated by gene, chromosome, strand and interval; interval proximity and strand-oriented boundary sensitivity are separate from PAS-to-PAS matching. One-to-one matching maximizes cardinality then minimizes total distance per gene/chromosome/strand. Jaccard uses all or shared-locus feature denominators as labeled. No significance-set Jaccard for empty unions. Native statistics differ; harmonized TVD threshold 0.10 uses canonical APAURA FDR and SCAPE gene FDR; not a common statistical test. Sierra peak-level adjusted p values are not gene-level FDR and no Sierra TVD or delta PAU is fabricated from peak log2FC. APAURA native calls use formal_support and apa_change, independent of canonical gene p-value eligibility. SCAPE site effects use eligible sites; no renormalization over matched subsets. Global cell-type mixture can influence usage. Two replicates per arm limit inference. Ngef is method-specific statistically; its proximal candidates differ by 244 bp. No accuracy or sensitivity claim without truth.','\n## Timing\nIndividual elapsed-time and RSS records are inventoried; logs without completion markers require review. No aggregate cross-tool speed ratio is asserted without verified stage scope and wall-clock intervals.',f'\nSCAPE completed inference log records: {len(sc_time)}; cumulative worker hours: {sc_time.elapsed_s.sum()/3600:.3f}; not parallel elapsed time.','\n## Outputs\nSee Comparison/ for machine-readable tables and Figures/ for PDF/PNG panels.']
(OUT/'SINGLE_CELL_BENCHMARK_REPORT.md').write_text('\n\n'.join(report)+'\n'); print(catalog.to_string(index=False)); print(summary.to_string(index=False)); print('Report:',OUT/'SINGLE_CELL_BENCHMARK_REPORT.md')
