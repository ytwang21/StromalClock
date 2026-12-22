#!/usr/bin/env python
"""Stromal Fig4 c-g: frozen SOURCE-EN nonzero features, Top5 celltypes.

Default TF inference: measured-universe CollecTRI target overrepresentation.
Optional independent query runs of LISA2 complement, never replace, that prior.
All age results use training sample proxies: no claim of independent validation.
"""
from pathlib import Path
import os
for _k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[_k]='1'
os.environ.setdefault('MPLCONFIGDIR','/tmp/stromal-top5-matplotlib')
import sys,argparse,json,hashlib,logging,fcntl,subprocess,shutil,time
from datetime import datetime
from zoneinfo import ZoneInfo
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.linalg as la
from scipy.stats import t as student_t, spearmanr, hypergeom
import joblib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch
import networkx as nx

ROOT=Path('<PROJECT_PARENT>')
BENCH=ROOT/'AgePrediction/GeneModel/StromalClock_Rebenchmark_2026'
F3=ROOT/'F3_ds_analysis/F3_analysis'
BASES={'Fibroblast':BENCH/'Fibro_Accelerated_20261102/results/Fibro', 'Endothelial':BENCH/'Endo'}
DEFAULT_OUT=F3/'Top5_SourceNonzero_Fig4_cg'
sys.path[:0]=[str(BENCH/'Fibro_Accelerated_20261102/vendor'),str(BENCH)]
COLORS=['#0072B2','#D55E00','#009E73','#CC79A7','#E69F00']
LOG=logging.getLogger('Top5')

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()

def table(d,p):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);d.to_csv(p,index=False)

def dump(d,p):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(d,indent=2,ensure_ascii=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))

def bh(values):
    p=np.asarray(values,float);out=np.full(len(p),np.nan);good=np.flatnonzero(np.isfinite(p))
    order=good[np.argsort(p[good])];n=len(order)
    if n:out[order]=np.minimum(1,np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1])
    return out

def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':10,
        'axes.labelsize':8,'legend.fontsize':7,'xtick.labelsize':7,'ytick.labelsize':7,
        'axes.linewidth':.6,'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white'})

def save(fig,p,args):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    for ext in ('png','pdf'):fig.savefig(p.with_suffix('.'+ext),dpi=args.dpi,bbox_inches='tight',pad_inches=.12)
    plt.close(fig)

def clean(ax):
    for s in ('top','right'):ax.spines[s].set_visible(False)

def association(meta,y,min_age=40,min_n=20):
    """Within-study adjusted linear slope; GSE-cluster covariance, or HC3 for 3-4 GSE.
    QR removes redundant nuisance columns; explicit age-confounding/df guards.
    """
    y=np.asarray(y,float);age=pd.to_numeric(meta.Age,errors='coerce').to_numpy(float)
    good=np.isfinite(y)&np.isfinite(age)&(age>=min_age)
    d=meta.loc[good].reset_index(drop=True);y=y[good];age=age[good]
    r=dict(Status='insufficient_coverage',n_units=len(d),n_GSE=d.GSE.nunique(),
        beta_per_10years=np.nan,P_value=np.nan,CI_low=np.nan,CI_high=np.nan,spearman_rho=np.nan,
        age_effective_GSE=np.nan,max_GSE_age_information_fraction=np.nan)
    if len(d)<min_n or d.GSE.nunique()<3 or np.std(y)<1e-10 or np.ptp(age)<10:return r
    blocks=[np.ones((len(d),1))]
    for col in ['GSE','tissue','sex','Disease_Status','Data_Type']:
        if col in d:blocks.append(pd.get_dummies(d[col].fillna('unknown').astype(str),drop_first=True,dtype=float).to_numpy())
    A=np.column_stack(blocks);_,R,piv=la.qr(A,mode='economic',pivoting=True)
    diag=np.abs(np.diag(R));rank=int(np.sum(diag>max(diag.max(initial=1)*1e-9,1e-9)))
    A=A[:,sorted(piv[:rank])];x=(age-age.mean())/10
    residual=x-A@np.linalg.lstsq(A,x,rcond=None)[0]
    if np.linalg.norm(residual)<1e-8*max(1,np.linalg.norm(x)):
        r['Status']='age_confounded_with_nuisance';return r
    information=np.array([np.sum(residual[d.GSE.eq(g)]**2) for g in d.GSE.unique()])
    fractions=information/information.sum()
    r['age_effective_GSE']=float(1/np.sum(fractions**2))
    r['max_GSE_age_information_fraction']=float(fractions.max())
    X=np.column_stack([A,x]);n,k=X.shape
    if n-k<8:r['Status']='insufficient_residual_df';return r
    coef=np.linalg.lstsq(X,y,rcond=None)[0];err=y-X@coef;bread=np.linalg.pinv(X.T@X)
    G=d.GSE.nunique()
    if G>=5:
        scores=np.vstack([X[d.GSE.eq(g)].T@err[d.GSE.eq(g)] for g in d.GSE.unique()])
        cov=bread@(scores.T@scores)@bread*G/(G-1)*(n-1)/(n-k);df=G-1;method='GSE_cluster'
    else:
        leverage=np.einsum('ij,jk,ik->i',X,bread,X);u=err/np.maximum(1-leverage,1e-8)
        cov=bread@((X*u[:,None]).T@(X*u[:,None]))@bread;df=n-k;method='HC3_3to4_GSE'
    se=np.sqrt(max(0,cov[-1,-1]))
    if not np.isfinite(se) or se<1e-12:r['Status']='invalid_uncertainty';return r
    b=float(coef[-1]);q=student_t.ppf(.975,df)
    r.update(Status='estimated',beta_per_10years=b,P_value=float(2*student_t.sf(abs(b/se),df)),
        CI_low=b-q*se,CI_high=b+q*se,spearman_rho=float(spearmanr(age,y).statistic),
        SE=se,df=df,uncertainty=method,age_min=float(age.min()),age_max=float(age.max()))
    return r

def collapse(X,meta):
    codes,groups=pd.factorize(meta.group_id,sort=True)
    out=np.full((len(groups),X.shape[1]),np.nan)
    for i in range(len(groups)):
        a=X[codes==i];n=np.isfinite(a).sum(axis=0)
        out[i]=np.divide(np.nansum(a,axis=0),n,out=np.full(X.shape[1],np.nan),where=n>0)
    for c in ['Age','GSE','tissue','sex','Disease_Status','Age_group']:
        if c in meta and meta.groupby('group_id')[c].nunique(dropna=False).gt(1).any():
            raise ValueError('Conflicting sample-proxy annotation: '+c)
    m=meta.groupby('group_id',sort=True).first().reindex(groups)
    m.index.name='group_id';m=m.reset_index()
    return out,m

def resources(out):
    dest=out/'resources';dest.mkdir(parents=True,exist_ok=True)
    for n in ['CollecTRI.csv','CellAge_ind.csv','fig4.pdf','fig4.ipynb']:
        if not (dest/n).exists():shutil.copy2(F3/'resources'/n,dest/n)
    net=pd.read_csv(dest/'CollecTRI.csv');net['source']=net.source.str.upper();net['target']=net.target.str.upper()
    conflict=net.groupby(['source','target']).weight.nunique();bad=set(conflict[conflict>1].index)
    table(pd.DataFrame(list(bad),columns=['TF','Gene']),out/'audit/ambiguous_prior_signs_excluded.csv')
    net=net[[tuple(x) not in bad for x in net[['source','target']].to_numpy()]]
    table(pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in dest.iterdir() if p.is_file()]),out/'audit/resource_manifest.csv')
    return net[net.weight.isin([-1,1])].drop_duplicates(['source','target']).reset_index(drop=True)

def prepare(lin,out,args):
    b=BASES[lin];s=b/'stable_clock_optimization';csv=s/'performance_first_features.csv'
    f=pd.read_csv(csv).rename(columns={'feature':'Feature'});model=s/'final_EN_source_bundle.joblib'
    bundle=joblib.load(model)
    if bundle['selected_features']!=f.Feature.tolist():raise ValueError('Model/CSV feature order mismatch')
    coef=np.asarray(bundle['model'].coef_)
    if not np.allclose(coef,f.source_model_coefficient,rtol=1e-12,atol=1e-12):raise ValueError('Source coefficient mismatch')
    f['Coefficient']=coef;f['Frequency']=f.selection_frequency;f['Gene']=f.Gene.str.upper()
    full=f.groupby('Celltype').size().rename('n_full_stable')
    non=f[f.Coefficient.ne(0)].groupby('Celltype').size().rename('n_source_nonzero')
    rank=pd.concat([full,non],axis=1).fillna(0).astype(int).reset_index()
    rank=rank.sort_values(['n_source_nonzero','n_full_stable','Celltype'],ascending=[False,False,True]).reset_index(drop=True)
    rank['Rank']=np.arange(1,len(rank)+1);rank['Selected_Top5']=rank.Rank.le(5)
    rank['Tied_at_cutoff']=rank.n_source_nonzero.eq(rank.iloc[4].n_source_nonzero)
    cts=rank.head(5).Celltype.tolist();selected=f[f.Celltype.isin(cts)&f.Coefficient.ne(0)].copy()
    assert len(cts)==5 and selected.Coefficient.ne(0).all()
    table(rank,out/'tables/Celltype_ranking.csv');table(f,out/'tables/all_bootstrap_stable_features.csv')
    table(selected,out/'tables/selected_source_nonzero_features.csv')
    table(selected.assign(Weighted=lambda x:x.Coefficient*x.Frequency).groupby('Gene').agg(n_celltypes=('Celltype','nunique'),weighted_score=('Weighted','sum')).reset_index(),out/'tables/selected_genes.csv')
    # Exact original sample-proxy and Age_group annotation from checked F3 cache.
    cached=F3/lin/'intermediate/training_sample_metadata.csv';meta=pd.read_csv(cached)
    samples=pd.read_csv(b/'features/train/samples.csv')
    if samples.sample_id.tolist()!=meta.sample_id.tolist():raise ValueError('Cached metadata row mismatch')
    for col in ['Age','GSE','group_id']:
        if col in samples:
            if col=='Age':assert np.allclose(samples[col],meta[col])
            else:assert samples[col].astype(str).equals(meta[col].astype(str))
    schema=json.loads((b/'features/train/schema.json').read_text());lookup=pd.Index(schema['features'])
    raw=sp.load_npz(b/'features/train/pseudobulk.npz').tocsc()
    if len(meta)!=raw.shape[0]:raise ValueError('Expression sample row mismatch')
    counts=pd.read_csv(b/'audit/train_sample_subtype_counts.csv').pivot(index='sample_id',columns='Celltype',values='n_cells').reindex(meta.sample_id).fillna(0)
    data={};coverage=[];genes=np.array(schema['genes'],str);ugenes=np.char.upper(genes)
    if len(set(ugenes))!=len(genes):raise ValueError('Case-insensitive gene alias collision')
    for ct in cts:
        idx=lookup.get_indexer([ct+'_'+g for g in genes]);assert (idx>=0).all()
        X=raw[:,idx].toarray().astype(float);present=counts[ct].to_numpy()>=args.min_cells
        X[~present]=np.nan;GX,GM=collapse(X,meta)
        adult=GM.Age.to_numpy()>=args.min_age;qual=adult&np.isfinite(GX).any(axis=1)
        # Stable clock genes were selected across the source lifespan. Do not erase
        # an entire celltype's TF query merely because older-age coverage is absent.
        tf_present=np.isfinite(GX).any(axis=1)
        detected=np.sum((GX>0)&tf_present[:,None],axis=0)>=3
        background=set(ugenes[detected]);query=set(selected.loc[selected.Celltype.eq(ct),'Gene'])&background
        data[ct]=dict(X=GX,M=GM,genes=ugenes,background=background,query=query,qualified=qual)
        coverage.append(dict(Celltype=ct,n_source_nonzero=int(selected.Celltype.eq(ct).sum()),n_input_stable_genes=selected.loc[selected.Celltype.eq(ct),'Gene'].nunique(),n_query_after_detection=len(query),n_background=len(background),n_all_source_proxies_for_TF=int(tf_present.sum()),n_proxies=int(qual.sum()),n_GSE=GM.loc[qual,'GSE'].nunique(),n_tissues=GM.loc[qual,'tissue'].nunique(),min_cells=args.min_cells,min_age=args.min_age))
    table(pd.DataFrame(coverage),out/'tables/coverage.csv');table(meta,out/'intermediate/training_sample_metadata.csv')
    files=[model,csv,s/'CURRENT_FINAL_MODEL.json',b/'features/train/schema.json',b/'features/train/pseudobulk.npz',b/'features/train/samples.csv',b/'audit/train_sample_subtype_counts.csv',cached]
    table(pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in files]),out/'audit/input_manifest.csv')
    protocol=json.loads((s/'CURRENT_FINAL_MODEL.json').read_text())
    dump(dict(model_path=str(model),model_id=bundle['model_id'],training_scope=bundle['training_scope'],coefficient_scope='SOURCE EN; exact coefficient != 0; no adapted coefficients',n_full=len(f),n_source_nonzero=int(f.Coefficient.ne(0).sum()),selected_celltypes=cts,selection_data=protocol['selected'].get('selection_data'),independent_external_validation=False),out/'audit/model_audit.json')
    return selected,cts,data

def expression_panels(f,cts,data,out,args):
    assoc=[];cohorts=[];tissues=[]
    for ct in cts:
        d=data[ct];M=d['M'];X=d['X'];index={g:i for i,g in enumerate(d['genes'])}
        for r in f[f.Celltype.eq(ct)].itertuples():
            y=X[:,index[r.Gene]];valid=np.isfinite(y)&(M.Age.to_numpy()>=args.min_age)
            sd=float(np.std(y[valid])) if valid.any() else 0
            z=(y-np.mean(y[valid]))/sd if sd>1e-10 else y*np.nan
            for age,scope in [(args.min_age,'Primary'),(18,'Adult_sensitivity')]:
                a=association(M,z,age,args.min_proxies);assoc.append(dict(Feature=r.Feature,Celltype=ct,Gene=r.Gene,Coefficient=r.Coefficient,Scope=scope,min_age=age,**a))
            for g,ix in M.groupby('GSE').groups.items():
                ix=np.array(list(ix));good=valid[ix];ix=ix[good];status='insufficient_coverage';rho=p=np.nan
                if len(ix)>=args.min_cohort_proxies and np.ptp(M.Age.to_numpy()[ix])>=10 and np.std(y[ix])>1e-10:
                    rr=spearmanr(M.Age.to_numpy()[ix],y[ix]);rho=float(rr.statistic);p=float(rr.pvalue);status='estimated'
                cohorts.append(dict(Feature=r.Feature,Celltype=ct,Gene=r.Gene,GSE=g,n_units=len(ix),rho=rho,P_value=p,Status=status))
            for tissue,ix in M.groupby('tissue',dropna=False).groups.items():
                ix=np.array(list(ix));a=association(M.iloc[ix].reset_index(drop=True),z[ix],args.min_age,args.min_proxies)
                tissues.append(dict(Feature=r.Feature,Celltype=ct,Gene=r.Gene,tissue=tissue,**a))
    A=pd.DataFrame(assoc)
    for _,ix in A.groupby('Scope').groups.items():A.loc[ix,'FDR']=bh(A.loc[ix,'P_value'])
    C=pd.DataFrame(cohorts);C['FDR']=bh(C.P_value)
    T=pd.DataFrame(tissues);T['FDR']=bh(T.P_value)
    table(A,out/'tables/c_feature_age_associations.csv');table(C,out/'tables/d_within_GSE_associations.csv');table(T,out/'tables/d_within_tissue_adjusted_associations.csv')
    primary=A[A.Scope.eq('Primary')].copy();palette=dict(zip(cts,COLORS))
    fig,ax=plt.subplots(figsize=(7.5,4.8))
    for ct,g in primary[primary.Status.eq('estimated')].groupby('Celltype',sort=False):
        ax.scatter(g.beta_per_10years,g.Coefficient,c=palette[ct],s=np.where(g.FDR.lt(args.fdr),35,12),alpha=.7,label=ct,linewidths=0)
    labels=primary[primary.Status.eq('estimated')].assign(abs_coef=lambda x:x.Coefficient.abs()).nlargest(8,'abs_coef')
    table(labels,out/'tables/c_displayed_gene_labels.csv')
    for r in labels.itertuples():
        ax.annotate(r.Gene,(r.beta_per_10years,r.Coefficient),xytext=(3,3),textcoords='offset points',fontsize=6)
    ax.axhline(0,color='.65',lw=.6);ax.axvline(0,color='.65',lw=.6)
    ax.set(xlabel='Adjusted RNA expression effect (SD per 10 years)',ylabel='Frozen source EN coefficient',title=f'c  Clock weights versus stromal RNA aging (age ≥ {args.min_age:g})')
    eligibility=primary.groupby('Celltype').agg(n_features=('Feature','size'),n_estimable=('Status',lambda x:int(x.eq('estimated').sum()))).reindex(cts).reset_index()
    table(eligibility,out/'tables/c_plot_eligibility.csv')
    handles=[Line2D([],[],marker='o',ls='',color=palette[ct],label=ct+f' (n={int(eligibility.loc[eligibility.Celltype.eq(ct),"n_estimable"].iloc[0])})',markersize=5) for ct in cts]
    ax.legend(handles=handles,loc='upper left',bbox_to_anchor=(1,1),frameon=False,title='Celltype (estimable features)')
    fig.text(.1,-.02,'Larger points: adjusted age association q < 0.05. Training data; exploratory.',fontsize=7);clean(ax)
    save(fig,out/'figures/c_clock_weight_vs_stromal_RNA_age',args)
    records=[]
    for rr in primary.itertuples():
        cc=C[C.Feature.eq(rr.Feature)&C.Status.eq('estimated')];n=len(cc)
        # Prespecified direction is source coefficient; also save main adjusted-effect agreement.
        sign=np.sign(rr.Coefficient);directional=cc.rho*sign>0
        significant=cc.FDR.lt(args.fdr)&directional
        records.append(dict(Feature=rr.Feature,Celltype=rr.Celltype,Gene=rr.Gene,Coefficient=rr.Coefficient,n_GSE_tested=n,n_same_direction=int(directional.sum()),n_GSE_FDR_supported=int(significant.sum()),fraction_same_direction=float(directional.mean()) if n else np.nan,median_rho=float(cc.rho.median()) if n else np.nan,Supporting_GSE=';'.join(cc.loc[significant,'GSE']),Interpretation='Within-training-study concordance with clock sign; not independent replication'))
    D=pd.DataFrame(records);table(D,out/'tables/d_cross_GSE_support_summary.csv')
    fig,ax=plt.subplots(figsize=(7.5,4.8));rng=np.random.default_rng(args.seed)
    for ct,g in D[D.n_GSE_tested.ge(2)].groupby('Celltype',sort=False):
        ax.scatter(g.n_GSE_tested+rng.uniform(-.12,.12,len(g)),g.fraction_same_direction,s=12+12*g.n_GSE_FDR_supported,c=palette[ct],label=ct,alpha=.65)
    ax.axhline(.5,color='.6',ls='--',lw=.7);ax.set(xlabel='GSE with sufficient within-study age coverage',ylabel='Fraction agreeing with source clock coefficient sign',ylim=(-.05,1.05),title='d  Cross-study consistency of stromal RNA aging')
    handles=[Line2D([],[],marker='o',ls='',color=palette[ct],label=ct+f' (n={int((D.Celltype.eq(ct)&D.n_GSE_tested.ge(2)).sum())})',markersize=5) for ct in cts]
    ax.legend(handles=handles,loc='upper left',bbox_to_anchor=(1,1),frameon=False,title='Celltype (eligible features)')
    fig.text(.1,-.02,'Point size: number of concordant GSE associations passing global BH q < 0.05.',fontsize=7);clean(ax);save(fig,out/'figures/d_cross_GSE_RNA_consistency',args)
    # Retain tissue-specific variation, including insufficient-coverage entries in full CSV.
    order=f.assign(abs_coef=lambda x:x.Coefficient.abs()).nlargest(30,'abs_coef').Feature.tolist()
    mat=T.pivot(index='Feature',columns='tissue',values='beta_per_10years').reindex(order).dropna(how='all').dropna(axis=1,how='all')
    fig,ax=plt.subplots(figsize=(max(7,.45*max(1,len(mat.columns))),max(3,.2*max(1,len(mat)))))
    if mat.empty:ax.axis('off');ax.text(.05,.5,'No tissue-specific effects estimable under source-adjusted coverage criteria.')
    else:
        a=np.ma.masked_invalid(mat.to_numpy(float));v=max(.1,float(np.nanpercentile(np.abs(a.compressed()),95)))
        im=ax.imshow(a,aspect='auto',cmap='RdBu_r',vmin=-v,vmax=v)
        ax.set_yticks(range(len(mat)),mat.index,fontsize=6);ax.set_xticks(range(len(mat.columns)),mat.columns,rotation=60,ha='right')
        fig.colorbar(im,ax=ax,label='Adjusted RNA effect (SD / 10 years)',shrink=.6)
    ax.set_title('d supplement  Tissue-specific age effects; display chosen by |clock weight|')
    save(fig,out/'figures/d_tissue_specific_age_effects',args)
    return A,D

def aging_panel(lin,f,out,args):
    path=BASES[lin]/'enrichment/provided_gene_sets_cleaned.json';sets=json.loads(path.read_text())
    picked={k:set(str(x).upper() for x in sets.get(k,[])) for k in ['GenAge','CellAge']}
    d=f.copy();d['GenAge_project_list']=d.Gene.isin(picked['GenAge']);d['CellAge_project_list']=d.Gene.isin(picked['CellAge'])
    d['n_supporting_lists']=d[['GenAge_project_list','CellAge_project_list']].sum(axis=1)
    d['Evidence_scope']='Project-supplied subsets; full database coverage/provenance not established'
    table(d,out/'tables/e_aging_list_feature_support.csv');shutil.copy2(path,out/'resources/provided_gene_sets_cleaned.json')
    fig,ax=plt.subplots(figsize=(6,4.5));rng=np.random.default_rng(args.seed)
    for k,g in d.groupby('n_supporting_lists'):
        xx=k+rng.uniform(-.12,.12,len(g));ax.scatter(xx,g.Coefficient,c=COLORS[int(k)],s=14,alpha=.7)
        for x,r in zip(xx,g.itertuples()):
            if k>0:ax.annotate(r.Gene,(x,r.Coefficient),xytext=(3,1),textcoords='offset points',fontsize=5)
    counts=d.n_supporting_lists.value_counts()
    ax.axhline(0,color='.6',lw=.6);ax.set(xticks=[0,1,2],xticklabels=[f'{k} lists\n(n={int(counts.get(k,0))})' for k in [0,1,2]],xlabel='Project-supplied GenAge / CellAge subset support',ylabel='Frozen source EN coefficient',title='e  Aging-list support for Top5 source-active features')
    fig.text(.1,-.02,'Annotation overlap only; list subsets are not asserted to be complete official databases.',fontsize=7)
    clean(ax);save(fig,out/'figures/e_aging_database_subset_support',args)

def ora(query,bg,net,min_targets):
    query=set(query)&set(bg);bg=set(bg);rows=[]
    for tf,g in net.groupby('source',sort=True):
        targets=set(g.target)&bg
        if len(targets)<min_targets:continue
        hits=query&targets;N=len(bg);n=len(query);K=len(targets);k=len(hits)
        p=float(hypergeom.sf(k-1,N,K,n)) if n and N else 1.
        rows.append(dict(TF=tf,P_value=p,n_overlap=k,n_query=n,n_targets=K,n_background=N,Genes=';'.join(sorted(hits))))
    return pd.DataFrame(rows,columns=['TF','P_value','n_overlap','n_query','n_targets','n_background','Genes'])

def tf_analysis(f,cts,data,net,out,args):
    rows=[]
    for ct in cts:
        a=ora(data[ct]['query'],data[ct]['background'],net,args.min_targets);a['Celltype']=ct;rows.append(a)
    separated=pd.concat(rows,ignore_index=True);separated['FDR']=bh(separated.P_value)
    # Fair merged test: both union query and union measured background, each gene once.
    bg=set.union(*(data[c]['background'] for c in cts));query=set.union(*(data[c]['query'] for c in cts))
    merged=ora(query,bg,net,args.min_targets);merged['FDR']=bh(merged.P_value);merged['Celltype']='Merged_Top5'
    table(separated,out/'TF/separate/CollecTRI_all_tests.csv');table(merged,out/'TF/merged/CollecTRI_all_tests.csv')
    dump({'merged_query':'deduplicated union of detected source-nonzero stable genes across Top5', 'merged_background':'union of Top5 genes detected in >=3 qualified sample proxies', 'separate_multiple_testing':'BH over all eligible TF x Top5 tests, including zero-overlap tests','merged_multiple_testing':'BH over all eligible TF tests, including zero-overlap tests','candidate_selection':'overlap >=2; top TFs by ORA P then TF, independent of age; significance retained explicitly'},out/'TF/parameters.json')
    return separated,merged

def choose_candidates(separated,merged,cts,args):
    sep={}
    for ct in cts:
        d=separated[separated.Celltype.eq(ct)&separated.n_overlap.ge(2)].sort_values(['P_value','TF']).head(args.top_tf_per_celltype)
        sep[ct]=d.TF.tolist()
    m=merged[merged.n_overlap.ge(2)].sort_values(['P_value','TF']).head(args.top_tf_merged).TF.tolist()
    return sep,m

def draw_network(f,cts,data,net,separated,merged,mode,out,args,method='CollecTRI'):
    """One graph includes five cells; gene nodes unique by symbol; edge provenance retained.
    TF_Cell is candidate association, not a directly measured TF -> cell mechanism.
    TF_Gene is a curated prior, never an experimentally verified interaction here.
    """
    sep,pooled=choose_candidates(separated,merged,cts,args);edges=[]
    for ct in cts:
        candidates=sep[ct] if mode=='separate' else pooled
        for tf in candidates:
            rr=(separated[separated.Celltype.eq(ct)&separated.TF.eq(tf)] if mode=='separate' else merged[merged.TF.eq(tf)]).iloc[0]
            hits=net[net.source.eq(tf)&net.target.isin(set(f.loc[f.Celltype.eq(ct),'Gene'])&data[ct]['background'])]
            if mode=='merged' and len(hits)<2:continue
            edges.append(dict(source='TF::'+tf,target='Cell::'+ct,Edge_Type='TF_Cell',Celltype=ct,TF=tf,Gene='',weight=np.nan,TF_P_value=rr.P_value,TF_FDR=rr.FDR,Evidence='Celltype ORA' if mode=='separate' else 'Pooled ORA + >=2 cell-specific curated stable-target overlaps; not cell-specific enrichment'))
            for h in hits.itertuples():
                edges.append(dict(source='TF::'+tf,target='Gene::'+h.target,Edge_Type='TF_Gene',Celltype=ct,TF=tf,Gene=h.target,weight=h.weight,TF_P_value=rr.P_value,TF_FDR=rr.FDR,Evidence='CollecTRI curated signed prior'))
    for r in f.itertuples():edges.append(dict(source='Cell::'+r.Celltype,target='Gene::'+r.Gene,Edge_Type='Cell_Gene',Celltype=r.Celltype,TF='',Gene=r.Gene,weight=r.Coefficient,TF_P_value=np.nan,TF_FDR=np.nan,Evidence='Exact source-nonzero stable feature membership'))
    E=pd.DataFrame(edges);stem=f'f_GRN_{mode}_{method}';table(E,out/'networks'/f'{stem}_full_edges.csv')
    # Show highest-weight linked genes per cell. Complete membership/edge tables stay untruncated.
    display=set()
    for ct in cts:
        linked=set(E.loc[E.Celltype.eq(ct)&E.Edge_Type.eq('TF_Gene'),'Gene'])
        d=f[f.Celltype.eq(ct)].assign(linked=lambda x:x.Gene.isin(linked),abs_coef=lambda x:x.Coefficient.abs())
        display.update(d.sort_values(['linked','abs_coef','Gene'],ascending=[False,False,True]).head(args.display_genes_per_celltype).Gene)
    show=E[E.Edge_Type.eq('TF_Cell')|E.Gene.isin(display)].copy()
    # TFs whose all prior target edges were omitted stay connected to their inference cell(s).
    G=nx.DiGraph();node_rows=[];palette=dict(zip(cts,COLORS))
    weighted=f.assign(score=lambda x:x.Coefficient*x.Frequency).groupby('Gene').score.sum()
    for ct in cts:G.add_node('Cell::'+ct,Node_Type='Celltype',Label=ct,Color=palette[ct],Gene_score=0.)
    for r in show.itertuples():
        for name in [r.source,r.target]:
            if name not in G:
                kind,label=name.split('::',1);G.add_node(name,Node_Type='TF' if kind=='TF' else 'Gene',Label=label,Color='#F0C541' if kind=='TF' else '',Gene_score=float(weighted.get(label,0.)))
        # Multiple CT contexts are preserved in CSV; graph draws a single geometric edge.
        if not G.has_edge(r.source,r.target):G.add_edge(r.source,r.target,Edge_Type=r.Edge_Type,weight=float(r.weight) if pd.notna(r.weight) else 0.)
    pos={};tfs=sorted(n for n,d in G.nodes(data=True) if d['Node_Type']=='TF');genes=sorted(n for n,d in G.nodes(data=True) if d['Node_Type']=='Gene')
    for i,ct in enumerate(cts):
        a=np.pi/2-2*np.pi*i/5;pos['Cell::'+ct]=np.array([1.5*np.cos(a),1.5*np.sin(a)])
    for i,n in enumerate(tfs):
        a=np.pi/2-2*np.pi*i/max(1,len(tfs));pos[n]=np.array([.65*np.cos(a),.65*np.sin(a)])
    # Assign each gene to its strongest contributing cell's outer arc.
    assignment=f.assign(abs_coef=lambda x:x.Coefficient.abs()).sort_values('abs_coef',ascending=False).drop_duplicates('Gene').set_index('Gene').Celltype
    for i,ct in enumerate(cts):
        ns=[n for n in genes if assignment.get(n.split('::',1)[1])==ct];center=np.pi/2-2*np.pi*i/5
        angles=center+np.linspace(-.47,.47,len(ns)) if len(ns)>1 else [center]
        for j,(n,a) in enumerate(zip(ns,angles)):pos[n]=np.array([(2.55+.23*(j%2))*np.cos(a),(2.55+.23*(j%2))*np.sin(a)])
    fig,ax=plt.subplots(figsize=(15,12));ax.set_aspect('equal');ax.axis('off')
    for typ,color,ls,width,alpha in [('Cell_Gene','#B0B0B0','solid',.65,.35),('TF_Cell','#626262','dashed',1.0,.6),('TF_Gene','#A56A8C','dotted',.8,.55)]:
        es=[(u,v) for u,v,d in G.edges(data=True) if d['Edge_Type']==typ]
        if es:nx.draw_networkx_edges(G,pos,edgelist=es,ax=ax,edge_color=color,style=ls,width=width,alpha=alpha,arrows=typ=='TF_Gene',arrowsize=8,node_size=140)
    cells=['Cell::'+c for c in cts]
    nx.draw_networkx_nodes(G,pos,nodelist=cells,node_color=COLORS,node_shape='s',node_size=700,edgecolors='white',linewidths=1,ax=ax)
    if tfs:nx.draw_networkx_nodes(G,pos,nodelist=tfs,node_color='#F0C541',node_shape='^',node_size=250,edgecolors='white',linewidths=.6,ax=ax)
    vals=[G.nodes[n]['Gene_score'] for n in genes];v=max(.01,max(map(abs,vals),default=.01));norm=TwoSlopeNorm(vmin=-v,vcenter=0,vmax=v)
    if genes:nx.draw_networkx_nodes(G,pos,nodelist=genes,node_color=vals,cmap=plt.get_cmap('RdBu_r'),vmin=-v,vmax=v,node_shape='o',node_size=80,edgecolors='white',linewidths=.5,ax=ax)
    for n,(x,y) in pos.items():
        kind=G.nodes[n]['Node_Type'];label=G.nodes[n]['Label']
        if kind=='Gene':ax.text(x*1.06,y*1.06,label,fontsize=6,ha='left' if x>0 else 'right',va='center')
        elif kind=='Celltype':ax.text(x,y-.15,label,fontsize=7,ha='center',va='top',bbox=dict(fc='white',ec='none',alpha=.8,pad=1))
        else:ax.text(x,y+.07,label,fontsize=6,ha='center',va='bottom')
    node_handles=[Line2D([],[],marker=m,ls='',color=c,label=l,markersize=s) for m,c,l,s in [('s','#888888','Celltype',9),('o','#BF7777','Gene',7),('^','#F0C541','TF',8)]]
    l1=ax.legend(handles=node_handles,title='Node category',loc='upper left',bbox_to_anchor=(1.01,1),frameon=False);ax.add_artist(l1)
    l2=ax.legend(handles=[Patch(fc=palette[c],label=c) for c in cts],title='Celltype identity',loc='upper left',bbox_to_anchor=(1.01,.84),frameon=False);ax.add_artist(l2)
    handles=[Line2D([],[],color=c,ls=s,label=t) for t,c,s in [('TF_Cell','#626262','--'),('TF_Gene','#A56A8C',':'),('Cell_Gene','#B0B0B0','-')]]
    ax.legend(handles=handles,title='Edge category',loc='upper left',bbox_to_anchor=(1.01,.59),frameon=False)
    cax=fig.add_axes([.92,.23,.013,.13]);fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap='RdBu_r'),cax=cax,label='Σ(source coefficient × frequency)')
    ax.set(xlim=(-3.3,3.3),ylim=(-3.3,3.35));ax.set_title(f'f  {method}: '+('TF inference separately within each celltype' if mode=='separate' else 'TF inference on merged Top5 gene union'),pad=20)
    save(fig,out/'figures'/stem,args)
    for n,d in G.nodes(data=True):node_rows.append(dict(Node=n,**d,x=pos[n][0],y=pos[n][1]))
    table(pd.DataFrame(node_rows),out/'networks'/f'{stem}_displayed_nodes.csv');table(show,out/'networks'/f'{stem}_displayed_edges.csv')
    nx.write_graphml(G,out/'networks'/f'{stem}.graphml')
    return sep,pooled

def target_scores(f,cts,data,net,separated,merged,out,args):
    sep,pooled=choose_candidates(separated,merged,cts,args);rows=[];long=[];curves=[]
    for ct in cts:
        d=data[ct];X=d['X'];M=d['M'];qual=d['qualified'];index={g:i for i,g in enumerate(d['genes'])}
        for tf in sorted(set(sep[ct])|set(pooled)):
            edges=net[net.source.eq(tf)&net.target.isin(d['background'])]
            if len(edges)<args.min_targets:continue
            idx=[index[g] for g in edges.target];Y=X[:,idx]
            normalization_groups=(M.Age.to_numpy()>=18)&np.isfinite(X).any(axis=1)
            good=np.isfinite(Y)&normalization_groups[:,None];n=good.sum(axis=0)
            mu=np.divide(np.nansum(np.where(good,Y,np.nan),axis=0),n,out=np.zeros(len(idx)),where=n>0)
            sd=np.sqrt(np.divide(np.nansum(np.where(good,(Y-mu)**2,np.nan),axis=0),n,out=np.zeros(len(idx)),where=n>0))
            variable=sd>1e-10;Z=(Y[:,variable]-mu[variable])/sd[variable];w=edges.weight.to_numpy()[variable]
            score=np.full(len(M),np.nan);coverage=np.isfinite(Z).sum(axis=1)>=args.min_targets
            if variable.sum()>=args.min_targets:score[coverage]=np.nanmean(Z[coverage]*w,axis=1)
            # Hold out every model-stable gene, not just the current displayed subset.
            allstable=set(pd.read_csv(BASES[args.lineage]/'stable_clock_optimization/performance_first_features.csv').Gene.str.upper())
            held=np.array([g not in allstable and g!=tf for g in edges.target.to_numpy()[variable]])
            sensitivity=np.full(len(M),np.nan)
            if held.sum()>=args.min_targets:sensitivity[coverage]=np.nanmean(Z[coverage][:,held]*w[held],axis=1)
            metrics={'Signed_target_score':score,'Score_excluding_all_stable_genes':sensitivity}
            if tf in index:metrics['TF_expression']=X[:,index[tf]]
            for metric,y in metrics.items():
                for age,scope in [(args.min_age,'Primary'),(18,'Adult_sensitivity')]:
                    a=association(M,y,age,args.min_proxies)
                    rows.append(dict(Celltype=ct,TF=tf,Metric=metric,Scope=scope,n_variable_targets=int(variable.sum()),n_nonstable_targets=int(held.sum()),**a))
                frame=M[['group_id','Age','GSE','tissue','Age_group']].copy();frame['Celltype']=ct;frame['TF']=tf;frame['Metric']=metric;frame['Value']=y;long.append(frame)
            frame=pd.DataFrame({'Age_group':M.Age_group,'Score':score,'qualified':np.isfinite(score)})
            for ag,g in frame[frame.qualified].groupby('Age_group'):
                curves.append(dict(Celltype=ct,TF=tf,Age_group=ag,n_groups=len(g),mean_target_score=g.Score.mean()))
    A=pd.DataFrame(rows) if rows else pd.DataFrame(columns=['Celltype','TF','Metric','Scope','n_variable_targets','n_nonstable_targets','Status','n_units','n_GSE','beta_per_10years','P_value','CI_low','CI_high','spearman_rho'])
    A['FDR']=np.nan
    for _,ix in A.groupby(['Metric','Scope']).groups.items():A.loc[ix,'FDR']=bh(A.loc[ix,'P_value'])
    table(A,out/'tables/g_TF_target_score_age_associations.csv')
    L=pd.concat(long,ignore_index=True) if long else pd.DataFrame(columns=['Celltype','TF','Value'])
    table(L,out/'intermediate/g_TF_expression_and_target_scores.csv')
    loso=[]
    for rr in A[A.Scope.eq('Primary')&A.Metric.eq('Signed_target_score')&A.FDR.lt(args.fdr)].itertuples():
        sub=L[L.Celltype.eq(rr.Celltype)&L.TF.eq(rr.TF)&L.Metric.eq(rr.Metric)]
        # Use full metadata, including nuisance columns not duplicated into the long table.
        M=data[rr.Celltype]['M'];y=sub.set_index('group_id').Value.reindex(M.group_id).to_numpy()
        groups=M.loc[np.isfinite(y)&M.Age.ge(args.min_age),'GSE'].unique()
        for omitted in groups:
            keep=M.GSE.ne(omitted).to_numpy();a=association(M.loc[keep].reset_index(drop=True),y[keep],args.min_age,args.min_proxies)
            loso.append(dict(Celltype=rr.Celltype,TF=rr.TF,Omitted_GSE=omitted,Original_beta=rr.beta_per_10years,Original_FDR=rr.FDR,**a))
    table(pd.DataFrame(loso,columns=None if loso else ['Celltype','TF','Omitted_GSE','Status']),out/'tables/g_significant_TF_score_LOSO.csv')
    table(pd.DataFrame(curves),out/'tables/g_TF_target_score_original_Age_group_means.csv')
    for mode,selection in [('separate',sep),('merged',{ct:pooled for ct in cts})]:
        keep=np.array([tf in selection[ct] for ct,tf in zip(A.Celltype,A.TF)],bool)
        d=A[keep&A.Metric.eq('Signed_target_score')&A.Scope.eq('Primary')&A.Status.eq('estimated')].copy()
        # Plot all estimable top candidates; no need to manufacture significant discoveries.
        d=d.sort_values(['FDR','P_value','TF']).head(30).iloc[::-1].copy()
        palette=dict(zip(cts,COLORS));d['Plot_color']=d.Celltype.map(palette);d['Significant']=d.FDR.lt(args.fdr)
        table(d,out/'tables'/f'g_TF_target_score_age_{mode}_displayed.csv')
        fig,ax=plt.subplots(figsize=(8,max(3,.23*len(d))))
        if d.empty:ax.axis('off');ax.text(.05,.5,'No TF target-score age association estimable with current coverage.')
        else:
            for y,r in enumerate(d.itertuples()):
                color=palette[r.Celltype];significant=r.FDR<args.fdr
                ax.hlines(y,r.CI_low,r.CI_high,color=color,lw=1.3 if significant else .9,alpha=.95)
                ax.scatter([r.beta_per_10years],[y],facecolors=[color] if significant else 'white',edgecolors=[color],linewidths=1.1,s=34 if significant else 25,zorder=3)
            ax.set_yticks(np.arange(len(d)),d.TF+' | '+d.Celltype,fontsize=7);ax.axvline(0,color='.5',lw=.7)
            ax.set_xlabel('Adjusted signed target-score change per 10 years (95% CI)');clean(ax)
        ax.set_title('g  TF target-score aging: '+mode+' candidate inference')
        ct_handles=[Line2D([],[],marker='o',ls='-',color=palette[ct],label=ct,markersize=5,lw=1) for ct in cts]
        first=ax.legend(handles=ct_handles,title='Celltype',frameon=False,loc='upper left',bbox_to_anchor=(1.02,1));ax.add_artist(first)
        sig_handles=[Line2D([],[],marker='o',ls='',color='#333333',markerfacecolor='#333333',label='BH q < 0.05',markersize=5),Line2D([],[],marker='o',ls='',color='#333333',markerfacecolor='white',label='BH q ≥ 0.05',markersize=5)]
        ax.legend(handles=sig_handles,title='Statistical support',frameon=False,loc='upper left',bbox_to_anchor=(1.02,.45))
        save(fig,out/'figures'/f'g_TF_target_score_age_{mode}',args)
    return A

def lisa_run(all_features,out,args):
    worker=Path(__file__).resolve().with_name('lisa_worker.py')
    if not worker.exists():raise FileNotFoundError('Missing bundled lisa_worker.py')
    envpython=Path(args.lisa_python)
    params=dict(data_path=args.lisa_data,rp_map='enhanced_10K',assays=['Direct','H3K27ac','DNase'],background_strategy='regulatory',num_background_genes=3000,seed=args.seed,jobs=args.lisa_jobs,lineages={})
    for lin,f in all_features.items():
        queries={ct:sorted(set(g.Gene)) for ct,g in f.groupby('Celltype')};queries['Merged_Top5']=sorted(set(f.Gene));params['lineages'][lin]=queries
    p=out/'LISA2/lisa_parameters.json';dump(params,p)
    env=os.environ.copy();env['_PYTHON_SYSCONFIGDATA_NAME']='_sysconfigdata_x86_64_conda_linux_gnu'
    env['OMP_NUM_THREADS']=env['OPENBLAS_NUM_THREADS']=env['MKL_NUM_THREADS']='1'
    LOG.info('Starting LISA2: 5 separate queries + 1 merged query per lineage; 12 total')
    completed=subprocess.run([str(envpython),str(worker),str(p),str(p.parent)],env=env,check=False)
    if completed.returncode:raise RuntimeError('LISA2 worker exited '+str(completed.returncode))
    status=pd.read_csv(p.parent/'celltype_run_status.csv')
    if status.Status.eq('failed').any():raise RuntimeError('LISA2 query failure; inspect LISA2/celltype_run_status.csv')
    return status

def lisa_figures(lin,f,cts,data,net,out,args):
    base=args.output_dir/'LISA2'/lin/'celltypes';rows=[];merged=None
    # Exclude non-TF epigenetic factors from TF graph, preserving unfiltered raw LISA results.
    bona=set(net.loc[net['TF.category'].astype(str).str.contains('dbTF',regex=False),'source']) if 'TF.category' in net else set(net.source)
    for ct in cts+['Merged_Top5']:
        p=base/ct/'TF_ranking.csv'
        if not p.exists():continue
        a=pd.read_csv(p);a=a[a.TF.isin(bona)].copy();a['n_overlap']=[len(set(net.loc[net.source.eq(tf),'target'])&(set(f.Gene) if ct=='Merged_Top5' else set(f.loc[f.Celltype.eq(ct),'Gene']))) for tf in a.TF];a['Celltype']=ct
        if ct=='Merged_Top5':merged=a
        else:rows.append(a)
    if len(rows)!=5 or merged is None:
        dump({'Status':'incomplete_or_insufficient_LISA_genes','Reason':'A missing eligible query is not replaced by invented TFs'},out/'TF/LISA2_plot_status.json');return
    separate=pd.concat(rows,ignore_index=True);separate['FDR']=bh(separate.P_value)
    table(separate,out/'TF/separate/LISA2_TF_tests_Top5_BH.csv');table(merged,out/'TF/merged/LISA2_TF_tests.csv')
    for mode in ['separate','merged']:draw_network(f,cts,data,net,separate,merged,mode,out,args,method='LISA2')

def shared_tf_audit(out,args):
    """Audit actual display selection, distinguish shared candidates from shared FDR support."""
    prior=pd.read_csv(out/'resources/CollecTRI.csv')
    dbtf=set(prior.loc[prior['TF.category'].astype(str).str.contains('dbTF',regex=False),'source'].str.upper())
    report=['# c–g 图逐项解释与共享 TF 审计','',
        '本次保留原统计方法和阈值，覆盖更新图片、Python、Notebook 与结果包。f 的两行底部说明已移除；g 的点和 95% CI 按 Celltype 使用固定颜色，实心表示 BH q<0.05，空心表示未达到阈值。c、d 图例补齐五个 Celltype，并标明实际可估计/可展示的特征数，n=0 不意味着该 Celltype 没有入选模型。','',
        '## c：Stromal RNA aging 从哪里来？','',
        '点来自各自 performance_first_features.csv 中的 Celltype×Gene 特征；按 source Final EN 精确系数非零筛选，再按每个 Celltype 的非零特征数选择 Top5。Fibroblast 为 293 个特征/279 个不同基因；Endothelial 为 190 个特征/187 个不同基因。没有额外导入一批“stromal marker genes”，也没有以 TF 身份筛选这些点。',
        '', '表达来自训练 pseudobulk.npz，依照 schema.json 的同一 Celltype×Gene 列匹配。按原 sample/GSE-GSM proxy 聚合；Celltype 缺失作 NA。每个样本该 Celltype 至少 5 个细胞。横轴为 ≥40 岁表达年龄回归系数（SD/10 年），调整 GSE、tissue、sex、Disease_Status 等可用变量；纵轴为冻结 source EN 系数。原先较大的点表示表达年龄关联 q<0.05。',
        '', '文字标注只选“能估计年龄效应的特征中 |source coefficient| 最大的 8 个”，与 TF 身份、年龄效应显著性无关。c_displayed_gene_labels_with_TF_identity.csv 给出全部标注及是否在本地 CollecTRI dbTF 目录中。模型权重正/负不等于促进/延缓衰老；条件预测系数与单基因年龄趋势可以不一致。','',
        '## d：两个图回答什么不同问题？','',
        '| 图 | 分析单位与问题 | 展示含义 | 资格要求 |',
        '|---|---|---|---|',
        '| cross_GSE_RNA_consistency | 在不同研究 GSE 内，分别看同一个 Celltype×Gene 的 RNA–年龄 Spearman 相关 | x=合格 GSE 数；y=研究内相关方向与 source clock 系数方向一致的比例；点大小=同向且通过全量 BH 的 GSE 数 | ≥40 岁；每个 GSE ≥8 个有效 proxy、年龄跨度≥10 年；至少两个合格 GSE 才入图 |',
        '| tissue_specific_age_effects | 在某一个组织内估计同一个特征的调整后年龄斜率 | 行=Celltype×Gene；列=tissue；红/蓝=表达随年龄的正/负效应，不是表达量高低；空白=不可估计 | 每个组织内 ≥20 proxy、≥3 GSE、跨度≥10 年，并通过年龄混杂/残差自由度检查 |',
        '', '前者检查跨研究方向重复性，后者描述组织内效应差异。组织热图只展示按 |模型权重| 预选的 Top30 中能估计的行；不按显著性挑行。不能将“某组织颜色更深”解释成该组织更衰老。两者都使用训练研究，不是独立外部重复验证。','',
        '## e：它不是 TF 富集图，阈值也不是 P 值','',
        'e 中每个点仍然是 Top5 source-nonzero Celltype×Gene 特征。横轴是该基因被项目提供的 GenAge/CellAge 列表支持的数量（0、1、2），纵轴是 source EN 系数。两份项目子集分别为 225 与 114 个基因，尚不能当作完整官方数据库。除 Top5、source coefficient !=0 之外，e 没有额外 P/q、fold-change 或表达阈值。只标注有至少一个列表支持的基因；未标注的点仍在 0 lists 组。正系数不能直接称为促衰老，负系数不能直接称为抗衰老。','',
        '## f：显示更多 TF，不等于显著富集更多 TF','',
        '分开版本每个 Celltype 最多选 5 个 overlap≥2 的候选；合并版本最多先选 12 个候选，再要求候选与某一个 Celltype 至少有两个先验 stable-target 重叠才能画该 TF_Cell 连接。这是展示规则。统计表保留所有合格 TF 检验，含零重叠检验；分开分析对全部 TF×5 celltypes 一起 BH，合并对其全部 TF 检验 BH。',
        '', '“shared Top5 candidate”指同一 TF 出现在至少两个 Celltype 各自的 Top5；“shared significant TF”则要求至少两个 Celltype 各自的跨 Top5 校正 q<0.05。两者不能混用。CollecTRI 先验中的调控因子也可能是复合体或共因子；并非图上所有 regulator 都是单个直接 DNA-binding TF。','',
        '## g：每个圆和横线分别是什么？','',
        '每一行是某个 TF 在某个 Celltype 中的一次年龄关联估计，不是一个细胞、样本或基因。圆的 x 坐标是其有符号靶基因评分每 10 岁的变化，横线是该斜率的 95% CI，竖直 0 线表示无年龄斜率。评分由全部可测的 CollecTRI 靶基因标准化表达按调控符号取均值构成，不只使用 stable genes，也不是 TF 本身的 RNA 表达。',
        '', '旧版橙红色表示 q<0.05、灰色表示不显著。新版颜色仅表示 Celltype；实心表示 q<0.05、空心表示 q≥0.05。95% CI 来自 GSE 聚类或小 GSE 情况的 HC3；显著性使用跨 Top5 的 BH，因此 CI 不跨 0 并不保证 q<0.05。','']
    display_stats=[]
    for lin in BASES:
        dest=out/lin;cts=pd.read_csv(dest/'tables/Celltype_ranking.csv').head(5).Celltype.tolist()
        sep=pd.read_csv(dest/'TF/separate/CollecTRI_all_tests.csv');merged=pd.read_csv(dest/'TF/merged/CollecTRI_all_tests.csv')
        chosen=pd.concat([sep[sep.Celltype.eq(ct)&sep.n_overlap.ge(2)].sort_values(['P_value','TF']).head(args.top_tf_per_celltype) for ct in cts],ignore_index=True)
        top_pairs=set(zip(chosen.TF,chosen.Celltype));summ=[]
        for tf,d in sep.groupby('TF'):
            top=d[d.Celltype.map(lambda ct:(tf,ct) in top_pairs)];nom=d[d.P_value.lt(.05)&d.n_overlap.ge(2)];sig=d[d.FDR.lt(args.fdr)]
            summ.append(dict(TF=tf,n_Top5_candidate_celltypes=len(top),Top5_candidate_Celltypes=';'.join(top.Celltype),n_nominal_P05_celltypes=len(nom),nominal_P05_Celltypes=';'.join(nom.Celltype),n_FDR05_celltypes=len(sig),FDR05_Celltypes=';'.join(sig.Celltype),best_P=d.P_value.min(),best_FDR=d.FDR.min(),in_CollecTRI_dbTF_catalog=tf in dbtf))
        S=pd.DataFrame(summ).sort_values(['n_Top5_candidate_celltypes','best_P'],ascending=[False,True])
        table(S,dest/'TF/shared_TF_statistics_all.csv');shared=S[S.n_Top5_candidate_celltypes.ge(2)]
        table(shared,dest/'TF/shared_TF_Top5_candidates.csv');table(S[S.n_FDR05_celltypes.ge(2)],dest/'TF/shared_TF_FDR05.csv')
        for metric in ['P_value','FDR','n_overlap']:
            matrix=sep.pivot(index='TF',columns='Celltype',values=metric).reindex(columns=cts).reset_index()
            table(matrix,dest/'TF'/f'TF_by_Celltype_{metric}.csv')
        labels=pd.read_csv(dest/'tables/c_displayed_gene_labels.csv');labels['in_CollecTRI_dbTF_catalog']=labels.Gene.isin(dbtf)
        labels['Label_selection']='Largest 8 absolute source coefficients among estimable primary-age features; not TF selection'
        table(labels,dest/'tables/c_displayed_gene_labels_with_TF_identity.csv')
        rows=S[S.TF.isin(set(chosen.TF))].TF.tolist()
        P=sep.pivot(index='TF',columns='Celltype',values='P_value').reindex(index=rows,columns=cts)
        H=sep.pivot(index='TF',columns='Celltype',values='n_overlap').reindex(index=rows,columns=cts)
        Q=sep.pivot(index='TF',columns='Celltype',values='FDR').reindex(index=rows,columns=cts)
        values=-np.log10(P.clip(lower=1e-12));values=values.mask(H.lt(2))
        fig,ax=plt.subplots(figsize=(7.5,max(4,.24*len(rows))));cmap=plt.get_cmap('YlGnBu').copy();cmap.set_bad('#EEEEEE')
        im=ax.imshow(np.ma.masked_invalid(values.to_numpy()),aspect='auto',cmap=cmap,vmin=0,vmax=6)
        for i,tf in enumerate(rows):
            for j,ct in enumerate(cts):
                if (tf,ct) in top_pairs:ax.plot(j-.18,i,'o',mfc='none',mec='black',ms=5,mew=.8)
                if pd.notna(Q.loc[tf,ct]) and Q.loc[tf,ct]<args.fdr:ax.text(j+.18,i,'*',ha='center',va='center',fontsize=12)
        ax.set_yticks(range(len(rows)),rows,fontsize=7);ax.set_xticks(range(5),cts,rotation=45,ha='right',fontsize=7)
        for tick,color in zip(ax.get_xticklabels(),COLORS):tick.set_color(color)
        ax.set_title(lin+': Celltype-shared TF candidates');fig.colorbar(im,ax=ax,label='−log10(ORA P); descriptive rank',shrink=.65)
        fig.subplots_adjust(bottom=.3)
        fig.text(.12,.02,'Open circle: celltype Top5 candidate. *: BH q < 0.05. Grey: fewer than 2 prior target overlaps.',fontsize=7)
        save(fig,dest/'figures/TF_celltype_shared_candidate_heatmap',args)
        coverage=pd.read_csv(dest/'tables/coverage.csv')
        E=pd.read_csv(dest/'tables/e_aging_list_feature_support.csv');counts=E.n_supporting_lists.value_counts()
        report+=['## '+lin,'','### c、d 的实际覆盖','',coverage[['Celltype','n_source_nonzero','n_proxies','n_GSE','n_tissues']].to_markdown(index=False),'',
            '这里 n_proxies 是 ≥40 岁、每样本该 Celltype ≥5 个细胞之后的 proxy 数；不是原始单细胞数。',
            '', '### c 的文字标注','',labels[['Celltype','Gene','Coefficient','in_CollecTRI_dbTF_catalog']].to_markdown(index=False),'',
            '### e 的列表支持','',f'0 个列表支持：{int(counts.get(0,0))} 个特征；1 个：{int(counts.get(1,0))} 个；2 个：{int(counts.get(2,0))} 个。','',
            E[E.n_supporting_lists.gt(0)][['Celltype','Gene','Coefficient','GenAge_project_list','CellAge_project_list']].to_markdown(index=False),'',
            '### 分开分析中的共享候选','',shared[['TF','Top5_candidate_Celltypes','n_FDR05_celltypes','best_FDR']].to_markdown(index=False) if len(shared) else '没有共享 Top5 候选。','',
            f'至少两个 Celltype 均通过跨 Top5 BH q<0.05 的 shared TF：{int(S.n_FDR05_celltypes.ge(2).sum())} 个。','',
            '### 合并基因集的显著 TF','',merged[merged.FDR.lt(args.fdr)].sort_values('FDR')[['TF','n_overlap','FDR','Genes']].to_markdown(index=False) if merged.FDR.lt(args.fdr).any() else '没有 TF 通过 BH q<0.05。','']
        for mode,a in [('separate',sep),('merged',merged)]:
            nodes=pd.read_csv(dest/'networks'/f'f_GRN_{mode}_CollecTRI_displayed_nodes.csv')
            display_stats.append(dict(Lineage=lin,Mode=mode,n_TF_tests=len(a),n_FDR05_TF_celltype_tests=int(a.FDR.lt(args.fdr).sum()),n_displayed_TF_nodes=int(nodes.Node_Type.eq('TF').sum())))
    table(pd.DataFrame(display_stats),out/'TF_inference_display_counts.csv')
    report+=['## 对 Fibroblast 的具体解释','',
        'c 的 8 个标注并非按 TF 选取，且本地 dbTF 目录中均未被归类为 dbTF。e 的 8 个列表支持特征是 INSR、CHEK1、CKS2、EZH2、CENPP、JAK1、NAMPT、SOD2；其余 285 个点仍显示在 0 lists。',
        '', '分开分析的 BMAL1/CLOCK 在 eFibro_COL6A3_pan 显著（两者 q≈0.01997）；同名候选也出现在 Myfibro_FMN1_eye Top5，但后者 q≈0.838，不能说两种 Celltype 都显著。NR3C1 为 Myfibro_CALD1_pan/qFibro_CLU_pan 的共享候选；TP63 为 Myfibro_TAGLN_pan/Myfibro_CALD1_pan 的共享候选，均没有达到两种 Celltype 共同显著。',
        '', '合并显著的 7 个因子为 BMAL1、CLOCK、NR3C1、GATA3、TP63、NPAS2、BMAL2。其中 BMAL1/CLOCK/NPAS2/BMAL2 构成最集中的昼夜节律相关候选模块，重叠目标包括 PER2、PER3、CRY2、BHLHE40/41、HLF、NAMPT 等。多个因子共享同一批靶基因，不能当作多份独立验证。NR3C1 提供激素应激/SASP 调控的生物学假设；GATA3、TP63 等应保留为候选，不能统一命名为抗衰老因子。',
        '', 'BMAL1 对细胞衰老的作用有实验文献支持；糖皮质激素受体依赖的部分 SASP 抑制也在人 fibroblast 实验中有报道。但本数据 g 中 Fibroblast 没有主要年龄关联通过 FDR，所以这里能提出“stable clock genes 指向节律相关靶基因网络”，不能下结论“这些 TF 在老年被激活/抑制”。没有采样时刻信息时，也无法区分年龄与昼夜相位/采样时间差异。',
        '', 'Fibroblast 的组织内可估计结果集中在 eFibro_COL6A3_pan 的 brain、Myfibro_CALD1_pan 的 brain，以及 Myfibro_FMN1_eye 的 eye，均无组织内关联通过全量 FDR。不能把热图作组织特异衰老机制的确证。qFibro_CLU_pan 虽有 14 个 ≥40 岁 GSE，但只有一个 GSE 满足每研究≥8 proxy且跨度≥10年的严格要求，所以不进入跨 GSE 图。',
        '', '## 对 Endothelial 的具体解释','',
        'c 只有 VenEC_DKK3_eye、ArtEC_ABCB1_brain、ArtEC_LDB2_pan 有可估计的点：EndoMT_CFD_pan 只有 5 个合格 ≥40 岁 proxy，CapEC_ESAM_pan 只有 1 个，低于回归需要的 20 个；这两者仍然在 Top5 模型和 f 的 TF 基因集分析中。新版图例将显示 n=0，统计阈值不放宽。',
        '', '跨 GSE d 只有 VenEC_DKK3_eye（58 个特征）和 ArtEC_LDB2_pan（26 个特征）能进入。ArtEC_ABCB1_brain 虽整体有 28 个 proxy/7 GSE，却只有一个研究同时满足 ≥8 proxy 和 ≥10 年跨度，不能算跨至少两研究的重复性。',
        '', '组织内 d 只有 VenEC_DKK3_eye 的 eye 和 ArtEC_ABCB1_brain 的 brain 达到估计资格；没有结果通过 FDR。VenEC eye 的 URB1-AS1 为名义正关联（P≈0.0077、q≈0.681），MYO5B/CFI/KIZ 为名义负关联、CES1 为名义正关联，均仅可作为后续验证线索。ArtEC_LDB2_pan 可以跨组织整体估计，但拆到单个组织后不满足当前覆盖/可识别性要求；不代表其没有年龄信号。此图主要暴露了覆盖集中在 eye/brain 的限制，尚不足以建立广泛组织特异衰老结论。',
        '', 'e 只有 LYL1 和 CCL2 两个有列表支持的基因，均只匹配 GenAge 项目子集；LYL1 是 TF，CCL2 不是 TF。其余 188 个特征并未删除，也没有因 P 值被过滤。零个基因同时匹配两份子集，不能解释为 Endothelial 与衰老无关。',
        '', 'Endothelial 的分开/合并 ORA 均无 TF 达到 q<0.05。分开候选在 VenEC 指向 BMAL1/CLOCK，在 EndoMT_CFD 指向 SP3/SMAD3/SP1，在 CapEC_ESAM 指向 NKX2-5/FOS/CTNNB1/SMAD4/GATA3，在动脉亚型则出现 IRF3/EGR1/HNF4A/AR/NR1I2 等。可提出细胞身份不同的候选调控方向，但不能把这些名称全部称为已富集的显著衰老 TF。共享 Top5 候选为 GATA3（VenEC/CapEC）和 SP1（EndoMT/ArtEC_LDB2），共享显著 TF 为零。',
        '', '旧 g 的红色 EGR1 | ArtEC_ABCB1_brain 确实表示评分年龄关联显著：β≈−0.05359/10年，BH q≈0.001448，95% CI≈[−0.06538, −0.04180]。这是靶基因评分的年龄关联显著，不是 stable-gene TF 富集显著，也不是 EGR1 本身表达下降的证据。该模型实际年龄信息约等于 1.95 个 GSE，最大研究占比约 58.4%；LOSO 删除 GSE222007 后覆盖不足，删除 GSE243076 后不确定性无法估计。因此应称为来源敏感的候选关联，不作稳健跨研究结论。新版将以 ArtEC_ABCB1_brain 对应的紫色实心点和紫色 CI 展示。',
        '', '## 生物学背景的原始研究（用于提出假设，不替代本项目证据）','',
        '- [BMAL1 regulates cellular senescence in vivo](https://pmc.ncbi.nlm.nih.gov/articles/PMC3272294/)',
        '- [Glucocorticoids suppress selected components of the SASP](https://pmc.ncbi.nlm.nih.gov/articles/PMC3387333/)',
        '- [Endothelial BMAL1 decline during aging leads to bone loss by destabilizing extracellular fibrillin-1](https://jci.org/articles/view/176660)',
        '', '上述内皮 BMAL1 研究提供 stromal aging 相关背景，不能把小鼠骨髓内皮结论直接移植到本项目 human eye/brain/pan 内皮，也不能用它把本项目未显著 ORA 升格为显著结果。']
    (out/'FIGURE_EXPLANATIONS_CN.md').write_text('\n'.join(report)+'\n')

def methods(args):
    return f'''# Top5 source-active stable celltypes: Fig4 c–g adapted for stromal tissues

## Inputs and selection
Only `final_EN_source_bundle.joblib` coefficients are used. Exact zero coefficients are removed before ranking celltypes and defining gene queries. Top5: descending source-nonzero feature count, then full stable count, then name. Both rankings and ties are exported. No retraining, coefficient edits, or FT30 weight use. Feature = Celltype × Gene, so one gene in two celltypes is two features; merged queries deduplicate genes.

The current performance-first model choice used ALL100 outcomes. Source weights are unfine-tuned, but the overall selection process is not independent of external outcomes. All expression analyses here are training-data exploration.

## c and d replace plasma proteomics with multi-tissue stromal RNA
c: source EN coefficient vs standardized expression-age slope. Primary age >= {args.min_age:g}; adult >=18 sensitivity. Subtype absence is missing, not zero. At least {args.min_cells} cells per cached sample; collapse GSE/GSM sample proxies before inference. No claim that proxies are unique donors.

Adjust for GSE, tissue, sex, Disease_Status and Data_Type when present. Age collinearity and residual-df checks precede estimation. At least {args.min_proxies} proxies, 3 GSE and 10-year span. GSE-cluster covariance with >=5 GSE; HC3 for 3–4, flagged. BH over all Top5 feature tests, separately by primary/sensitivity. Each estimated effect includes effective GSE count and maximum study share of residualized age information, to expose age effects dependent on a single study. Slopes are not causal aging effects and coefficient signs are not pro/anti-aging labels.

d: within-GSE Spearman RNA-age effects require >= {args.min_cohort_proxies} proxies and >=10-year span. BH over all estimable feature×GSE tests. Fraction of study signs agreeing with source coefficient and count of concordant q<{args.fdr} studies are reported. Cross-study agreement is not independent replication because these are training studies. Tissue-specific source-adjusted slopes/coverage are exported separately. Tissue heatmap display is chosen by |source weight|, never by age P.

## e: aging-list support
Project-supplied GenAge and CellAge subsets are used, with their exact input copied. These are not asserted to be the full official databases; annotation overlap is not proof of senescence. Full per-feature membership is exported.

## f: two inference designs, each with all five cells in one graph
Separate: five CollecTRI ORA queries, each against its own measured/detected background (>=3 observed source proxies across the full training lifespan). TF enrichment tests the stable clock gene sets; age specificity is assessed separately in g. Lack of older-age coverage does not erase a celltype's full-lifespan TF gene query. BH over all eligible TF×Top5 tests including zero-overlap tests. Merged: one deduplicated union query against the union measured background; BH over all TF tests. Minimum prior target set={args.min_targets}; display candidates require >=2 overlaps. Candidates are top-ranked without age-based selection; their q values may be nonsignificant. All tests are retained.

Optional LISA2: 12 independent queries (10 celltype + 2 merged), full hg38 Direct/H3K27ac/DNase, regulatory background 3000, seed {args.seed}. Requires >=20 mapped genes. ChIP-dataset P values aggregate by Bonferroni minP×n-datasets, then BH over TFs; additional separate-mode BH across Top5. Raw chromatin factors are retained but graph TFs must appear in the local CollecTRI dbTF catalog. LISA and ORA evidence are never treated as interchangeable P values.

Node legends: Celltype squares (five colors), Gene circles (sum of source coefficient×bootstrap frequency), TF gold triangles. Edge legends: TF_Cell dashed grey candidate association, TF_Gene dotted purple curated directional prior (sign retained in tables), Cell_Gene solid light grey source-active feature membership. TF_Cell in merged mode requires >=2 cell-specific curated target overlaps and means pooled candidate attribution, not cell-specific enrichment. TF_Gene in merged mode remains a curated prior, not a newly inferred context-specific interaction. TFs also present as model genes have distinct TF:: and Gene:: nodes.

Figures limit genes per cell to {args.display_genes_per_celltype}; all source-active membership and TF–gene edges are retained in full CSV, and display nodes/edges and GraphML are exported. A displayed nonsignificant top TF is a candidate, not an established master regulator.

## g: TF target-score aging
Candidates come from separate/merged ORA ranks independently of age. Signed mean target expression after per-target standardization across observed adult (>=18) proxies; all detected curated targets are used, not only stable genes. Minimum {args.min_targets} variable targets. Sensitivity removes every stable model gene and the TF itself. TF RNA expression is analyzed separately. Age models and uncertainty as c; BH across all Top5 TF×celltype candidates, separately by metric and primary/sensitivity scope. Significant primary target-score findings additionally undergo leave-one-GSE-out (LOSO) analysis. Strong study concentration, poor LOSO stability or insufficient coverage limits interpretation even if q<0.05. No significant result is a valid outcome. Original obs Age_group labels are preserved in the exported means; these means include every age group with a finite score, standardized against adult expression. In g, both points and confidence intervals use fixed Celltype colors shared with c/f. Filled circles denote BH q<0.05, hollow circles denote q>=0.05. Each row is a TF×Celltype association estimate and its 95% interval, not an individual cell or sample. F network footnotes are omitted from the figure; full evidence definitions remain in this methods file.

## Running
`python run_top5_source_fig4.py --output-dir PATH` produces c–g with CollecTRI.
Add `--run-lisa --lisa-jobs 2` to run the optional long LISA stage and add both LISA network versions. Completed exact-query LISA jobs resume. Output-specific execution lock prevents overlapping writers. Every scientific figure is PNG and PDF. Main source models/features and parent analysis outputs are never overwritten.
'''

def findings(out,args):
    lines=['# 结果导读：Top5 source-active stable features','',
        '本分析使用未 fine-tune 的 source Final EN 非零特征。c、d 使用多组织 stromal RNA，不使用血浆蛋白。主要年龄分析为 ≥40 岁，≥18 岁为敏感性分析。',
        '', 'f 的两版分别是逐 Celltype TF 富集和五者基因并集 TF 富集；每张图都包含五个 Celltype。网络为候选调控图，TF–Gene 连边来自 CollecTRI 先验。图中展示的 Top TF 可以不显著，统计结论必须查全量 P/q 表。','']
    for lin in BASES:
        d=out/lin;r=pd.read_csv(d/'tables/Celltype_ranking.csv').head(5)
        lines+=['## '+lin,'',r[['Celltype','n_source_nonzero','n_full_stable']].to_markdown(index=False),'',
            '### TF 靶基因富集支持','']
        for label,path in [('各 Celltype 分开',d/'TF/separate/CollecTRI_all_tests.csv'),('合并基因集',d/'TF/merged/CollecTRI_all_tests.csv')]:
            a=pd.read_csv(path);sig=a[a.FDR.lt(args.fdr)].sort_values('FDR')
            lines+=[label+'：'+str(len(sig))+' 项通过 BH q<0.05。','']
            if len(sig):lines+=[sig[['Celltype','TF','n_overlap','FDR','Genes']].head(15).to_markdown(index=False),'']
        a=pd.read_csv(d/'tables/g_TF_target_score_age_associations.csv');sig=a[a.Scope.eq('Primary')&a.Metric.eq('Signed_target_score')&a.FDR.lt(args.fdr)]
        lines+=['### ≥40 岁 TF 靶基因评分关联','']
        if sig.empty:lines+=['没有通过既定 FDR 阈值的主要年龄关联。因此不能由网络富集推断这些 TF 随年龄被激活或抑制。','']
        else:
            cols=['Celltype','TF','beta_per_10years','FDR','n_units','n_GSE','age_effective_GSE','max_GSE_age_information_fraction']
            lines+=[sig[cols].to_markdown(index=False),'','这些是调整来源后的统计关联。有效 GSE 数少、单研究年龄信息占比高的结果需谨慎；请同时查看 g_significant_TF_score_LOSO.csv 和去除所有 stable genes 的评分敏感性结果，不能直接解释为 TF 活性或因果效应。','']
        coverage=pd.read_csv(d/'tables/coverage.csv');low=coverage[coverage.n_proxies.lt(args.min_proxies)|coverage.n_GSE.lt(3)]
        if len(low):lines+=['### 覆盖限制','',low[['Celltype','n_proxies','n_GSE','n_all_source_proxies_for_TF']].to_markdown(index=False),'','这些 Celltype 可以基于完整训练年龄范围的 stable genes 做 TF 富集，但 ≥40 岁表达关联不足以作可靠结论。','']
    lines+=['## 图和结果文件','',
        '- `figures/c_clock_weight_vs_stromal_RNA_age.*`：模型权重与 stromal RNA 年龄效应。',
        '- `figures/d_cross_GSE_RNA_consistency.*`：跨 GSE 方向一致性；补图显示组织差异。',
        '- `figures/e_aging_database_subset_support.*`：项目提供的 GenAge/CellAge 子集注释支持，未声称是完整官方数据库。',
        '- `figures/f_GRN_separate_CollecTRI.*` 和 `f_GRN_merged_CollecTRI.*`：所需两版五种 Celltype 同图网络。',
        '- `figures/g_TF_target_score_age_separate.*` 和 `g_TF_target_score_age_merged.*`：TF 靶基因评分与年龄关联。',
        '- `networks/*_full_edges.csv` 保留完整连边；`*_displayed_nodes.csv`、`*_displayed_edges.csv` 和 GraphML 记录图上内容。',
        '', '所有结果为训练数据探索性分析。当前 source 模型虽未 fine-tune，其原始方案选择使用过 ALL100 结局；不构成独立外验。',
        '', '可选 LISA2 需要使用 --run-lisa；未运行时不应把 CollecTRI 结果称为 LISA 结果。']
    (out/'KEY_FINDINGS_CN.md').write_text('\n'.join(lines)+'\n')

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output-dir',type=Path,default=DEFAULT_OUT);p.add_argument('--min-age',type=float,default=40)
    p.add_argument('--min-cells',type=int,default=5);p.add_argument('--min-proxies',type=int,default=20)
    p.add_argument('--min-cohort-proxies',type=int,default=8);p.add_argument('--min-targets',type=int,default=5)
    p.add_argument('--top-tf-per-celltype',type=int,default=5);p.add_argument('--top-tf-merged',type=int,default=12)
    p.add_argument('--display-genes-per-celltype',type=int,default=12);p.add_argument('--seed',type=int,default=2556)
    p.add_argument('--fdr',type=float,default=.05);p.add_argument('--dpi',type=int,default=300)
    p.add_argument('--run-lisa',action='store_true');p.add_argument('--lisa-jobs',type=int,default=2)
    p.add_argument('--lisa-python',default='<external-project>/miniconda3/envs/lisa_env/bin/python')
    p.add_argument('--lisa-data',default='<external-project>/miniconda3/envs/lisa_env/lib/python3.7/site-packages/lisa/data/hg38_1000_2.0.h5')
    args=p.parse_args(argv);args.output_dir=args.output_dir.resolve();out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
    lock=(out/'pipeline.lock').open('w')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:raise RuntimeError('Another pipeline process owns this output directory')
    lock.write(str(os.getpid()));lock.flush()
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s',handlers=[logging.StreamHandler(),logging.FileHandler(out/'pipeline.log')])
    logging.getLogger('fontTools').setLevel(logging.WARNING)
    style();started=time.time();dump(dict(Status='running',PID=os.getpid(),started_at=datetime.now(ZoneInfo('Asia/Shanghai')).isoformat(),arguments=vars(args)),out/'run_status.json')
    try:
        net=resources(out);features={};summaries=[]
        for lin in BASES:
            LOG.info('Preparing %s',lin);args.lineage=lin;dest=out/lin
            f,cts,data=prepare(lin,dest,args);features[lin]=f
            (dest/'resources').mkdir(parents=True,exist_ok=True)
            A,D=expression_panels(f,cts,data,dest,args);aging_panel(lin,f,dest,args)
            separated,merged=tf_analysis(f,cts,data,net,dest,args)
            for mode in ['separate','merged']:draw_network(f,cts,data,net,separated,merged,mode,dest,args)
            G=target_scores(f,cts,data,net,separated,merged,dest,args)
            summaries.append(dict(Lineage=lin,n_source_active_Top5_features=len(f),n_unique_genes=f.Gene.nunique(),Top5=';'.join(cts),n_primary_age_FDR=int((A.Scope.eq('Primary')&A.FDR.lt(args.fdr)).sum()),n_separate_TF_ORA_FDR=int(separated.FDR.lt(args.fdr).sum()),n_merged_TF_ORA_FDR=int(merged.FDR.lt(args.fdr).sum()),n_primary_TF_score_age_FDR=int((G.Metric.eq('Signed_target_score')&G.Scope.eq('Primary')&G.FDR.lt(args.fdr)).sum())))
            LOG.info('%s core panels complete: %s',lin,cts)
        if args.run_lisa:
            lisa_run(features,out,args)
            for lin in BASES:
                args.lineage=lin;f,cts,data=prepare(lin,out/lin,args);lisa_figures(lin,f,cts,data,net,out/lin,args)
        table(pd.DataFrame(summaries),out/'analysis_summary.csv');(out/'METHODS_AND_README.md').write_text(methods(args));findings(out,args);shared_tf_audit(out,args)
        figures=sorted(out.glob('*/figures/*.png'));table(pd.DataFrame([dict(Lineage=x.parent.parent.name,PNG=str(x),PDF=str(x.with_suffix('.pdf'))) for x in figures]),out/'FIGURE_INDEX.csv')
        # Verify requested five-cell figures and all six mandatory legend categories via exports.
        checks=[]
        for lin in BASES:
            for mode in ['separate','merged']:
                stem=out/lin/'networks'/f'f_GRN_{mode}_CollecTRI'
                nodes=pd.read_csv(str(stem)+'_displayed_nodes.csv');edges=pd.read_csv(str(stem)+'_full_edges.csv')
                assert nodes.Node_Type.eq('Celltype').sum()==5
                assert {'Celltype','TF','Gene'}<=set(nodes.Node_Type)
                assert {'TF_Cell','TF_Gene','Cell_Gene'}<=set(edges.Edge_Type)
                checks.append(dict(Lineage=lin,Mode=mode,Celltype_nodes=5,node_categories_verified=True,edge_categories_verified=True))
        dump({'checks':checks,'PNG_PDF_pairs':len(figures),'core_complete':True,'LISA_requested':args.run_lisa},out/'validation.json')
        dump(dict(Status='complete',core_complete=True,LISA_requested=args.run_lisa,elapsed_seconds=time.time()-started,finished_at=datetime.now(ZoneInfo('Asia/Shanghai')).isoformat()),out/'run_status.json');LOG.info('All requested core panels complete; PNG/PDF pairs: %d',len(figures))
    except BaseException as e:
        dump(dict(Status='failed',error=repr(e),elapsed_seconds=time.time()-started),out/'run_status.json');LOG.exception('Pipeline failed');raise

if __name__=='__main__':main()
