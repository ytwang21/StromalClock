#!/usr/bin/env python3
"""Atlas 30<=Age<=90 sensitivity plots; External retained at its original ages."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/stromal-original-style-mpl')
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import scipy.linalg as la
from scipy.stats import spearmanr,t as student_t
import matplotlib.pyplot as plt
import render_original_style as r
import render_full_general_trends as base

STATES=base.STATES;WIDTH=base.WIDTH;PITCH=base.PITCH;PLOT_HEIGHT=base.PLOT_HEIGHT

def bh(p):
    p=np.asarray(p,float);order=np.argsort(p)
    ranked=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    out=np.empty(len(p));out[order]=np.minimum(ranked,1);return out

def age_tests(tab):
    """Same sample-level Spearman and GSE/tissue-adjusted test as original J/K."""
    rows=[];designs={}
    for (cohort,level,ct),g in tab.groupby(['cohort','Level','Subtype'],observed=True):
        rho,p=spearmanr(g.Age,g.Proportion) if g.Proportion.nunique()>1 else (0.,1.)
        means=g.groupby('Age_bin').Proportion.mean()
        binned_rho=float(spearmanr(means.index,means).statistic) if means.nunique()>1 else 0.
        if cohort not in designs:
            dummy=pd.get_dummies(g[['GSE','tissue']].fillna('Unknown').astype(str),drop_first=True,dtype=float).to_numpy()
            Z=np.column_stack([np.ones(len(g)),dummy]);age=g.Age.to_numpy()/10
            Q,R,piv=la.qr(Z,mode='economic',pivoting=True);diag=np.abs(np.diag(R));rank=int((diag>1e-8).sum());Q=Q[:,:rank]
            designs[cohort]=(Q,rank,age,g.unit_id.tolist())
        Q,rank,age,ids=designs[cohort];assert ids==g.unit_id.tolist()
        x=age-Q@(Q.T@age);y=g.Proportion.to_numpy();yr=y-Q@(Q.T@y)
        ss=x@x;ng=g.GSE.nunique();beta=se=p_adj=np.nan
        if ss>1e-8 and ng>=3 and len(g)>rank+2:
            beta=(x@yr)/ss;res=yr-x*beta
            scores=pd.Series(x*res).groupby(g.GSE.to_numpy()).sum().to_numpy()
            se=np.sqrt(np.sum(scores**2)/ss**2*ng/(ng-1)*(len(g)-1)/(len(g)-rank-1))
            p_adj=2*student_t.sf(abs(beta/se),ng-1) if se>0 else np.nan
        rows.append(dict(cohort=cohort,Level=level,Subtype=ct,n_units=len(g),n_GSE=ng,rho=rho,P_value=p,
            beta_pp_per_decade=beta,SE_cluster_GSE=se,P_adjusted=p_adj,mean_proportion=g.Proportion.mean(),
            n_present=int(g.Proportion.gt(0).sum()),binned_mean_rho=binned_rho))
    out=pd.DataFrame(rows);out['FDR']=out.groupby(['cohort','Level']).P_value.transform(bh);out['FDR_adjusted']=np.nan
    for _,g in out.groupby(['cohort','Level']):
        ix=g.index[g.P_adjusted.notna()];out.loc[ix,'FDR_adjusted']=bh(out.loc[ix,'P_adjusted'])
    return out

def prepare(lin):
    anns=pd.read_csv(r.DATA/'celltype_annotation.csv');anns=anns[anns.lineage.eq(lin)]
    children={state:sorted(anns.loc[anns.Celltype_general.eq(state),'Celltype'].unique()) for state in STATES[lin]}
    atlas=pd.read_csv(r.DATA/f'{lin}_Atlas_sample_proportions.csv.gz')
    before=atlas.drop_duplicates('unit_id');atlas=atlas[atlas.Age.between(30,90,inclusive='both')].copy();after=atlas.drop_duplicates('unit_id')
    assert after.Age.between(30,90).all()
    assert not after.empty and after.Age.min()>=30 and after.Age.max()<=90
    assert atlas.groupby('unit_id').Age.nunique().eq(1).all()
    # All annotation levels/types enter the original BH families, even omitted figures.
    computed=age_tests(atlas)
    previous=pd.read_csv(r.DATA/f'{lin}_all_trend_tests.csv');external=previous[previous.cohort.eq('External')]
    tests=pd.concat([computed,external],ignore_index=True)
    tests.to_csv(r.DATA/f'{lin}_30_90_all_trend_tests.csv',index=False)
    external_summary=pd.read_csv(r.DATA/f'{lin}_full_hierarchy_trend_summary.csv')
    results=external_summary[external_summary.cohort.eq('External')].to_dict('records')
    requests=[('Celltype_general',state,state) for state in STATES[lin]]
    requests += [('Celltype',ct,state) for state in STATES[lin] for ct in children[state]]
    for level,ct,parent in requests:
        tab=atlas[atlas.Level.eq(level)&atlas.Subtype.eq(ct)]
        assert not tab.empty,(level,ct)
        rng=np.random.default_rng(int.from_bytes(hashlib.sha256(f'Atlas30-90|20261214|{lin}|{level}|{ct}'.encode()).digest()[:4],'little'))
        for age_bin,g in tab.groupby('Age_bin',sort=True):
            groups=[v.Proportion.to_numpy() for _,v in g.groupby('GSE',observed=True)];ng=len(groups);lo=hi=np.nan
            if ng>=2:
                sums=np.array([x.sum() for x in groups]);ns=np.array([len(x) for x in groups])
                draws=rng.integers(0,ng,(1500,ng));boot=sums[draws].sum(1)/ns[draws].sum(1);lo,hi=np.quantile(boot,[.025,.975])
            results.append(dict(Level=level,Subtype=ct,Parent=parent,cohort='Atlas',Age_bin=int(age_bin),
                n_units=len(g),n_GSE=ng,mean=g.Proportion.mean(),CI_low=lo,CI_high=hi))
    summ=pd.DataFrame(results);summ.to_csv(r.DATA/f'{lin}_30_90_hierarchy_trend_summary.csv',index=False)
    # The age filter drops whole age-consistent specimens, so within-specimen proportions/denominators remain valid.
    for state,cts in children.items():
        child=atlas[atlas.Level.eq('Celltype')&atlas.Subtype.isin(cts)].groupby('unit_id').Proportion.sum()
        parent=atlas[atlas.Level.eq('Celltype_general')&atlas.Subtype.eq(state)].set_index('unit_id').Proportion
        assert np.allclose(child.reindex(parent.index),parent,atol=1e-8)
    audit=dict(original_units=len(before),retained_units=len(after),removed_units=len(before)-len(after),
        retained_GSE=int(after.GSE.nunique()),retained_cells=int(after.n_cells.sum()),
        retained_age_min=float(after.Age.min()),retained_age_max=float(after.Age.max()),
        exactly_90_units=int(after.Age.eq(90).sum()),Atlas_filter='30 <= numeric Age <= 90',
        external_filter='none; original summary and statistical tests reused exactly',
        multiple_testing='BH per cohort and annotation level using all originally annotated types, including undisplayed types',
        proportion_denominator='all lineage cells in each included specimen, unchanged',
        displayed_states=STATES[lin],displayed_Atlas_Celltypes=sum(map(len,children.values())))
    return children,summ,tests,audit

def chart(fig,height,top,x,width,cohort,level,ct,color,summary,tests):
    atlas=cohort=='Atlas';bins=list(range(2,9)) if atlas else list(range(9))
    labels=r.AGE_LABELS[2:-1]+['90'] if atlas else r.AGE_LABELS
    ax=fig.add_axes([x,(height-top-PLOT_HEIGHT)/height,width,PLOT_HEIGHT/height])
    g=summary[summary.cohort.eq(cohort)&summary.Level.eq(level)&summary.Subtype.eq(ct)].set_index('Age_bin').reindex(bins)
    xx=np.arange(len(bins));ax.plot(xx,g['mean'],'o-',c=color,ms=4,lw=1.6)
    ok=g.CI_low.notna()
    ax.errorbar(xx[ok],g.loc[ok,'mean'],yerr=[g.loc[ok,'mean']-g.loc[ok,'CI_low'],g.loc[ok,'CI_high']-g.loc[ok,'mean']],fmt='none',c=color,lw=1,capsize=2.5)
    maximum=float(g.CI_high.max() if g.CI_high.notna().any() else g['mean'].max())
    ax.set(xlim=(-.4,len(bins)-.6),ylim=(0,max(1,maximum)*1.65))
    ax.set_xticks(xx,labels,rotation=45,ha='right',fontsize=12);ax.tick_params(axis='y',labelsize=12)
    ax.set_ylabel('Proportion (%)',fontsize=13.5)
    test=tests[tests.cohort.eq(cohort)&tests.Level.eq(level)&tests.Subtype.eq(ct)]
    assert len(test)==1;test=test.iloc[0]
    txt=f'ρ={test.rho:.2f}\nβadj={test.beta_pp_per_decade:+.2f}; q={test.FDR_adjusted:.3g}' if np.isfinite(test.FDR_adjusted) else f'ρ={test.rho:.2f}\nadjusted test unavailable'
    ax.text(.02,.98,txt,transform=ax.transAxes,va='top',fontsize=10.65,bbox=dict(fc='white',ec='none',alpha=.85,pad=.3))
    return ax

def render(lin,letter):
    name={'fibro':'Fibroblast','endo':'Endothelial'}[lin]
    children,summ,tests,audit=prepare(lin);fine=r.fine_palette()
    blocks=[];cursor=.90
    for state in STATES[lin]:
        fine_rows=(len(children[state])+2)//3;blocks.append((state,cursor));cursor+=3.75+PITCH*fine_rows
    height=cursor+.35;fig=plt.figure(figsize=(WIDTH,height));fig.text(.025,1-.28/height,letter,fontsize=22,weight='bold',va='top')
    for state,start in blocks:
        fig.text(.085,1-start/height,state,fontsize=20,weight='bold',color=r.COLORS[state],va='top')
        for col,cohort in enumerate(['Atlas','External']):
            n=int(tests[tests.cohort.eq(cohort)].iloc[0].n_units)
            ax=chart(fig,height,start+.68,.085+col*.475,.405,cohort,'Celltype_general',state,r.COLORS[state],summ,tests)
            ax.set_title(f'Atlas 30–90 · n={n:,}' if cohort=='Atlas' else f'External · n={n:,}',fontsize=15,weight='bold',pad=12,loc='left')
        fig.text(.085,1-(start+2.75)/height,'Atlas 30–90 · Celltype',fontsize=15,weight='bold',va='top')
        for k,ct in enumerate(children[state]):
            row,col=divmod(k,3)
            ax=chart(fig,height,start+3.75+row*PITCH,.085+col*.315,.245,'Atlas','Celltype',ct,fine[ct],summ,tests)
            title=ct
            if len(ct)>22:
                prefix,suffix=ct.rsplit('_',1);title=prefix+'_\n'+suffix
            ax.set_title(title,fontsize=15,weight='bold',pad=12,loc='left')
    stem=r.F1/f'Fig1{letter}_{name}_30-90'
    r.save(fig,stem,f'Fig1{letter}_30-90',f'Atlas inclusive age 30–90 with all shown parent/fine types; External subtype curves unchanged; Atlas tests and GSE-bootstrap CIs re-estimated; exploratory age-range sensitivity')
    with r.fitz.open(stem.with_suffix('.pdf')) as doc:
        text=doc[0].get_text();flat=''.join(text.split())
        assert 'composition by age' not in text
        assert all(''.join(ct.split()) in flat for cts in children.values() for ct in cts)
        if lin=='endo':assert 'EndoMT' not in text and 'MCs' not in text
        doc[0].get_pixmap(matrix=r.fitz.Matrix(1.15,1.15),clip=r.fitz.Rect(0,0,WIDTH*72,12*72),alpha=False).save(f'/tmp/Fig1{letter}_30_90_top.png')
    print(name,': Atlas specimens',audit['retained_units'],'; exact age 90',audit['exactly_90_units'],'; finished',flush=True)
    return audit

def main():
    r.setup();targets={'Fig1J_Fibroblast_30-90','Fig1K_Endothelial_30-90'}
    originals={str(p):r.sha(p) for p in r.OUT.rglob('*') if p.is_file() and p.suffix in ['.pdf','.png'] and p.stem not in targets}
    audits={lin:render(lin,letter) for lin,letter in [('fibro','J'),('endo','K')]}
    assert all(r.sha(p)==value for p,value in originals.items())
    r.dump(r.DATA/'atlas_30_90_analysis.json',dict(analyses=audits,bootstrap_resamples=1500,
        interpretation='Exploratory age-range sensitivity; do not interpret stronger appearance as replication. External is unfiltered.',
        boundary='Exact age 90 retained and shown separately as 90; ages >90 and <30 removed from Atlas only.',
        original_plot_files_unchanged=len(originals)))
    idx=pd.read_csv(r.HOME/'panel_index.csv');idx=pd.concat([idx,pd.DataFrame(r.INDEX)],ignore_index=True).drop_duplicates('panel',keep='last')
    idx.to_csv(r.HOME/'panel_index.csv',index=False);idx[idx.panel.str.startswith('Fig1')].to_csv(r.F1/'panel_index.csv',index=False)
    report=json.loads((r.HOME/'validation_report.json').read_text());report['Atlas_30_90_sensitivity']=audits;r.dump(r.HOME/'validation_report.json',report)
    r.dump(r.HOME/'source_code_sha256.json',{str(p.relative_to(r.HOME)):r.sha(p) for p in (r.HOME/'code').glob('*.py')})
    files=sorted(p for p in r.OUT.rglob('*') if p.is_file())
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=r.sha(p)) for p in files]).to_csv(r.HOME/'output_manifest.csv',index=False)
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size) for p in files]).to_csv(r.HOME/'current_directory_inventory.csv',index=False)
    print('PASS: four new 30-90 files; all',len(originals),'previous figure files unchanged.')

if __name__=='__main__':main()
