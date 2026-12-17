#!/usr/bin/env python3
"""Per-subtype Atlas/External plots followed by all Atlas fine-celltype plots."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/stromal-original-style-mpl')
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import render_original_style as r

STATES={'fibro':['qFibro','eFibro','iFibro','Myfibro'],
        'endo':['ArtEC','CapEC','VenEC','LEC']}
WIDTH=10.5;PITCH=2.9;PLOT_HEIGHT=1.31

def prepare(lin):
    annotations=pd.read_csv(r.DATA/'celltype_annotation.csv')
    annotations=annotations[annotations.lineage.eq(lin)][['Celltype','Celltype_general']].drop_duplicates()
    children={state:sorted(annotations.loc[annotations.Celltype_general.eq(state),'Celltype']) for state in STATES[lin]}
    requests=[(cohort,'Celltype_general',state,state) for state in STATES[lin] for cohort in ['Atlas','External']]
    requests += [('Atlas','Celltype',ct,state) for state in STATES[lin] for ct in children[state]]
    cached=[]
    for filename in [f'{lin}_trend_summary.csv',f'{lin}_full_general_trend_summary.csv',f'{lin}_full_hierarchy_trend_summary.csv']:
        p=r.DATA/filename
        if p.exists():cached.append(pd.read_csv(p))
    cache=pd.concat(cached,ignore_index=True).drop_duplicates(['cohort','Level','Subtype','Age_bin'],keep='last')
    tabs={cohort:pd.read_csv(r.DATA/f'{lin}_{cohort}_sample_proportions.csv.gz') for cohort in ['Atlas','External']}
    # Child proportions retain the whole-lineage denominator used by original J/K.
    atlas=tabs['Atlas']
    for state,cts in children.items():
        child=atlas[atlas.Level.eq('Celltype')&atlas.Subtype.isin(cts)].groupby('unit_id').Proportion.sum()
        parent=atlas[atlas.Level.eq('Celltype_general')&atlas.Subtype.eq(state)].set_index('unit_id').Proportion
        assert np.allclose(child.reindex(parent.index),parent,atol=1e-8),state
    results=[]
    for cohort,level,ct,parent in requests:
        old=cache[cache.cohort.eq(cohort)&cache.Level.eq(level)&cache.Subtype.eq(ct)]
        if len(old):results.extend(old.to_dict('records'));continue
        seed=int.from_bytes(hashlib.sha256(f'20261214|{lin}|{cohort}|{level}|{ct}'.encode()).digest()[:4],'little')
        rng=np.random.default_rng(seed)
        tab=tabs[cohort];tab=tab[tab.Level.eq(level)&tab.Subtype.eq(ct)]
        assert not tab.empty,(cohort,level,ct)
        for age_bin,g in tab.groupby('Age_bin',sort=True):
            groups=[v.Proportion.to_numpy() for _,v in g.groupby('GSE',observed=True)]
            ng=len(groups);lo=hi=np.nan
            if ng>=2:
                sums=np.array([x.sum() for x in groups]);ns=np.array([len(x) for x in groups])
                draws=rng.integers(0,ng,(1500,ng));boot=sums[draws].sum(1)/ns[draws].sum(1)
                lo,hi=np.quantile(boot,[.025,.975])
            results.append(dict(Level=level,Subtype=ct,Parent=parent,cohort=cohort,Age_bin=int(age_bin),
                n_units=len(g),n_GSE=ng,mean=g.Proportion.mean(),CI_low=lo,CI_high=hi))
    summary=pd.DataFrame(results)
    summary.to_csv(r.DATA/f'{lin}_full_hierarchy_trend_summary.csv',index=False)
    return children,summary

def chart(fig,height,top,x,width,cohort,level,ct,color,summary,tests):
    ax=fig.add_axes([x,(height-top-PLOT_HEIGHT)/height,width,PLOT_HEIGHT/height])
    g=summary[summary.cohort.eq(cohort)&summary.Level.eq(level)&summary.Subtype.eq(ct)].set_index('Age_bin').reindex(range(9))
    ax.plot(range(9),g['mean'],'o-',c=color,ms=4,lw=1.6)
    ok=g.CI_low.notna()
    ax.errorbar(np.arange(9)[ok],g.loc[ok,'mean'],yerr=[g.loc[ok,'mean']-g.loc[ok,'CI_low'],g.loc[ok,'CI_high']-g.loc[ok,'mean']],fmt='none',c=color,lw=1,capsize=2.5)
    maximum=float(g.CI_high.max() if g.CI_high.notna().any() else g['mean'].max())
    ax.set(xlim=(-.4,8.4),ylim=(0,max(1,maximum)*1.65))
    ax.set_xticks(range(9),r.AGE_LABELS,rotation=45,ha='right',fontsize=12)
    ax.tick_params(axis='y',labelsize=12);ax.set_ylabel('Proportion (%)',fontsize=13.5)
    test=tests[tests.cohort.eq(cohort)&tests.Level.eq(level)&tests.Subtype.eq(ct)]
    assert len(test)==1,(cohort,level,ct)
    test=test.iloc[0]
    txt=f'ρ={test.rho:.2f}\nβadj={test.beta_pp_per_decade:+.2f}; q={test.FDR_adjusted:.3g}' if np.isfinite(test.FDR_adjusted) else f'ρ={test.rho:.2f}\nadjusted test unavailable'
    ax.text(.02,.98,txt,transform=ax.transAxes,va='top',fontsize=10.65,bbox=dict(fc='white',ec='none',alpha=.85,pad=.3))
    return ax

def render(lin,letter):
    name={'fibro':'Fibroblast','endo':'Endothelial'}[lin]
    children,summ=prepare(lin);tests=pd.read_csv(r.DATA/f'{lin}_all_trend_tests.csv');fine=r.fine_palette()
    # One Subtype pair followed immediately by its own Atlas-only Celltypes.
    blocks=[];cursor=.90
    for state in STATES[lin]:
        fine_rows=(len(children[state])+2)//3
        blocks.append((state,cursor,fine_rows));cursor+=3.75+PITCH*fine_rows
    height=cursor+.35;fig=plt.figure(figsize=(WIDTH,height))
    fig.text(.025,1-.28/height,letter,fontsize=22,weight='bold',va='top')
    for state,start,nrows in blocks:
        fig.text(.085,1-start/height,state,fontsize=20,weight='bold',color=r.COLORS[state],va='top')
        for col,cohort in enumerate(['Atlas','External']):
            x=.085+col*.475;n=int(tests[tests.cohort.eq(cohort)].iloc[0].n_units)
            ax=chart(fig,height,start+.68,x,.405,cohort,'Celltype_general',state,r.COLORS[state],summ,tests)
            ax.set_title(f'{cohort} · Subtype · n={n:,}',fontsize=15,weight='bold',pad=12,loc='left')
        fig.text(.085,1-(start+2.75)/height,'Atlas · Celltype',fontsize=15,weight='bold',va='top')
        for k,ct in enumerate(children[state]):
            row,col=divmod(k,3)
            ax=chart(fig,height,start+3.75+row*PITCH,.085+col*.315,.245,'Atlas','Celltype',ct,fine[ct],summ,tests)
            title=ct
            if len(ct)>22:
                prefix,suffix=ct.rsplit('_',1);title=prefix+'_\n'+suffix
            ax.set_title(title,fontsize=15,weight='bold',pad=12,loc='left')
    stem=r.F1/f'Fig1{letter}_{name}_full'
    r.save(fig,stem,f'Fig1{letter}_full',f'{len(STATES[lin])} subtype groups: each Atlas/External parent pair followed by all {sum(map(len,children.values()))} Atlas fine Celltypes; no fine External plots; titles removed')
    print(name,':',len(STATES[lin]),'Subtype pairs;',sum(map(len,children.values())),'Atlas Celltypes; inches',WIDTH,height,flush=True)
    return children

def main():
    r.setup()
    targets={'Fig1J_Fibroblast_full','Fig1K_Endothelial_full'}
    originals={str(p):r.sha(p) for p in r.OUT.rglob('*') if p.is_file() and p.suffix in ['.pdf','.png'] and p.stem not in targets}
    allchildren={}
    for lin,letter in [('fibro','J'),('endo','K')]:allchildren[lin]=render(lin,letter)
    assert all(r.sha(p)==value for p,value in originals.items())
    # Check all labels, exclusion policy and number of charts in final PDFs.
    for lin,letter in [('fibro','J'),('endo','K')]:
        name='Fibroblast' if lin=='fibro' else 'Endothelial'
        path=r.F1/f'Fig1{letter}_{name}_full.pdf'
        with r.fitz.open(path) as doc:
            text=doc[0].get_text();flat=''.join(text.split())
            assert 'composition by age' not in text
            assert all(''.join(ct.split()) in flat for cts in allchildren[lin].values() for ct in cts)
            assert text.count('Proportion (%)')==2*len(STATES[lin])+sum(map(len,allchildren[lin].values()))
            if lin=='endo':assert 'EndoMT' not in text and 'MCs' not in text
            # Inspection only: low-resolution overview + readable crop kept outside delivery.
            doc[0].get_pixmap(matrix=r.fitz.Matrix(.38,.38),alpha=False).save(f'/tmp/Fig1{letter}_hierarchy_overview.png')
            doc[0].get_pixmap(matrix=r.fitz.Matrix(1.15,1.15),clip=r.fitz.Rect(0,0,WIDTH*72,12*72),alpha=False).save(f'/tmp/Fig1{letter}_hierarchy_top.png')
    idx=pd.read_csv(r.HOME/'panel_index.csv');idx=pd.concat([idx,pd.DataFrame(r.INDEX)],ignore_index=True).drop_duplicates('panel',keep='last')
    idx.to_csv(r.HOME/'panel_index.csv',index=False);idx[idx.panel.str.startswith('Fig1')].to_csv(r.F1/'panel_index.csv',index=False)
    report=json.loads((r.HOME/'validation_report.json').read_text())
    report['full_general_trends']={'states':STATES,'Atlas_Celltypes':allchildren,'External_level':'Celltype_general only','existing_main_and_other_panels_unchanged':True,'existing_plot_files_verified':len(originals),'statistics':'Frozen all-subtype tests / original BH families; no reranking or FDR recalculation; whole-lineage proportion denominator retained and checked; existing CIs retained, added CIs use 1500 GSE bootstrap','titles_removed':True}
    r.dump(r.HOME/'validation_report.json',report)
    r.dump(r.HOME/'source_code_sha256.json',{str(p.relative_to(r.HOME)):r.sha(p) for p in (r.HOME/'code').glob('*.py')})
    files=sorted(p for p in r.OUT.rglob('*') if p.is_file())
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=r.sha(p)) for p in files]).to_csv(r.HOME/'output_manifest.csv',index=False)
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size) for p in files]).to_csv(r.HOME/'current_directory_inventory.csv',index=False)
    print('PASS: four full PNG/PDF files overwritten; other figure files unchanged.')

if __name__=='__main__':main()
