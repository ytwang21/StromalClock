#!/usr/bin/env python3
"""Main Fig4/5 from saved GWAS and drug evidence; no upstream analyses overwritten."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/main-f45-mpl')
from pathlib import Path
import sys,json,hashlib,textwrap,html
from collections import Counter
from unified_palette import query_color,GENERAL
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize,TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import pearsonr,mannwhitneyu
import fitz
HOME=Path(__file__).resolve().parents[1]
PROJECT=HOME.parent
GW=PROJECT/'F5_durg_gwas/GWAS';DR=PROJECT/'F5_durg_gwas/Drug';RESP=DR/'drug_response'
OUT=HOME/'Main_Fig';F4=OUT/'Fig4';F5=OUT/'Fig5'
RED='#B84C55';BLUE='#337CB5';GREY='#A4A9AF';ORANGE='#CD873D';INK='#172B39'
PALETTE={'Fibroblast':RED,'Endothelial':BLUE,'Cross_lineage':'#7C739A'}
SOURCES={};INDEX=[];CHECKS={}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'pdf.fonttype':42,'ps.fonttype':42,'text.color':'black','axes.labelcolor':'black','xtick.color':'black','ytick.color':'black','axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,'savefig.facecolor':'white','figure.facecolor':'white'})

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def source(p):
    p=Path(p);SOURCES[str(p)]=sha(p);return p

def read(p,**kw):return pd.read_csv(source(p),**kw)
def csv(d,dest,name):d.to_csv(dest/'source_data'/name,index=False)
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2,ensure_ascii=False,default=str)+'\n')
def label(key):
    lin,name=key.split('__',1)
    return ('F: ' if lin=='Fibroblast' else 'E: ' if lin=='Endothelial' else 'F+E: ')+('All' if name=='all' else name)
def qfmt(q):return f'{q:.3g}' if q>=.001 else f'{q:.1e}'
def panel(dest,letter,w,h):
    fig=plt.figure(figsize=(w,h));fig.text(.015,.985,letter,fontsize=28,weight='bold',va='top');return fig

def save(fig,dest,code,name):
    fig.canvas.draw()
    # Scientific text must be inside its own standalone panel canvas.
    from matplotlib.text import Text
    renderer=fig.canvas.get_renderer();bad=[];outside_ticks=set()
    for ax in fig.axes:
        lo,hi=sorted(ax.get_xlim())
        for tick in ax.xaxis.get_major_ticks():
            if not lo<=tick.get_loc()<=hi:outside_ticks.update([id(tick.label1),id(tick.label2)])
        lo,hi=sorted(ax.get_ylim())
        for tick in ax.yaxis.get_major_ticks():
            if not lo<=tick.get_loc()<=hi:outside_ticks.update([id(tick.label1),id(tick.label2)])
    for t in fig.findobj(match=Text):
        if not t.get_visible() or not t.get_text().strip() or id(t) in outside_ticks:continue
        box=t.get_window_extent(renderer)
        if box.x0<-2 or box.y0<-2 or box.x1>fig.bbox.width+2 or box.y1>fig.bbox.height+2:bad.append(t.get_text())
    CHECKS[f'{dest.name}{code}_text_bounds']=bad
    stem=dest/'panels'/f'{dest.name}{code}_{name}'
    fig.savefig(stem.with_suffix('.pdf'));fig.savefig(stem.with_suffix('.png'),dpi=300);plt.close(fig)
    INDEX.append(dict(panel=dest.name+code,path=str(stem),width_inches=fig.get_figwidth(),height_inches=fig.get_figheight()))
    return stem

def compose(dest,placements,w,h):
    doc=fitz.open();page=doc.new_page(width=w*72,height=h*72);layout=[]
    for stem,x,y,ww,hh in placements:
        box=fitz.Rect(x*72,y*72,(x+ww)*72,(y+hh)*72)
        with fitz.open(stem.with_suffix('.pdf')) as src:
            assert abs(src[0].rect.width-ww*72)<.1 and abs(src[0].rect.height-hh*72)<.1
            page.show_pdf_page(box,src,0)
        layout.append(dict(panel_file=str(stem),box_pt=list(box)))
    doc.save(dest/(dest.name+'.pdf'),garbage=4,deflate=True)
    pix=page.get_pixmap(matrix=fitz.Matrix(300/72,300/72),alpha=False);pix.set_dpi(300,300);pix.save(dest/(dest.name+'.png'))
    page.get_pixmap(matrix=fitz.Matrix(1500/page.rect.width,1500/page.rect.width),alpha=False).save('/tmp/'+dest.name+'_preview.png');doc.close()
    dump(dest/(dest.name+'_layout.json'),dict(width_inches=w,height_inches=h,panels=layout))

def verify_bh(frame,p_column,q_column,family):
    for key,d in frame.groupby(family,sort=False) if family else [('global',frame)]:
        z=d[d[p_column].notna()];n=len(z)
        if not n:continue
        p=z[p_column].to_numpy();order=np.argsort(p);expected=np.empty(n)
        expected[order]=np.minimum(1,np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1])
        np.testing.assert_allclose(expected,z[q_column].to_numpy(),atol=2e-12,rtol=2e-10)
    CHECKS[p_column+'_'+q_column+'_BH_verified']=True


def fig4():
    cols=['GWAS_ID','trait','gene_set','Inter','n_trait_genes','M_input_in_background','N_background','FDR','FDR_all_testable','strict_p_value','inter_genes','aging_explicit','eye_disease','brain_disease']
    g=read(GW/'tables/expanded_traits/GWASCatalog/all_results.csv.gz',usecols=cols,low_memory=False)
    g['FE']=(g.Inter/g.M_input_in_background)/(g.n_trait_genes/g.N_background)
    m=read(GW/'tables/gwas_enrichment/sc2GWAS_all_results.csv.gz');m=m[m.method.eq('mannwhitney')].copy()
    verify_bh(g,'strict_p_value','FDR_all_testable','gene_set')
    verify_bh(m,'p_value','FDR_all_testable','gene_set')
    gs=read(GW/'tables/gene_set_summary.csv')
    # A: all 18 predefined gene sets, including empty MCs and both tissue unions.
    sums=gs[['gene_set','n_genes']].copy()
    sums['Catalog_q05']=sums.gene_set.map(g[g.FDR_all_testable.lt(.05)].groupby('gene_set').size()).fillna(0).astype(int)
    sums['MW_q05']=sums.gene_set.map(m[m.FDR_all_testable.lt(.05)].groupby('gene_set').size()).fillna(0).astype(int)
    fig=panel(F4,'A',8,6);ax=fig.add_axes([.48,.16,.32,.73]);yy=np.arange(len(sums));colors=[query_color(k) for k in sums.gene_set]
    ax.barh(yy,np.log10(1+sums.Catalog_q05),height=.67,color=colors)
    ax.set_yticks(yy,[label(k)+f' ({n})' for k,n in zip(sums.gene_set,sums.n_genes)],fontsize=10.5);ax.invert_yaxis();ax.tick_params(axis='y',length=0)
    for t,k in zip(ax.get_yticklabels(),sums.gene_set):t.set_color(query_color(k))
    ax.set_xlim(0,3.95);ax.set_xticks([0,1,2,3],['0','9','99','999']);ax.set_xlabel('Catalog trait labels\nq < 0.05 (log spacing)',fontsize=12);ax.spines['left'].set_visible(False)
    for y,n in zip(yy,sums.Catalog_q05):ax.text(np.log10(1+n)+.06,y,str(n),va='center',fontsize=10.5)
    other=fig.add_axes([.86,.16,.11,.73],sharey=ax);other.set_xlim(0,1);other.axis('off')
    for y,n in zip(yy,sums.MW_q05):other.text(.5,y,str(n),ha='center',va='center',fontsize=11,color=INK)
    fig.text(.915,.91,'MW\nstudies',ha='center',fontsize=11);fig.text(.49,.945,'Gene set (stable genes)',fontsize=12)
    a=save(fig,F4,'A','evidence_burden');csv(sums,F4,'A_gene_set_evidence_counts.csv')
    # B: representative exact reported labels spanning distinct biological domains.
    traits=['Height','Hemoglobin','Heel bone mineral density','Systolic blood pressure','HDL cholesterol','Fasting blood glucose','Estimated glomerular filtration rate (creatinine)','Cortical surface area','Free cholesterol levels in large HDL','Refractive error','Glaucoma','Diabetic retinopathy (PheCode 250.7)','IDP dMRI TBSS L1 External capsule L']
    groups=['Fibroblast__all','Fibroblast__qFibro','Fibroblast__eFibro','Fibroblast__iFibro','Fibroblast__Myfibro','Endothelial__all','Endothelial__ArtEC','Endothelial__CapEC','Endothelial__VenEC','Endothelial__LEC','Endothelial__EndoMT']
    display=g[g.trait.isin(traits)&g.gene_set.isin(groups)].copy();assert len(display)==len(traits)*len(groups)
    fig=panel(F4,'B',12,6);ax=fig.add_axes([.36,.25,.58,.64])
    for row in display.itertuples():
        x=groups.index(row.gene_set);y=traits.index(row.trait)
        if row.Inter<=0:continue
        color=plt.cm.viridis(min(-np.log10(max(row.FDR_all_testable,1e-16))/4,1));s=16+9*np.sqrt(row.Inter)
        ax.scatter(x,y,s=s,fc=color if row.FDR_all_testable<.05 else 'white',ec=color if row.FDR_all_testable<.05 else '#B9BEC3',lw=.8)
    labels={'Estimated glomerular filtration rate (creatinine)':'eGFR (creatinine)','IDP dMRI TBSS L1 External capsule L':'External capsule L (dMRI)','Diabetic retinopathy (PheCode 250.7)':'Diabetic retinopathy (250.7)'}
    ax.set_yticks(range(len(traits)),[labels.get(t,t) for t in traits],fontsize=11);ax.set_xticks(range(len(groups)),[label(k) for k in groups],rotation=52,ha='right',fontsize=11);ax.set_ylim(len(traits)-.5,-.7);ax.set_xlim(-.6,len(groups)-.4);ax.tick_params(length=0)
    for y in np.arange(.5,len(traits),1):ax.axhline(y,c='#F0F1F3',lw=.6,zorder=0)
    ax.axvline(4.5,c='#C8CDD1',lw=1)
    for t,k in zip(ax.get_xticklabels(),groups):t.set_color(query_color(k))
    for sp in ax.spines.values():sp.set_visible(False)
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(0,4),cmap='viridis'),cax=fig.add_axes([.42,.095,.26,.017]),orientation='horizontal');cb.set_label('−log10(all-testable q)',fontsize=11);cb.ax.tick_params(labelsize=10)
    fig.legend(handles=[Line2D([],[],ls='',marker='o',mfc=plt.cm.viridis(.6),mec='none',label='q < 0.05'),Line2D([],[],ls='',marker='o',mfc='white',mec='#B9BEC3',label='q ≥ 0.05')],loc='lower right',bbox_to_anchor=(.98,.015),frameon=False,fontsize=10)
    b=save(fig,F4,'B','trait_specificity');csv(display,F4,'B_Catalog_displayed_tests.csv')
    # C: source-level concentration; counts are not independent loci or replications.
    hits=g[g.gene_set.eq('Fibroblast__iFibro')&g.FDR_all_testable.lt(.05)]
    counts=hits.inter_genes.str.split(';').explode().value_counts().head(9).rename_axis('Gene').reset_index(name='N_significant_trait_labels')
    counts['Denominator_labels']=len(hits);counts['Fraction']=counts.N_significant_trait_labels/len(hits)
    fig=panel(F4,'C',8,5.2);ax=fig.add_axes([.18,.24,.72,.61]);ax.barh(range(len(counts)),counts.N_significant_trait_labels,color=[RED if n in ['FADS1','FADS2'] else '#D4A0A5' for n in counts.Gene],height=.68)
    ax.set_yticks(range(len(counts)),counts.Gene,fontsize=13);ax.invert_yaxis();ax.set_xlim(0,1900);ax.set_xlabel('Significant iFibro trait labels containing gene',fontsize=12);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
    for y,row in enumerate(counts.itertuples()):ax.text(row.N_significant_trait_labels+22,y,str(row.N_significant_trait_labels),fontsize=11,va='center')
    fig.text(.18,.925,'Fibroblast · iFibro',fontsize=15,color=RED)
    nf=int(hits.inter_genes.map(lambda z:'FADS2' in z.split(';')).sum());fig.text(.18,.09,f'FADS2 occurs in {nf:,} / {len(hits):,} significant labels',fontsize=13)
    c=save(fig,F4,'C','iFibro_gene_concentration');csv(counts,F4,'C_iFibro_gene_participation.csv');csv(hits,F4,'C_iFibro_all_significant_tests.csv')
    # D: all four significant eye-disease labels in the lineage-level Fibroblast set.
    eye=g[g.gene_set.eq('Fibroblast__all')&g.eye_disease&g.FDR_all_testable.lt(.05)].sort_values('FDR_all_testable')
    assert len(eye)==4
    genes=sorted(set(';'.join(eye[~eye.trait.eq('Refractive error')].inter_genes).split(';')))
    eye_matrix=np.array([[gene in row.inter_genes.split(';') for gene in genes] for row in eye.itertuples()],int)
    subgroups=['Fibroblast__qFibro','Fibroblast__eFibro','Fibroblast__iFibro','Fibroblast__Myfibro'];membership=[]
    for key in subgroups:
        members=set(source(GW/f'gene_sets/reference_raw_symbols/{key}.txt').read_text().split());membership.append([gene in members for gene in genes])
    matrix=np.vstack([eye_matrix,membership]);fig=panel(F4,'D',12,5.2);ax=fig.add_axes([.34,.27,.62,.53])
    ax.imshow(matrix,aspect='auto',cmap=matplotlib.colors.ListedColormap(['#F0F2F4',RED]),vmin=0,vmax=1,interpolation='none')
    eyenames={'Diabetic retinopathy (PheCode 250.7)':'Diabetic retinopathy','Lagophthalmos (PheCode 374.2)':'Lagophthalmos'}
    yl=[eyenames.get(t,t)+f' · q={qfmt(q)}' for t,q in zip(eye.trait,eye.FDR_all_testable)]+['qFibro','eFibro','iFibro','Myfibro']
    ax.set_yticks(range(len(matrix)),yl,fontsize=11.5);ax.set_xticks(range(len(genes)),genes,rotation=65,ha='right',fontsize=11);ax.tick_params(length=0)
    ax.axhline(3.5,c='white',lw=6)
    ax.set_xticks(np.arange(-.5,len(genes),1),minor=True);ax.set_yticks(np.arange(-.5,8,1),minor=True);ax.grid(which='minor',c='white',lw=1);ax.tick_params(which='minor',length=0)
    for sp in ax.spines.values():sp.set_visible(False)
    fig.text(.34,.91,'Fibroblast · eye-disease overlaps',fontsize=15,color=RED)
    fig.text(.34,.055,'Red = overlap / stable-gene membership',fontsize=12)
    d=save(fig,F4,'D','eye_gene_context');csv(pd.DataFrame(matrix,index=eye.trait.tolist()+subgroups,columns=genes).rename_axis('Row').reset_index(),F4,'D_eye_gene_context_matrix.csv');csv(eye,F4,'D_eye_disease_all_significant_tests.csv')
    # E: explicitly show the absence of q<.05 aging evidence under full correction.
    aging=g[g.gene_set.eq('Fibroblast__all')&g.aging_explicit].sort_values('FDR_all_testable').head(7).copy()
    fig=panel(F4,'E',8,5.2);ax=fig.add_axes([.59,.20,.35,.64]);yy=np.arange(len(aging))
    for y,row in zip(yy,aging.itertuples()):
        ax.plot([row.FDR,row.FDR_all_testable],[y,y],color='#B7BFC6',lw=1.4)
    ax.scatter(aging.FDR,yy,s=45,fc='white',ec=GREY,label='Reference pipeline');ax.scatter(aging.FDR_all_testable,yy,s=48,c=RED,label='All-testable')
    names={'Frailty (Factor 3 - Multimorbidity)':'Frailty · multimorbidity','Telomere length (principal component 1)':'Telomere length · PC1','Longevity (age >99th survival percentile)':'Longevity · >99th percentile','Longevity (age >90th survival percentile)':'Longevity · >90th percentile'}
    ax.set_yticks(yy,[names.get(t,t) for t in aging.trait],fontsize=11);ax.invert_yaxis();ax.set_xscale('log');ax.set_xlim(.01,1);ax.set_xticks([.01,.05,.1,.5,1],['.01','.05','.1','.5','1']);ax.axvline(.05,c='#79828A',ls='--',lw=1);ax.set_xlabel('BH-adjusted q',fontsize=12);ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
    fig.text(.12,.91,'Fibroblast · explicit aging traits',fontsize=15,color=RED)
    fig.legend(*ax.get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.53,.015),frameon=False,ncol=2,fontsize=10.5)
    e=save(fig,F4,'E','aging_evidence_scope');csv(aging,F4,'E_explicit_aging_displayed_tests.csv')
    # F: display every MW discovery at q<.05; recompute only to verify originals.
    mw=m[m.FDR_all_testable.lt(.05)].copy();mw['lineage_order']=mw.gene_set.str.startswith('Endothelial').astype(int);mw=mw.sort_values(['lineage_order','FDR_all_testable']).drop(columns='lineage_order');assert len(mw)==3
    fig=panel(F4,'F',12,5.2);rows=[]
    for col,row in enumerate(mw.itertuples()):
        raw=read(GW/f'data/magma/{row.GWAS_ID}.genes.out.gz',sep=r'\s+')
        raw.GENE=raw.GENE.astype(str).str.strip().str.upper();raw=raw[np.isfinite(raw.ZSTAT)&np.isfinite(raw.P)&raw.P.between(0,1)].copy()
        query=set(source(GW/f'gene_sets/reference_raw_symbols/{row.gene_set}.txt').read_text().split());inside=raw.GENE.isin(query);zin=raw.loc[inside,'ZSTAT'].to_numpy();zout=raw.loc[~inside,'ZSTAT'].to_numpy()
        u,p=mannwhitneyu(zin,zout,alternative='greater',method='auto');assert np.isclose(p,row.p_value,rtol=1e-9,atol=1e-15);assert len(zin)==row.n_measured_rows;assert np.isclose(np.median(zin),row.median_z_in) and np.isclose(np.median(zout),row.median_z_bg)
        CHECKS[row.GWAS_ID+'_MW_original_P_verified']=True
        ax=fig.add_axes([.08+col*.31,.20,.23,.52]);parts=ax.violinplot([zout,zin],positions=[0,1],showmedians=True,showextrema=False,widths=.72)
        for body,color in zip(parts['bodies'],[GREY,PALETTE[row.gene_set.split('__')[0]]]):body.set_facecolor(color);body.set_edgecolor('white');body.set_alpha(.8)
        parts['cmedians'].set_color('black');ax.set_xticks([0,1],['Other genes','Stable genes'],rotation=25,ha='right',fontsize=11);ax.set_ylabel('Gene ZSTAT' if col==0 else '',fontsize=12);ax.set_ylim(-3.5,6);ax.tick_params(labelsize=10)
        heading='\n'.join(textwrap.wrap(row.trait,30));fig.text(.195+col*.31,.91,heading,ha='center',va='top',fontsize=12,weight='bold')
        ax.text(.5,1.03,label(row.gene_set)+f'\nq={qfmt(row.FDR_all_testable)}; n={len(zin)}',ha='center',va='bottom',transform=ax.transAxes,fontsize=10.5,color=PALETTE[row.gene_set.split('__')[0]])
        raw['Group']=np.where(inside,'Stable genes','Other genes');raw['gene_set']=row.gene_set;raw['GWAS_ID']=row.GWAS_ID;rows.append(raw[['GWAS_ID','gene_set','GENE','ZSTAT','P','Group']])
    f=save(fig,F4,'F','scored_GWAS_distributions');csv(mw,F4,'F_scored_GWAS_all_q05_tests.csv');csv(pd.concat(rows),F4,'F_gene_ZSTAT_displayed_distributions.csv')
    compose(F4,[(a,0,0,8,6),(b,8.2,0,12,6),(c,0,6.2,8,5.2),(d,8.2,6.2,12,5.2),(e,0,11.6,8,5.2),(f,8.2,11.6,12,5.2)],20.2,16.8)
    CHECKS['Catalog_total_rows']=len(g);CHECKS['Catalog_aging_strict_q05']=int(g[g.aging_explicit].FDR_all_testable.lt(.05).sum());CHECKS['iFibro_FADS2_fraction']=nf/len(hits)
    return dict(Catalog_significant_gene_sets=sums[sums.Catalog_q05.gt(0)].to_dict('records'),iFibro_significant_labels=len(hits),iFibro_FADS2_labels=nf,MW_q05_total=len(mw),aging_explicit_q05=CHECKS['Catalog_aging_strict_q05'])

def fig5():
    # Fig5 is now exclusively the drug_response delivery, with larger regular text.
    import render_fig5_response_main
    return render_fig5_response_main.main()


def documentation(find4,find5):
    caption4='''Fig4 | Genetic-trait context of stable stromal gene sets.

A: All 18 prespecified gene sets. Labels in parentheses are unique stable genes. Catalog bars count exact reported trait labels with saved all-testable BH q<0.05; the separate MW column counts studies, not trait labels. Bar positions are log10(1+count). MCs has zero input genes. Counts do not represent independent diseases, loci, or replication events.
B: Thirteen representative exact reported labels spanning anthropometric, hematologic, cardiometabolic, skeletal, eye and brain-imaging phenotypes, across both lineages and their subtypes. Filled dots: q<0.05; hollow: non-significant comparisons with positive overlap. Area=16+9*sqrt(overlap); color=-log10(q), capped at 4. Zero overlaps are omitted. Labels are shortened only for display; source CSV retains exact names. These labels were chosen for interpretable biological coverage, not a new statistical family. All-testable q is retained from the full source comparisons.
C: Gene participation within every significant iFibro Catalog label. A label can contribute to multiple genes, and shared/locus-linked annotations must not be counted as independent support. This is descriptive overlap accounting, not fine mapping or a causal gene assignment.
D: All four q<0.05 eye-disease labels for the global Fibroblast set, plus membership in the four stable Fibroblast subtype gene sets. Columns are the complete union of genes for Glaucoma, Diabetic retinopathy (250.7), and Lagophthalmos (374.2). The much larger Refractive error set is shown only on those columns; its full 55-gene overlap is in D_eye_disease_all_significant_tests.csv. Red means membership. These four associations use global Fibroblast genes, not eye-specific celltype signatures.
E: Seven strongest all-testable explicit-aging comparisons for global Fibroblast. The source reference-pipeline q uses positive-overlap filtering/full query size; all-testable q uses background-restricted inputs and all testable labels including zero overlaps. These scopes differ in both input/background handling and BH family. No explicit-aging comparison across any input set survives all-testable q<0.05; reference q values must not be substituted for that conclusion.
F: All three scored sc2GWAS MW discoveries at saved q<0.05. Full valid gene-row ZSTAT distributions are shown for input versus other genes, preserving the original raw uppercase input symbols (rather than later alias-remapped gene-set files), one-sided greater test and per-input-set 784-study BH family. Axes show -3.5 to 6 for readability, without changing the tests. Every original P value, median and input row count is verified from the saved full gene tables. These studies are not evidence of aging-specificity or eye-specific disease effects just because a query has an eye celltype name.

Sources: saved GWAS Catalog release 2026-12-08, HGNC-approved positional SNP-mapped genes with SNP P≤5e-8; Catalog full annotation background N=29,863. Hypergeometric all-testable P/q values are used unchanged. Positional mapped genes are annotations, not experimentally established causal targets. q families remain separate for each gene set and data source; related traits and nested gene sets are dependent. sc2GWAS full scored studies are a different source and analysis unit and are never pooled with Catalog counts. No GENEasso truncated list is used for a full-distribution MW analysis.
'''
    for dest,caption,findings in [(F4,caption4,find4)]:
        (dest/'figure_caption.md').write_text(caption)
        dump(dest/'selected_findings.json',findings)
        pd.DataFrame([i for i in INDEX if i['panel'].startswith(dest.name)]).to_csv(dest/'panel_index.csv',index=False)
        (dest/'README.md').write_text(f'# {dest.name}\n\nMain files: `{dest.name}.pdf` (vector) and `{dest.name}.png` (300 dpi). Independent panel files: `panels/`. Displayed statistics and exact memberships: `source_data/`. See `figure_caption.md` for selection rules and interpretation.\n\nRebuild: `MPLCONFIGDIR=/tmp/main-f45-mpl OPENBLAS_NUM_THREADS=1 <external-project>/miniconda3/bin/python {Path(__file__).resolve()}`\n\nOnly figure delivery directories are written. Upstream GWAS/Drug analysis files are read-only. All saved P/q values and robustness thresholds are preserved.\n')


def main():
    protected={str(p):sha(p) for name in ['Fig1','Fig2','Fig3'] for p in (OUT/name).rglob('*') if p.is_file()}
    find4=fig4();find5=fig5();documentation(find4,find5)
    assert not any(value for key,value in CHECKS.items() if key.endswith('_text_bounds')),'Text outside panel canvas'
    assert all(sha(p)==h for p,h in protected.items()),'Existing main figure changed'
    assert all(sha(p)==h for p,h in SOURCES.items()),'Scientific input changed'
    for dest in [F4]:
        dump(dest/'input_provenance.json',SOURCES)
        dump(dest/'validation.json',dict(status='passed',checks=CHECKS,existing_main_figure_files_unchanged=len(protected),upstream_source_hashes_verified=len(SOURCES),code_sha256=sha(__file__)))
        files=sorted(p for p in dest.rglob('*') if p.is_file() and p.name!='output_manifest.csv')
        pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in files]).to_csv(dest/'output_manifest.csv',index=False)
    print(json.dumps(dict(status='rendered',Fig4=find4,Fig5=find5,text_overflow={k:v for k,v in CHECKS.items() if k.endswith('_text_bounds') and v}),indent=2,default=str),flush=True)

if __name__=='__main__':main()
