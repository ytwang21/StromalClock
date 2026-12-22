#!/usr/bin/env python3
"""Rebuild Fig4 from the completed 2026-12-18 GWAS results; upstream files read only."""
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp/fig4-updated-mpl')
from pathlib import Path
import sys, json, hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
from matplotlib.text import Text
from scipy.stats import mannwhitneyu
import pymupdf as fitz

HOME = Path(__file__).resolve().parents[1]
GW = HOME.parent/'F5_durg_gwas/GWAS'
OUT = HOME/'Main_Fig/Fig4'
RED, BLUE, GREY = '#B84C55', '#337CB5', '#CBD0D5'
Q_THRESHOLD = .25
FONT_SCALE = 2.0
BODY_PT, TITLE_PT, LETTER_PT = 36, 40, 62
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':16,'pdf.fonttype':42,
    'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,
    'axes.linewidth':.8,'figure.facecolor':'white','savefig.facecolor':'white',
    'axes.labelsize':17,'xtick.labelsize':15,'ytick.labelsize':15})
SOURCES, CHECKS, INDEX, GENERATED = {}, {}, [], set()
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def track(p):
    p=Path(p); SOURCES[str(p)]=sha(p); return p
def read(p, **kwargs): return pd.read_csv(track(p), **kwargs)
def dump(p, value):
    Path(p).write_text(json.dumps(value, indent=2, ensure_ascii=False, default=str)+'\n')
    GENERATED.add(Path(p))
def csv(d, name):
    p=OUT/'source_data'/name; d.to_csv(p,index=False); GENERATED.add(p)
def col(k): return RED if k.startswith('Fibroblast') else BLUE
def name(k):
    lin,sub=k.split('__'); return lin if sub=='all' else sub
def qstr(q): return f'{q:.3f}' if q>=.001 else f'{q:.1e}'
def panel(letter,w,h):
    fig=plt.figure(figsize=(w,h))
    fig.text(.012,.987,letter,fontsize=31,fontweight='bold',va='top')
    return fig
def save(fig,letter,slug):
    # One body-text size across panels; figure titles and panel letters have clear hierarchy.
    fig.canvas.draw()
    font_audit=[]
    for t in fig.findobj(match=Text):
        previous=t.get_fontsize()
        is_letter=t in fig.texts and t.get_text()==letter
        is_title=t in fig.texts and previous>=19 and not is_letter
        t.set_fontsize(LETTER_PT if is_letter else TITLE_PT if is_title else BODY_PT)
        if t.get_text().strip():font_audit.append(dict(text=t.get_text(),before_pt=previous,after_pt=t.get_fontsize()))
    CHECKS[letter+'_font_policy_pt']={'body':BODY_PT,'title':TITLE_PT,'panel_letter':LETTER_PT}
    csv(pd.DataFrame(font_audit),letter+'_font_sizes.csv')
    fig.canvas.draw(); renderer=fig.canvas.get_renderer(); bad=[]
    ignored=set()
    for ax in fig.axes:
        for axis,limits in [(ax.xaxis,ax.get_xlim()),(ax.yaxis,ax.get_ylim())]:
            lo,hi=sorted(limits)
            for t in axis.get_major_ticks():
                if not lo<=t.get_loc()<=hi: ignored.update([id(t.label1),id(t.label2)])
    for t in fig.findobj(match=Text):
        if not t.get_visible() or not t.get_text().strip() or id(t) in ignored: continue
        b=t.get_window_extent(renderer)
        if b.x0 < -2 or b.y0 < -2 or b.x1 > fig.bbox.width+2 or b.y1 > fig.bbox.height+2:
            bad.append(t.get_text())
    CHECKS[letter+'_text_outside_canvas']=bad
    assert not bad, (letter,bad)
    stem=OUT/'panels'/f'Fig4{letter}_{slug}'
    for suffix in ['.pdf','.png']:
        dest=stem.with_suffix(suffix); fig.savefig(dest,dpi=300); GENERATED.add(dest)
    INDEX.append(dict(panel=letter,path=str(stem),width_inches=fig.get_figwidth(),height_inches=fig.get_figheight()))
    plt.close(fig); return stem
def bh_check(d,pcol,qcol,groups):
    for _,z in d.groupby(groups,sort=False):
        z=z[z[pcol].notna()]; n=len(z)
        if n==0: continue
        p=z[pcol].to_numpy(); ix=np.argsort(p); q=np.empty(n)
        q[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*n/np.arange(1,n+1))[::-1])[::-1])
        np.testing.assert_allclose(q,z[qcol],rtol=2e-9,atol=2e-12)

def main():
    for d in [OUT/'panels',OUT/'source_data']: d.mkdir(parents=True,exist_ok=True)
    old_manifest=pd.read_csv(OUT/'output_manifest.csv') if (OUT/'output_manifest.csv').exists() else pd.DataFrame()
    upstream=read(GW/'tables/gwas_enrichment/all_results.csv.gz',low_memory=False)
    bh_check(upstream,'p_value','FDR',['gene_set','method'])
    CHECKS['saved_full_score_BH_verified']=True
    assert upstream.GWAS_ID.nunique()==830
    h=upstream[upstream.method.eq('hypergeom')].copy()
    m=upstream[upstream.method.eq('mannwhitney')].copy()
    keys=upstream.gene_set.drop_duplicates().tolist()
    # Order gene sets exactly as the analysis report, with both lineage blocks.
    keys=[f'Fibroblast__{s}' for s in ['all','qFibro','eFibro','iFibro','Myfibro','Myfibro_FMN1_eye','Myfibro_ARAP2_brain']]+[f'Endothelial__{s}' for s in ['all','ArtEC','CapEC','VenEC','LEC','EndoMT','MCs','VenEC_DKK3_eye','ArtEC_ABCB1_brain']]
    sets={k:set(track(GW/'gene_sets'/f'{k}.txt').read_text().split()) for k in keys}
    qc=read(GW/'audit/gwas_enrichment_input_qc.csv')
    manifest=read(GW/'tables/gwas_enrichment/scored_trait_manifest.csv')
    profiles={}
    def profile(gid):
        if gid not in profiles:
            r=qc[qc.GWAS_ID.eq(gid)].iloc[0]
            p=track(r.path)
            assert sha(p)==r.sha256
            z=pd.read_csv(p,sep=r'\s+',comment='#',dtype={'GENE':str})
            if r.source=='MAGMA_Files_Public':
                hg=read(GW/'inputs/hgnc_complete_set.tsv',sep='\t',dtype=str,low_memory=False)
                hg=hg[hg.status.eq('Approved')&hg.entrez_id.notna()]
                hg=hg[~hg.entrez_id.duplicated(keep=False)]
                mp=dict(zip(hg.entrez_id,hg.symbol.str.upper()))
                raw=z.GENE.str.strip(); z.GENE=raw.map(mp).fillna('ENTREZ:'+raw)
            else: z.GENE=z.GENE.str.strip().str.upper()
            profiles[gid]=z
        return profiles[gid]
    def result(gid,k,method='mannwhitney'):
        d=m if method=='mannwhitney' else h
        return d[d.GWAS_ID.eq(gid)&d.gene_set.eq(k)].iloc[0]

    # A: saved evidence across every predefined gene set; count datasets, not independent traits.
    summary=pd.DataFrame({'gene_set':keys,'n_genes':[len(sets[k]) for k in keys]})
    for method,d in [('HG',h),('MW',m)]:
        summary[f'{method}_q25']=summary.gene_set.map(d[d.FDR.le(Q_THRESHOLD)].groupby('gene_set').size()).fillna(0).astype(int)
    summary['displayed_in_A']=summary[['HG_q25','MW_q25']].sum(axis=1).gt(0)
    shown=summary[summary.displayed_in_A].reset_index(drop=True)
    shown_keys=shown.gene_set.tolist()
    CHECKS['A_displayed_rows']=len(shown)
    CHECKS['A_omitted_zero_count_sets']=summary.loc[~summary.displayed_in_A,'gene_set'].tolist()
    fig=panel('A',12,12)
    for lineage,bottom,height,heading_y in [('Fibroblast',.60,.22,.855),('Endothelial',.17,.32,.515)]:
        group=shown[shown.gene_set.str.startswith(lineage+'__')].reset_index(drop=True)
        groupkeys=group.gene_set.tolist();y=np.arange(len(group))
        for j,method in enumerate(['HG','MW']):
            ax=fig.add_axes([.52+j*.24,bottom,.19,height])
            ax.barh(y,group[f'{method}_q25'],height=.68,color=col(groupkeys[0]))
            ax.set_ylim(len(group)-.3,-.7); ax.set_xlim(0,310 if method=='HG' else 205)
            ax.set_xticks([0,300] if method=='HG' else [0,200])
            ax.get_xticklabels()[0].set_ha('left');ax.get_xticklabels()[-1].set_ha('right')
            ax.set_yticks(y,[name(k)+f' ({len(sets[k])})' for k in groupkeys] if j==0 else ['']*len(group),fontsize=18)
            ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
            for tick,k in zip(ax.get_yticklabels(),groupkeys):tick.set_color(col(k))
            for i,row in group.iterrows():
                ax.text(row[f'{method}_q25']+4,i,str(row[f'{method}_q25']),va='center',fontsize=18)
            if lineage=='Fibroblast':ax.set_title('Enriched\ncount' if j==0 else 'Score-test\ncount',fontsize=18,pad=20)
        fig.text(.045,heading_y,lineage,color=RED if lineage=='Fibroblast' else BLUE,fontsize=20)
    fig.text(.50,.065,'GWAS dataset count (q ≤ 0.25)',ha='center',fontsize=18)
    fig.text(.13,.95,'830 datasets · 378 reported traits',fontsize=20)
    a=save(fig,'A','evidence_burden');csv(summary,'A_gene_set_evidence_counts.csv')
    csv(shown,'A_displayed_gene_set_evidence_counts.csv')

    # B: matched trait landscape, across unfiltered source-specific BH families.
    ids=['PUB_Pardinas2018.SCZ','PUB_Vuckovic2020.hct','PUB_Vuckovic2020.hgb','PUB_Vuckovic2020.ret','PUB_Vuckovic2020.hlr','PUB_Vuckovic2020.hlr_p','PUB_Vuckovic2020.eo','PUB_Vuckovic2020.mcv','PUB_Vuckovic2020.rbc','PUB_Yengo2018.Height','SC_G_662','SC_G_704']
    labels=['Schizophrenia¹','Hematocrit¹','Hemoglobin¹','Reticulocyte count¹','HLR count¹','HLR percentage¹','Eosinophil count¹','MCV¹','Red blood cell count¹','Height¹','Risk taking','Baldness']
    groups=[k for k in keys[:5]+keys[7:13] if k in shown_keys]
    CHECKS['B_displayed_gene_sets']=groups
    CHECKS['B_excludes_A_zero_count_sets']=all(k in shown_keys for k in groups)
    display=h[h.GWAS_ID.isin(ids)&h.gene_set.isin(groups)].merge(m[['gene_set','GWAS_ID','FDR']],on=['gene_set','GWAS_ID'],suffixes=('_HG','_MW'))
    fig=panel('B',18,12);ax=fig.add_axes([.32,.32,.65,.56])
    for row in display.itertuples():
        x=groups.index(row.gene_set); y=ids.index(row.GWAS_ID)
        if row.FDR_HG<=Q_THRESHOLD:
            ax.scatter(x,y,s=4*(34+11*np.sqrt(row.Inter)),fc=col(row.gene_set),ec=col(row.gene_set),lw=1.4)
        if row.FDR_MW<=Q_THRESHOLD:
            ax.text(x+.32,y-.17,'*',fontsize=21,ha='center',va='center',color='black')
    ax.set_xticks(range(len(groups)),[name(k) for k in groups],rotation=48,ha='right',fontsize=15)
    ax.set_yticks(range(len(ids)),labels,fontsize=18);ax.set_ylim(11.6,-.7);ax.set_xlim(-.6,len(groups)-.35);ax.tick_params(length=0)
    for tick,k in zip(ax.get_xticklabels(),groups):tick.set_color(col(k))
    for y in np.arange(.5,12,1):ax.axhline(y,color='#E9EDF0',lw=.8,zorder=0)
    ax.axvline(sum(k.startswith('Fibroblast') for k in groups)-.5,color='#AAB2BA',lw=1)
    for sp in ax.spines.values():sp.set_visible(False)
    handles=[Line2D([],[],ls='',marker='o',markersize=12,mfc=RED,mec=RED,label='Gene overlap q ≤ 0.25'),Line2D([],[],ls='',marker='*',markersize=14,color='black',label='Gene scores q ≤ 0.25')]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.64,.005),ncol=2,frameon=False,fontsize=18)
    fig.text(.32,.94,'Fibroblast',color=RED,fontsize=20);fig.text(.66,.94,'Endothelial',color=BLUE,fontsize=20)
    fig.text(.025,.025,'¹ Public\nMAGMA',fontsize=18)
    fig.text(.32,.080,'Circle area: overlapping GWAS-hit genes',fontsize=18)
    b=save(fig,'B','trait_landscape');csv(display,'B_displayed_full_score_tests.csv')
    coverage=qc[qc.GWAS_ID.isin(ids)][['GWAS_ID','source','n_rows','min_gene_p','max_gene_p']]
    coverage=coverage.copy()
    coverage['min_gene_p']=coverage.GWAS_ID.map(lambda gid:profile(gid).P.min())
    coverage['max_gene_p']=coverage.GWAS_ID.map(lambda gid:profile(gid).P.max())
    assert coverage.n_rows.ge(10000).all() and coverage.max_gene_p.gt(.05).all()
    CHECKS['B_all_selected_GWAS_have_broad_provided_gene_coverage']=True
    csv(coverage,'B_selected_GWAS_coverage.csv')

    # C: shared blood-trait signals; original P values, no logarithmic transform.
    bloodids=['PUB_Vuckovic2020.hct','PUB_Vuckovic2020.hgb','PUB_Vuckovic2020.ret']; matched={}
    for gid in bloodids:
        z=profile(gid); z=z[z.GENE.isin(sets['Fibroblast__all'])].copy()
        z=z.sort_values('P').drop_duplicates('GENE').set_index('GENE')
        matched[gid]=z
    shared=set.intersection(*[set(z.index[(z.P<.05)&(z.ZSTAT.abs()>1.5)]) for z in matched.values()])
    wide=pd.DataFrame({gid:z.P for gid,z in matched.items()}).loc[sorted(shared)]
    wide['worst_P']=wide.max(axis=1);wide=wide.sort_values(['worst_P']).head(18)
    CHECKS['shared_blood_trait_stable_genes']=len(shared)
    CHECKS['C_uses_original_gene_P_without_logarithm']=True
    CHECKS['selected_trait_examples_exclude_sleep_and_circadian']=not any(token in text.lower() for text in labels for token in ['chronotype','morning','sleep','circadian'])
    fig=panel('C',15,15);ax=fig.add_axes([.18,.19,.56,.68])
    cmap=LinearSegmentedColormap.from_list('fibro_signal',['#702431',RED,'#E3B9BD','#FFFFFF'])
    bounds=[0,1e-15,1e-12,1e-10,1e-8,1e-6,.05]
    norm=BoundaryNorm(bounds,cmap.N)
    values=wide[bloodids].to_numpy()
    im=ax.imshow(values,aspect='auto',norm=norm,cmap=cmap,interpolation='none')
    for iy in range(len(wide)):
        for ix in range(3):
            val=values[iy,ix]
            ax.text(ix,iy,f'{val:.1e}',ha='center',va='center',fontsize=10.5,color='white' if val<1e-10 else '#30252A')
    ax.set_yticks(range(18),wide.index,fontsize=18);ax.set_xticks(range(3),['Hematocrit','Hemoglobin','Retic.\ncount'],fontsize=18)
    for tick in ax.get_xticklabels():tick.set_rotation(25);tick.set_ha('right')
    ax.tick_params(length=0);ax.set_xticks(np.arange(-.5,3),minor=True);ax.set_yticks(np.arange(-.5,18),minor=True);ax.grid(which='minor',color='white',lw=1);ax.tick_params(which='minor',length=0)
    for sp in ax.spines.values():sp.set_visible(False)
    cb=fig.colorbar(im,cax=fig.add_axes([.78,.29,.023,.43]),ticks=bounds,spacing='uniform')
    cb.ax.set_yticklabels(['0','1e−15','1e−12','1e−10','1e−8','1e−6','.05'])
    cb.set_label('Gene P value',fontsize=16,labelpad=24)
    fig.text(.16,.94,f'Fibroblast · {len(shared)} shared GWAS-hit genes',color=RED,fontsize=19)
    c=save(fig,'C','shared_blood_gene_signals');csv(wide.rename_axis('Gene').reset_index(),'C_shared_genes_displayed.csv')
    csv(pd.DataFrame({gid:z.P for gid,z in matched.items()}).loc[sorted(shared)].rename_axis('Gene').reset_index(),'C_all_shared_genes.csv')

    # D: matched global-gene-set MW effect sizes, not a formal between-lineage test.
    effectids=ids[:6]+['PUB_Vuckovic2020.mcv','PUB_Yengo2018.Height']
    effectlabels=labels[:6]+['MCV¹','Height¹']
    effects=m[m.GWAS_ID.isin(effectids)&m.gene_set.isin(['Fibroblast__all','Endothelial__all'])].copy()
    effects=effects[effects.FDR.le(Q_THRESHOLD)].copy()
    effects['probability_superiority']=effects.statistic/(effects.n_measured_rows*effects.n_background_rows)
    assert effects.probability_superiority.between(0,1).all()
    fig=panel('D',15,15);ax=fig.add_axes([.39,.26,.40,.59])
    for row in effects.itertuples():
        y=effectids.index(row.GWAS_ID)
        ax.scatter(row.probability_superiority,y,s=260,facecolor=col(row.gene_set),edgecolor=col(row.gene_set),linewidth=1.7)
        ax.text(1.05,y,qstr(row.FDR),transform=ax.get_yaxis_transform(),va='center',ha='left',fontsize=14,color=col(row.gene_set),clip_on=False)
    ax.axvline(.5,ls='--',color='#929DA6',lw=1);ax.set_yticks(range(8),effectlabels,fontsize=17)
    ax.set_ylim(7.7,-.7);ax.set_xlim(.49,.56);ax.set_xticks([.50,.52,.54,.56]);ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
    ax.set_xlabel('P(Zstable > Zother)\nGene-score comparison',fontsize=17,labelpad=13)
    fig.text(.15,.94,'Selected trait associations',fontsize=19)
    fig.text(.81,.89,'q value',fontsize=16)
    fig.text(.39,.035,'Fibroblast · q ≤ 0.25',color=RED,fontsize=14)
    d=save(fig,'D','lineage_score_effects');csv(effects,'D_MW_lineage_effects.csv')

    # E: retain the three representative non-global examples; apply the same q cutoff.
    discoveries=[('Fibroblast__Myfibro_FMN1_eye','SC_G_294','Gestation / fetal-\ngrowth disorders'),('Fibroblast__Myfibro','SC_G_662','Risk taking'),('Endothelial__VenEC','SC_G_704','Baldness')]
    fig=panel('E',15,11);raw=[]
    for j,(k,gid,title) in enumerate(discoveries):
        z=profile(gid); mask=z.GENE.isin(sets[k]); a0=z.loc[mask,'ZSTAT'].to_numpy();a1=z.loc[~mask,'ZSTAT'].to_numpy();r=result(gid,k)
        assert r.FDR<=Q_THRESHOLD
        check=mannwhitneyu(a0,a1,alternative='greater',method='auto')
        np.testing.assert_allclose(check.pvalue,r.p_value,rtol=1e-8)
        assert len(a0)==r.n_measured_rows and len(a1)==r.n_background_rows
        CHECKS[f'{gid}_{k}_MW_raw_P_verified']=True
        ax=fig.add_axes([.10+j*.305,.25,.235,.46])
        vp=ax.violinplot([a0,a1],positions=[0,1],widths=.77,showextrema=False,showmedians=True,points=160)
        for body,cc in zip(vp['bodies'],[col(k),GREY]):body.set_facecolor(cc);body.set_alpha(.72);body.set_edgecolor(cc)
        vp['cmedians'].set_color('#303943');vp['cmedians'].set_linewidth(2)
        ax.set_xticks([0,1],['Stable','Other'],fontsize=14)
        ax.text(.5,-.23,f'n = {len(a0)} / {len(a1):,}',ha='center',transform=ax.transAxes,fontsize=14)
        ax.set_xlim(-.55,1.55);ax.set_ylim(min(z.ZSTAT.min()-.2,-3),z.ZSTAT.max()+.3)
        ax.set_ylabel('Gene association ZSTAT' if j==0 else '',fontsize=17)
        ax.set_title(title,fontsize=16,pad=55)
        ax.text(.5,1.025,'q = '+qstr(r.FDR),ha='center',transform=ax.transAxes,fontsize=15)
        fig.text(.10+j*.305+.235/2,.945,k.split('__')[1],color=col(k),fontsize=17,va='top',ha='center')
        for group,v in [('Stable',z.loc[mask]),('Other',z.loc[~mask])]:
            zz=v[['GENE','P','ZSTAT']].copy();zz['group']=group;zz['gene_set']=k;zz['GWAS_ID']=gid;raw.append(zz)
    e=save(fig,'E','subtype_specific_score_distributions');csv(pd.concat(raw),'E_displayed_gene_statistics.csv')
    csv(pd.DataFrame([result(gid,k) for k,gid,_ in discoveries]),'E_displayed_MW_tests.csv')

    # F: one saved reference-HG q definition, with the same q<=.25 selection throughout.
    cat=read(GW/'tables/expanded_traits/GWASCatalog/by_gene_set/Fibroblast__all/hypergeom_all.csv.gz')
    bh_check(cat,'p_value','FDR',['gene_set']);bh_check(cat,'strict_p_value','FDR_all_testable',['gene_set'])
    aging=cat[cat.aging_explicit&cat.FDR.le(Q_THRESHOLD)].sort_values(['FDR','trait']).head(7).copy()
    short={'Biological age (BioAge)':'Biological age (BioAge)','Hospital frailty risk score':'Hospital frailty risk score','Frailty (Factor 3 - Multimorbidity)':'Frailty · multimorbidity','Telomere length (principal component 1)':'Telomere length · PC1','Longevity (age >90th survival percentile)':'Longevity · >90th percentile','Longevity (age >99th survival percentile)':'Longevity · >99th percentile','Parental lifespan':'Parental lifespan'}
    fig=panel('F',15,11);ax=fig.add_axes([.55,.23,.34,.60])
    for y,row in enumerate(aging.itertuples()):
        ax.hlines(y,0,row.FDR,color=RED,lw=3,alpha=.45)
        ax.scatter(row.FDR,y,s=240,fc=RED,ec=RED,zorder=3)
        ax.text(row.FDR+.008,y,qstr(row.FDR),va='center',fontsize=14,color=RED)
    ax.set_yticks(range(7),[short.get(t,t) for t in aging.trait],fontsize=16)
    ax.set_ylim(6.6,-.6);ax.set_xlim(0,.26);ax.set_xticks([0,.10,.20,.25],['0','.10','.20','.25'])
    ax.axvline(Q_THRESHOLD,color='#BCC3C9',ls=':',lw=1)
    ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False);ax.set_xlabel('BH-adjusted q',fontsize=17)
    fig.text(.14,.94,'Direct aging phenotypes · GWAS Catalog',fontsize=19)
    fig.text(.14,.09,'Fibroblast · q ≤ 0.25',color=RED,fontsize=16)
    f=save(fig,'F','direct_aging_evidence');csv(aging,'F_Catalog_aging_displayed_tests.csv')

    # Compose at native panel dimensions, retaining vector paths and fonts.
    placements=[(a,0,0,12,12),(b,12,0,18,12),(c,0,12,15,15),(d,15,12,15,15),(e,0,27,15,11),(f,15,27,15,11)]
    doc=fitz.open();page=doc.new_page(width=30*72,height=38*72);layout=[]
    for stem,x,y,w,hh in placements:
        box=fitz.Rect(x*72,y*72,(x+w)*72,(y+hh)*72)
        with fitz.open(stem.with_suffix('.pdf')) as src:page.show_pdf_page(box,src,0)
        layout.append(dict(panel_file=str(stem),box_pt=list(box)))
    dest=OUT/'Fig4.pdf';doc.save(dest,garbage=4,deflate=True);doc.close();GENERATED.add(dest)
    with fitz.open(dest) as doc:
        page=doc[0];pix=page.get_pixmap(dpi=300,alpha=False);pix.save(OUT/'Fig4.png')
        page.get_pixmap(matrix=fitz.Matrix(1800/page.rect.width,1800/page.rect.width),alpha=False).save('/tmp/fig4_new_gwas_review/Fig4_preview.png')
        CHECKS['composite_text_contains_all_panels']=all(k in page.get_text() for k in ['A','B','C','D','E','F'])
        CHECKS['main_pdf_page_size_inches']=[page.rect.width/72,page.rect.height/72]
    GENERATED.add(OUT/'Fig4.png')
    dump(OUT/'Fig4_layout.json',dict(width_inches=30,height_inches=38,panels=layout))
    p=OUT/'panel_index.csv';pd.DataFrame(INDEX).to_csv(p,index=False);GENERATED.add(p)
    caption='''Figure 4. Genetic associations of stable stromal aging signatures.
(A) Separate Fibroblast and Endothelial subplots show numbers of GWAS datasets associated with each stable-gene set at q ≤ 0.25. Enriched count denotes datasets passing the gene-overlap enrichment test; score-test count denotes datasets passing the gene-score comparison. Both plotted values are numbers of datasets, not numbers of shared genes or numerical gene scores. Sets with zero qualifying datasets in both tests are omitted. Such zero counts mean no test passes q ≤ 0.25; they do not establish that there are no overlapping genes. Gene overlap tests whether stable aging genes overlap trait-associated genes more than expected by chance (hypergeometric test). Gene scores compares the provided GWAS gene-association scores of stable genes against other genes (one-sided Mann–Whitney test). The latter is a score-distribution test, not a gene-set intersection test. Parentheses give unique input-gene counts. The complete screen covers 784 sc2GWAS and 46 public MAGMA datasets, with 378 reported trait labels. Counts are datasets, not independent traits or replications; the complete-screen overview is retained while selected examples exclude sleep and circadian phenotypes.
(B) Representative trait associations, emphasizing newly added public blood-cell GWAS. Columns for gene sets with zero qualifying datasets in both tests across the full screen are removed, matching A. Filled circles indicate gene-overlap q ≤ 0.25; circle area scales with overlapping trait-associated genes. Asterisks indicate gene-score q ≤ 0.25. Blank entries have no qualifying overlap result; a score-test asterisk can appear without an overlap circle. Superscript 1 identifies public MAGMA datasets. HLR denotes high-light-scatter reticulocytes; MCV denotes mean corpuscular volume. Labels use full lineage names for global signatures and unprefixed subtype/celltype identifiers.
(C) Shared Fibroblast stable-gene associations across hematocrit, hemoglobin concentration and reticulocyte-count GWAS. Shared genes satisfy the original hit definition, P < 0.05 and |ZSTAT| > 1.5, in all three datasets. The 18 displayed genes have the smallest maximum raw P across these datasets. Each cell reports the original gene P in scientific notation; Retic. count denotes reticulocyte count. Color also uses original P values, with explicitly labeled unequal P-value intervals to separate very small values; no logarithm is applied. These gene-level P values are not gene-set q values. Related blood phenotypes from the same source are not independent replication.
(D) Selected lineage-level gene-score associations with q ≤ 0.25. The effect size U/(n_stable × n_other) is the probability that a random stable-gene ZSTAT exceeds a random other-gene ZSTAT, with half weight for ties. Numbers show original gene-set q values. Corresponding Endothelial tests not meeting q ≤ 0.25 are omitted. These within-GWAS comparisons do not test differences between lineages.
(E) Three representative non-global gene-score associations meeting q ≤ 0.25, with Fibroblast examples before Endothelial. Violin plots show the full provided gene-ZSTAT distributions for measured stable genes versus other provided genes. Sample sizes are stable / other genes. A tissue suffix identifies the original signature, not the tissue in which GWAS was conducted.
(F) Seven highest-ranked direct-aging GWAS Catalog traits for the global Fibroblast stable-gene set, all with q ≤ 0.25 under the saved primary gene-overlap analysis. Points and labels show the original q values. The analysis uses 662 input stable genes and a source-specific background of 29,863 genes, with BH correction over nonzero-overlap tests. Only this primary analysis is plotted.
All trait-level inclusion and graphical significance marking use the single cutoff q ≤ 0.25, preserving saved BH families without recomputing correction after choosing panels. The original gene-hit rule P < 0.05 and |ZSTAT| > 1.5 remains an upstream analysis definition, not an additional gene-set q cutoff. Full-score gene-overlap tests use a union background of 20,923 genes across provided score tables. GWAS Catalog overlaps use a separate source-specific background of 29,863 genes. For the gene-score test, other genes are the remaining rows in that particular provided GWAS gene-statistics table. Input coverage differs across datasets; all selected B examples have at least 10,000 provided gene rows and include nonsignificant genes. Mapped gene overlaps and gene-level scores do not establish causal genes, direction of disease risk, or an aging mechanism. Source cohorts and trait labels can overlap. Upstream GWAS data were not modified.
'''
    for filename,content in [('figure_caption.md',caption),('README.md','新版 Fig4 基于 2026-12-18 完成的 GWAS 结果。主图及六组子图均已更新。\n\n主要发现：Fibroblast 全局稳定基因在新增公开血液性状、精神分裂症和身高等 GWAS 中出现关联；部分 Endothelial 信号只在基因交集检验中出现，不能称为两种检验共同验证。所有展示与计数统一采用 q≤0.25，三个非全局集合为代表性示例。F 展示同一原始基因交集检验下的直接衰老相关性状。已移除睡眠/晨型/生物节律示例；C 显示血液性状的原始基因 P 值，采用不等间隔分段着色并在格内标值。A 分为 Fibroblast 和 Endothelial 两块；B 同步去除 A 中两类检验计数均为0的集合对应列。正文、坐标、图例、数值统一36 pt，标题40 pt，子图字母62 pt。\n\n详见 figure_caption.md、source_data、selected_findings.json 和 validation.json。所有 q 值沿用完整分析的原始 BH family。16 个集合均保留在统计表中；A 仅绘制至少一种检验有 q≤0.25 结果的10个集合，省略两种检验计数均为0的6个集合。0表示未达阈值，不代表完全没有交集基因。A 两列均为数据集数，而非基因交集数或分数本身。主图 PDF 保持矢量，PNG 为 300 dpi (9000×11400)。\n')]:
        p=OUT/filename;p.write_text(content);GENERATED.add(p)
    dump(OUT/'selected_findings.json',dict(n_scored_datasets=830,n_distinct_reported_traits=int(manifest.trait.nunique()),lineage_palette={'Fibroblast':RED,'Endothelial':BLUE},q_threshold=Q_THRESHOLD,font_policy_pt=dict(body=BODY_PT,title=TITLE_PT,panel_letter=LETTER_PT),n_MW_q25=int(m.FDR.le(Q_THRESHOLD).sum()),n_HG_q25=int(h.FDR.le(Q_THRESHOLD).sum()),shared_blood_trait_gene_count=len(shared),selection='A: 10 of 16 signatures with at least one qualifying dataset; both-zero signatures omitted; B: representative non-circadian traits with broad coverage; C: shared blood-trait hits ranked by worst raw P; D: matched global signatures; E: three representative non-global MW examples meeting q<=.25; F: seven strongest reference direct-aging Catalog tests meeting q<=.25.',limitations=['Related traits and sources are not independent replications.','q<=.25 exploratory; original BH families retained.','HG and MW measure different evidence.','No causal, risk-direction or age-mechanism claims.','Some other sc2GWAS files contain truncated provided scores; headline examples show the full available distributions without inventing missing genes.']))
    dump(OUT/'input_provenance.json',SOURCES)
    assert all(sha(p)==digest for p,digest in SOURCES.items())
    CHECKS['all_input_files_unchanged']=True
    CHECKS['png_pixels']=[9000,11400]
    CHECKS['single_q_threshold']=Q_THRESHOLD
    CHECKS['D_all_displayed_tests_meet_q25']=bool(effects.FDR.le(Q_THRESHOLD).all())
    CHECKS['E_all_displayed_tests_meet_q25']=all(result(gid,k).FDR<=Q_THRESHOLD for k,gid,_ in discoveries)
    CHECKS['F_all_displayed_tests_meet_q25']=bool(aging.FDR.le(Q_THRESHOLD).all())
    CHECKS['lineage_palette']={'Fibroblast':RED,'Endothelial':BLUE}
    dump(OUT/'validation.json',CHECKS)
    dump(OUT/'palette_validation.json',dict(Fibroblast=RED,Endothelial=BLUE,all_panels_share_lineage_colors=True))
    # Remove obsolete generated panels/tables from the previous manifest only when unmodified.
    removed=[]
    if not old_manifest.empty:
        for r in old_manifest.itertuples():
            p=Path(r.path)
            if p.parent in [OUT/'panels',OUT/'source_data'] and p not in GENERATED and p.exists() and sha(p)==r.sha256:
                p.unlink();removed.append(str(p))
    obsolete_stems=['Fig4B_trait_specificity','Fig4C_iFibro_gene_concentration','Fig4D_eye_gene_context','Fig4E_aging_evidence_scope','Fig4F_scored_GWAS_distributions']
    for stem in obsolete_stems:
        for suffix in ['.pdf','.png']:
            p=OUT/'panels'/(stem+suffix)
            if p.exists():p.unlink();removed.append(str(p))
    for filename in ['F_gene_ZSTAT_displayed_distributions.csv','F_scored_GWAS_all_q05_tests.csv']:
        p=OUT/'source_data'/filename
        if p.exists():p.unlink();removed.append(str(p))
    CHECKS['obsolete_generated_files_removed']=removed
    dump(OUT/'validation.json',CHECKS)
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(GENERATED)]).to_csv(OUT/'output_manifest.csv',index=False)
    print(json.dumps(CHECKS,indent=2));print('DONE',OUT/'Fig4.pdf')

def _write_high_resolution_png(page, target, dpi, band_rows=256):
    """Lossless RGB export in bands, retaining the original publication DPI."""
    import struct,zlib
    scale=dpi/72
    matrix=fitz.Matrix(scale,scale)
    rect=(page.rect*matrix).irect
    width,height=rect.width,rect.height
    display=page.get_displaylist()
    def chunk(stream,kind,data):
        stream.write(struct.pack('>I',len(data))+kind+data+struct.pack('>I',zlib.crc32(kind+data)&0xffffffff))
    with Path(target).open('wb') as stream:
        stream.write(b'\x89PNG\r\n\x1a\n')
        chunk(stream,b'IHDR',struct.pack('>IIBBBBB',width,height,8,2,0,0,0))
        ppm=round(dpi/.0254)
        chunk(stream,b'pHYs',struct.pack('>IIB',ppm,ppm,1))
        encoder=zlib.compressobj(6)
        for y0 in range(0,height,band_rows):
            y1=min(height,y0+band_rows)
            pix=display.get_pixmap(matrix=matrix,colorspace=fitz.csRGB,alpha=False,
                clip=fitz.Rect(0,y0/scale,page.rect.width,y1/scale))
            assert pix.x==0 and pix.width==width and pix.y<=y0 and pix.y+pix.height>=y1
            pixels=pix.samples
            for yy in range(y0-pix.y,y1-pix.y):
                data=encoder.compress(b'\x00'+pixels[yy*pix.stride:yy*pix.stride+width*3])
                if data:chunk(stream,b'IDAT',data)
            del pix,pixels
        data=encoder.flush()
        if data:chunk(stream,b'IDAT',data)
        chunk(stream,b'IEND',b'')
    return [width,height]


def _analysis_workflow_pdf(kind,target,width,height):
    """Short labels and original vector icons; no illustrative data are inferred."""
    from matplotlib.patches import FancyBboxPatch,FancyArrowPatch,Ellipse,Circle,Polygon,Rectangle
    large=kind=='Fig4'
    body,title,letter=(36,40,62) if large else (20,24,32)
    heading='GWAS analysis' if large else 'Drug-response analysis'
    names=['Stable genes','GWAS','Association','Trait links'] if large else ['Stable genes','CCLE + PRISM','Association','Drug candidates']
    descriptions=['Fibroblast / Endothelial','GWAS resources','Overlap / Scores','q ≤ 0.25'] if large else ['Fibroblast / Endothelial','Expression + drug response','Score vs. AUC','Robustness checks']
    ink,grey='#455463','#C7D0D7'
    with plt.rc_context({'font.family':'DejaVu Sans','font.size':body,'font.weight':'normal',
            'pdf.fonttype':42,'savefig.facecolor':'white','figure.facecolor':'white'}):
        fig=plt.figure(figsize=(width,height));ax=fig.add_axes([0,0,1,1])
        ax.set_xlim(0,width);ax.set_ylim(0,height);ax.axis('off')
        fig.text(.012,.987,'A',fontsize=letter,fontweight='bold' if large else 'normal',va='top')
        ax.text(1.45 if large else .95,height-.52,heading,fontsize=title,va='center')
        margin,gap=.8,.95;ww=(width-2*margin-3*gap)/4
        bottom,hh=.30,height-1.30;texts=[]
        def label(text,x,y,left,fs=body,color=ink):
            artist=ax.text(x,y,text,ha='center',va='center',fontsize=fs,color=color)
            texts.append((artist,left,bottom,ww,hh));return artist
        def stroke(x,y,c=ink,lw=2):ax.plot(x,y,color=c,lw=lw,solid_capstyle='round')
        def scatter_icon(cx,cy,sw,sh):
            x0,y0=cx-sw/2,cy-sh/2
            stroke([x0,x0,x0+sw],[y0+sh,y0,y0],grey)
            xs=np.array([.10,.20,.25,.34,.42,.49,.58,.65,.73,.82,.91])
            ys=np.array([.85,.68,.80,.64,.53,.64,.39,.48,.23,.31,.17])
            ax.scatter(x0+xs*sw,y0+ys*sh,s=30 if large else 20,c=[RED if i%2 else BLUE for i in range(len(xs))],zorder=4)
            stroke([x0+.08*sw,x0+.94*sw],[y0+.87*sh,y0+.18*sh],ink,2)
        for i,name in enumerate(names):
            left=margin+i*(ww+gap);cx=left+ww/2
            ax.add_patch(FancyBboxPatch((left,bottom),ww,hh,boxstyle='round,pad=0.05,rounding_size=0.13',fc='white',ec=grey,lw=1.5))
            label(name,cx,bottom+hh-.48,left,title)
            cy=bottom+hh*.46
            if i==0:
                for j,color in enumerate([RED,BLUE]):
                    x=left+ww*(.265 if j==0 else .735)
                    if j==0:
                        vertices=np.array([[-.95,-.15],[-.37,.10],[-.76,.47],[-.12,.30],[.45,.58],[.28,.20],[.98,.12],[.42,-.11],[.67,-.46],[.04,-.28],[-.53,-.55],[-.36,-.23]])
                        vertices=vertices*np.array([ww*.18,.75])+[x,cy+.10]
                        ax.add_patch(Polygon(vertices,closed=True,fc=color,ec=color,alpha=.75,lw=2))
                    else:
                        ax.add_patch(Ellipse((x,cy+.1),ww*.35,.70,angle=12,fc=color,ec=color,alpha=.75,lw=2))
                        stroke([x-ww*.16,x+ww*.15],[cy-.23,cy-.05],color,1.5)
                    ax.add_patch(Ellipse((x,cy+.1),ww*.075,.26,fc='white',ec=color,lw=1.2))
                    label('Fibroblast' if j==0 else 'Endothelial',x,bottom+.38,left,body,color)
            elif i==1 and large:
                x0,y0=left+ww*.17,bottom+.52;sw,sh=ww*.66,hh*.42
                ax.add_patch(Rectangle((x0-.12,y0-.10),sw+.24,sh+.34,fc='#F7F9FB',ec=grey,lw=1.3))
                xs=np.linspace(x0+.10,x0+sw-.10,27)
                heights=np.array([.18,.28,.16,.50,.23,.35,.92,.31,.25,.19,.36,.60,.24,.18,.30,.42,.25,.95,.35,.20,.30,.52,.34,.18,.63,.22,.31])*sh
                ax.vlines(xs,y0,y0+heights,colors=[RED if k//5%2==0 else BLUE for k in range(len(xs))],linewidth=4)
                stroke([x0,x0+sw],[y0,y0],ink,1.5)
            elif i==1:
                for j in range(6):
                    for k in range(5):
                        x=left+ww*.14+j*ww*.055;y=bottom+.73+k*.19
                        ax.add_patch(Rectangle((x,y),ww*.043,.14,fc=[RED,'#E8C9CC','#DBE8F2',BLUE][(j*3+k)%4],ec='white',lw=.5))
                px,py=left+ww*.64,bottom+.74
                ax.add_patch(FancyBboxPatch((px-.15,py-.10),ww*.25+.3,1.0,boxstyle='round,pad=.04,rounding_size=.08',fc='#F7F9FB',ec=grey,lw=1.5))
                for j in range(3):
                    for k in range(4):ax.add_patch(Circle((px+j*ww*.12,py+k*.25),.065,fc=RED if (j+k)%3==0 else BLUE,alpha=.60,ec='none'))
            elif i==2 and large:
                a,b=left+ww*.27,left+ww*.73
                ax.add_patch(Circle((a-.30,cy+.13),.54,fc=RED,alpha=.48,ec=RED,lw=2))
                ax.add_patch(Circle((a+.30,cy+.13),.54,fc=BLUE,alpha=.48,ec=BLUE,lw=2))
                x0,y0=b-ww*.14,cy-.35;sw,sh=ww*.28,.94
                stroke([x0,x0,x0+sw],[y0+sh,y0,y0],grey)
                xs=np.linspace(0,1,80)
                for center,color in [(.32,BLUE),(.66,RED)]:
                    ys=np.exp(-.5*((xs-center)/.16)**2)*sh*.82
                    ax.fill_between(x0+xs*sw,y0,y0+ys,color=color,alpha=.17)
                    stroke(x0+xs*sw,y0+ys,color,2)
                label('Overlap',a,bottom+.38,left);label('Scores',b,bottom+.38,left)
            elif i==2:
                scatter_icon(cx,cy+.12,ww*.57,1.12)
                label('Score vs. AUC',cx,bottom+.36,left)
            elif large:
                positions=[(-.92,.13),(-.40,.67),(.36,.53),(.93,.02),(.35,-.50),(-.40,-.42)]
                for j,k in [(0,1),(0,5),(1,2),(1,5),(2,3),(2,4),(3,4),(4,5),(0,4)]:
                    xx,yy=positions[j];xxx,yyy=positions[k];stroke([cx+xx,cx+xxx],[cy+.28+yy,cy+.28+yyy],grey,1.6)
                for j,(xx,yy) in enumerate(positions):ax.add_patch(Circle((cx+xx,cy+.28+yy),.14 if j%2 else .18,fc=RED if j%2 else BLUE,ec='white',lw=1,zorder=4))
                label('q ≤ 0.25',cx,bottom+.37,left)
            else:
                fx=left+ww*.27;fy=cy+.16
                ax.add_patch(Polygon([(fx-.50,fy+.55),(fx+.50,fy+.55),(fx+.16,fy-.05),(fx+.16,fy-.47),(fx-.12,fy-.62),(fx-.12,fy-.05)],closed=True,fc='#DCE4EB',ec=ink,lw=1.6))
                px,py=left+ww*.68,cy+.17
                ax.add_patch(FancyBboxPatch((px-.49,py-.18),.98,.36,boxstyle='round,pad=0,rounding_size=.18',fc='white',ec=BLUE,lw=2.2,mutation_aspect=1))
                ax.add_patch(FancyBboxPatch((px-.49,py-.18),.50,.36,boxstyle='round,pad=0,rounding_size=.18',fc=RED,ec=RED,lw=1))
                stroke([px+.23,px+.39,px+.69],[py+.48,py+.31,py+.71],BLUE,3)
            if i<3:ax.add_patch(FancyArrowPatch((left+ww+.12,bottom+hh*.5),(left+ww+gap-.12,bottom+hh*.5),arrowstyle='-|>',mutation_scale=28 if large else 22,lw=2,color='#77848E'))
        fig.canvas.draw();renderer=fig.canvas.get_renderer()
        for text,left,y,sw,sh in texts:
            box=text.get_window_extent(renderer).transformed(ax.transData.inverted())
            assert box.x0>=left-.02 and box.x1<=left+sw+.02 and box.y0>=y-.02 and box.y1<=y+sh+.02,(kind,text.get_text(),list(box.extents))
        fig.savefig(target);plt.close(fig)
    return dict(title=heading,style='Short labels with vector cell, data, association and result icons',
        stages=[dict(title=t,description=d) for t,d in zip(names,descriptions)],
        font_sizes_pt=dict(body=body,title=title,panel_letter=letter),lineage_colors=dict(Fibroblast=RED,Endothelial=BLUE))


def add_analysis_workflow(outdir):
    """Prepend A and shift saved vector panels, preserving all scientific results."""
    import re,shutil,tempfile
    outdir=Path(outdir);kind=outdir.name
    assert kind in ['Fig4','Fig5']
    layout_path=outdir/(kind+'_layout.json')
    original_layout=json.loads(layout_path.read_text())
    already=original_layout.get('analysis_workflow_added',False)
    base=original_layout['result_layout'] if already else original_layout
    result_panels=base['panels']
    count=6 if kind=='Fig4' else 8
    assert len(result_panels)==count
    mapping={chr(65+i):chr(66+i) for i in range(count)}
    dpi=300 if kind=='Fig4' else 600
    width=base['width_inches'];flow_height=4.6 if kind=='Fig4' else 4.2
    offset=flow_height+.20
    height=base['height_inches']+offset
    root=outdir.parent.parent
    protected={str(p):sha(p) for folder in root.joinpath('Main_Fig').iterdir()
        if folder.is_dir() and folder!=outdir for p in folder.rglob('*') if p.is_file()}
    old_source=list((outdir/'source_data').iterdir())
    numeric_hashes={}
    new_result=[];index=[];old_panel_files=[]
    def remap_name(filename):
        if already:return filename
        return re.sub(r'^([A-H])(?:_([A-H]))?(?=_)',
            lambda m:mapping.get(m[1],m[1])+('_'+mapping.get(m[2],m[2]) if m[2] else ''),filename)
    def spans(page):
        return [s for b in page.get_text('dict')['blocks'] if 'lines' in b for line in b['lines'] for s in line['spans']]
    def shift_caption(text):
        if already:return text
        text=re.sub(r'^\(([A-H])\)',lambda m:'('+mapping.get(m[1],m[1])+')',text,flags=re.M)
        text=re.sub(r'^([A-H])(?:[–-]([A-H]))?:',lambda m:mapping.get(m[1],m[1])+('–'+mapping.get(m[2],m[2]) if m[2] else '')+':',text,flags=re.M)
        if kind=='Fig4':text=text.replace('matching A','matching B').replace('selected B examples','selected C examples')
        return text
    with tempfile.TemporaryDirectory(prefix='stromal-analysis-workflow-') as temporary:
        stage=Path(temporary);(stage/'panels').mkdir();(stage/'source_data').mkdir()
        for record in result_panels:
            old=Path(record['panel_file'])
            match=re.fullmatch(kind+r'([A-Z])_(.+)',old.name);assert match,old
            before=match[1];after=before if already else mapping[before]
            new_stem=outdir/'panels'/(kind+after+'_'+match[2])
            old_panel_files.extend([old.with_suffix('.pdf'),old.with_suffix('.png')])
            staged=stage/'panels'/new_stem.with_suffix('.pdf').name
            if already:
                shutil.copyfile(old.with_suffix('.pdf'),staged)
                shutil.copyfile(old.with_suffix('.png'),staged.with_suffix('.png'))
            else:
                with fitz.open(old.with_suffix('.pdf')) as doc:
                    page=doc[0];ss=spans(page)
                    candidates=[s for s in ss if s['text'].strip()==before and s['size']>=30 and s['bbox'][0]<60 and s['bbox'][1]<80]
                    assert len(candidates)==1,(kind,before,candidates)
                    marker=candidates[0];body_before=[(s['text'].strip(),round(s['size'],4),s['color']) for s in ss if s is not marker and s['text'].strip()]
                    if before!=after:
                        box=fitz.Rect(marker['bbox'])
                        page.add_redact_annot(box,fill=(1,1,1))
                        page.apply_redactions(images=0,graphics=0,text=0)
                        font='/usr/share/fonts/dejavu-sans-fonts/DejaVuSans-Bold.ttf' if kind=='Fig4' else '<external-project>/miniconda3/fonts/DejaVuSans.ttf'
                        page.insert_font(fontname='PanelLetter',fontfile=font)
                        page.insert_text(marker['origin'],after,fontsize=marker['size'],fontname='PanelLetter',color=(0,0,0))
                    new_spans=spans(page)
                    marker_after=[s for s in new_spans if s['text'].strip()==after and s['size']>=30 and s['bbox'][0]<60 and s['bbox'][1]<80]
                    assert len(marker_after)==1
                    body_after=[(s['text'].strip(),round(s['size'],4),s['color']) for s in new_spans if s is not marker_after[0] and s['text'].strip()]
                    assert body_before==body_after,(kind,old.name,'scientific text changed')
                    doc.subset_fonts();doc.save(staged,garbage=4,deflate=True)
                with fitz.open(staged) as doc:_write_high_resolution_png(doc[0],staged.with_suffix('.png'),dpi)
            box=record['box_pt'];new_result.append(dict(panel_file=str(new_stem),box_pt=box))
            index.append(dict(panel=kind+after,path=str(new_stem),width_inches=(box[2]-box[0])/72,height_inches=(box[3]-box[1])/72,png_dpi=dpi))
        for old in old_source:
            if not old.is_file():continue
            target=stage/'source_data'/remap_name(old.name)
            shutil.copyfile(old,target)
            if old.name.endswith('_font_sizes.csv') and not already:
                data=pd.read_csv(target)
                if 'text' in data:data['text']=data['text'].map(lambda x:mapping.get(x,x) if isinstance(x,str) and len(x)==1 else x)
                data.to_csv(target,index=False)
            elif old.suffix=='.csv' and old.name!='panel_inventory.csv':numeric_hashes[str(outdir/'source_data'/target.name)]=sha(old)
        workflow_stem=outdir/'panels'/(kind+'A_workflow')
        workflow_file=stage/'panels'/workflow_stem.with_suffix('.pdf').name
        workflow=_analysis_workflow_pdf(kind,workflow_file,width,flow_height)
        with fitz.open(workflow_file) as doc:_write_high_resolution_png(doc[0],workflow_file.with_suffix('.png'),dpi)
        index.insert(0,dict(panel=kind+'A',path=str(workflow_stem),width_inches=width,height_inches=flow_height,png_dpi=dpi))
        placements=[dict(panel_file=str(workflow_stem),box_pt=[0,0,width*72,flow_height*72])]
        for record in new_result:
            box=record['box_pt'];placements.append(dict(panel_file=record['panel_file'],box_pt=[box[0],box[1]+offset*72,box[2],box[3]+offset*72]))
        composite=stage/(kind+'.pdf');doc=fitz.open();page=doc.new_page(width=width*72,height=height*72)
        for record in placements:
            with fitz.open(stage/'panels'/(Path(record['panel_file']).name+'.pdf')) as src:
                page.show_pdf_page(fitz.Rect(record['box_pt']),src,0)
        doc.save(composite,garbage=4,deflate=True);doc.close()
        with fitz.open(composite) as doc:
            pixels=_write_high_resolution_png(doc[0],stage/(kind+'.png'),dpi)
            doc[0].get_pixmap(matrix=fitz.Matrix(1700/doc[0].rect.width,1700/doc[0].rect.width),alpha=False).save('/tmp/'+kind+'_analysis_workflow_preview.png')
            letters=[chr(65+i) for i in range(count+1)]
            assert all(code in doc[0].get_text().split() for code in letters)
        # Commit the completed delivery and remove superseded panel names.
        targets=set()
        for sub in ['panels','source_data']:
            for source in (stage/sub).iterdir():
                target=outdir/sub/source.name;shutil.copyfile(source,target);targets.add(target)
        for old in old_panel_files+old_source:
            if old.is_file() and old not in targets:old.unlink()
        for ext in ['.pdf','.png']:shutil.copyfile(stage/(kind+ext),outdir/(kind+ext))
    assert all(sha(p)==digest for p,digest in numeric_hashes.items())
    assert all(sha(p)==digest for p,digest in protected.items())
    base=dict(base);base['panels']=new_result
    layout=dict(original_layout,width_inches=width,height_inches=height,panels=placements,
        analysis_workflow_added=True,workflow_height_inches=flow_height,workflow_gap_inches=.2,
        result_layout=base,png_dpi=dpi)
    if kind=='Fig5':layout['rows']=['A workflow','[B above D] C','E F','G H I']
    layout_path.write_text(json.dumps(layout,indent=2)+'\n')
    index.sort(key=lambda item:item['panel'])
    pd.DataFrame(index).to_csv(outdir/'panel_index.csv',index=False)
    if (outdir/'source_data/panel_inventory.csv').exists():pd.DataFrame(index).to_csv(outdir/'source_data/panel_inventory.csv',index=False)
    caption_path=outdir/'figure_caption.md';caption=shift_caption(caption_path.read_text())
    caption=caption.replace('GWAS workflow:','GWAS workflow (schematic icons):').replace('Drug-response workflow:','Drug-response workflow (schematic icons):')
    if not already:
        paragraph='(A) GWAS workflow: lineage- and celltype-resolved stable aging gene sets are compared with scored GWAS resources and GWAS Catalog gene sets. Gene-overlap and gene-score tests retain their source-specific backgrounds and original BH families. Displayed associations use q ≤ 0.25; genes, traits and celltype context are then summarized. GWAS gene scores are precomputed inputs, not a new MAGMA run.\n' if kind=='Fig4' else 'A: Drug-response workflow: stable gene signatures are matched to CCLE transcriptomes and PRISM drug-response measurements; ssGSEA signature scores are associated with AUC using Pearson correlation and BH correction. Original cancer-lineage adjustment, Spearman and alternative-AUC sensitivity checks prioritize robust negative associations. This describes observational associations, not drug efficacy in normal stromal cells.\n'
        marker='(B)' if kind=='Fig4' else 'B: Light bars'
        pos=caption.index(marker);caption=caption[:pos]+paragraph+caption[pos:]
    if kind=='Fig5':
        caption=re.sub(r'\nCurrent layout:.*', '\nCurrent layout: workflow A spans the first row; B above D at left and complete C at right; E/F occupy the next row; G/H/I the final row. All pre-existing panels retain their native dimensions, content, observations, color scales and regular fonts. Canvas '+f'{width:g} × {height:g} inches.\n',caption,flags=re.S)
    caption_path.write_text(caption)
    (outdir/'README.md').write_text(f'{kind}: analysis workflow added as A. Existing panels shift forward by one letter.\n\n'+
        ('A GWAS workflow; B lineage-separated dataset counts; C trait landscape; D original-P blood-gene heatmap; E gene-score effects; F subtype distributions; G direct-aging traits.\n' if kind=='Fig4' else 'A drug-response workflow; B candidate counts; C complete drug-response heatmap; D shared global effects; E robustness; F–I measured response examples.\n')+
        f'\nAll previous results, source data values, panel dimensions, fonts and lineage colors are preserved. PNG: {dpi} dpi. PDF: vector. Panel index, source tables and figure caption use the updated labels.\n')
    findings_path=outdir/'selected_findings.json';findings=json.loads(findings_path.read_text())
    if not already and 'selection' in findings:findings['selection']=re.sub(r'\b([A-H]):',lambda m:mapping.get(m[1],m[1])+':',findings['selection'])
    findings['analysis_workflow']=workflow;findings['result_panel_mapping']=mapping
    findings_path.write_text(json.dumps(findings,indent=2,ensure_ascii=False)+'\n')
    validation_path=outdir/'validation.json';validation=json.loads(validation_path.read_text())
    if not already:
        if isinstance(validation.get('checks'),dict):
            validation['checks']={remap_name(key):value for key,value in validation['checks'].items()}
        else:
            validation={remap_name(key):value for key,value in validation.items()}
    validation['png_pixels']=pixels
    validation['main_pdf_page_size_inches']=[width,height]
    validation['number_of_panels']=count+1
    validation['analysis_workflow_update']=dict(status='passed',panels=count+1,mapping=mapping,
        all_scientific_panel_text_preserved=True,all_numeric_source_tables_unchanged=True,
        workflow_text_fits_cards=True,other_figure_files_unchanged=True,png_pixels=pixels,png_dpi=dpi,
        workflow_code_sha256=sha(__file__))
    validation_path.write_text(json.dumps(validation,indent=2,ensure_ascii=False)+'\n')
    files=sorted(p for p in outdir.rglob('*') if p.is_file() and p.name!='output_manifest.csv')
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in files]).to_csv(outdir/'output_manifest.csv',index=False)
    print(json.dumps(dict(figure=kind,status='passed',panels=count+1,png_pixels=pixels,png_dpi=dpi,analysis_workflow=workflow),indent=2),flush=True)


if __name__=='__main__':
    if '--workflow-only' in sys.argv:add_analysis_workflow(OUT)
    else:
        main()
        add_analysis_workflow(OUT)
