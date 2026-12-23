#!/usr/bin/env python3
"""Source-supported parallel GWAS workflow and expanded endothelial examples.

Read saved source-specific reference BH q values; never refit or subset-adjust tests.
Retain B/D/E PDFs byte for byte. Rebuild only A/C/F/G and compose at native size.
"""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/fig4-analysis-revision-mpl')
from pathlib import Path
from collections import Counter
import json,shutil,textwrap,sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.text import Text
from scipy.stats import mannwhitneyu
import render_fig4_updated_gwas as v

HOME=v.HOME;OUT=v.OUT;GW=v.GW
STAGE=Path('/tmp/fig4-analysis-revision')
(STAGE/'panels').mkdir(parents=True,exist_ok=True)
(STAGE/'source_data').mkdir(exist_ok=True)
RED,BLUE=v.RED,v.BLUE
INDEX=[];AUDIT={};LAYOUT={};CAT={}
STEMS={'A':'workflow','B':'evidence_burden','C':'trait_landscape','D':'shared_blood_gene_signals',
       'E':'lineage_score_effects','F':'subtype_specific_score_distributions','G':'direct_aging_evidence'}

def save(fig,code):
    # Reuse the established exact 36/40/62 pt policy and bounds verification.
    original=v.OUT;v.OUT=STAGE
    try:stem=v.save(fig,code,STEMS[code])
    finally:v.OUT=original
    row=v.INDEX[-1].copy();row['panel']='Fig4'+code;row['path']=str(OUT/'panels'/stem.name);row['png_dpi']=300
    INDEX.append(row)
    with v.fitz.open(stem.with_suffix('.pdf')) as doc:
        doc[0].get_pixmap(matrix=v.fitz.Matrix(.55,.55),alpha=False).save(f'/tmp/Fig4{code}_analysis_revision.png')
    print('Rendered',code,flush=True)

def export(d,name):d.to_csv(STAGE/'source_data'/name,index=False)

def load():
    for file in [GW/'README.md',GW/'run_gwas.py',GW/'audit/stable_feature_sources.json']:v.track(file)
    upstream=v.read(GW/'tables/gwas_enrichment/all_results.csv.gz',low_memory=False)
    v.bh_check(upstream,'p_value','FDR',['gene_set','method'])
    assert upstream.GWAS_ID.nunique()==830
    coverage=v.read(GW/'tables/expanded_traits/trait_coverage.csv')
    assert int(coverage[(coverage.source=='GWASCatalog')&(coverage.panel=='all')].iloc[0].n_analysis_units)==54745
    assert int(coverage[(coverage.source=='GENEasso')&(coverage.panel=='all')].iloc[0].n_analysis_units)==8546
    background=v.read(GW/'tables/gwas_enrichment/union_background_genes.csv')
    assert len(background)==20923
    for lin in ['Fibroblast','Endothelial']:
        tab=v.read(GW/f'tables/expanded_traits/GWASCatalog/by_gene_set/{lin}__all/hypergeom_all.csv.gz',low_memory=False)
        v.bh_check(tab,'p_value','FDR',['gene_set']);CAT[lin]=tab
    summary=v.read(OUT/'source_data/B_gene_set_evidence_counts.csv')
    assert len(summary)==16
    assert {lin:len(set(v.track(GW/'gene_sets'/f'{lin}__all.txt').read_text().split())) for lin in CAT}=={'Fibroblast':662,'Endothelial':360}
    AUDIT.update(saved_BH_values_verified=True,q_threshold=.25,lineages_analyzed_separately=True,
                 n_full_score_datasets=830,full_score_union_background=20923,catalog_background=29863,
                 formal_MAGMA_run=False,GWAS_statistics='Existing precomputed gene-level P and ZSTAT')
    return upstream

def workflow():
    fig=v.panel('A',30,7.0);ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,30),ylim=(0,7.0));ax.axis('off')
    margin=.70;gap=.80;ww=(30-2*margin-3*gap)/4
    for i,title in enumerate(['Stable aging genes','GWAS resources','Association tests','Trait links']):
        ax.text(margin+i*(ww+gap)+ww/2,6.45,title,ha='center',va='center',fontsize=40,color='#243C52')
    actual=[];card_texts=[]
    middle=3.55;neutral='#526A80'
    def box(left,cy,height,color):
        ax.add_patch(FancyBboxPatch((left,cy-height/2),ww,height,boxstyle='round,pad=0,rounding_size=.13',fc='white',ec=color,lw=2.1))
    def text(left,cy,height,y,s,color=neutral):
        artist=ax.text(left+ww/2,cy+y,s,fontsize=36,color=color,ha='center',va='center')
        card_texts.append((artist,left,cy-height/2,ww,height))
    # One resource box and one algorithm box describe the common procedure.
    for i,lines in [(1,[(.96,'sc2GWAS · 784'),(.32,'Public MAGMA · 46'),(-.32,'GWAS Catalog · 54,745'),(-.96,'GENEasso · 8,546')]),
                    (2,[(.66,'Hypergeometric'),(0.,'Mann–Whitney U'),(-.66,'BH · q ≤ 0.25')])]:
        left=margin+i*(ww+gap);box(left,middle,3.20,neutral)
        for dy,label in lines:text(left,middle,3.20,dy,label)
    first_right=margin+ww;resource_left=margin+ww+gap;join=(first_right+resource_left)/2
    for lin,cy,ng in [('Fibroblast',4.85,662),('Endothelial',2.25,360)]:
        color=RED if lin=='Fibroblast' else BLUE
        box(margin,cy,1.60,color);text(margin,cy,1.60,.32,lin,color);text(margin,cy,1.60,-.32,f'{ng} unique genes',color)
        ax.plot([first_right+.06,join,join],[cy,cy,middle],color=color,lw=2.5)
        left=margin+3*(ww+gap);cx=left+ww/2;box(left,cy,2.20,color)
        term='Biological age (BioAge)' if lin=='Fibroblast' else 'Longevity (100 years and older)'
        row=CAT[lin][CAT[lin].trait.eq(term)].iloc[0];assert row.FDR<=.25
        text(left,cy,2.20,.62,row.inter_genes.replace(';',' · '),color)
        ax.add_patch(FancyArrowPatch((cx,cy+.35),(cx,cy-.07),arrowstyle='-|>',mutation_scale=27,lw=2.5,color=color))
        text(left,cy,2.20,-.32,'Biological age (BioAge)' if lin=='Fibroblast' else 'Longevity (100+ years)',color)
        text(left,cy,2.20,-.85,'Catalog q = '+v.qstr(row.FDR),color);actual.append(row.to_dict())
        association_right=margin+2*(ww+gap)+ww
        ax.add_patch(FancyArrowPatch((association_right+.08,middle),(left-.08,cy),arrowstyle='-|>',mutation_scale=30,lw=2.7,color=color))
    ax.add_patch(FancyArrowPatch((join,middle),(resource_left-.08,middle),arrowstyle='-|>',mutation_scale=27,lw=2.7,color=neutral))
    resource_right=resource_left+ww;association_left=margin+2*(ww+gap)
    ax.add_patch(FancyArrowPatch((resource_right+.08,middle),(association_left-.08,middle),arrowstyle='-|>',mutation_scale=30,lw=2.7,color=neutral))
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    for artist,left,bottom,width,height in card_texts:
        rect=artist.get_window_extent(renderer).transformed(ax.transData.inverted())
        assert rect.x0>=left-.02 and rect.x1<=left+width+.02 and rect.y0>=bottom-.02 and rect.y1<=bottom+height+.02,artist.get_text()
    AUDIT['A']=dict(overall_title_removed=True,shared_resources_boxes=1,shared_association_boxes=1,
        common_procedure_applied_separately=True,lineage_input_boxes=2,lineage_trait_output_boxes=2,
        input_feature_and_gene_set_counts_removed=True,descriptive_footer_removed=True,
        stable_features={'Fibroblast':724,'Endothelial':375},unique_stable_genes={'Fibroblast':662,'Endothelial':360},
        algorithms=['Unique gene extraction from celltype–gene features','Precomputed gene statistics / mapped gene sets',
                    'Hypergeometric upper tail','One-sided greater Mann–Whitney U','BH by original gene-set/method/source families'],
        actual_gene_trait_examples=actual)
    export(pd.DataFrame(actual),'A_actual_gene_trait_examples.csv');save(fig,'A')

def landscape(upstream):
    old=v.read(OUT/'source_data/C_displayed_full_score_tests.csv')
    AUDIT['previous_C_display_table_sha256']=v.SOURCES.pop(str(OUT/'source_data/C_displayed_full_score_tests.csv'))
    groups=old.gene_set.drop_duplicates().tolist()
    ids=['PUB_Pardinas2018.SCZ','PUB_Vuckovic2020.hct','PUB_Vuckovic2020.hgb','PUB_Vuckovic2020.ret',
         'PUB_Vuckovic2020.hlr','PUB_Vuckovic2020.hlr_p','PUB_Vuckovic2020.eo','PUB_Vuckovic2020.mcv',
         'PUB_Vuckovic2020.rbc','PUB_Yengo2018.Height','SC_G_662','SC_G_704',
         'SC_G_706','PUB_ieu-a-1239','SC_G_680']
    labels=['Schizophrenia¹','Hematocrit¹','Hemoglobin¹','Reticulocyte count¹','HLR count¹','HLR percentage¹',
            'Eosinophil count¹','MCV¹','Red blood cell count¹','Height¹','Risk taking','Baldness',
            'High blood pressure','Years of schooling¹','Fluid intelligence test']
    h=upstream[upstream.method.eq('hypergeom')];m=upstream[upstream.method.eq('mannwhitney')]
    display=h[h.GWAS_ID.isin(ids)&h.gene_set.isin(groups)].merge(m[['gene_set','GWAS_ID','FDR']],on=['gene_set','GWAS_ID'],suffixes=('_HG','_MW'))
    assert len(display)==len(ids)*len(groups)
    common=display[display.GWAS_ID.isin(old.GWAS_ID.unique())].set_index(['gene_set','GWAS_ID']).sort_index()
    before=old.set_index(['gene_set','GWAS_ID']).sort_index()
    for column in ['p_value','FDR_HG','FDR_MW','Inter']:np.testing.assert_allclose(common[column],before[column],equal_nan=True)
    fig=v.panel('C',18,13.5);ax=fig.add_axes([.32,.28,.65,.62])
    for row in display.itertuples():
        x=groups.index(row.gene_set);y=ids.index(row.GWAS_ID)
        if row.FDR_HG<=.25:ax.scatter(x,y,s=4*(34+11*np.sqrt(row.Inter)),fc=v.col(row.gene_set),ec=v.col(row.gene_set),lw=1.4)
        if row.FDR_MW<=.25:ax.text(x+.32,y-.17,'*',ha='center',va='center',fontsize=21,color='black')
    ax.set_xticks(range(len(groups)),[v.name(k) for k in groups],rotation=48,ha='right',fontsize=18)
    ax.set_yticks(range(len(ids)),labels,fontsize=18);ax.set_ylim(len(ids)-.4,-.7);ax.set_xlim(-.6,len(groups)-.35);ax.tick_params(length=0)
    for t,k in zip(ax.get_xticklabels(),groups):t.set_color(v.col(k))
    for y in np.arange(.5,len(ids),1):ax.axhline(y,color='#E9EDF0',lw=.8,zorder=0)
    ax.axvline(sum(k.startswith('Fibroblast') for k in groups)-.5,color='#AAB2BA',lw=1)
    for sp in ax.spines.values():sp.set_visible(False)
    handles=[Line2D([],[],ls='',marker='o',ms=12,mfc=RED,mec=RED,label='Gene overlap q ≤ 0.25'),
             Line2D([],[],ls='',marker='*',ms=14,color='black',label='Gene scores q ≤ 0.25')]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.64,.005),ncol=2,frameon=False,fontsize=18)
    fig.text(.32,.95,'Fibroblast',color=RED,fontsize=20);fig.text(.66,.95,'Endothelial',color=BLUE,fontsize=20)
    fig.text(.025,.025,'¹ Public\nMAGMA',fontsize=18)
    qc=v.read(GW/'audit/gwas_enrichment_input_qc.csv');coverage=v.read(OUT/'source_data/C_selected_GWAS_coverage.csv')
    AUDIT['previous_C_coverage_sha256']=v.SOURCES.pop(str(OUT/'source_data/C_selected_GWAS_coverage.csv'))
    new=[]
    for gid in ids[-3:]:
        rec=qc[qc.GWAS_ID.eq(gid)].iloc[0];path=Path(rec.path)
        if not path.exists():path=GW/'resources/expanded/public_magma'/path.name
        available=path.exists();pmin=pmax=np.nan
        if available:
            path=v.track(path);assert v.sha(path)==rec.sha256
            raw=pd.read_csv(path,sep=r'\s+',comment='#');pmin=raw.P.min();pmax=raw.P.max()
        new.append(dict(GWAS_ID=gid,source=rec.source,n_rows=rec.n_rows,min_gene_p=pmin,max_gene_p=pmax,
                        original_raw_table_available=available,original_raw_table_sha256=rec.sha256))
    coverage=pd.concat([coverage[~coverage.GWAS_ID.isin(ids[-3:])],pd.DataFrame(new)],ignore_index=True)
    assert coverage.n_rows.ge(10000).all() and coverage.max_gene_p.dropna().gt(.05).all()
    endo=display[display.gene_set.isin(['Endothelial__ArtEC','Endothelial__CapEC'])&display.GWAS_ID.isin(ids[-3:])]
    assert endo.assign(passed=endo.FDR_HG.le(.25)|endo.FDR_MW.le(.25)).groupby('gene_set').passed.any().all()
    AUDIT['C']=dict(n_trait_rows=len(ids),added_GWAS_IDs=ids[-3:],all_original_values_unchanged=True,
        all_selected_datasets_ge_10000_measured_rows=True,circle_area_footer_removed=True,
        highlighted_endothelial_tests=endo[(endo.FDR_HG<=.25)|(endo.FDR_MW<=.25)].to_dict('records'))
    export(display,'C_displayed_full_score_tests.csv');export(coverage,'C_selected_GWAS_coverage.csv');save(fig,'C')

def violins(upstream):
    raw=v.read(OUT/'source_data/F_displayed_gene_statistics.csv');tests=v.read(OUT/'source_data/F_displayed_MW_tests.csv')
    discoveries=[('Fibroblast__Myfibro_FMN1_eye','SC_G_294','Gestation / fetal-\ngrowth disorders'),
                 ('Fibroblast__Myfibro','SC_G_662','Risk taking'),('Endothelial__VenEC','SC_G_704','Baldness')]
    fig=v.panel('F',15,11)
    for j,(key,gid,title) in enumerate(discoveries):
        z=raw[raw.gene_set.eq(key)&raw.GWAS_ID.eq(gid)];a0=z[z.group.eq('Stable')].ZSTAT.to_numpy();a1=z[z.group.eq('Other')].ZSTAT.to_numpy()
        row=tests[tests.gene_set.eq(key)&tests.GWAS_ID.eq(gid)].iloc[0]
        original=upstream[upstream.gene_set.eq(key)&upstream.GWAS_ID.eq(gid)&upstream.method.eq('mannwhitney')].iloc[0]
        assert row.FDR<=.25;np.testing.assert_allclose(row.FDR,original.FDR)
        np.testing.assert_allclose(mannwhitneyu(a0,a1,alternative='greater',method='auto').pvalue,row.p_value,rtol=1e-8)
        ax=fig.add_axes([.112+j*.315,.25,.205,.46]);vp=ax.violinplot([a0,a1],positions=[0,1],widths=.56,showextrema=False,showmedians=True,points=160)
        for body,c in zip(vp['bodies'],[v.col(key),v.GREY]):body.set_facecolor(c);body.set_edgecolor(c);body.set_alpha(.72)
        vp['cmedians'].set_color('#303943');vp['cmedians'].set_linewidth(2)
        ax.set_xticks([0,1],['Stable','Other'],fontsize=14)
        ax.text(.5,-.23,f'n = {len(a0)} / {len(a1):,}',ha='center',transform=ax.transAxes,fontsize=14)
        ax.set_xlim(-.40,1.40);ax.set_ylim(min(z.ZSTAT.min()-.2,-3),z.ZSTAT.max()+.3)
        ax.set_ylabel('Gene association ZSTAT' if j==0 else '',fontsize=17);ax.set_title(title,fontsize=16,pad=55)
        ax.text(.5,1.025,'q = '+v.qstr(row.FDR),ha='center',transform=ax.transAxes,fontsize=15)
        fig.text(.112+j*.315+.205/2,.945,key.split('__')[1],color=v.col(key),fontsize=17,va='top',ha='center')
    AUDIT['F']=dict(original_data_and_tests_retained=True,violin_width_previous=.77,violin_width_current=.56,
        subplot_width_previous=.235,subplot_width_current=.205,subplot_gap_previous=.07,subplot_gap_current=.11)
    save(fig,'F')

def aging():
    parts=[]
    for lin,n in [('Fibroblast',7),('Endothelial',2)]:
        d=CAT[lin];eligible=d[d.aging_explicit&d.FDR.le(.25)].sort_values(['FDR','trait']).copy()
        AUDIT.setdefault('G',{})[lin+'_eligible_count']=len(eligible)
        chosen=eligible.head(n).copy();chosen['lineage']=lin;parts.append(chosen)
    d=pd.concat(parts,ignore_index=True);assert len(d)==9
    short={'Frailty (Factor 3 - Multimorbidity)':'Frailty · multimorbidity','Telomere length (principal component 1)':'Telomere length · PC1',
           'Longevity (age >90th survival percentile)':'Longevity · >90th percentile','Longevity (age >99th survival percentile)':'Longevity · >99th percentile'}
    labels=['\n'.join(textwrap.wrap(short.get(t,t),32,break_long_words=False,break_on_hyphens=False)) for t in d.trait]
    ys=np.r_[np.arange(7),8,9.7]
    fig=v.panel('G',15,13.5);ax=fig.add_axes([.58,.20,.31,.67])
    for y,row in zip(ys,d.itertuples()):
        c=v.col(row.gene_set);ax.hlines(y,0,row.FDR,color=c,lw=3,alpha=.45);ax.scatter(row.FDR,y,s=240,fc=c,ec=c,zorder=3)
        ax.text(row.FDR+.008,y,v.qstr(row.FDR),va='center',fontsize=14,color=c)
    ax.set_yticks(ys,labels,fontsize=18)
    for t,lin in zip(ax.get_yticklabels(),d.lineage):t.set_color(RED if lin=='Fibroblast' else BLUE)
    ax.set_ylim(10.7,-.7);ax.set_xlim(0,.26);ax.set_xticks([0,.10,.20,.25],['0','.10','.20','.25'])
    ax.axhline(7,color='#E0E4E7',lw=1.3);ax.axvline(.25,color='#BCC3C9',ls=':',lw=1)
    ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False);ax.set_xlabel('BH-adjusted q',fontsize=17)
    fig.text(.50,.96,'Direct aging phenotypes · GWAS Catalog',fontsize=19,ha='center')
    fig.legend(handles=[Line2D([],[],color=RED,lw=3,label='Fibroblast'),Line2D([],[],color=BLUE,lw=3,label='Endothelial')],
               loc='lower center',bbox_to_anchor=(.5,.025),ncol=2,frameon=False,fontsize=18)
    AUDIT['G'].update(n_Fibroblast_displayed=7,n_Endothelial_displayed=2,all_displayed_q_le_025=True,
        original_q_family='Saved reference FDR; BH within gene set and Catalog source, over nonzero-overlap traits',
        endothelial_examples=d[d.lineage.eq('Endothelial')][['trait','Inter','inter_genes','FDR','FDR_all_testable']].to_dict('records'))
    export(d,'G_Catalog_aging_displayed_tests.csv');save(fig,'G')

def compose():
    global LAYOUT
    sizes={row['panel'][-1]:(row['width_inches'],row['height_inches']) for row in INDEX}
    top=sizes['A'][1]+.2;mid=top+max(sizes[c][1] for c in 'BC');bottom=mid+15;h=bottom+max(sizes[c][1] for c in 'FG')
    specs=[('A',0,0),('B',0,top),('C',12,top),('D',0,mid),('E',15,mid),('F',0,bottom),('G',15,bottom)]
    doc=v.fitz.open();page=doc.new_page(width=30*72,height=h*72);placements=[]
    for code,x,y in specs:
        w,hh=sizes[code];stem='Fig4'+code+'_'+STEMS[code];rect=v.fitz.Rect(x*72,y*72,(x+w)*72,(y+hh)*72)
        with v.fitz.open(STAGE/'panels'/f'{stem}.pdf') as panel:
            assert np.allclose([rect.width,rect.height],[panel[0].rect.width,panel[0].rect.height],atol=.001)
            page.show_pdf_page(rect,panel,0)
        placements.append(dict(panel_file=str(OUT/'panels'/stem),box_pt=list(rect)))
    doc.save(STAGE/'Fig4.pdf',garbage=4,deflate=True);doc.close()
    with v.fitz.open(STAGE/'Fig4.pdf') as doc:
        v._write_high_resolution_png(doc[0],STAGE/'Fig4.png',300)
        doc[0].get_pixmap(matrix=v.fitz.Matrix(1600/doc[0].rect.width,1600/doc[0].rect.width),alpha=False).save('/tmp/Fig4_analysis_revision_overview.png')
    LAYOUT=dict(width_inches=30,height_inches=h,panels=placements,analysis_workflow_added=True,workflow_height_inches=sizes['A'][1],
        workflow_gap_inches=.2,png_dpi=300,rows=['A: common procedure, lineage-specific inputs and trait outputs','B C','D E','F G'],composition_scale='Native 1:1; no aspect distortion')

def commit():
    for path in STAGE.rglob('*'):
        if path.suffix in ['.pdf','.png','.csv']:shutil.copy2(path,OUT/path.relative_to(STAGE))
    idx=pd.DataFrame(sorted(INDEX,key=lambda x:x['panel']));idx.to_csv(OUT/'panel_index.csv',index=False)
    prev=pd.read_csv(HOME/'panel_index.csv');pd.concat([prev[~prev.panel.str.startswith('Fig4')],idx],ignore_index=True).to_csv(HOME/'panel_index.csv',index=False)
    v.dump(OUT/'Fig4_layout.json',LAYOUT)
    caption=(OUT/'figure_caption.md').read_text()
    import re
    replacements={
        'A':'Two independent lineage branches map 724/375 stable celltype–gene features to 662/360 unique genes and their 7/9 predefined gene sets. The GWAS workflow uses 784 sc2GWAS and 46 precomputed public MAGMA gene-statistic tables, 54,745 exact reported GWAS Catalog trait labels and 8,546 GENEasso analysis units. Full-score gene hits satisfy P<0.05 and |ZSTAT|>1.5. Hypergeometric tests use the union background of 20,923 measured genes; one-sided greater Mann–Whitney U compares measured stable-gene ZSTAT rows against the remaining rows in each provided table. Catalog uses mapped genes at SNP P≤5e−8 and the 29,863-gene source annotation background; GENEasso is a published P<1e−5 truncated association-gene resource, assessed only by overlap. Source-specific existing BH families and reference FDR values are retained. No new MAGMA computation is performed. Separate actual Catalog overlaps illustrate APOE/ATP2B1–BioAge (Fibroblast, q=.034963) and MYO5B–longevity at 100 years or older (Endothelial, q=.211989). These links are gene-set overlaps, not causal gene-to-trait edges.',
        'C':'Trait-association landscape retaining the original twelve GWAS datasets and adding high blood pressure (SC_G_706), years of schooling (PUB_ieu-a-1239) and fluid intelligence test (SC_G_680). Filled circle area represents the number of overlapping GWAS-hit genes when the original overlap test has q≤.25; stars indicate the original gene-score test q≤.25. The added rows reveal ArtEC overlap with high blood pressure, CapEC overlap with years of schooling, and a CapEC score association with fluid intelligence. All 15 selected tables provide at least 10,000 measured gene rows; labels are source-reported phenotypes, not all aging-specific phenotypes. Previously omitted both-zero gene sets remain omitted. No BH recalculation is performed after selecting traits.',
        'F':'The same three source gene-score distributions and original Mann–Whitney q values are retained, in Fibroblast-first order. Individual violin widths decrease from .77 to .56; subplot width decreases from .235 to .205 of panel width, increasing the gaps between subplots from .07 to .11. Stable/Other measurements and all cohort sizes are unchanged.',
        'G':'Seven original top-ranked Fibroblast lineage-wide direct-aging Catalog results and the two qualifying Endothelial lineage-wide results are shown using the same original reference-mode FDR≤.25 rule. Endothelial epigenetic age acceleration in alcohol use disorder overlaps APOL2 (q=.127407); longevity at 100 years or older overlaps MYO5B (q=.211989). Each Endothelial result has one overlapping gene. These are exploratory source-defined traits; the alcohol-use-disorder context must not be generalized to universal epigenetic aging. Saved all-testable sensitivity q values are 1 for both Endothelial results; these are retained in the exported data, while the figure consistently displays only the requested original reference q definition.'}
    for code,paragraph in replacements.items():caption=re.sub(r'(?ms)^\('+code+r'\).*?(?=^\([A-G]\)|^All trait-level|\Z)','('+code+') '+paragraph+'\n',caption,count=1)
    caption=caption.replace('Two independent lineage branches map 724/375 stable celltype–gene features to 662/360 unique genes and their 7/9 predefined gene sets.',
        'The workflow displays 662 Fibroblast and 360 Endothelial unique genes. One shared GWAS-resources box and one shared association-tests box describe the procedure applied separately to each lineage; these boxes do not represent pooling of the input genes or tests. Two outgoing arrows preserve separate lineage-specific trait examples.')
    # Replace outdated layout commentary while retaining the source/statistical definitions.
    caption=re.sub(r'(?s)\nCurrent layout:.*','',caption)
    caption=caption.replace('all selected C examples have at least 10,000 provided gene rows and include nonsignificant genes.',
                            'all selected C examples have at least 10,000 provided gene rows according to the saved input QC.')
    (OUT/'figure_caption.md').write_text(caption)
    (OUT/'Fig4_legend_and_methods.md').write_text(caption)
    (OUT/'README.md').write_text('Rebuild: code/render_fig4_analysis_revision.py; use --workflow-only to retain B–G byte for byte. A displays separate lineage unique-gene counts, one common GWAS-resources box and one common association-tests box, then two lineage-specific trait outputs. Common boxes describe the procedure applied independently to each lineage. C retains 15 broadly covered GWAS datasets; F retains its separated narrow violins; G retains seven Fibroblast and two Endothelial aging results. Fonts retain the established body/title/letter policy of 36/40/62 pt. Primary original reference q≤.25 is retained throughout; no subset-specific BH recomputation. See figure_caption.md and content_revision_validation.json.\n')
    v.dump(OUT/'content_revision_validation.json',dict(status='passed',checks=AUDIT,plot_checks=v.CHECKS,source_sha256=v.SOURCES))
    findings=json.loads((OUT/'selected_findings.json').read_text());findings.update(current_revision=AUDIT,current_renderer=str(Path(__file__).resolve()))
    findings['analysis_workflow']=AUDIT['A'];findings['selection']='B/D/E retained; C original 12 plus three endothelial-informative full-score datasets; F original distributions with wider gaps; G seven Fibroblast and two Endothelial lineage-wide Catalog results.'
    v.dump(OUT/'selected_findings.json',findings)
    v.dump(OUT/'source_code_sha256.json',{str(Path(__file__).relative_to(HOME)):v.sha(__file__),str(Path(v.__file__).relative_to(HOME)):v.sha(v.__file__)})
    notebook=OUT/'Fig4_redistributed.ipynb'
    if notebook.exists():
        nb=json.loads(notebook.read_text())
        for cell in nb.get('cells',[]):cell['source']=[line.replace('render_fig4_updated_gwas.py','render_fig4_analysis_revision.py') for line in cell.get('source',[])]
        v.dump(notebook,nb)
    own=sorted(p for p in OUT.rglob('*') if p.is_file() and p.name!='output_manifest.csv')
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=v.sha(p)) for p in own]).to_csv(OUT/'output_manifest.csv',index=False)
    files=sorted(p for root in [HOME/'Main_Fig',HOME/'ExtendedFig'] for p in root.rglob('*') if p.is_file())
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=v.sha(p)) for p in files]).to_csv(HOME/'output_manifest.csv',index=False)
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size) for p in files]).to_csv(HOME/'current_directory_inventory.csv',index=False)

def main():
    global STAGE
    workflow_only='--workflow-only' in sys.argv
    if workflow_only:
        STAGE=Path('/tmp/fig4-workflow-merged-revision');(STAGE/'panels').mkdir(parents=True,exist_ok=True);(STAGE/'source_data').mkdir(exist_ok=True)
        prior=json.loads((OUT/'content_revision_validation.json').read_text())
        AUDIT.update(prior['checks']);v.CHECKS.update(prior['plot_checks']);v.SOURCES.update(prior['source_sha256'])
    protected={str(p):v.sha(p) for code in ['Fig1','Fig2','Fig3','Fig5'] for p in (HOME/'Main_Fig'/code).rglob('*') if p.is_file()}
    retained={}
    old_index=pd.read_csv(OUT/'panel_index.csv')
    for code in ('BCDEFG' if workflow_only else 'BDE'):
        row=old_index[old_index.panel.eq('Fig4'+code)].iloc[0]
        for suffix in ['.pdf','.png']:
            source=Path(row.path+suffix);retained[str(source)]=v.sha(source);shutil.copy2(source,STAGE/'panels'/source.name)
        INDEX.append(row.to_dict())
    upstream=load();workflow()
    if not workflow_only:landscape(upstream);violins(upstream);aging()
    compose()
    assert all(v.sha(p)==h for p,h in protected.items())
    assert all(v.sha(p)==h for p,h in retained.items())
    assert all(v.sha(p)==h for p,h in v.SOURCES.items())
    AUDIT.update(other_figure_files_unchanged=len(protected),B_D_E_files_byte_identical=6,all_source_files_unchanged=True,
                 font_policy_pt=dict(body=36,title=40,panel_letter=62),png_dpi=300)
    if workflow_only:AUDIT.update(B_through_G_files_byte_identical=len(retained),workflow_only_revision=True)
    commit();print('PASS: Fig4 workflow updated; B–G retained byte for byte.' if workflow_only else 'PASS: Fig4 A/C/F/G updated; B/D/E retained byte for byte; original statistical inputs unchanged.',flush=True)

if __name__=='__main__':main()
