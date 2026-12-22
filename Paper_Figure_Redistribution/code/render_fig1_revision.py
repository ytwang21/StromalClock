#!/usr/bin/env python3
"""Fig1 A–Q revision: same source values, coordinated native-size panels."""
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp/fig1-revision-mpl')
from pathlib import Path
import sys, json, pickle, hashlib, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Ellipse, FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.text import Text
import pymupdf as fitz
from render_fig4_updated_gwas import _write_high_resolution_png

HOME=Path(__file__).resolve().parents[1]
OUT=HOME/'Main_Fig/Fig1'
OLD=HOME.parent/'F1_StromalAtlas/results/fig1_20261103_v2'
DATA=HOME/'data'
STAGE=Path('/tmp/fig1-dec22-overlay-revision'); STAGE.mkdir(exist_ok=True)
CFG=json.loads((OUT/'config_used.json').read_text())
ATLAS=pickle.load(open(OLD/'prepared_plot_data.pkl','rb'))['data']
GENERAL=CFG['general_colors']; ORDER=CFG['general_order']
NAMES={'fibro':'Fibroblast','endo':'Endothelial'}
LINEAGE={'fibro':'#B84C55','endo':'#337CB5'}
BODY=28.; TITLE=BODY*1.3; LETTER=44.; W=36.; DPI=300
LEFT_HEIGHTS={'A':11.,'BC':14.,'DE':16.,'FG':14.64}
TREND_W=18.; TREND_H=5.5; SIDE_GAP=.4; RIGHT_GAP=1./9
MAIN_W=W+SIDE_GAP+TREND_W; MAIN_H=56.
COHORT_COLORS={'External':'#27394A'}
AGE=['<20','20–29','30–39','40–49','50–59','60–69','70–79','80–89','≥90']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':BODY,'font.weight':'normal',
    'axes.titlesize':TITLE,'axes.labelsize':BODY,'xtick.labelsize':BODY,'ytick.labelsize':BODY,
    'legend.fontsize':BODY,'legend.title_fontsize':BODY,'pdf.fonttype':42,'ps.fonttype':42,
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':1.,
    'figure.facecolor':'white','savefig.facecolor':'white'})
PANELS=[]; FONT_AUDIT=[]; CHECKS={}

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''): h.update(block)
    return h.hexdigest()

def dump(p,x):
    Path(p).write_text(json.dumps(x,indent=2,ensure_ascii=False,default=str)+'\n')

def panel(letter,w,h,title=None):
    fig=plt.figure(figsize=(w,h))
    fig.text(.18/w,1-.12/h,letter,fontsize=LETTER,va='top')
    if title:
        fig.text(.5,1-.20/h,title,fontsize=TITLE,ha='center',va='top')
    return fig

def save(fig,letter,slug):
    stem=STAGE/f'Fig1{letter}_{slug}'
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    errors=[]
    for t in fig.findobj(match=Text):
        if not t.get_visible() or not t.get_text(): continue
        size=t.get_fontsize()
        assert any(np.isclose(size,s) for s in [BODY,TITLE,LETTER]),(letter,t.get_text(),size)
        bb=t.get_window_extent(renderer)
        # Invisible tick labels on secondary axes have no physical extent.
        if bb.width and bb.height and (bb.x0<-.5 or bb.y0<-.5 or bb.x1>fig.bbox.width+.5 or bb.y1>fig.bbox.height+.5):
            errors.append(t.get_text())
        FONT_AUDIT.append(dict(panel=letter,text=t.get_text(),font_pt=size))
    if errors: raise ValueError(('Text outside panel',letter,errors))
    fig.savefig(stem.with_suffix('.pdf'))
    w,h=fig.get_size_inches();plt.close(fig)
    with fitz.open(stem.with_suffix('.pdf')) as doc:
        _write_high_resolution_png(doc[0],stem.with_suffix('.png'),DPI)
        doc[0].get_pixmap(matrix=fitz.Matrix(.4,.4),alpha=False).save(f'/tmp/Fig1{letter}_revision_preview.png')
    PANELS.append(dict(panel='Fig1'+letter,stem=stem.name,width_inches=w,height_inches=h))
    print('Rendered',stem.name,flush=True)

def arrow(ax,a,b,color='#607080',lw=2.5):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=28,lw=lw,color=color))

def cell_cloud(ax,x,y,color,seed=42,n=80,sx=.5,sy=.3):
    r=np.random.default_rng(seed)
    xy=r.normal(size=(n,2))*[sx,sy]+[x,y]
    ax.scatter(xy[:,0],xy[:,1],s=12,c=color,alpha=.8,edgecolors='none')

def workflow():
    h=LEFT_HEIGHTS['A'];fig=panel('A',W,h);ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,W),ylim=(0,7.4));ax.axis('off')
    # Vector diagrams are schematic; no observed UMAP or filtering data are implied.
    xs=[.85,7.15,13.05,20.25,26.0]; widths=[5.5,5.1,6.4,4.95,9.45]
    titles=['1  Data collection','2  Data screening','3  Filtering','4  Batch correction','5  Celltype annotation']
    for x,w in zip(xs,widths):
        ax.add_patch(FancyBboxPatch((x-.08,.18),w+.16,7.0,
            boxstyle='round,pad=0,rounding_size=.18',facecolor='none',
            edgecolor='#8296A9',linewidth=2.2,linestyle=(0,(5,4)),zorder=0))
    for x,w,t in zip(xs,widths,titles):
        if 'Batch' in t: t='4  Batch\ncorrection'
        ax.text(x+w/2,6.9,t,ha='center',va='top',fontsize=TITLE,color='#172E47',linespacing=1.05)
    for x,w,nx in zip(xs,widths,xs[1:]):arrow(ax,(x+w+.16,3.9),(nx-.16,3.9))
    x=xs[0];mid=x+widths[0]/2
    for yy in [5.15,4.80,4.45]:
        ax.add_patch(Rectangle((mid-1.0,yy),2,.45,fc='#E9EFF4',ec='#607080',lw=1.7))
        ax.add_patch(Ellipse((mid,yy+.45),2,.35,fc='white',ec='#607080',lw=1.7))
    ax.text(mid,5.75,'GEO',ha='center',va='center')
    ax.text(mid,3.65,'Automated retrieval',ha='center',va='center')
    for lin,yy in [('fibro',2.55),('endo',1.15)]:
        ax.text(mid,yy+.35,NAMES[lin],color=LINEAGE[lin],ha='center')
        ax.text(mid,yy-.20,f'{ATLAS[lin]["record"]["n_studies"]} GSE studies',ha='center')
    x=xs[1];mid=x+widths[1]/2
    for k,yy in enumerate([5.1,4.55,4.0]):
        ax.plot([mid-1.7,mid+1.7],[yy,yy],c='#96A9B6',lw=2)
        ax.text(mid-2.1,yy,'✓',color='#477E6D',va='center')
    ax.text(mid,2.9,'Metadata\nharmonization',ha='center',va='center',linespacing=1.4)
    ax.text(mid,1.25,'Sample / dataset QC',ha='center',va='center')
    x=xs[2];mid=x+widths[2]/2
    for lin,yy in [('fibro',4.85),('endo',3.2)]:
        ax.text(mid,yy+.5,NAMES[lin],ha='center',color=LINEAGE[lin])
        for k,v in enumerate([.45,.8,.65,1.,.75]):
            ax.add_patch(Rectangle((mid-1.4+k*.58,yy-.55),.4,v,fc=LINEAGE[lin],ec='none'))
    ax.text(mid,1.35,'aveExp(top10 DEGs)>=0.2',ha='center',va='center')
    x=xs[3];mid=x+widths[3]/2
    for j,(dx,dy,c) in enumerate([(-.8,.45,'#93B4D1'),(.7,.3,'#C8858D'),(0,-.45,'#9CBDAF')]):
        cell_cloud(ax,mid+dx,3.7+dy,c,42+j,n=75,sx=.55,sy=.32)
    ax.text(mid,2.1,'BBKNN',ha='center')
    x=xs[4];w=widths[4]
    for col,lin in enumerate(['fibro','endo']):
        cx=x+w*(.24+.51*col)
        ax.text(cx,5.60,NAMES[lin],ha='center',color=LINEAGE[lin])
        for i,state in enumerate(ORDER[lin]):
            yy=4.98-i*.56
            ax.scatter(cx-1.30,yy,s=170,c=GENERAL[state],edgecolors='none')
            ax.text(cx-.94,yy,state,va='center')
        n=ATLAS[lin]['obs'].Celltype.nunique()
        arrow(ax,(cx,1.5),(cx,.95))
        ax.text(cx,.50,f'{n} Celltypes',ha='center')
    save(fig,'A','Atlas_workflow')

def umap(lin,letter):
    d=ATLAS[lin];r=d['record'];w,h=18.,LEFT_HEIGHTS['BC']
    fig=panel(letter,w,h,NAMES[lin]+' atlas')
    fig.text(.5,1-1.0/h,f'{r["n_cells"]:,} cells | {r["n_samples"]:,} samples | {r["n_Tissue_from_Celltype"]} tissues',
             ha='center',va='top')
    ax=fig.add_axes([.06,.08,.64,.73]);lg=fig.add_axes([.72,.14,.27,.63]);lg.axis('off')
    order=np.random.default_rng(42).permutation(len(d['xy']));xy=d['xy'][order]
    values=d['obs'].Celltype_general.astype(str).to_numpy()[order]
    ax.scatter(xy[:,0],xy[:,1],c=[GENERAL[v] for v in values],s=1.1,alpha=.9,edgecolors='none',rasterized=False)
    ax.set_aspect('equal',adjustable='datalim');ax.set(xticks=[],yticks=[])
    for spine in ax.spines.values():spine.set_visible(False)
    for end in [(.21,.025),(.025,.22)]:
        ax.annotate('',xy=end,xytext=(.025,.025),xycoords='axes fraction',arrowprops=dict(arrowstyle='->',lw=1.6))
    ax.text(.22,.025,'UMAP-1',transform=ax.transAxes,va='center')
    ax.text(.025,.24,'UMAP-2',transform=ax.transAxes,rotation=90,ha='center',va='bottom')
    handles=[Line2D([],[],marker='o',ls='',color=GENERAL[s],label=s,ms=18) for s in ORDER[lin]]
    lg.legend(handles=handles,loc='center left',frameon=False,title='Subtype',handlelength=.8,handletextpad=.4,labelspacing=.7,borderaxespad=0)
    save(fig,letter,NAMES[lin]+'_Celltype_general')

def count(v):
    return f'{v/1e6:.2f}M' if v>=1e6 else (f'{v/1e3:.1f}k' if v>=10000 else f'{int(v):,}')

def coverage(kind,letter):
    w,h=18.,LEFT_HEIGHTS['DE'];fig=panel(letter,w,h,'Tissue distribution' if kind=='tissue' else 'Age-group distribution')
    labels=sorted(set(ATLAS['fibro'][kind].index)|set(ATLAS['endo'][kind].index),key=lambda x:(x!='pan',x)) if kind=='tissue' else list('ABCDEFGH')+['Unknown']
    palette=CFG['tissue_colors' if kind=='tissue' else 'age_colors']
    for col,metric in enumerate(['n_cells','n_samples']):
        left=.15+col*.465;aw=.365
        ax=fig.add_axes([left,.13,aw,.64])
        maximum=max(ATLAS[l][kind][metric].max() for l in ['fibro','endo'])*1.65
        for sign,lin in [(-1,'fibro'),(1,'endo')]:
            values=ATLAS[lin][kind].reindex(labels,fill_value=0)[metric]
            ax.barh(np.arange(len(labels)),sign*values,color=[palette[k] for k in labels],height=.76)
            for yy,v in enumerate(values):
                if v:ax.text(sign*(v+.025*maximum),yy,count(v),va='center',ha='right' if sign<0 else 'left')
        ax.axvline(0,c='#6F7B86',lw=1)
        ax.set_yticks(range(len(labels)),labels if col==0 else ['']*len(labels));ax.set_ylim(len(labels)-.5,-.5)
        ax.set_xlim(-maximum,maximum);ax.set_xticks([-maximum/1.65,0,maximum/1.65])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:count(abs(x))))
        ax.tick_params(axis='y',length=0,pad=9);ax.spines[['left','right','top']].set_visible(False)
        ax.set_xlabel('Cells' if metric=='n_cells' else 'Samples',labelpad=15)
        ax.set_title('Cell number' if metric=='n_cells' else 'Sample number',fontsize=BODY,pad=65)
        ax.text(.24,1.035,'Fibroblast',transform=ax.transAxes,ha='center',color=LINEAGE['fibro'])
        ax.text(.76,1.035,'Endothelial',transform=ax.transAxes,ha='center',color=LINEAGE['endo'])
    save(fig,letter,'tissue_summary' if kind=='tissue' else 'age_summary')

def markers(lin,letter):
    w,h=18.,LEFT_HEIGHTS['FG'];fig=panel(letter,w,h)
    tab=pd.read_csv(OUT/'Fig1HI_marker_display_values.csv');tab=tab[tab.lineage.eq(NAMES[lin])]
    groups=ORDER[lin];genes=list(dict.fromkeys(tab.gene))
    # The saved display table is the exact previous normalized expression/fraction data.
    values=tab.set_index(['subtype','gene']).reindex(pd.MultiIndex.from_product([groups,genes]))
    assert len(values)==len(tab) and values.gene_scaled_mean.notna().all()
    ax=fig.add_axes([.13,4.032/h,.69,(h-1.632-4.032)/h]);xx,yy=np.meshgrid(range(len(genes)),range(len(groups)))
    cmap=LinearSegmentedColormap.from_list('white_red',['#FFFFFF','#F7D5D8','#D77D86','#B84C55','#8D1524'])
    dots=ax.scatter(xx.ravel(),yy.ravel(),s=1300*values.fraction_expressing.to_numpy(),
                    c=values.gene_scaled_mean.to_numpy(),cmap=cmap,norm=PowerNorm(gamma=.7,vmin=0,vmax=1),
                    edgecolors='#7F5A5D',linewidths=.65)
    ax.set_xticks(range(len(genes)),genes,rotation=65,ha='right',rotation_mode='anchor')
    ax.set_yticks(range(len(groups)),groups);ax.set(xlim=(-.7,len(genes)-.3),ylim=(len(groups)-.5,-1.5))
    ax.tick_params(length=0,pad=12)
    for spine in ax.spines.values():spine.set_visible(False)
    # Brackets retain the original marker-set groups and gene ordering.
    original=ATLAS[lin]['marker'].drop_duplicates('gene').set_index('gene').marker_set
    for state in groups:
        positions=[i for i,g in enumerate(genes) if original[g]==state]
        if positions:
            a,b=min(positions),max(positions)
            ax.plot([a-.3,b+.3],[-.82,-.82],lw=3,c=GENERAL[state],clip_on=False)
            ax.text((a+b)/2,-1.08,state,ha='center',va='center')
    cax=fig.add_axes([.85,.38,.02,.44]);cb=fig.colorbar(dots,cax=cax,ticks=[0,.5,1]);cb.set_label('Mean expression\n(per-gene 0–1)',labelpad=12)
    if cb.solids is not None:cb.solids.set_rasterized(False)
    handles=[Line2D([],[],ls='',marker='o',ms=np.sqrt(1300*f),mfc='#D77D86',mec='#7F5A5D',label=f'{int(f*100)}%') for f in [.05,.25,.5,1]]
    legend=fig.legend(handles=handles,title='Cells expressing (%)',loc='lower center',bbox_to_anchor=(.52,.015),frameon=False,ncol=4,
               columnspacing=1.25,handletextpad=.6,labelspacing=.55)
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    gap=min(t.get_window_extent(renderer).y0 for t in ax.get_xticklabels())-legend.get_window_extent(renderer).y1
    assert gap>8,('Gene labels intersect dot-size legend',lin,gap)
    save(fig,letter,NAMES[lin]+'_markers')

def ptext(v):return 'n/a' if not np.isfinite(v) else (f'{v:.2g}' if v<.01 else f'{v:.3f}')

def trend(lin,state,letter):
    w,h=TREND_W,TREND_H;fig=panel(letter,w,h)
    fig.text(.5,1-.18/h,state,color=GENERAL[state],ha='center',va='top',fontsize=TITLE)
    summary=pd.read_csv(DATA/f'{lin}_full_general_trend_summary.csv')
    tests=pd.read_csv(DATA/f'{lin}_all_trend_tests.csv')
    ax=fig.add_axes([1.45/w,1.15/h,16.05/w,2.85/h])
    handles=[];maximum=.5
    for col,cohort in enumerate(['Atlas','External']):
        g=summary[summary.Subtype.eq(state)&summary.cohort.eq(cohort)].set_index('Age_bin').reindex(range(9))
        t=tests[tests.Subtype.eq(state)&tests.Level.eq('Celltype_general')&tests.cohort.eq(cohort)]
        assert len(t)==1 and g['mean'].notna().all();t=t.iloc[0]
        color=GENERAL[state] if cohort=='Atlas' else COHORT_COLORS['External']
        label=f'{cohort}: p={ptext(t.P_adjusted)}, q={ptext(t.FDR_adjusted)}'
        line,=ax.plot(range(9),g['mean'],marker='o' if cohort=='Atlas' else 's',ls='-',c=color,ms=8,lw=2.6,label=label)
        handles.append(line)
        ok=g.CI_low.notna()
        ax.errorbar(np.arange(9)[ok],g.loc[ok,'mean'],yerr=[g.loc[ok,'mean']-g.loc[ok,'CI_low'],g.loc[ok,'CI_high']-g.loc[ok,'mean']],fmt='none',c=color,lw=1.5,capsize=4)
        maximum=max(maximum,float(g['mean'].max()),float(g.CI_high.max()))
    ax.set(xlim=(-.4,8.4),ylim=(0,maximum*1.13))
    ax.set_xticks(range(9),AGE);ax.yaxis.set_major_locator(MaxNLocator(nbins=4,min_n_ticks=3))
    ax.set_ylabel('Proportion (%)',labelpad=10);ax.set_xlabel('Age (years)',labelpad=10)
    ax.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,1.035),ncol=2,frameon=False,
              labelcolor='linecolor',handlelength=1.8,columnspacing=1.0,handletextpad=.5,borderaxespad=0)
    CHECKS.setdefault('displayed_age_effect_tests',[]).extend([
        dict(panel=letter,subtype=state,cohort=cohort,p=float(t.P_adjusted),q=float(t.FDR_adjusted))
        for cohort in ['Atlas','External']
        for _,t in tests[tests.Subtype.eq(state)&tests.Level.eq('Celltype_general')&tests.cohort.eq(cohort)].iterrows()])
    save(fig,letter,NAMES[lin]+'_'+state+'_age_proportion')

def compose():
    rows=[(['A'],LEFT_HEIGHTS['A']),(['B','C'],LEFT_HEIGHTS['BC']),(['D','E'],LEFT_HEIGHTS['DE']),(['F','G'],LEFT_HEIGHTS['FG'])]
    doc=fitz.open();page=doc.new_page(width=MAIN_W*72,height=MAIN_H*72)
    y=0.;placements=[]
    for letters,h in rows:
        for i,l in enumerate(letters):
            record=next(r for r in PANELS if r['panel']=='Fig1'+l);w=W/len(letters)
            assert np.isclose(record['width_inches'],w) and np.isclose(record['height_inches'],h)
            rect=fitz.Rect(i*w*72,y*72,(i+1)*w*72,(y+h)*72)
            with fitz.open(STAGE/(record['stem']+'.pdf')) as source:page.show_pdf_page(rect,source,0)
            placements.append(dict(panel=l,x_inches=i*w,y_inches=y,width_inches=w,height_inches=h,scale=1.))
        y+=h+.12
    assert np.isclose(y-.12,MAIN_H)
    for i,l in enumerate('HIJKLMNOPQ'):
        record=next(r for r in PANELS if r['panel']=='Fig1'+l)
        assert np.isclose(record['width_inches'],TREND_W) and np.isclose(record['height_inches'],TREND_H)
        x=W+SIDE_GAP;y=i*(TREND_H+RIGHT_GAP)
        rect=fitz.Rect(x*72,y*72,(x+TREND_W)*72,(y+TREND_H)*72)
        with fitz.open(STAGE/(record['stem']+'.pdf')) as source:page.show_pdf_page(rect,source,0)
        placements.append(dict(panel=l,x_inches=x,y_inches=y,width_inches=TREND_W,height_inches=TREND_H,scale=1.))
    assert np.isclose(y+TREND_H,MAIN_H)
    target=STAGE/'Fig1_StromalAtlas_main.pdf';doc.save(target,garbage=4,deflate=True);doc.close()
    with fitz.open(target) as doc:
        _write_high_resolution_png(doc[0],target.with_suffix('.png'),DPI)
        doc[0].get_pixmap(matrix=fitz.Matrix(.32,.32),alpha=False).save('/tmp/Fig1_revision_overview.png')
    dump(STAGE/'Fig1_StromalAtlas_main_layout.json',dict(width_inches=MAIN_W,height_inches=MAIN_H,placements=placements,body_font_pt=BODY,title_font_pt=TITLE,panel_letter_font_pt=LETTER,composition_scale=1.,layout='A–G left block; H–Q one right-hand column aligned with top of A',previous_canvas_inches=[36,72.56]))

def validate():
    expected=list('ABCDEFGHIJKLMNOPQ');assert [p['panel'][4:] for p in PANELS]==expected
    with fitz.open(STAGE/'Fig1_StromalAtlas_main.pdf') as doc:
        p=doc[0];text=p.get_text()
        for val in ['848 GSE studies','748 GSE studies','32 Celltypes','38 Celltypes','aveExp(top10 DEGs)>=0.2','BBKNN','Fibroblast atlas','Endothelial atlas']:
            assert val in text,val
        assert text.count('Proportion (%)')==10
        assert text.count('Atlas: p=')==10 and text.count('External: p=')==10
        assert 'composition by age' not in text
        spans=[s for b in p.get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans']]
        sizes={l:[s['size'] for s in spans if s['text']==l] for l in expected}
        for l in expected:assert any(np.isclose(s,LETTER) for s in sizes[l]),(l,sizes[l])
    CHECKS.update(status='passed',studies={l:ATLAS[l]['record']['n_studies'] for l in ATLAS},
        fine_celltypes={l:ATLAS[l]['obs'].Celltype.nunique() for l in ATLAS},
        body_font_pt=BODY,title_font_pt=TITLE,title_to_legend_ratio=1.3,panel_letter_font_pt=LETTER,
        main_panels=expected,trend_subtypes=ORDER,trend_axes=10,trend_curves=20,source_statistics_recomputed=False,
        curve_colors=dict(Atlas='Canonical subtype color',External=COHORT_COLORS['External']),
        legend_statistics='P_adjusted paired with FDR_adjusted from frozen all_trend_tests tables',
        canvas_inches=[MAIN_W,MAIN_H],height_reduction_percent=100*(1-MAIN_H/72.56),
        source_umap_cells_per_lineage=160000,marker_mapping='Saved per-gene scaled means; white-to-red; PowerNorm gamma .7; dot area proportional to fraction expressing',
        main_panel_scaling='1.0 for every panel; fonts remain physically identical across composition',
        standalone_full_and_30_90='Existing independent sensitivity/hierarchical sheets preserved; not part of this main figure')
    dump(STAGE/'revision_validation.json',CHECKS)
    pd.DataFrame(FONT_AUDIT).to_csv(STAGE/'font_audit.csv',index=False)

def commit():
    # Preserve the two tissue UMAPs exactly, as explicitly requested.
    extended=HOME/'ExtendedFig';extended.mkdir(exist_ok=True)
    moved=[]
    for stem in ['Fig1D_Fibroblast_Tissue_from_Celltype','Fig1E_Endothelial_Tissue_from_Celltype']:
        for ext in ['.pdf','.png']:
            src=OUT/(stem+ext);dst=extended/src.name
            if src.exists():
                if dst.exists():assert sha(src)==sha(dst)
                digest=sha(src);shutil.move(str(src),str(dst));assert sha(dst)==digest
            else:digest=sha(dst)
            moved.append(dict(path=str(dst),sha256=digest))
    superseded=['Fig1F_tissue_summary','Fig1G_age_summary','Fig1H_Fibroblast_markers','Fig1I_Endothelial_markers',
                'Fig1J_Fibroblast_age_proportion','Fig1K_Endothelial_age_proportion']
    for p in STAGE.glob('*'):
        if p.suffix in ['.pdf','.png'] or p.name in ['Fig1_StromalAtlas_main_layout.json','font_audit.csv','revision_validation.json']:
            shutil.copy2(p,OUT/p.name)
    for stem in superseded:
        for ext in ['.pdf','.png']:(OUT/(stem+ext)).unlink(missing_ok=True)
    records=[dict(panel=p['panel'],path=str(OUT/p['stem']),width_inches=p['width_inches'],height_inches=p['height_inches']) for p in PANELS]
    pd.DataFrame(records).to_csv(OUT/'panel_index.csv',index=False)
    cfg=CFG.copy();cfg.update(figure_size=[MAIN_W,MAIN_H],legend_fontsize=BODY,
        legend_title_fontsize=BODY,statistics_fontsize=BODY,main_panels='ABCDEFGHIJKLMNOPQ',
        style_policy='Native-size coordinated main panels; body 28pt, titles 36.4pt, letters 44pt; no composition scaling',
        rendering_entry_point=str(Path(__file__).resolve()))
    dump(OUT/'config_used.json',cfg)
    dump(OUT/'extended_panel_move_validation.json',moved)
    (OUT/'figure_caption.md').write_text('''Figure 1. Construction and composition of the stromal atlas. (A) GEO retrieval, metadata harmonization and sample/dataset quality control, lineage filtering using aveExp(top10 DEGs)>=0.2, BBKNN batch correction, and subtype/fine-celltype annotation. The Fibroblast and Endothelial atlases contain 848 and 748 distinct studies and 32 and 38 fine Celltypes, respectively. Workflow icons are schematic. (B,C) Subtype-colored UMAP views of the Fibroblast and Endothelial atlases; existing fixed stratified display cells and coordinates are retained. Counts describe the full respective atlas. (D,E) Tissue and original age-group distributions of cells and samples. Tissue is the existing Celltype suffix annotation; tissue sample counts can overlap across categories and should not be summed to obtain atlas sample totals. Age-group categories retain their original definitions, including Unknown. (F,G) Marker expression by subtype: white-to-red represents saved per-gene 0–1 scaled mean expression, and dot area represents the fraction of cells expressing each gene. (H–K) Atlas and External age-associated composition for Myfibro, eFibro, iFibro and qFibro. (L–Q) The corresponding comparisons for ArtEC, CapEC, VenEC, EndoMT, MCs and LEC. Trends use numeric ages and the original nine numeric age bins, distinct from the categorical summary in E. Points are sample/specimen-level means of proportions among all included cells of the lineage, with GSE-bootstrap 95% confidence intervals; single-study bins have no interval. ρ is the original sample-level Spearman correlation; βadj is the original adjusted slope in percentage points per decade; q is the original BH-adjusted age-effect P value, retaining the full original testing families. No curve selection, tests, normalization, or source data are changed in this revision. These exploratory cohort comparisons do not establish replicated age effects or causality. The original tissue UMAP panels were moved byte-for-byte to ../../ExtendedFig/ and are excluded from this main figure. Independent full and 30–90 sensitivity sheets are preserved separately and are not the main H–Q panels.\n''')
    (OUT/'panel_mapping.md').write_text('# Current Fig1 panels\n\n'+ '\n'.join(f'- {p["panel"]}: {p["stem"]}' for p in PANELS)+'\n\nOriginal D/E tissue UMAPs: ../../ExtendedFig/ (unchanged). Legacy standalone full / 30–90 sheets remain separate and are not included in the main-panel index.\n')
    (OUT/'README.md').write_text('Fig1 A–Q was rebuilt with code/render_fig1_revision.py. All main-panel PDFs are composed at native size, without font scaling. All body text is 28pt; centered main titles are 36.4pt; panel letters are 44pt. Main and panel PNGs are lossless 300-dpi renders of the PDFs. The source embeddings, summary tables, marker values, trend means/intervals and tests remain unchanged. See revision_validation.json, font_audit.csv, figure_caption.md and panel_mapping.md. Original tissue UMAP D/E PDFs and PNGs were moved unchanged to ../../ExtendedFig/.\n')
    caption=(OUT/'figure_caption.md').read_text().replace(
        'ρ is the original sample-level Spearman correlation; βadj is the original adjusted slope in percentage points per decade; q is the original BH-adjusted age-effect P value, retaining the full original testing families.',
        'Each subtype has a single shared axis with both cohorts. Atlas uses its canonical subtype color; External uses dark blue-grey. Colored legends report p (the original adjusted age-effect P value, P_adjusted) and its corresponding BH q value (FDR_adjusted), retaining the full original testing families. Unavailable statistics are displayed as n/a.')
    (OUT/'figure_caption.md').write_text(caption)
    with (OUT/'README.md').open('a') as f:
        f.write('Current layout: A–G in the left block; H–Q form one right-hand column starting next to A. Canvas: 54.4 × 56 inches, compared with the previous 36 × 72.56 inches. Each trend has one shared axis and two cohort curves, with the same original means, confidence intervals and matched adjusted p/q values.\n')
    notebook=OUT/'Fig1_StromalAtlas.ipynb'
    if notebook.exists():
        nb=json.loads(notebook.read_text())
        cell_sources=[
            ('markdown','# Fig1: Stromal atlas, A–Q\n\nUpdated 2026-12-22. The adjacent panel index describes the current main figure. Original tissue UMAP panels are preserved in ../../ExtendedFig/.\n'),
            ('code',f"from pathlib import Path\nimport sys, subprocess\nHOME=Path({str(HOME)!r})\nOUT=HOME/'Main_Fig/Fig1'\nREBUILD=False\nif REBUILD:\n    subprocess.run([sys.executable,str(HOME/'code/render_fig1_revision.py')],check=True)\n"),
            ('code',"from IPython.display import display, Image\ndisplay(Image(filename=str(OUT/'Fig1_StromalAtlas_main.png'),width=1000))\n"),
            ('code',"import pandas as pd\ndisplay(pd.read_csv(OUT/'panel_index.csv'))\n")]
        nb['cells']=[dict(cell_type=kind,metadata={},source=source.splitlines(keepends=True),
                    **({'execution_count':None,'outputs':[]} if kind=='code' else {})) for kind,source in cell_sources]
        dump(notebook,nb)
    dump(OUT/'source_code_sha256.json',{str(p.relative_to(HOME)):sha(p) for p in [Path(__file__).resolve(),HOME/'code/render_fig4_updated_gwas.py']})
    dump(OUT/'redistribution_validation.json',dict(status='passed',current_policy='Coordinated A–Q main panels at native composition size; original scientific values retained',details=str(OUT/'revision_validation.json')))
    # Root index must not continue to advertise obsolete main panel letters/files.
    idx=HOME/'panel_index.csv'
    if idx.exists():
        previous=pd.read_csv(idx);previous=previous[~previous.panel.astype(str).str.startswith('Fig1')]
        pd.concat([previous,pd.DataFrame(records)],ignore_index=True).to_csv(idx,index=False)
    files=sorted(p for root in [HOME/'Main_Fig',extended] for p in root.rglob('*') if p.is_file())
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in files]).to_csv(HOME/'output_manifest.csv',index=False)
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size) for p in files]).to_csv(HOME/'current_directory_inventory.csv',index=False)
    print('Committed validated Fig1 A–Q and original ExtendedFig panels.',flush=True)

def main():
    inputs=[OLD/'prepared_plot_data.pkl',OUT/'Fig1HI_marker_display_values.csv']
    inputs += [DATA/f'{l}_{s}.csv' for l in ['fibro','endo'] for s in ['full_general_trend_summary','all_trend_tests']]
    source_hashes={str(p):sha(p) for p in inputs}
    others={str(p):sha(p) for d in ['Fig2','Fig3','Fig4','Fig5'] for p in (HOME/'Main_Fig'/d).rglob('*') if p.suffix in ['.pdf','.png']}
    if '--resume-initial' in sys.argv:
        for letter,slug in [('A','Atlas_workflow'),('B','Fibroblast_Celltype_general'),('C','Endothelial_Celltype_general'),
                            ('D','tissue_summary'),('E','age_summary'),('F','Fibroblast_markers'),('G','Endothelial_markers')]:
            if '--refresh-markers' in sys.argv and letter in ['F','G']:
                markers('fibro' if letter=='F' else 'endo',letter)
                continue
            stem=STAGE/f'Fig1{letter}_{slug}'
            assert stem.with_suffix('.png').exists()
            with fitz.open(stem.with_suffix('.pdf')) as d:
                PANELS.append(dict(panel='Fig1'+letter,stem=stem.name,width_inches=d[0].rect.width/72,height_inches=d[0].rect.height/72))
                for b in d[0].get_text('dict')['blocks']:
                    for line in b.get('lines',[]):
                        for s in line['spans']:FONT_AUDIT.append(dict(panel=letter,text=s['text'],font_pt=s['size']))
    else:
        workflow();umap('fibro','B');umap('endo','C');coverage('tissue','D');coverage('age','E');markers('fibro','F');markers('endo','G')
    letters=iter('HIJKLMNOPQ')
    for lin in ['fibro','endo']:
        for state in ORDER[lin]:trend(lin,state,next(letters))
    compose();validate()
    assert all(sha(p)==v for p,v in source_hashes.items())
    assert all(sha(p)==v for p,v in others.items())
    CHECKS.update(source_sha256=source_hashes,other_figure_files_verified_unchanged=len(others))
    dump(STAGE/'revision_validation.json',CHECKS)
    commit()

if __name__=='__main__':main()
