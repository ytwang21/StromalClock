#!/usr/bin/env python3
"""Keep existing artwork intact; assemble the redistributed figures inside this delivery only.

Existing panels are copied or embedded from the pre-edit archive. Only panel letters
are changed when necessary. New panels use the project's original plotting style.
"""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/stromal-original-style-mpl')
from pathlib import Path
import sys,json,hashlib,shutil,io,textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Rectangle,Ellipse
from matplotlib.lines import Line2D
from PIL import Image
import pymupdf as fitz

HOME=Path(__file__).resolve().parents[1]
PROJECT=HOME.parent
ARCHIVE=PROJECT  # restored original artwork, verified by source hashes
OUT=HOME/'Main_Fig'
F1=OUT/'Fig1'
F2=OUT/'Fig2'
F3=OUT/'Fig3'
OLD1=ARCHIVE/'F1_StromalAtlas/results/fig1_20261103_v2'
OLD2=ARCHIVE/'F2_ModelPerformance'
OLD3=ARCHIVE/'F3_ds_analysis/F3_figure'
DATA=HOME/'data';DPI=300
COLORS=json.loads((OLD1/'config_used.json').read_text())['general_colors']
AGE_LABELS=['<20','20–29','30–39','40–49','50–59','60–69','70–79','80–89','≥90']
INDEX=[];REUSE=[]

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,data):Path(p).write_text(json.dumps(data,indent=2,ensure_ascii=False,default=str)+'\n')
def setup():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':'black',
      'axes.labelcolor':'black','xtick.color':'black','ytick.color':'black','pdf.fonttype':42,
      'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,
      'savefig.facecolor':'white','figure.facecolor':'white','axes.titlesize':12})

def record(stem,panel,mode,source=None):
    stem=Path(stem)
    with fitz.open(stem.with_suffix('.pdf')) as d:w,h=d[0].rect.width/72,d[0].rect.height/72
    INDEX.append(dict(panel=panel,path=str(stem),description=mode,width_inches=w,height_inches=h))
    if source:REUSE.append(dict(panel=panel,source=str(source),source_sha256=sha(source),output=str(stem.with_suffix('.pdf')),mode=mode))

def export_pdf(doc,stem):
    stem=Path(stem);stem.parent.mkdir(parents=True,exist_ok=True)
    doc.save(stem.with_suffix('.pdf'),garbage=4,deflate=True)
    pix=doc[0].get_pixmap(matrix=fitz.Matrix(DPI/72,DPI/72),alpha=False);pix.set_dpi(DPI,DPI);pix.save(stem.with_suffix('.png'))

def save(fig,stem,panel,description):
    stem=Path(stem);stem.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(stem.with_suffix('.pdf'));fig.savefig(stem.with_suffix('.png'),dpi=DPI);plt.close(fig);record(stem,panel,description)
    return stem

def reuse(source,stem,panel,old_letter=None,new_letter=None):
    """Keep original appearance. If needed, edit only the isolated panel-letter span."""
    source=Path(source);stem=Path(stem);stem.parent.mkdir(parents=True,exist_ok=True)
    if not old_letter or old_letter==new_letter:
        for ext in ['.pdf','.png']:shutil.copy2(source.with_suffix(ext),stem.with_suffix(ext))
        assert sha(source)==sha(stem.with_suffix('.pdf'))
        record(stem,panel,'Original PDF/PNG copied byte-for-byte',source);return stem
    d=fitz.open(source);p=d[0]
    spans=[s for b in p.get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans'] if s['text'].strip()==old_letter]
    if not spans:raise ValueError('Original panel letter missing: '+str(source))
    s=max(spans,key=lambda x:x['size']);box=fitz.Rect(s['bbox']);font=fm.findfont(fm.FontProperties(family='DejaVu Sans',weight='bold' if 'Bold' in s['font'] else 'normal'))
    # Cover only the old letter rather than rewriting the 160,000-point vector
    # content stream. Every original plot object remains intact underneath.
    p.draw_rect(box & p.rect,color=None,fill=(1,1,1),overlay=True)
    p.insert_font(fontname='OriginalPanelLetter',fontfile=font)
    p.insert_text(s['origin'],new_letter,fontname='OriginalPanelLetter',fontsize=s['size'],color=(0,0,0))
    # Pixel-level check against the source PDF outside the letter rectangle at 72 dpi.
    with fitz.open(source) as original:
        a=original[0].get_pixmap(alpha=False);b=p.get_pixmap(alpha=False)
        aa=np.frombuffer(a.samples,np.uint8).reshape(a.height,a.width,a.n);bb=np.frombuffer(b.samples,np.uint8).reshape(b.height,b.width,b.n)
        changed=np.any(aa!=bb,axis=2);mask=np.ones(changed.shape,bool)
        x0=max(0,int(box.x0)-4);x1=min(a.width,int(box.x1)+20);y0=max(0,int(box.y0)-4);y1=min(a.height,int(box.y1)+4)
        mask[y0:y1,x0:x1]=False
        assert not changed[mask].any(),('Existing artwork changed outside panel letter',source.name)
    export_pdf(d,stem);d.close()
    record(stem,panel,'Original artwork; panel letter only '+old_letter+' → '+new_letter,source);return stem

def title(fig,letter,text):
    fig.text(.025,.97,letter,fontsize=22,weight='bold',va='top',color='black')
    fig.text(.075 if fig.get_figwidth()<10 else .057,.966,text,fontsize=15,weight='bold',va='top',color='black')

def fine_palette():
    from unified_palette import FINE
    return FINE.copy()


def workflow():
    """User-specified GEO/QC/marker-threshold/BBKNN/annotation schematic."""
    fig=plt.figure(figsize=(20,5.6))
    # Match the regular-weight B/C letter size after composition (23.66 pt).
    fig.text(.004,.985,'A',fontsize=34.63161777,weight='normal',va='top')
    blue='#003DFF';navy='#0B3568';red='#DB4854';batchblue='#2474B5'
    # Extra width for direct labels on the seven requested annotation examples.
    bounds=[(.018,.155),(.185,.163),(.36,.17),(.545,.135),(.695,.29)]
    heads=['Data collection','Data screening','Filtering strategy','BBKNN','Celltype annotation']
    rng=np.random.default_rng(42);axes=[]
    for i,((left,width),heading) in enumerate(zip(bounds,heads)):
        ax=fig.add_axes([left,.055,width,.79]);axes.append(ax)
        ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
        ax.scatter(.055,.95,s=540,c=navy,clip_on=False)
        ax.text(.055,.95,str(i+1),ha='center',va='center',fontsize=18,weight='bold',color='white')
        ax.text(.145,.95,heading,fontsize=21,weight='bold',color=blue,va='center')
        if i<4:
            # Arrows sit between stages and do not cross text or glyphs.
            ax.annotate('',xy=(1.14,.54),xytext=(.95,.54),xycoords='axes fraction',
                arrowprops=dict(arrowstyle='-|>',lw=2.8,color=blue,mutation_scale=22,shrinkA=0,shrinkB=0),annotation_clip=False)
    # 1: GEO database -> crawler script -> downloaded expression files.
    ax=axes[0]
    for j in range(3):
        y=.59+j*.065
        ax.add_patch(Rectangle((.12,y),.42,.075,fc='#DEE5EF',ec='#72859A',lw=1.2))
        ax.add_patch(Ellipse((.33,y+.075),.42,.045,fc='#EBEEF4',ec='#72859A',lw=1.2))
    ax.text(.33,.68,'GEO',fontsize=28,weight='bold',ha='center',va='center',color=navy)
    ax.add_patch(Rectangle((.64,.59),.28,.20,fc='white',ec=navy,lw=1.5))
    ax.plot([.64,.92],[.75,.75],color=navy,lw=1)
    ax.text(.78,.665,'</>',fontsize=25,ha='center',va='center',color=blue)
    ax.annotate('',xy=(.61,.685),xytext=(.55,.685),arrowprops=dict(arrowstyle='->',color=blue,lw=1.8))
    ax.text(.51,.42,'Automated crawler',ha='center',fontsize=21,weight='bold')
    ax.text(.51,.27,'Public scRNA-seq',ha='center',fontsize=20)
    # 2: Explicit harmonization plus sample/dataset eligibility QC.
    ax=axes[1]
    ax.add_patch(Rectangle((.27,.55),.42,.25,fc='white',ec=navy,lw=1.5))
    for y in [.74,.66,.58]:
        ax.plot([.34,.50],[y,y],color='#72859A',lw=2)
        ax.plot([.55,.59,.66],[y,y-.025,y+.035],color='#009E73',lw=2.3)
    ax.text(.50,.43,'Metadata\nharmonization',ha='center',va='top',fontsize=21,linespacing=1.15)
    ax.text(.50,.18,'Sample / dataset QC',ha='center',fontsize=20,weight='bold')
    # 3: Qualitative threshold illustration, without inventing a numeric cutoff.
    ax=axes[2]
    for y,label,color,length in [(.70,'Fibroblast','#B84C55',.80),(.41,'Endothelial','#337CB5',.71)]:
        ax.text(.06,y+.10,label,fontsize=21,weight='bold',va='bottom',color=color)
        for k in range(8):
            ax.add_patch(Rectangle((.065+k*.108,y-.025),.09,.07,fc=color if k<round(length*8) else '#E4E4E4',ec='white',lw=.5))
        ax.plot([.65,.65],[y-.065,y+.085],color='#333333',ls='--',lw=1.7)
        ax.text(.65,y+.07,'θ',fontsize=19,ha='center',va='bottom')
    ax.text(.50,.12,'Marker-list thresholds',ha='center',fontsize=20,weight='bold')
    # 4: Batch-balanced neighborhood schematic (synthetic points, no UMAP data).
    ax=axes[3]
    z=rng.normal(0,[.15,.11],(70,2));z[:,0]+=.50;z[:,1]+=.56
    for ii in range(0,70,5):
        distances=((z-z[ii])**2).sum(axis=1)
        for jj in np.argsort(distances)[1:5]:
            ax.plot(z[[ii,jj],0],z[[ii,jj],1],color='#C2CAD3',lw=.7,zorder=1)
    ax.scatter(z[::2,0],z[::2,1],s=29,c=red,alpha=.85,lw=0,zorder=2)
    ax.scatter(z[1::2,0],z[1::2,1],s=29,c=batchblue,alpha=.85,lw=0,zorder=2)
    # 5: Directly labeled example clusters, rather than a paragraph of celltypes.
    ax=axes[4];fine=fine_palette()
    examples=[('CapEC_ESAM_pan','CapEC\nESAM\n(pan)','CapEC'),('ArtEC_CXCL12_pan','ArtEC\nCXCL12\n(pan)','ArtEC'),
      ('CapEC_CD93_pan','CapEC\nCD93\n(pan)','CapEC'),('EndoMT_C1R_pan','EndoMT\nC1R\n(pan)','EndoMT')]
    fibro=[('eFibro_COL6A3_pan','eFibro\nCOL6A3\n(pan)','eFibro'),('eFibro_COL3A1_pan','eFibro\nCOL3A1\n(pan)','eFibro'),
      ('eFibro_COL1A2_pan','eFibro\nCOL1A2\n(pan)','eFibro')]
    for label,items,xs,y in [('Endothelial',examples,[.12,.37,.62,.87],.69),('Fibroblast',fibro,[.17,.50,.83],.27)]:
        ax.text(.015,y+.155,label,fontsize=21,weight='bold',va='center',color='#B84C55' if label=='Fibroblast' else '#337CB5')
        for (celltype,display,state),x in zip(items,xs):
            pts=rng.normal(0,[.026,.027],(35,2));pts[:,0]+=x;pts[:,1]+=y
            ax.scatter(pts[:,0],pts[:,1],s=24,c=COLORS[state],lw=0,alpha=.9)
            ax.text(x,y-.065,display,ha='center',va='top',fontsize=18,linespacing=1.05)
    return save(fig,F1/'Fig1A_Atlas_workflow','Fig1A',
        'GEO automated crawler; metadata and sample/dataset QC; fibroblast/endothelial marker-list thresholds; BBKNN; directly labeled example celltypes. Schematic glyphs, not measured embeddings.')

def trends(lin,letter,fine):
    name={'fibro':'Fibroblast','endo':'Endothelial'}[lin];sel=pd.read_csv(DATA/f'{lin}_selected_trends.csv');summ=pd.read_csv(DATA/f'{lin}_trend_summary.csv');tests=pd.read_csv(DATA/f'{lin}_all_trend_tests.csv')
    state={'fibro':'eFibro','endo':'ArtEC'}[lin]
    sel=sel[sel.Level.eq('Celltype_general')&sel.Subtype.eq(state)]
    assert len(sel)==1
    height=3.267
    fig=plt.figure(figsize=(7,height))
    fig.text(.025,1-.18/height,letter,fontsize=22,weight='bold',va='top')
    for j,c in enumerate(['Atlas','External']):
        n=int(tests[tests.cohort.eq(c)].iloc[0].n_units)
        fig.text(.315+j*.465,1-.65/height,f'{c} · n={n:,}',ha='center',fontsize=11,weight='bold')
    for i,r in enumerate(sel.itertuples()):
        color=COLORS[r.Subtype] if r.Level=='Celltype_general' else fine[r.Subtype]
        for j,c in enumerate(['Atlas','External']):
            ax=fig.add_axes([.13+j*.465,(height-2.4868)/height,.37,1.311/height]);g=summ[summ.Subtype.eq(r.Subtype)&summ.Level.eq(r.Level)&summ.cohort.eq(c)].set_index('Age_bin').reindex(range(9))
            ax.plot(range(9),g['mean'],'o-',c=color,ms=4,lw=1.6)
            ok=g.CI_low.notna();ax.errorbar(np.arange(9)[ok],g.loc[ok,'mean'],yerr=[g.loc[ok,'mean']-g.loc[ok,'CI_low'],g.loc[ok,'CI_high']-g.loc[ok,'mean']],fmt='none',c=color,lw=1,capsize=2.5)
            ax.set(xlim=(-.4,8.4),ylim=(0,max(1,float(g.CI_high.max() if g.CI_high.notna().any() else g['mean'].max()))*1.65))
            ax.set_xticks(range(9),AGE_LABELS,rotation=45,ha='right',fontsize=12);ax.tick_params(axis='y',labelsize=12)
            if j==0:ax.set_ylabel('Proportion (%)',fontsize=13.5)
            s=tests[tests.Subtype.eq(r.Subtype)&tests.Level.eq(r.Level)&tests.cohort.eq(c)].iloc[0]
            if np.isfinite(s.FDR_adjusted):txt=f'ρ={s.rho:.2f}\nβadj={s.beta_pp_per_decade:+.2f}; q={s.FDR_adjusted:.2g}'
            else:txt=f'ρ={s.rho:.2f}\nadjusted test unavailable'
            ax.text(.02,.98,txt,transform=ax.transAxes,va='top',fontsize=10.65,bbox=dict(fc='white',ec='none',alpha=.85,pad=.3))
            if j==0:ax.set_title(r.Subtype,loc='left',fontsize=15,weight='bold',pad=12)
    return save(fig,F1/f'Fig1{letter}_{name}_age_proportion','Fig1'+letter,'Main panel: '+state+' only; Atlas/External full original age range; no composition title; original saved statistics and CI unchanged')

def enrichment(stem,panel,lineage=None):
    d=pd.read_csv(DATA/'overall_enrichment_displayed.csv');groups=['GO','KEGG','Reactome','MSigDB Hallmark'];fig=plt.figure(figsize=(14,9.3));title(fig,'C','Overall functional enrichment of stable genes')
    heights={g:max(1,int(d[d.Display_group.eq(g)].groupby('lineage').size().max())) for g in groups}
    for j,lin in enumerate(['Fibroblast','Endothelial']):
        fig.text(.04+j*.50,.90,lin,fontsize=12,weight='bold');ax=fig.add_axes([.33+j*.5,.23,.145,.61]);ys=[];labels=[];rows=[];y=0
        for group in groups:
            start=y;z=d[d.lineage.eq(lin)&d.Display_group.eq(group)].sort_values(['FDR','P_value'])
            ax.text(-2.08,start-.8,group,transform=ax.get_yaxis_transform(),weight='bold',fontsize=10)
            if z.empty:ys.append(y);labels.append('No pathway at FDR < 0.10');rows.append(None)
            for r in z.itertuples():
                import re
                term=re.sub(r'\s*\(GO:\d+\)','',r.Term).replace('_',' ')
                if group=='GO':term+=' ['+r.Database.split('_')[-1]+']'
                ys.append(y);labels.append('\n'.join(textwrap.wrap(term,40)));rows.append(r);y+=1
            y=start+heights[group]+1.5
        for yy,r in zip(ys,rows):
            if r is None:continue
            color=plt.cm.viridis(min(-np.log10(max(r.FDR,1e-12))/3,1))
            ax.scatter(r.Gene_ratio,yy,s=18+7*r.Overlap,fc=color if r.FDR<.05 else 'white',ec=color if r.FDR>=.05 else '#555555',lw=.9)
        ax.set_yticks(ys,labels,fontsize=9);ax.set_ylim(y-.6,-1.3);ax.set_xlim(left=0);ax.set_xlabel('Gene ratio');ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0);ax.xaxis.set_major_locator(plt.MaxNLocator(3))
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0,3),cmap='viridis'),cax=fig.add_axes([.35,.14,.23,.015]),orientation='horizontal');cb.set_label('−log10(BH FDR); display capped at 3',fontsize=9);cb.ax.tick_params(labelsize=8)
    fig.legend(handles=[Line2D([],[],ls='',marker='o',mfc=plt.cm.viridis(.6),mec='#555555',label='FDR < 0.05'),Line2D([],[],ls='',marker='o',mfc='white',mec=plt.cm.viridis(.6),label='0.05 ≤ FDR < 0.10')],loc='lower right',bbox_to_anchor=(.98,.10),frameon=False,fontsize=9)
    fig.text(.035,.028,'New overall ORA results; the original dotplot / viridis style is retained. Size = 18 + 7 × overlap genes (pt²).\nFilled: FDR < .05; hollow: explicitly exploratory FDR .05–.10. Per-library BH includes zero-hit terms; all original statistics are unchanged.',fontsize=9,linespacing=1.45)
    return save(fig,stem,panel,'New overall ORA results, using the original enrichment-dotplot style; statistics unchanged')

def embedded_panel(sources,stem,panel,title_text,width=14):
    """Embed complete source PDF pages (or explicit source-page clips), without repainting."""
    w=width*72;gap=14;header=37;cell=(w-(len(sources)+1)*gap)/len(sources);heights=[]
    for source,clip in sources:
        with fitz.open(source) as d:r=fitz.Rect(clip) if clip else d[0].rect;heights.append(cell*r.height/r.width)
    h=max(heights);out=fitz.open();page=out.new_page(width=w,height=h+header+12)
    page.insert_font(fontname='OriginalBold',fontfile=fm.findfont(fm.FontProperties(family='DejaVu Sans',weight='bold')))
    page.insert_text((14,24),panel[-1],fontsize=22,fontname='OriginalBold')
    page.insert_text((51,23),title_text,fontsize=15,fontname='OriginalBold')
    for i,((source,clip),hh) in enumerate(zip(sources,heights)):
        with fitz.open(source) as d:page.show_pdf_page(fitz.Rect(gap+i*(cell+gap),header,gap+i*(cell+gap)+cell,header+hh),d,0,clip=clip,keep_proportion=True)
    export_pdf(out,stem);out.close();record(stem,panel,'Original artwork embedded unchanged; only crop into subpanel / new outer panel label')
    for source,clip in sources:REUSE.append(dict(panel=panel,source=str(source),source_sha256=sha(source),clip=list(clip) if clip else None,mode='Source content embedded unchanged'))
    return stem

def compact_tissue_panel(stem):
    """Delete a blank 160-pt horizontal band; source artwork is embedded unchanged."""
    stem=Path(stem);source=fitz.open(stem.with_suffix('.pdf'));page=source[0]
    y0,y1=100,260
    band=page.get_pixmap(matrix=fitz.Matrix(1,1),clip=fitz.Rect(0,y0,page.rect.width,y1),alpha=False)
    assert np.frombuffer(band.samples,np.uint8).min()>=250,('Crop band is not blank',stem)
    out=fitz.open();target=out.new_page(width=page.rect.width,height=page.rect.height-(y1-y0))
    target.show_pdf_page(fitz.Rect(0,0,page.rect.width,y0),source,0,clip=fitz.Rect(0,0,page.rect.width,y0))
    target.show_pdf_page(fitz.Rect(0,y0,page.rect.width,target.rect.height),source,0,clip=fitz.Rect(0,y1,page.rect.width,page.rect.height))
    temporary=stem.with_name(stem.name+'_spacing_tmp');export_pdf(out,temporary)
    height=target.rect.height/72;out.close();source.close()
    for ext in ['.pdf','.png']:temporary.with_suffix(ext).replace(stem.with_suffix(ext))
    for entry in INDEX:
        if entry['path']==str(stem):entry['height_inches']=height
    return stem

def compose(rows,stem,width=14,row_gaps=None):
    gap=12;W=width*72;heights=[]
    row_gaps=[gap]*(len(rows)+1) if row_gaps is None else row_gaps
    assert len(row_gaps)==len(rows)+1
    for row in rows:
        cell=(W-gap*(len(row)+1))/len(row);h=[]
        for p in row:
            with fitz.open(p.with_suffix('.pdf')) as d:h.append(cell*d[0].rect.height/d[0].rect.width)
        heights.append(max(h))
    out=fitz.open();page=out.new_page(width=W,height=sum(heights)+sum(row_gaps));y=row_gaps[0];layout=[]
    for row_number,(row,h) in enumerate(zip(rows,heights)):
        cell=(W-gap*(len(row)+1))/len(row)
        for i,p in enumerate(row):
            r=fitz.Rect(gap+i*(cell+gap),y,gap+i*(cell+gap)+cell,y+h)
            with fitz.open(p.with_suffix('.pdf')) as d:page.show_pdf_page(r,d,0,keep_proportion=True)
            layout.append(dict(panel_file=str(p),box_pt=list(r)))
        y+=h+row_gaps[row_number+1]
    export_pdf(out,stem);out.close()
    dump(stem.parent/(stem.name+'_layout.json'),dict(width_inches=width,height_inches=(sum(heights)+sum(row_gaps))/72,panels=layout))

def supplementary(fine):
    """Only the extra newly generated supplements need rendering; old ones are reused."""
    import pickle
    with (PROJECT/'F1_StromalAtlas/results/fig1_20261103_v2/prepared_plot_data.pkl').open('rb') as stream:data=pickle.load(stream)['data']
    for lin,name in [('fibro','Fibroblast'),('endo','Endothelial')]:
        item=data[lin];fig=plt.figure(figsize=(10,9));title(fig,'S',name+' | Celltype atlas')
        ax=fig.add_axes([.025,.10,.63,.75]);xy=item['xy'];values=item['obs'].Celltype.astype(str)
        ax.scatter(xy[:,0],xy[:,1],s=.45,c=[fine[v] for v in values],lw=0,rasterized=True);ax.set_aspect('equal');ax.axis('off')
        fig.legend(handles=[Line2D([],[],ls='',marker='o',ms=5,c=fine[c],label=c) for c in sorted(set(values))],loc='center left',bbox_to_anchor=(.67,.49),frameon=False,fontsize=8.5,handlelength=.8)
        save(fig,F1/f'supplementary/Supp_Fig1_{name}_Celltype','Supp_Fig1_'+lin,'New fine-type supplement; original fine Celltype colors')
    alltests=pd.read_csv(DATA/'overall_enrichment_all_tests.csv.gz')
    for lin in ['Fibroblast','Endothelial']:
        fig=plt.figure(figsize=(14,14));title(fig,'S',lin+' | overall canonical enrichment')
        for k,db in enumerate(['GO_BP','GO_CC','GO_MF','KEGG','Reactome','MSigDB Hallmark']):
            z=alltests[alltests.lineage.eq(lin)&alltests.Database.eq(db)&alltests.FDR.lt(.1)&alltests.Overlap.ge(3)].sort_values('FDR').head(10)
            ax=fig.add_axes([.31+(k%2)*.5,.72-(k//2)*.285,.16,.19]);ax.set_title(db,fontsize=11)
            if len(z):
                for y,r in enumerate(z.itertuples()):
                    color=plt.cm.viridis(min(-np.log10(max(r.FDR,1e-12))/3,1));ax.scatter(r.Gene_ratio,y,s=18+4*r.Overlap,fc=color if r.FDR<.05 else 'white',ec=color,lw=.8)
                ax.set_yticks(range(len(z)),['\n'.join(textwrap.wrap(str(v).replace('_',' '),38)) for v in z.Term],fontsize=8);ax.invert_yaxis()
            else:ax.set_yticks([]);ax.text(.5,.5,'No FDR < 0.10 terms',ha='center',transform=ax.transAxes,fontsize=10)
            ax.set_xlabel('Gene ratio');ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0);ax.xaxis.set_major_locator(plt.MaxNLocator(3))
        fig.text(.035,.04,'Original enrichment-dotplot style. Filled: FDR < .05; hollow: FDR .05–.10, exploratory.\nPoint area = 18 + 4 × overlap (pt²); color = −log10(FDR), capped at 3. All statistical tests are unchanged.',fontsize=10,linespacing=1.5)
        save(fig,F3/f'panels/Supp_{lin}_six_library_ORA','Supp_Fig3_'+lin,'New six-library ORA supplement in original dotplot style')

def main():
    setup();fine=fine_palette();original_hashes={row['source']:sha(row['source']) for row in json.loads((HOME/'original_style_reuse_manifest.json').read_text())}
    source_data_hashes={str(p):sha(p) for p in DATA.iterdir() if p.is_file()}
    print('Fig1: original B–I artwork + new A/J/K',flush=True)
    a=workflow();reused=[]
    specs=[('A','B','Fibroblast_Celltype_general'),('B','C','Endothelial_Celltype_general'),('C','D','Fibroblast_Tissue_from_Celltype'),('D','E','Endothelial_Tissue_from_Celltype'),('E','F','tissue_summary'),('F','G','age_summary'),('G','H','Fibroblast_markers'),('H','I','Endothelial_markers')]
    for old,new,name in specs:
        print('  Reusing original Fig1'+old+' as Fig1'+new,flush=True)
        reused.append(reuse(OLD1/f'Fig1{old}_{name}.pdf',F1/f'Fig1{new}_{name}','Fig1'+new,old,new))
    b,c,d,e,f,g,h,i=reused;j=trends('fibro','J',fine);k=trends('endo','K',fine)
    compact_tissue_panel(d);compact_tissue_panel(e)
    compose([[a],[b,c],[d,e],[f,g],[h,i],[j,k]],F1/'Fig1_StromalAtlas_main',row_gaps=[12,12,12,12,12,4,12])
    print('Fig2: updated four-step workflow; existing B–E artwork retained',flush=True)
    import render_fig2_workflow as workflow_update
    workflow_update.r=sys.modules[__name__]
    a=workflow_update.make_workflow()
    b=reuse(OLD2/'panels/Fig2B_R2_heatmap.pdf',F2/'panels/Fig2B_R2_heatmap','Fig2B')
    c=reuse(OLD2/'panels/Fig2C_MAE_heatmap.pdf',F2/'panels/Fig2C_MAE_heatmap','Fig2C')
    d=reuse(OLD2/'panels/Fig2E_Fibro_squareplot.pdf',F2/'panels/Fig2D_Fibro_squareplot','Fig2D','E','D')
    e=reuse(OLD2/'panels/Fig2F_Endo_squareplot.pdf',F2/'panels/Fig2E_Endo_squareplot','Fig2E','F','E')
    f=workflow_update.remove_F_title()
    import render_fig2_balanced as balanced_fig2
    balanced_fig2.r=sys.modules[__name__]
    balanced_fig2.build()
    print('Fig3: ten panels in three rows, separate lineages and enlarged GRNs',flush=True)
    import render_fig3_balanced as balanced_fig3
    balanced_fig3.r=sys.modules[__name__]
    balanced_fig3.PANEL_DIR=F3/'panels'
    balanced_fig3.build()
    # Retained historical supplementary plots are also restored without restyling.
    for lin,letter in [('Fibroblast','I'),('Endothelial','J')]:
        reuse(OLD1/f'Fig1{letter}_{lin}_signatures.pdf',F1/f'supplementary/Supp_Fig1_{lin}_signatures','Supp_Fig1_signature_'+lin)
    supplementary(fine)
    for p,h in original_hashes.items():assert sha(p)==h,('Archive modified',p)
    for p,h in source_data_hashes.items():assert sha(p)==h,('Analysis result modified',p)
    pd.DataFrame(INDEX).to_csv(HOME/'panel_index.csv',index=False);dump(HOME/'original_style_reuse_manifest.json',REUSE)
    dump(HOME/'color_map_celltype_general.json',COLORS);dump(HOME/'color_map_celltype.json',fine)
    for fig,dest in [('Fig1',F1),('Fig2',F2),('Fig3',F3)]:
        pd.DataFrame([r for r in INDEX if r['panel'].startswith(fig)]).to_csv(dest/'panel_index.csv',index=False)
        (dest/'README.md').write_text('# '+fig+' — original plotting styles retained\n\nOnly new panels are redrawn. Existing artwork is copied/embedded from 原项目目录 without changing its colors, fonts, axes, data or chart type. Panel letters are updated where needed. Current paths and source hashes: '+str(HOME/'original_style_reuse_manifest.json')+'.\n\nOnly this Paper_Figure_Redistribution delivery is modified; external restored figures remain unchanged.\n')
    report=dict(status='passed',output_root=str(OUT),policy='Existing plots unchanged; only required panel letters/crops and main-figure arrangement updated. No reference-image-2 palette.',independent_panels=len(INDEX),original_archive_images_verified=len(original_hashes),analysis_result_files_verified=len(source_data_hashes),reuse=REUSE)
    dump(HOME/'validation_report.json',report)
    (HOME/'README.md').write_text('''# 新版排版，保留原图风格\n\n本次仅重画新增图，撤销上一轮“水色花影”配色及整体风格重绘。原图直接从 `原项目目录` 复用：不改配色、字体、坐标、数值或图形类型。为满足新版排版，只替换必要的 panel 字母，或将旧双谱系计数图拆为两个 panel。\n\n结果覆盖在原新版路径 `current_figures/` 中。本目录只保留一套当前结果，不再建立版本副本或重复 ZIP。外面的 F1_StromalAtlas、F2_ModelPerformance、F3_ds_analysis 保持已恢复的旧版。\n\n- Fig1：A/J/K 新绘；B–I 复用旧图。\n- Fig2：A 按最新要求重排为四步，保留原红蓝风格及原示意图素材，14 个模型各有图标，去掉 MedAE；B/C 保留旧图；D/E 对旧 E/F 只改字母；F 搬入原外验图并去掉 External validation 标题。\n- Fig3：A/B 稳定特征计数紧凑排版；C 恢复七套 Aging sets 的交集并排除 SASP；D 为合并展示的原始 ORA（不再按数据库分区）；E 保留原 TF heatmap 并去掉底部说明；F 保留原圆形 GRN。所有面板去掉外层标题。\n\n`original_style_reuse_manifest.json` 记录复用来源和 SHA256。替换字母的图已逐像素验证：字母区域之外与原 PDF 渲染完全一致。历史归档及所有分析数据未被修改。新年龄组成和富集图保留原统计方法及证据边界，不将不显著结果改成显著。\n\n重现：\n```bash\nMPLCONFIGDIR=/tmp/stromal-original-style-mpl OPENBLAS_NUM_THREADS=1 python TabulaStromal/Paper_Figure_Redistribution/code/render_original_style.py\n```\n''')
    print('Completed: original artwork preserved; current main figures overwritten inside delivery',flush=True)

if __name__=='__main__':main()
