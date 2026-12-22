#!/usr/bin/env python3
"""Two independent StromalClock branches, original logo, actual downstream examples.

All existing Fig2 text sizes are doubled at native composition size. Predictions,
metrics and testing families remain frozen. Only workflow scatter displays subsample.
"""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/fig2-large-mpl')
from pathlib import Path
import sys,json,pickle,shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Circle,FancyBboxPatch,FancyArrowPatch
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath
from matplotlib.text import Text
import render_fig2_revision as p
from render_fig4_updated_gwas import _write_high_resolution_png

r=p.r;HOME=p.HOME;OUT=p.OUT;SOURCE=p.SOURCE
STAGE=Path('/tmp/fig2-large-text-revision');(STAGE/'panels').mkdir(parents=True,exist_ok=True)
COL=11.2;GAP=.18;BASE_FW=19.;BASE_W=2*COL+BASE_FW+2*GAP
A_FIG_W=.75*BASE_W;AW=26.67;BASE_SW=BASE_W-A_FIG_W-GAP;BASE_SH=10.9
BASE_AH=2*BASE_SH+GAP;A_HEIGHT_SCALE=1.15;AH=BASE_AH*A_HEIGHT_SCALE
SH=(AH-GAP)/2;SIDE_SCALE=SH/BASE_SH;SW=BASE_SW*SIDE_SCALE
W=A_FIG_W+GAP+SW;FW=W-2*(COL+GAP);SIDE_RIGHT_MARGIN=(BASE_SW-1.38-8.2)*SIDE_SCALE
BASE_LOW_H=16.;LOW_HEIGHT_SCALE=1.20;LOW_H=BASE_LOW_H*LOW_HEIGHT_SCALE;PW=AW*72;PH=BASE_AH*72
NAVY=p.NAVY;RED=p.RED;BLUE=p.BLUE;COLORS=p.COLORS
FONT=[];LAYOUT={};EXAMPLES={};BASE_SAVE=p.ORIGINAL_SAVE
BRAND_FONT=FontProperties(fname='/usr/share/fonts/urw-base35/NimbusRoman-BoldItalic.otf')
SUB_FONT=FontProperties(fname='/usr/share/fonts/urw-base35/NimbusRoman-Regular.otf')

def load_examples():
    enrichroot=HOME.parent/'F3_ds_analysis/Enrichment'
    ora=p.read(enrichroot/'Endothelial/_shared/tables/ORA_lineage_FDR10.csv')
    rows=[]
    for term in ['Cytoplasmic Translation (GO:0002181)','Wound Healing, Spreading of Cells (GO:0044319)']:
        q=ora[ora.Celltype.eq('ArtEC_CXCL12_pan')&ora.Contrast.eq('DE_vs_FGH')&ora.Term.eq(term)]
        assert len(q);rows.append(q.sort_values('q_lineage').iloc[0].to_dict())
    tf=p.read(HOME/'Main_Fig/Fig3/source_data/Fig3F_displayed_edges.csv')
    tf=tf[tf.lineage.eq('Fibroblast')&tf.TF.eq('BMAL1')&tf.Gene.eq('PER2')&tf.Celltype.eq('eFibro_COL6A3_pan')].iloc[0].to_dict()
    gw=p.read(HOME/'Main_Fig/Fig4/source_data/G_Catalog_aging_displayed_tests.csv')
    gw=gw[gw.trait.eq('Biological age (BioAge)')&gw.gene_set.eq('Fibroblast__all')].iloc[0].to_dict()
    assert set(gw['inter_genes'].split(';'))=={'APOE','ATP2B1'}
    drug=p.read(HOME/'Main_Fig/Fig5/source_data/F_I_case_original_statistics.csv')
    drug=drug[(drug.Drug.eq('talazoparib')&drug.Query.eq('Fibroblast__Myfibro_TAGLN_pan'))|
              (drug.Drug.eq('dasatinib')&drug.Query.eq('Endothelial__Global'))]
    assert len(drug)==2
    EXAMPLES.update(enrichment=rows,TF=tf,GWAS=gw,Drug=drug.to_dict('records'))
    p.AUDIT['actual_downstream_examples']=EXAMPLES
    atlas=p.track(HOME.parent/'F1_StromalAtlas/results/fig1_20261103_v2/prepared_plot_data.pkl')
    return pickle.load(open(atlas,'rb'))['data']

def txt(ax,x,y,s,size=24,color='black',ha='center',va='center',**kwargs):
    return ax.text(x*72,y*72,s,fontsize=size,color=color,ha=ha,va=va,fontweight=kwargs.pop('fontweight','normal'),**kwargs)
def arrow(ax,x0,y0,x1,y1,color='#8194A5'):
    ax.add_patch(FancyArrowPatch((x0*72,y0*72),(x1*72,y1*72),arrowstyle='-|>',mutation_scale=36,lw=2.8,color=color))
def frame(ax,y0,y1,color):
    ax.add_patch(FancyBboxPatch((.20*72,y0*72),(AW-.4)*72,(y1-y0)*72,
        boxstyle='round,pad=0,rounding_size=12',fc='none',ec=color,lw=3.5,linestyle=(0,(8,5)),zorder=0))
def heading(ax,y,num,s):
    ax.add_patch(Circle((.68*72,y*72),22,fc=NAVY,ec='none'))
    txt(ax,.68,y,str(num),28,'white');txt(ax,1.12,y,s,32,NAVY,ha='left')
def ax_inches(fig,x,y,w,h):
    return fig.add_axes([x/AW,(BASE_AH-y-h)/BASE_AH,w/AW,h/BASE_AH])

def sample_display(tab,n=60):
    if len(tab)<=n:return tab.copy()
    # Fixed random samples within age strata; retain chronological/prediction extremes.
    extremes=set(tab.Age.nsmallest(1).index)|set(tab.Age.nlargest(1).index)|set(tab.prediction.nsmallest(1).index)|set(tab.prediction.nlargest(1).index)
    ranked=tab.Age.rank(method='first');bins=pd.qcut(ranked,6,labels=False)
    picked=set(extremes)
    for b in sorted(bins.unique()):
        group=tab.loc[bins.eq(b)].drop(index=list(picked),errors='ignore')
        picked.update(group.sample(n=min(8,len(group)),random_state=42+int(b)).index)
    remaining=tab.drop(index=list(picked),errors='ignore')
    if len(picked)<n:picked.update(remaining.sample(n=min(n-len(picked),len(remaining)),random_state=71).index)
    return tab.loc[sorted(picked)[:n]].copy()

def workflow(internal,external,metrics,atlas):
    fig=plt.figure(figsize=(A_FIG_W,AH));ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,PW),ylim=(PH,0));ax.axis('off')
    txt(ax,.08,.18,'A',54,ha='left',va='top',fontweight='bold')
    # Original icon is embedded losslessly from the original figure after PDF export.
    logo_left=AW/2-3.65;word_x=logo_left+1.45
    txt(ax,word_x,.59,'Stromal',40,NAVY,ha='left',fontproperties=BRAND_FONT)
    advance=TextPath((0,0),'Stromal',size=40,prop=BRAND_FONT).get_extents().width/72/(A_FIG_W/AW)
    txt(ax,word_x+advance,.59,'Clock',40,'#00B5EA',ha='left',fontproperties=BRAND_FONT)
    txt(ax,word_x,1.10,'Individual aging clock(scRNA)',28,NAVY,ha='left',fontproperties=SUB_FONT)
    for top,bottom,color in [(1.70,6.00,'#637FA0'),(6.35,10.95,'#8A71A5'),(11.30,17.00,'#438A96'),(17.35,21.70,'#B78950')]:frame(ax,top,bottom,color)
    heading(ax,2.08,1,'Data preprocessing & feature construction')
    for x,s in [(2.8,'Single-cell transcriptomes'),(7.4,'Cell type annotation'),(14.0,'Expression matrices'),(22.3,'Individual clocks')]:txt(ax,x,2.62,s,25,NAVY)
    for lin,key,y in [('Fibroblast','fibro',3.48),('Endothelial','endo',4.93)]:
        color=COLORS[lin];txt(ax,2.8,y+.57,lin,25,color)
        aa=ax_inches(fig,1.22,y-.52,3.25,1.05)
        xy=atlas[key]['xy'];order=np.random.default_rng(42).choice(len(xy),16000,replace=False)
        aa.scatter(xy[order,0],xy[order,1],s=2.8,c=color,alpha=.75,lw=0);aa.set_aspect('equal',adjustable='datalim');aa.axis('off')
        labels=['eFibro_COL6A3_pan','Myfibro_TAGLN_pan'] if key=='fibro' else ['ArtEC_CXCL12_pan','CapEC_ESAM_pan']
        txt(ax,7.4,y-.20,labels[0],23,color);txt(ax,7.4,y+.21,labels[1],23,color)
        # These grids intentionally describe the schema, with no quantitative colorbar.
        rgb=np.array(matplotlib.colors.to_rgb(color))
        for i in range(5):
            for j in range(8):
                alpha=.18+.65*((i+2*j)%7)/6
                ax.add_patch(Rectangle(((11.1+j*.74)*72,(y-.43+i*.18)*72),.68*72,.15*72,fc=1-alpha*(1-rgb),ec='none'))
        txt(ax,10.52,y,'Samples',20,NAVY,rotation=90)
        box=FancyBboxPatch((19.18*72,(y-.50)*72),6.15*72,1.0*72,boxstyle='round,pad=0,rounding_size=10',fc=color,ec=color,lw=2)
        ax.add_patch(box);txt(ax,22.25,y-.17,lin+' StromalClock',25,'white');txt(ax,22.25,y+.20,'Individual aging clock',23,'white')
        for x0,x1 in [(4.57,5.35),(9.50,10.37),(17.42,18.85)]:arrow(ax,x0,y,x1,y)
    txt(ax,14.0,5.66,'Features: Celltype × Gene',25,NAVY)
    arrow(ax,AW/2,6.03,AW/2,6.31)
    heading(ax,6.73,2,'Model');txt(ax,AW-.75,6.73,'Model zoo · 14 models · fit separately by lineage',25,NAVY,ha='right')
    models=['ElasticNet','XGBoost','ExtraTrees','MLP','Ridge','Lasso','RandomForest','GradientBoosting','Supervised_PCA_Ridge','SVR','IdealAge(DeepSets)','IdealAge(Pseudobulk)','Ensemble','JungClock']
    names={'ElasticNet':'StromalClock','GradientBoosting':'Gradient\nBoosting','Supervised_PCA_Ridge':'Supervised\nPCA Ridge','IdealAge(DeepSets)':'IdealAge\n(DeepSets)','IdealAge(Pseudobulk)':'IdealAge\n(Pseudobulk)'}
    for k,m in enumerate(models):
        row,col=divmod(k,7);cx=.62+(col+.5)*(AW-1.24)/7;cy=7.45+row*1.9
        ga=ax_inches(fig,cx-80/72,cy-60/72,160/72,120/72);ga.set(xlim=(-40,40),ylim=(30,-30));ga.axis('off')
        p.glyphs.glyph(ga,m,0,0)
        for t in ga.texts:t.set_fontsize(t.get_fontsize()*2)
        for line in ga.lines:line.set_linewidth(line.get_linewidth()*2)
        for coll in ga.collections:coll.set_sizes(coll.get_sizes()*4);coll.set_linewidths(coll.get_linewidths()*2)
        for patch in ga.patches:
            patch.set_linewidth(patch.get_linewidth()*2)
            if isinstance(patch,FancyArrowPatch):patch.set_mutation_scale(patch.get_mutation_scale()*2)
        txt(ax,cx,cy+.65,names.get(m,m),24,'#9B2C83' if m=='ElasticNet' else 'black',va='top',linespacing=1.05)
    arrow(ax,AW/2,10.98,AW/2,11.27)
    heading(ax,11.70,3,'Validation')
    fw=(AW-1.35)/2
    for label,left,table,scope in [('Internal validation',.48,internal,'Internal'),('External validation',.87+fw,external,'External')]:
        ax.add_patch(FancyBboxPatch((left*72,12.20*72),fw*72,4.42*72,boxstyle='round,pad=0,rounding_size=11',fc='#FCFDFE',ec='#9AABBA',lw=2.2,zorder=0))
        txt(ax,left+fw/2,12.61,label,28,NAVY)
        for col,lin in enumerate(COLORS):
            center=left+(col+.5)*fw/2
            txt(ax,center,13.09,lin,24,COLORS[lin])
            rec=metrics[metrics.scope.eq(scope)&metrics.lineage.eq(lin)].iloc[0]
            txt(ax,center,13.48,f'R²={rec.R2:.3f} · MAE={rec.MAE:.2f} · n={int(rec.n)}',19)
            aa=ax_inches(fig,center-2.35,13.88,4.70,2.08)
            full=table[table.lineage.eq(lin)];g=sample_display(full)
            aa.scatter(g.Age,g.prediction,s=32,c=COLORS[lin],alpha=.72,lw=0)
            lo=min(-20,np.floor(min(full.Age.min(),full.prediction.min())/20)*20);hi=max(120,np.ceil(max(full.Age.max(),full.prediction.max())/20)*20)
            aa.plot([lo,hi],[lo,hi],c='#8494A0',ls='--',lw=1.4);aa.set(xlim=(lo,hi),ylim=(lo,hi))
            aa.set_xticks([0,60,120]);aa.set_yticks([0,60,120]);aa.tick_params(labelsize=18,length=4,pad=4)
            aa.set_xlabel('Actual age (years)',fontsize=20,labelpad=6);aa.set_ylabel('Predicted age (years)',fontsize=20,labelpad=4)
            p.AUDIT.setdefault('workflow_display_sample_counts',[]).append(dict(scope=scope,lineage=lin,full_n=len(full),display_n=len(g),sample_ids=g.sample_id.tolist()))
    arrow(ax,AW/2,17.03,AW/2,17.31)
    heading(ax,17.73,4,'Downstream analysis')
    centers=np.linspace(2.75,AW-2.75,5)
    for cx,label in zip(centers,['Stable aging celltypes','Enrichment','TF','GWAS','Drug response']):txt(ax,cx,18.34,label,25,NAVY)
    aa=ax_inches(fig,.92,18.94,3.65,1.82);offset=0;positions=[];labels=[]
    for lin in COLORS:
        values=p.FIG3_TABLES[lin].n_features.to_numpy();aa.bar(np.arange(len(values))+offset,values,color=COLORS[lin],width=.85)
        positions.append(offset+(len(values)-1)/2);labels.append(lin+f'\n({len(values)} celltypes)');offset+=len(values)+2
    aa.set_xticks(positions,labels,fontsize=17);aa.set_yticks([0,40,80]);aa.tick_params(axis='y',labelsize=16)
    aa.set_ylabel('Stable features',fontsize=18);aa.set_ylim(0,92);aa.spines[['top','right']].set_visible(False)
    cx=centers[1];txt(ax,cx,18.95,'Endothelial',24,BLUE);txt(ax,cx,19.35,'ArtEC_CXCL12_pan',20,BLUE)
    txt(ax,cx,19.93,'GO · Cytoplasmic translation',20,NAVY);txt(ax,cx,20.28,f'q={EXAMPLES["enrichment"][0]["q_lineage"]:.4f}',20)
    txt(ax,cx,20.83,'GO · Wound healing,\nspreading of cells',20,NAVY,linespacing=1.10)
    txt(ax,cx,21.35,f'q={EXAMPLES["enrichment"][1]["q_lineage"]:.4f}',20)
    cx=centers[2];txt(ax,cx,18.95,'Fibroblast',24,RED);txt(ax,cx,19.42,'eFibro_COL6A3_pan',20,RED)
    txt(ax,cx,20.05,'BMAL1 → PER2',24,RED);txt(ax,cx,20.61,f'TF ORA q={EXAMPLES["TF"]["TF_FDR"]:.3f}',20)
    txt(ax,cx,21.12,'CollecTRI prior',20,NAVY)
    cx=centers[3];txt(ax,cx,18.95,'Fibroblast',24,RED);txt(ax,cx,19.50,'Biological age (BioAge)',20,NAVY)
    txt(ax,cx,20.05,'APOE · ATP2B1',24,RED);txt(ax,cx,20.61,'GWAS Catalog',20,NAVY)
    txt(ax,cx,21.12,f'q(all tests)={EXAMPLES["GWAS"]["FDR_all_testable"]:.3f}',20)
    cx=centers[4];aa=ax_inches(fig,cx-.25,19.12,2.27,1.05)
    ordered=[next(d for d in EXAMPLES['Drug'] if d['Drug']==name) for name in ['talazoparib','dasatinib']]
    for i,(d,c) in enumerate(zip(ordered,[RED,BLUE])):
        aa.barh(i,d['Pearson_r'],color=c,height=.62)
        aa.text(d['Pearson_r']/2,i,f'{d["Pearson_r"]:.2f}',color='white',ha='center',va='center',fontsize=18)
    aa.set(ylim=(1.7,-.7),xlim=(-.4,0));aa.set_yticks([0,1],['talazoparib','dasatinib'],fontsize=20)
    for t,c in zip(aa.get_yticklabels(),[RED,BLUE]):t.set_color(c)
    aa.set_xticks([-.4,-.2,0]);aa.tick_params(axis='x',labelsize=18);aa.tick_params(axis='y',length=0)
    aa.set_xlabel('Pearson r',fontsize=18,labelpad=5);aa.spines[['left','right','top']].set_visible(False)
    txt(ax,cx,21.00,'Fibroblast: Myfibro_TAGLN_pan',17,RED);txt(ax,cx,21.37,'Endothelial: Global',17,BLUE)
    save_workflow(fig,logo_left)
    p.AUDIT.update(model_zoo_grid=[2,7],workflow_lineage_branches=2,separate_UMAPs=True,separate_sample_feature_matrices=True,
        workflow_frame_colors=['#637FA0','#8A71A5','#438A96','#B78950'],workflow_frame_width_pt=3.5,workflow_text_scale=2.,model_icon_scale=2.,
        matrix_semantics='Two schematic sample × (Celltype × Gene) feature matrices, not inferred quantitative values',
        logo='Original tree-circle artwork; editable StromalClock wordmark; Individual aging clock(scRNA) subtitle')

def audit_text(fig,code):
    fig.canvas.draw()
    for t in fig.findobj(match=Text):
        if t.get_visible() and t.get_text():FONT.append(dict(panel=code,text=t.get_text(),font_pt=t.get_fontsize()))

def save_workflow(fig,logo_left):
    audit_text(fig,'A')
    stem=STAGE/'panels/Fig2A_workflow';fig.savefig(stem.with_suffix('.pdf'));plt.close(fig)
    imagepath=p.track(SOURCE/'data/workflow_original_extracted.png')
    with r.fitz.open(imagepath) as im:sourcebytes=im.convert_to_pdf()
    temp=Path('/tmp/Fig2A_brand_completed.pdf')
    with r.fitz.open(stem.with_suffix('.pdf')) as doc,r.fitz.open('pdf',sourcebytes) as original:
        ratio=original[0].rect.width/1536
        clip=r.fitz.Rect(12*ratio,7*ratio,93*ratio,88*ratio)
        target=r.fitz.Rect(logo_left*A_FIG_W/AW*72,.20*A_HEIGHT_SCALE*72,(logo_left*A_FIG_W/AW+1.12)*72,(.20*A_HEIGHT_SCALE+1.12)*72)
        doc[0].show_pdf_page(target,original,0,clip=clip)
        doc.save(temp,garbage=4,deflate=True)
    shutil.copy2(temp,stem.with_suffix('.pdf'))
    with r.fitz.open(stem.with_suffix('.pdf')) as doc:
        _write_high_resolution_png(doc[0],stem.with_suffix('.png'),300)
        doc[0].get_pixmap(matrix=r.fitz.Matrix(.65,.65),alpha=False).save('/tmp/Fig2A_large_preview.png')
    p.old.base.record(stem,'A',A_FIG_W,AH)

def finish(fig,code,stem):
    # This receives the previous renderer's final text styling and content aliases.
    if code in 'BC':
        fig.set_size_inches(COL,LOW_H)
        for i,aa in enumerate(fig.axes[:2]):aa.set_position([(3.05+i*4.04)/COL,3.1/BASE_LOW_H,3.86/COL,10.6/BASE_LOW_H])
        fig.axes[2].set_position([3.05/COL,1.16/BASE_LOW_H,7.45/COL,.18/BASE_LOW_H])
        for t in fig.texts:
            if t.get_text() not in [code,'R²','MAE (years)']:
                t.set_position((7.0/COL,.12/BASE_LOW_H));t.set_ha('center');t.set_va('bottom')
    elif code in 'DE':
        fig.set_size_inches(BASE_SW,BASE_SH);fig.axes[0].set_position([1.38/BASE_SW,1.10/BASE_SH,8.2/BASE_SW,8.2/BASE_SH])
    else:
        fig.set_size_inches(FW,LOW_H);fig.axes[0].set_position([.015,1.60/BASE_LOW_H,.985-SIDE_RIGHT_MARGIN/FW,13.0/BASE_LOW_H])
    fig.canvas.draw();before=[]
    for t in fig.texts:
        if t.get_text()==code and code in 'BCF':t.set_y(1-.18/LOW_H)
    for t in fig.findobj(match=Text):
        before.append((t,t.get_fontsize()));t.set_fontsize(t.get_fontsize()*2)
    assert all(np.isclose(t.get_fontsize(),size*2) for t,size in before)
    p.AUDIT.setdefault('font_scaling',{})[code]=dict(text_objects=len(before),scale=2.,all_verified=True)
    if code in 'DE':
        # Uniform panel letters are external to the proportionally enlarged plot.
        for t in fig.texts:
            if t.get_text()==code:t.set_fontsize(54/SIDE_SCALE)
    audit_text(fig,code);BASE_SAVE(fig,code,stem)
    if code in 'DE':
        enlarged=r.fitz.open();page=enlarged.new_page(width=SW*72,height=SH*72)
        with r.fitz.open(stem.with_suffix('.pdf')) as original:page.show_pdf_page(page.rect,original,0)
        temporary=Path(f'/tmp/Fig2{code}_proportional.pdf');enlarged.save(temporary,garbage=4,deflate=True);enlarged.close()
        shutil.copy2(temporary,stem.with_suffix('.pdf'))
        with r.fitz.open(stem.with_suffix('.pdf')) as doc:_write_high_resolution_png(doc[0],stem.with_suffix('.png'),300)
        p.old.base.INDEX[-1].update(width_inches=SW,height_inches=SH)
        for row in FONT:
            if row['panel']==code:row['font_pt']*=SIDE_SCALE
        p.AUDIT.setdefault('proportional_scatter_scale',{})[code]=dict(width_ratio=SIDE_SCALE,height_ratio=SIDE_SCALE,panel_letter_pt=54)
    with r.fitz.open(stem.with_suffix('.pdf')) as doc:doc[0].get_pixmap(matrix=r.fitz.Matrix(.7,.7),alpha=False).save(f'/tmp/Fig2{code}_large_preview.png')

def compose():
    global LAYOUT
    top=AH+GAP;h=top+LOW_H
    stems={row['panel'][-1]:Path(row['path']).name for row in p.old.base.INDEX}
    boxes=[('A',0,0,A_FIG_W,AH),('D',A_FIG_W+GAP,0,SW,SH),('E',A_FIG_W+GAP,SH+GAP,SW,SH),
           ('B',0,top,COL,LOW_H),('C',COL+GAP,top,COL,LOW_H),('F',2*(COL+GAP),top,FW,LOW_H)]
    doc=r.fitz.open();page=doc.new_page(width=W*72,height=h*72);placements=[]
    for code,x,y,width,height in boxes:
        rect=r.fitz.Rect(x*72,y*72,(x+width)*72,(y+height)*72)
        with r.fitz.open(STAGE/'panels'/f'{stems[code]}.pdf') as d:
            assert np.allclose([rect.width,rect.height],[d[0].rect.width,d[0].rect.height],atol=.001)
            page.show_pdf_page(rect,d,0)
        placements.append(dict(panel_file=str(OUT/'panels'/stems[code]),box_pt=list(rect)))
    target=STAGE/'Fig2_StromalClock_ModelPerformance.pdf';doc.save(target,garbage=4,deflate=True);doc.close()
    with r.fitz.open(target) as d:
        _write_high_resolution_png(d[0],target.with_suffix('.png'),300)
        d[0].get_pixmap(matrix=r.fitz.Matrix(1800/d[0].rect.width,1800/d[0].rect.width),alpha=False).save('/tmp/Fig2_large_overview.png')
    LAYOUT=dict(width_inches=W,height_inches=h,panels=placements,rows=['A [D above E]','B C F'],composition_scale='Native-size panels, 1:1',existing_text_scale=2.,
        height_revision=dict(A_previous_inches=BASE_AH,A_current_inches=AH,A_scale=A_HEIGHT_SCALE,
                             B_C_F_previous_inches=BASE_LOW_H,B_C_F_current_inches=LOW_H,B_C_F_scale=LOW_HEIGHT_SCALE,
                             current_font_sizes_retained_for_A_B_C_F=True,D_E_uniform_scale=SIDE_SCALE),
        alignment_revision=dict(D_top_equals_A_top=True,E_bottom_equals_A_bottom=True,D_E_scale=SIDE_SCALE,
                                F_previous_width_inches=BASE_FW,F_current_width_inches=FW,F_and_D_E_panel_right_aligned=True,
                                F_table_right_margin_inches=SIDE_RIGHT_MARGIN,D_E_axes_right_margin_inches=SIDE_RIGHT_MARGIN))

def commit():
    p.STAGE=STAGE;p.LAYOUT=LAYOUT;p.AUDIT.update(font_scale_all_panels=2.,main_layout_enlarged_for_text=True,composition_layout_unchanged=False,
                                              current_height_revision=LAYOUT['height_revision'],current_alignment_revision=LAYOUT['alignment_revision'])
    p.commit()
    index=pd.read_csv(OUT/'panel_index.csv');index['description']='Two independent clocks, doubled text and actual downstream examples; original B–F numeric results retained'
    index.to_csv(OUT/'panel_index.csv',index=False)
    prior=pd.read_csv(HOME/'panel_index.csv');pd.concat([prior[~prior.panel.str.startswith('Fig2')],index],ignore_index=True).to_csv(HOME/'panel_index.csv',index=False)
    p.dump(OUT/'Fig2_StromalClock_ModelPerformance_layout.json',LAYOUT)
    caption=(OUT/'figure_caption.md').read_text()
    caption=caption.replace('Input and downstream glyphs are schematic, except the validation scatter plots and stable-celltype count bars.',
        'Two lineage-specific models are explicitly shown. UMAP panels use fixed subsets of the original Atlas embedding (16,000 displayed cells per lineage); matrices illustrate sample × Celltype–Gene feature organization and do not encode measured quantitative expression. The original tree-circle logo is reused. Downstream examples are actual saved results, with no simulated enrichment, TF, GWAS or drug response values.')
    caption=caption.replace('Validation scatter plots retain all finite original prediction pairs, including negative predictions.',
        'Validation scatter displays use at most 60 fixed age-stratified samples per lineage/cohort, retaining extrema; displayed n and metrics use the full original prediction set, including negative predictions. D/E training plots retain every originally visible sample.')
    caption+='\nWorkflow examples: GO Cytoplasmic Translation and GO Wound Healing, Spreading of Cells are from Endothelial ArtEC_CXCL12_pan, DE_vs_FGH, in F3_ds_analysis/Enrichment (original q_lineage). BMAL1–PER2 is a CollecTRI prior-supported relation in the original eFibro_COL6A3_pan GRN; its shown q is the TF–Celltype ORA q, not a target-specific significance test. Biological age (BioAge) uses the Fibroblast GWAS Catalog overlap APOE/ATP2B1 and the original all-testable BH q=0.17193. Drug bars show original Pearson correlations across CCLE/PRISM cell lines for talazoparib with Fibroblast Myfibro_TAGLN_pan and dasatinib with Endothelial Global; these are exploratory cell-line associations, not clinical aging-treatment evidence. All previously displayed vector text in B–F is doubled; workflow text and model glyphs are enlarged and four colored dashed section frames are added.\n'
    (OUT/'figure_caption.md').write_text(caption)
    (OUT/'README.md').write_text('Rebuild current Fig2 with code/render_fig2_large_text.py. Two individual lineage clocks; original tree logo; distinct colored dashed stage frames. All prior Fig2 text sizes are doubled. B–F retain frozen numeric matrices, models, ranks, predictions and metrics. Only A validation displays subsample to at most 60 points; full-cohort metrics remain unchanged. Actual downstream examples and all input hashes are recorded in content_revision_validation.json. Native layout: A with D/E to the right, then B/C/F.\n')
    pd.DataFrame(FONT).to_csv(OUT/'font_audit.csv',index=False)
    nb=OUT/'make_fig2.ipynb'
    if nb.exists():
        d=json.loads(nb.read_text())
        for cell in d['cells']:
            cell['source']=[s.replace('render_fig2_revision.py','render_fig2_large_text.py') for s in cell.get('source',[])]
        p.dump(nb,d)
    p.dump(OUT/'source_code_sha256.json',{str(Path(__file__).relative_to(HOME)):p.sha(__file__),str(Path(p.__file__).relative_to(HOME)):p.sha(p.__file__)})
    p.dump(OUT/'layout_typography_validation.json',dict(status='passed',layout=LAYOUT,checks=p.AUDIT,current_entry_point=str(Path(__file__).resolve())))
    files=sorted(z for root in [HOME/'Main_Fig',HOME/'ExtendedFig'] for z in root.rglob('*') if z.is_file())
    pd.DataFrame([dict(path=str(z),bytes=z.stat().st_size,sha256=p.sha(z)) for z in files]).to_csv(HOME/'output_manifest.csv',index=False)
    pd.DataFrame([dict(path=str(z),bytes=z.stat().st_size) for z in files]).to_csv(HOME/'current_directory_inventory.csv',index=False)

def main():
    r.setup();protected={str(z):p.sha(z) for folder in ['Fig1','Fig3','Fig4','Fig5'] for z in (HOME/'Main_Fig'/folder).rglob('*') if z.is_file()}
    internal,external,metrics=p.load_sources();atlas=load_examples()
    workflow(internal,external,metrics,atlas)
    old=p.old;old.COL=COL;old.LOW_H=LOW_H;old.F_W=FW;old.SIDE_W=BASE_SW;old.OUT=STAGE;old.base.QA=STAGE
    p.ORIGINAL_SAVE=finish;old.base.save=p.save_figure
    for file in [SOURCE/'data/Fig2_performance_long.csv',SOURCE/'data/Fig2_R2_matrix.csv',SOURCE/'data/Fig2_MAE_matrix.csv',SOURCE/'data/Fig2_scatter_predictions.csv',SOURCE/'data/Fig2_scatter_metrics.csv',SOURCE/'benchmark/benchmark.csv']:p.track(file)
    old.heatmaps();old.scatters(AH);old.benchmark();compose()
    from PIL import Image
    Image.MAX_IMAGE_PIXELS=None
    for pdf in sorted((STAGE/'panels').glob('*.pdf'))+[STAGE/'Fig2_StromalClock_ModelPerformance.pdf']:
        with r.fitz.open(pdf) as doc:
            page=doc[0];bounds=page.rect+(-1,-1,1,1)
            for block in page.get_text('dict')['blocks']:
                for line in block.get('lines',[]):
                    for span in line['spans']:assert bounds.contains(r.fitz.Rect(span['bbox'])),(pdf.name,span['text'])
            with Image.open(pdf.with_suffix('.png')) as im:
                assert abs(im.width-page.rect.width*300/72)<=1 and abs(im.height-page.rect.height*300/72)<=1
    p.AUDIT.update(all_PDF_text_bounds_passed=True,all_PNG_resolution_dpi=300)
    assert all(p.sha(z)==v for z,v in p.HASHES.items())
    assert all(p.sha(z)==v for z,v in protected.items())
    p.AUDIT.update(other_figure_files_unchanged=len(protected),all_sources_unchanged=True,original_plot_checks=old.AUDIT)
    commit();print('PASS: Fig2 and six panels updated with doubled text and real examples.',flush=True)

if __name__=='__main__':main()
