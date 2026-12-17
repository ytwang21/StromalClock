#!/usr/bin/env python3
"""Four-step workflow with the original artwork, actual saved metrics and 14 model glyphs."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/stromal-original-style-mpl')
from pathlib import Path
import json,math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle,Ellipse,FancyArrowPatch
from matplotlib.lines import Line2D
import render_original_style as r
W,H=1008,750
BLUE='#003DFF';NAVY='#0B3568';RED='#B84C55';CYAN='#337CB5';PURPLE='#8A35DF'
MODELS=['XGBoost','ExtraTrees','ElasticNet','MLP','Ridge','Lasso','RandomForest','GradientBoosting',
        'Supervised_PCA_Ridge','SVR','IdealAge(DeepSets)','IdealAge(Pseudobulk)','Ensemble','JungClock']

def label(ax,x,y,s,size=11,weight='normal',color='black',ha='left',va='center'):
    return ax.text(x,y,s,fontsize=size,weight=weight,color=color,ha=ha,va=va,linespacing=1.1)

def arrow(ax,a,b,color=BLUE,lw=1.5,scale=11):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=scale,lw=lw,color=color))

def tree(ax,cx,cy,color):
    pts=[(cx,cy-13),(cx-13,cy),(cx+13,cy),(cx-22,cy+13),(cx-5,cy+13),(cx+20,cy+13)]
    for a,b in [(0,1),(0,2),(1,3),(1,4),(2,5)]:ax.plot([pts[a][0],pts[b][0]],[pts[a][1],pts[b][1]],c=color,lw=.9)
    ax.scatter(*np.array(pts).T,s=24,c=color,ec='white',lw=.4,zorder=3)

def glyph(ax,model,cx,cy):
    if model in ['XGBoost','ExtraTrees','RandomForest','GradientBoosting']:
        tree(ax,cx,cy,{'XGBoost':'#23A66B','ExtraTrees':'#8AB27A','RandomForest':'#789B7A','GradientBoosting':'#3B8BFF'}[model])
    elif model in ['ElasticNet','Ridge','Lasso','SVR','Supervised_PCA_Ridge']:
        color={'ElasticNet':'#8D35DC','Ridge':'#2587FF','Lasso':'#FF8C25','SVR':'#9529E5','Supervised_PCA_Ridge':'#8A35DF'}[model]
        ax.plot([cx-23,cx-23,cx+24],[cy-17,cy+15,cy+15],c=color,lw=1)
        if model in ['Ridge','Lasso']:
            xx=np.linspace(0,1,16);yy=(np.exp(-xx*8) if model=='Ridge' else np.maximum(.8-xx*4,0))
            ax.plot(cx-20+xx*40,cy+12-yy*27,c=color,lw=1.4)
        else:
            xx=np.linspace(cx-20,cx+20,7);yy=cy+8-.55*(xx-cx)+np.array([1,-2,3,-1,2,-2,0])
            ax.plot(xx,cy+8-.55*(xx-cx),c=color,lw=1.1);ax.scatter(xx,yy,c=color,s=7)
            if model=='SVR':
                for shift in [-7,7]:ax.plot(xx,cy+8-.55*(xx-cx)+shift,c=color,lw=.6,ls='--')
    elif model=='MLP':
        layers=[[(cx-22,cy+t) for t in [-13,0,13]],[(cx,cy+t) for t in [-18,-6,6,18]],[(cx+22,cy+t) for t in [-10,10]]]
        for l1,l2 in zip(layers,layers[1:]):
            for a in l1:
                for b in l2:ax.plot([a[0],b[0]],[a[1],b[1]],c='#B28CDF',lw=.55)
        ax.scatter(*np.array(sum(layers,[])).T,c=PURPLE,s=22,ec='white',lw=.4,zorder=3)
    elif model=='IdealAge(DeepSets)':
        for y in [-14,0,14]:
            ax.add_patch(Circle((cx-22,cy+y),4,fc='#B9A0F2',ec=PURPLE,lw=.8));ax.plot([cx-17,cx],[cy+y,cy],c=PURPLE,lw=.8)
        ax.add_patch(Circle((cx+4,cy),7,fc='white',ec=PURPLE,lw=1.2));label(ax,cx+4,cy,'Σ',size=10,color=PURPLE,ha='center')
        arrow(ax,(cx+12,cy),(cx+26,cy),PURPLE,lw=1,scale=8)
    elif model=='IdealAge(Pseudobulk)':
        for i in range(3):
            for j in range(3):ax.add_patch(Rectangle((cx-25+i*7,cy-13+j*9),5,6,fc=plt.cm.Blues(.3+j*.22),ec='none'))
        arrow(ax,(cx-2,cy),(cx+11,cy),CYAN,lw=1,scale=8)
        for j in range(3):ax.add_patch(Rectangle((cx+14,cy-13+j*9),15,6,fc=plt.cm.Blues(.3+j*.22),ec='none'))
    elif model=='Ensemble':
        for y in [-15,0,15]:
            ax.add_patch(Rectangle((cx-26,cy+y-4),15,8,fc='white',ec='#FF9525',lw=1))
            ax.plot([cx-11,cx+6],[cy+y,cy],c='#EBA03E',lw=.9)
        ax.add_patch(Circle((cx+12,cy),8,fc='#FFE3A0',ec='#E99C30',lw=1))
        label(ax,cx+12,cy,'Σ',size=12,color='#A56A12',ha='center');arrow(ax,(cx+21,cy),(cx+34,cy),'#D59126',lw=1,scale=8)
    elif model=='JungClock':
        ax.add_patch(Circle((cx,cy),19,fc='white',ec=PURPLE,lw=1.5))
        for k in range(12):
            a=2*np.pi*k/12;ax.plot([cx+16*np.sin(a),cx+18*np.sin(a)],[cy+16*np.cos(a),cy+18*np.cos(a)],c=PURPLE,lw=.6)
        ax.plot([cx,cx,cx+10],[cy-11,cy,cy+6],c=PURPLE,lw=1.6);ax.scatter([cx],[cy],s=10,c=PURPLE)


def mini_scatter(fig,box,points,lineages,metrics,metric=None):
    x,y,w,h=box;ax=fig.add_axes([x/W,(H-y-h)/H,w/W,h/H])
    for lin in lineages:
        d=points[points.lineage.eq(lin)]
        ax.scatter(d.Age,d.prediction,s=2.2,c=RED if lin=='Fibroblast' else CYAN,alpha=.55,lw=0)
    ax.plot([-20,140],[-20,140],ls='--',c='#8D99A1',lw=.6)
    subset=points[points.lineage.isin(lineages)]
    lo=min(-5,np.floor(subset.prediction.min()/20)*20);hi=max(120,np.ceil(subset.prediction.max()/20)*20)
    ax.set(xlim=(lo,hi),ylim=(lo,hi));ax.set_xticks([0,60,120]);ax.set_yticks([0,60,120]);ax.tick_params(labelsize=5.8,length=2,pad=1)
    ax.set_xlabel('Actual age',fontsize=6.4,labelpad=1);ax.set_ylabel('Predicted age',fontsize=6.4,labelpad=1)
    if metric:
        for i,lin in enumerate(lineages):
            rr=metrics[metrics.lineage.eq(lin)].iloc[0];val=f'{rr[metric]:.3f}' if metric=='R2' else f'{rr[metric]:.2f}'
            ax.text(.04,.97-i*.15,('Fibro' if lin=='Fibroblast' else 'Endo')+': '+val,transform=ax.transAxes,fontsize=6.8,va='top',color=RED if lin=='Fibroblast' else CYAN)
    else:
        rr=metrics[metrics.lineage.eq(lineages[0])].iloc[0]
        ax.text(.035,.97,f'n={int(rr.n)}\nR²={rr.R2:.3f}\nMAE={rr.MAE:.2f}',transform=ax.transAxes,fontsize=6.6,va='top',linespacing=1.05)
    return ax


def make_workflow():
    from harmonize_figures import fig2_art_source
    source=fig2_art_source();data=r.OLD2/'data'
    train=pd.read_csv(data/'Fig2_workflow_train_predictions.csv');ts=pd.read_csv(data/'Fig2_workflow_train_metrics.csv')
    external=pd.read_csv(data/'Fig2_workflow_external_predictions.csv');es=pd.read_csv(data/'Fig2_workflow_external_metrics.csv')
    fig=plt.figure(figsize=(W/72,H/72));ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,W),ylim=(H,0));ax.axis('off')
    label(ax,14,28,'A',22,'bold')
    for number,x,text in [(1,24,'Data processing & feature construction'),(2,443,'Model training & evaluation'),(3,780,'External validation'),(4,24,'Downstream analysis & biological insights')]:
        yy=95 if number<4 else 580
        ax.add_patch(Circle((x,yy),13,fc=NAVY,ec='none'));label(ax,x,yy,str(number),16,'bold','white','center')
        label(ax,x+24,yy,text,15 if number<4 else 16,'bold',BLUE)
    for x in [418,758]:ax.plot([x,x],[118,548],c='#D1E1F3',lw=.7)
    label(ax,433,127,'Model zoo (14 models)',12,'bold',BLUE)
    for k,model in enumerate(MODELS):
        if k<12:row,col=divmod(k,4);cx=471+col*81;cy=164+row*63
        else:cx=516+(k-12)*155;cy=357
        glyph(ax,model,cx,cy)
        display={'Supervised_PCA_Ridge':'Supervised\nPCA Ridge','GradientBoosting':'GradientBoosting',
                 'IdealAge(DeepSets)':'IdealAge\n(DeepSets)','IdealAge(Pseudobulk)':'IdealAge\n(Pseudobulk)'}.get(model,model)
        label(ax,cx,cy+25,display,8.1 if model=='GradientBoosting' else 9,'normal','black','center','top')
    label(ax,588,415,'Performance metrics',12,'bold',BLUE,'center')
    for x,metric,title in [(455,'R2','R²'),(610,'MAE','MAE')]:
        label(ax,x+55,438,title,9,'bold',NAVY,'center')
        mini_scatter(fig,(x,452,110,70),train,['Fibroblast','Endothelial'],ts,metric)
    ax.add_patch(Rectangle((779,207),213,137,fc='#F8FAFE',ec='#DCE7F6',lw=.6))
    label(ax,885,222,'External adaptation',12,'bold',BLUE,'center')
    label(ax,885,247,'Fit on 30% external samples',9,'normal','black','center')
    arrow(ax,(885,258),(885,282),'#00867B',lw=1.5)
    label(ax,885,296,'Predict all 100%',11,'bold','#00867B','center')
    label(ax,885,317,'K = 20,000 · fold 4',9,'normal','black','center')
    label(ax,885,334,'Includes fitted 30%; exploratory',7.8,'normal','#49626C','center')
    label(ax,885,365,'External validation results',12,'bold',BLUE,'center')
    for x,lin in [(786,'Fibroblast'),(898,'Endothelial')]:
        label(ax,x+43,390,lin,9,'bold',RED if lin=='Fibroblast' else CYAN,'center')
        mini_scatter(fig,(x,405,85,110),external,[lin],es)
    arrow(ax,(215,540),(215,560),BLUE,lw=2)
    ax.plot([14,994],[558,558],c='#8FB5EE',lw=.6)
    heads=['Stable aging\ncelltypes','GO/KEGG\nenrichment','TF (GRN)','GWAS','Drug targets\nlinking']
    centers=[108,305,502,699,896]
    for cx,heading in zip(centers,heads):label(ax,cx,613,heading,12,'bold',BLUE,'center')
    # The newly requested drug-target module: gene nodes -> target -> compound.
    for x,y in [(839,657),(839,690),(864,673)]:
        ax.add_patch(Rectangle((x-5,y-5),10,10,fc='#3C8ED4',ec='white',lw=.6));ax.plot([x+6,891],[y,675],c='#92B9DB',lw=1.1)
    ax.add_patch(Circle((896,675),13,fc='white',ec='#FFAA31',lw=2));ax.add_patch(Circle((896,675),6,fc='#FFAA31',ec='none'))
    arrow(ax,(911,675),(939,675),'#5B90C1',lw=1.4)
    ax.add_patch(Ellipse((960,675),34,16,fc='white',ec='#2474B5',lw=1.6));ax.add_patch(Ellipse((953,675),15,13,fc='#7BB7DF',ec='none'))
    label(ax,850,715,'Genes',8.5,'normal',NAVY,'center');label(ax,896,715,'Targets',8.5,'normal',NAVY,'center');label(ax,960,715,'Drugs',8.5,'normal',NAVY,'center')
    base=Path('/tmp/Fig2A_four_step_vector');fig.savefig(base.with_suffix('.pdf'));plt.close(fig)
    # Reuse original artwork through native PDF clipping; do not repaint those drawings.
    with r.fitz.open(base.with_suffix('.pdf')) as vector,r.fitz.open(source) as original:
        page=vector[0];imbox=original[0].get_image_rects(original[0].get_images()[0][0])[0]
        def original_art(pixel_rect,target_rect):
            x0,y0,x1,y1=pixel_rect
            clip=r.fitz.Rect(imbox.x0+x0/1536*imbox.width,imbox.y0+y0/1024*imbox.height,
                             imbox.x0+x1/1536*imbox.width,imbox.y0+y1/1024*imbox.height)
            page.show_pdf_page(r.fitz.Rect(target_rect),original,0,clip=clip,keep_proportion=True)
        original_art((0,0,1536,87),(45,5,996,61))
        original_art((315,145,837,704),(15,121,403,537))
        original_art((1230,140,1514,252),(789,120,986,198))
        original_art((18,805,332,1000),(15,636,201,737))
        original_art((645,820,939,1000),(213,636,399,737))
        original_art((1285,805,1518,994),(414,636,589,737))
        original_art((972,810,1257,1000),(608,636,790,737))
        # Solid lineage header bars keep the quantitative expression colors unchanged.
        for box,text,color in [(r.fitz.Rect(59,363,241,381),'Fibroblast lineage(Celltype_Gene)',RED),(r.fitz.Rect(243,363,398,381),'Endothelial lineage(Celltype_Gene)',CYAN)]:
            rgb=r.fitz.sRGB_to_pdf(int(color[1:],16));page.draw_rect(box,color=rgb,fill=rgb,width=1)
            fs=8 if text.startswith('Fibro') else 7.5
            tw=r.fitz.get_text_length(text,fontname='helv',fontsize=fs)
            page.insert_text((box.x0+(box.width-tw)/2,box.y0+11.5),text,fontname='helv',fontsize=fs,color=(1,1,1))
        from rename_fig2_workflow_brand import patch_native_workflow
        patch_native_workflow(page)
        stem=r.F2/'panels/Fig2A_workflow';r.export_pdf(vector,stem)
    r.record(stem,'Fig2A','Four steps; no collection stage or workflow title; 14 model glyphs including Ensemble/JungClock; R²/MAE only; five updated downstream modules')
    return stem


def remove_F_title():
    # Rebuild from the original comparison artwork, keeping only the F letter above it.
    source=r.PROJECT/'F2_ModelPerformance/benchmark/benchmark_external_validation_compact.pdf'
    return r.embedded_panel([(source,None)],r.F2/'panels/Fig2F_external_benchmark','Fig2F','')


def main():
    r.setup();targets={'Fig2A_workflow','Fig2F_external_benchmark','Fig2_StromalClock_ModelPerformance'}
    originals={str(p):r.sha(p) for p in r.OUT.rglob('*') if p.is_file() and p.suffix in ['.pdf','.png'] and p.stem not in targets}
    make_workflow();remove_F_title()
    layout=json.loads((r.F2/'Fig2_StromalClock_ModelPerformance_layout.json').read_text());p=[Path(x['panel_file']) for x in layout['panels']]
    import render_fig2_balanced as balanced_fig2
    balanced_fig2.r=r
    balanced_fig2.compact_benchmark();balanced_fig2.compose()
    assert all(r.sha(p)==value for p,value in originals.items())
    with r.fitz.open(r.F2/'panels/Fig2A_workflow.pdf') as doc:
        text=doc[0].get_text()
        assert 'StromalClock workflow' not in text and 'Data collection' not in text and 'MedAE' not in text
        assert all(model in text for model in ['Ensemble','JungClock','XGBoost','ExtraTrees','ElasticNet','MLP','Ridge','Lasso','RandomForest','GradientBoosting','SVR'])
        assert 'Drug targets' in text and 'TF (GRN)' in text
        assert [int(s['text']) for b in doc[0].get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans'] if s['text'] in ['1','2','3','4','5']]==[1,2,3,4]
        doc[0].get_pixmap(matrix=r.fitz.Matrix(1.4,1.4),alpha=False).save('/tmp/Fig2A_four_step_preview.png')
    with r.fitz.open(r.F2/'panels/Fig2F_external_benchmark.pdf') as doc:assert 'External validation' not in doc[0].get_text()
    idx=pd.read_csv(r.HOME/'panel_index.csv');idx=pd.concat([idx,pd.DataFrame(r.INDEX)],ignore_index=True).drop_duplicates('panel',keep='last')
    idx.to_csv(r.HOME/'panel_index.csv',index=False);idx[idx.panel.str.startswith('Fig2')].to_csv(r.F2/'panel_index.csv',index=False)
    report=json.loads((r.HOME/'validation_report.json').read_text());report['Fig2_four_step_workflow']={'models':MODELS,'all_models_have_vector_glyphs':True,'steps':4,'metrics':['R2','MAE'],'downstream':['stable aging celltypes','GO/KEGG enrichment','TF (GRN)','GWAS','Drug targets linking'],'original_B_to_E_and_other_plot_files_unchanged':len(originals),'F_title_removed':True,'sources_read_only':True};r.dump(r.HOME/'validation_report.json',report)
    r.dump(r.HOME/'source_code_sha256.json',{str(p.relative_to(r.HOME)):r.sha(p) for p in (r.HOME/'code').glob('*.py')})
    files=sorted(p for p in r.OUT.rglob('*') if p.is_file())
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=r.sha(p)) for p in files]).to_csv(r.HOME/'output_manifest.csv',index=False)
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size) for p in files]).to_csv(r.HOME/'current_directory_inventory.csv',index=False)
    print('PASS: Fig2 A/F + composite updated; other',len(originals),'PDF/PNG files unchanged.')

if __name__=='__main__':main()
