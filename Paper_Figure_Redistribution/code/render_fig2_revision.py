#!/usr/bin/env python3
"""Fig2 content revision. Frozen predictions/metrics; StromalClock display alias."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/fig2-revision-mpl')
from pathlib import Path
import sys,json,shutil,hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Ellipse,Circle,FancyBboxPatch,FancyArrowPatch
from matplotlib.text import Text
import render_fig2_compact_two_rows as old
import render_fig2_workflow as glyphs
from render_fig4_updated_gwas import _write_high_resolution_png

r=old.r
HOME=r.HOME;OUT=r.F2;SOURCE=r.OLD2
STAGE=Path('/tmp/fig2-content-revision');(STAGE/'panels').mkdir(parents=True,exist_ok=True)
NAVY='#172E47';RED='#B84C55';BLUE='#337CB5';GREY='#8194A5'
COLORS={'Fibroblast':RED,'Endothelial':BLUE}
LAYOUT=json.loads((OUT/'Fig2_StromalClock_ModelPerformance_layout.json').read_text())
AW=old.A_W;AH=next(x for x in LAYOUT['panels'] if Path(x['panel_file']).name.startswith('Fig2A_'))['box_pt'][3]/72
PW,PH=AW*72,AH*72
ROOT=HOME.parent.parent
MODEL_ROOT=ROOT/'AgePrediction/GeneModel/StromalClock_Rebenchmark_2026'
MODEL_DIRS={'Fibroblast':MODEL_ROOT/'Fibro_Accelerated_20261102/results/Fibro/stable_clock_optimization',
            'Endothelial':MODEL_ROOT/'Endo/stable_clock_optimization'}
AUDIT={};HASHES={};FEATURES={};NONZERO={};FIG3_COUNTS={};FIG3_TABLES={}
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def track(p):
    p=Path(p);HASHES[str(p)]=sha(p);return p
def read(p,**kwargs):return pd.read_csv(track(p),**kwargs)
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2,ensure_ascii=False,default=str)+'\n')

def load_sources():
    import joblib
    sys.path[:0]=[str(MODEL_ROOT),str(MODEL_ROOT/'Fibro_Accelerated_20261102/vendor')]
    for lin,p in MODEL_DIRS.items():
        bundle=joblib.load(track(p/'final_EN_source_bundle.joblib'))
        FEATURES[lin]=len(bundle['selected_features'])
        NONZERO[lin]=int(np.count_nonzero(bundle['model'].coef_))
        table=read(HOME.parent/f'F3_ds_analysis/F3_figure/source_data/B_{lin}_stable_celltypes.csv')
        assert table.n_features.sum()==FEATURES[lin]
        assert table.n_source_nonzero.sum()==NONZERO[lin]
        FIG3_COUNTS[lin]=len(table)
        FIG3_TABLES[lin]=table
    assert FEATURES=={'Fibroblast':724,'Endothelial':375}
    assert NONZERO=={'Fibroblast':645,'Endothelial':338}
    internal=pd.concat([read(SOURCE/f'data/{lin}_scatter_predictions_4.csv') for lin in COLORS],ignore_index=True)
    internal=internal[internal.model.eq('ElasticNet')&internal.split.eq('Valid')].copy()
    external=read(SOURCE/'benchmark/models/ElasticNet/external_predictions.csv')
    assert external.model.eq('ElasticNet').all()
    metrics=read(SOURCE/'data/Fig2_performance_long.csv')
    benchmark=read(SOURCE/'benchmark/benchmark.csv')
    results=[]
    for scope,table in [('Internal',internal),('External',external)]:
        for lin in COLORS:
            g=table[table.lineage.eq(lin)];y=g.Age.to_numpy();p=g.prediction.to_numpy()
            calc=dict(n=len(g),R2=1-np.sum((y-p)**2)/np.sum((y-y.mean())**2),MAE=np.abs(y-p).mean())
            if scope=='Internal':
                expected=metrics[metrics.lineage.eq(lin)&metrics.model.eq('ElasticNet')&metrics.split.eq('Valid')].iloc[0]
                for k in calc:np.testing.assert_allclose(calc[k],expected[k],atol=5e-6,rtol=0)
            else:
                expected=benchmark[benchmark.model.eq('ElasticNet')].iloc[0]
                for k in calc:np.testing.assert_allclose(calc[k],expected[f'{lin}_{k}'],atol=5e-6,rtol=0)
            results.append(dict(scope=scope,lineage=lin,**calc))
    AUDIT.update(final_selected_features=FEATURES,source_nonzero_features=NONZERO,
                 stable_celltypes_from_Fig3=FIG3_COUNTS,workflow_scatter_metrics=results,
                 raw_model_key='ElasticNet',display_model_name='StromalClock',model_retrained=False,
                 internal_scope='Original fold 4 Valid set; used in tuning, not independent untouched validation',
                 external_scope='Same as Fig2F: exploratory ALL100 includes external fitted30; adaptation block hidden only in artwork')
    return internal,external,pd.DataFrame(results)

def text(ax,x,y,s,size=12,color='black',ha='center',va='center',**kwargs):
    return ax.text(x,y,s,fontsize=size,color=color,ha=ha,va=va,fontweight='normal',**kwargs)
def arrow(ax,start,end):
    ax.add_patch(FancyArrowPatch(start,end,arrowstyle='-|>',mutation_scale=18,lw=1.6,color=GREY))
def roundbox(ax,x,y,w,h,color=GREY,fill='white'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=9',
                              fc=fill,ec=color,lw=1.1,zorder=0))
def step(ax,y,n,title):
    ax.add_patch(Circle((28,y),13,fc=NAVY,ec='none'))
    text(ax,28,y,str(n),14,'white');text(ax,51,y,title,16,NAVY,ha='left')

def workflow(internal,external,metrics):
    fig=plt.figure(figsize=(AW,AH));ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,PW),ylim=(PH,0));ax.axis('off')
    text(ax,6,6,'A',27,ha='left',va='top');text(ax,PW/2,22,'StromalClock',20,NAVY)
    step(ax,64,1,'Data preprocessing & feature construction')
    # Existing lineage palette throughout; schematic input illustrations.
    text(ax,155,99,'Single-cell transcriptomes',12.5,NAVY)
    rng=np.random.default_rng(42)
    for lin,cx in [('Fibroblast',123),('Endothelial',181)]:
        xy=rng.normal(size=(150,2))*[24,15]+[cx,150]
        ax.scatter(xy[:,0],xy[:,1],s=8,c=COLORS[lin],alpha=.75,lw=0)
    text(ax,452,99,'Cell type annotation',12.5,NAVY)
    for lin,cy in [('Fibroblast',131),('Endothelial',173)]:
        ax.add_patch(Ellipse((369,cy),29,19,fc=COLORS[lin],ec='none'))
        text(ax,392,cy,lin,12.5,COLORS[lin],ha='left')
    text(ax,743,99,'Expression matrix',12.5,NAVY)
    for i in range(4):
        for j in range(8):
            color=RED if i<2 else BLUE
            rgb=np.array(matplotlib.colors.to_rgb(color));alpha=.25+.65*((i+j*3)%7)/6
            ax.add_patch(Rectangle((671+j*18,119+i*16),15,13,fc=1-alpha*(1-rgb),ec='none'))
    text(ax,1034,99,'Celltype × Gene features',12.5,NAVY)
    for lin,cy in [('Fibroblast',135),('Endothelial',177)]:
        roundbox(ax,916,cy-16,246,32,COLORS[lin],COLORS[lin])
        text(ax,1039,cy,f'{lin} lineage (Celltype_Gene)',11.5,'white')
    for a,b in [(249,334),(569,644),(837,892)]:arrow(ax,(a,150),(b,150))
    arrow(ax,(PW/2,194),(PW/2,210))
    step(ax,225,2,'Model')
    text(ax,PW-26,225,'Model zoo · 14 models',12.5,NAVY,ha='right')
    models=['ElasticNet','XGBoost','ExtraTrees','MLP','Ridge','Lasso','RandomForest',
            'GradientBoosting','Supervised_PCA_Ridge','SVR','IdealAge(DeepSets)','IdealAge(Pseudobulk)','Ensemble','JungClock']
    names={'ElasticNet':'StromalClock','RandomForest':'RandomForest','GradientBoosting':'Gradient\nBoosting',
           'Supervised_PCA_Ridge':'Supervised\nPCA Ridge','IdealAge(DeepSets)':'IdealAge\n(DeepSets)',
           'IdealAge(Pseudobulk)':'IdealAge\n(Pseudobulk)'}
    for k,m in enumerate(models):
        row,col=divmod(k,7);cx=28+(col+.5)*(PW-56)/7;cy=268+row*75
        glyphs.glyph(ax,m,cx,cy)
        text(ax,cx,cy+25,names.get(m,m),12,'#9B2C83' if m=='ElasticNet' else 'black',va='top',linespacing=1.05)
    arrow(ax,(PW/2,387),(PW/2,402))
    step(ax,420,3,'Validation')
    frames=[('Internal validation',20,internal,'Internal'),('External validation',PW/2+14,external,'External')]
    fw=PW/2-34
    for heading,x,points,scope in frames:
        roundbox(ax,x,446,fw,255,color='#9AABBA',fill='#FCFDFE')
        text(ax,x+fw/2,464,heading,14,NAVY)
        for col,lin in enumerate(COLORS):
            left=x+49+col*(fw/2);top=514;ww=fw/2-66;hh=141
            text(ax,left+ww/2,487,lin,12,COLORS[lin])
            rec=metrics[metrics.scope.eq(scope)&metrics.lineage.eq(lin)].iloc[0]
            text(ax,left+ww/2,502,f'R²={rec.R2:.3f} · MAE={rec.MAE:.2f} · n={int(rec.n)}',9.5)
            aa=fig.add_axes([left/PW,(PH-top-hh)/PH,ww/PW,hh/PH])
            g=points[points.lineage.eq(lin)]
            aa.scatter(g.Age,g.prediction,s=8,c=COLORS[lin],alpha=.65,lw=0)
            lo=min(-20,np.floor(min(g.Age.min(),g.prediction.min())/20)*20)
            hi=max(120,np.ceil(max(g.Age.max(),g.prediction.max())/20)*20)
            aa.plot([lo,hi],[lo,hi],c='#8494A0',ls='--',lw=.7)
            aa.set(xlim=(lo,hi),ylim=(lo,hi));aa.set_xticks([0,60,120]);aa.set_yticks([0,60,120])
            aa.tick_params(labelsize=9,length=2,pad=2)
            aa.set_xlabel('Actual age (years)',fontsize=10,labelpad=3)
            aa.set_ylabel('Predicted age (years)',fontsize=10,labelpad=2)
            assert len(aa.collections[0].get_offsets())==len(g)
    arrow(ax,(PW/2,705),(PW/2,721))
    step(ax,737,4,'Downstream analysis')
    centers=np.linspace(130,PW-126,5)
    for cx,heading in zip(centers,['Stable aging celltypes','Enrichment','TF','GWAS','Drug response']):text(ax,cx,770,heading,12.5,NAVY)
    # One actual stable-feature-count bar for every Celltype in Fig3, not proportions.
    aa=fig.add_axes([54/PW,(PH-865)/PH,150/PW,76/PH])
    offset=0;positions=[];labels=[]
    for lin in COLORS:
        values=FIG3_TABLES[lin].n_features.to_numpy()
        aa.bar(np.arange(len(values))+offset,values,color=COLORS[lin],width=.85)
        positions.append(offset+(len(values)-1)/2);labels.append(f'{lin}\n({len(values)} celltypes)')
        offset+=len(values)+2
    aa.set_xticks(positions,labels,fontsize=8.5);aa.set_yticks([0,40,80]);aa.tick_params(axis='y',labelsize=8)
    aa.set_ylabel('Stable features',fontsize=9);aa.set_ylim(0,92);aa.spines[['top','right']].set_visible(False)
    AUDIT['workflow_stable_celltype_bars']={lin:dict(Celltype=tab.Celltype.tolist(),n_features=tab.n_features.tolist()) for lin,tab in FIG3_TABLES.items()}
    cx=centers[1]
    for i,(name,width) in enumerate([('GO',92),('KEGG',71),('Reactome',49)]):
        text(ax,cx-28,801+i*23,name,10,NAVY,ha='right')
        ax.add_patch(Rectangle((cx-19,794+i*23),width,13,fc=['#719CB9','#9D87B7','#85B39F'][i],ec='none'))
    cx=centers[2];pts=[(cx,821),(cx-45,795),(cx+45,795),(cx-48,850),(cx+48,850)]
    for x,y in pts[1:]:ax.plot([cx,x],[821,y],lw=1.3,c='#A8B6C2')
    ax.scatter([p[0] for p in pts[1:]],[p[1] for p in pts[1:]],s=140,c=[RED,BLUE,RED,BLUE],zorder=3)
    ax.scatter([cx],[821],s=220,c='#D7A254',marker='^',zorder=4)
    cx=centers[3];rng=np.random.default_rng(23)
    for j in range(4):
        xx=np.linspace(cx-68+j*35,cx-38+j*35,10);yy=850-rng.uniform(7,46,10)
        ax.scatter(xx,yy,s=12,c=RED if j%2==0 else BLUE,lw=0)
    ax.plot([cx-75,cx-75,cx+78],[788,859,859],c='#8194A5',lw=.8)
    cx=centers[4];ax.add_patch(Ellipse((cx-35,821),58,24,angle=-30,fc='white',ec=BLUE,lw=2))
    ax.add_patch(Ellipse((cx-47,827),26,21,angle=-30,fc='#A9C9DF',ec='none'))
    for i in range(4):
        for j in range(4):ax.add_patch(Rectangle((cx+12+j*13,794+i*15),11,13,fc=[RED,'#E6BBC0','#C6DCEB',BLUE][(i+j)%4],ec='none'))
    save_figure(fig,'A',STAGE/'panels/Fig2A_workflow',adjust=False)
    AUDIT['model_zoo_grid']=[2,7]

ORIGINAL_SAVE=old.base.save
def save_figure(fig,code,stem,adjust=True):
    if adjust:
        for t in fig.findobj(match=Text):
            value=t.get_text()
            if 'ElasticNet' in value:t.set_text(value.replace('ElasticNet','StromalClock'))
            if code in 'BC' and 'K = ' in value:t.set_visible(False)
        if code in 'BC':
            for t in fig.texts:
                if t.get_text() in ['R²','MAE (years)']:t.set_x(.5);t.set_ha('center')
            for ax in fig.axes[:2]:
                if ax.get_yticklabels():
                    labs=[t.get_text().replace('ElasticNet','StromalClock') for t in ax.get_yticklabels()]
                    ax.set_yticklabels(labs)
        if code in 'DE':
            lin='Fibroblast' if code=='D' else 'Endothelial'
            for t in fig.texts:
                if t.get_text()==lin:t.set_x(.5);t.set_ha('center')
            ax=fig.axes[0]
            for t in ax.texts:
                if 'Final EN:' in t.get_text():t.set_text(f'{NONZERO[lin]} stable features');t.set_fontweight('normal')
            for t in ax.get_legend().get_texts():
                if 'EN regression' in t.get_text():t.set_text('StromalClock regression')
    ORIGINAL_SAVE(fig,code,stem)
    with r.fitz.open(stem.with_suffix('.pdf')) as d:
        d[0].get_pixmap(matrix=r.fitz.Matrix(.85,.85),alpha=False).save(f'/tmp/Fig2{code}_content_preview.png')

def compose():
    doc=r.fitz.open();page=doc.new_page(width=LAYOUT['width_inches']*72,height=LAYOUT['height_inches']*72)
    for item in LAYOUT['panels']:
        stem=Path(item['panel_file']).name
        with r.fitz.open(STAGE/'panels'/f'{stem}.pdf') as d:
            target=r.fitz.Rect(item['box_pt'])
            assert np.allclose([target.width,target.height],[d[0].rect.width,d[0].rect.height],atol=.001)
            page.show_pdf_page(target,d,0)
    p=STAGE/'Fig2_StromalClock_ModelPerformance.pdf';doc.save(p,garbage=4,deflate=True);doc.close()
    with r.fitz.open(p) as d:
        _write_high_resolution_png(d[0],p.with_suffix('.png'),300)
        d[0].get_pixmap(matrix=r.fitz.Matrix(1500/d[0].rect.width,1500/d[0].rect.width),alpha=False).save('/tmp/Fig2_content_overview.png')

def commit():
    for p in STAGE.rglob('*'):
        if p.suffix in ['.pdf','.png']:shutil.copy2(p,OUT/p.relative_to(STAGE))
    index=pd.DataFrame(old.base.INDEX);index['path']=index.path.str.replace(str(STAGE),str(OUT),regex=False)
    index['description']='Updated workflow and StromalClock display names; frozen original predictions and metrics; existing composition layout retained'
    index.to_csv(OUT/'panel_index.csv',index=False)
    prior=pd.read_csv(HOME/'panel_index.csv');pd.concat([prior[~prior.panel.str.startswith('Fig2')],index],ignore_index=True).to_csv(HOME/'panel_index.csv',index=False)
    dump(OUT/'content_revision_validation.json',dict(status='passed',checks=AUDIT,source_sha256=HASHES))
    (OUT/'figure_caption.md').write_text('''Figure 2. StromalClock construction and predictive performance. (A) Data preprocessing and celltype–gene feature construction, a 14-model zoo (seven columns × two rows), internal/external validation, and downstream analyses of stable aging celltypes, enrichment, TF, GWAS and drug response. Input and downstream glyphs are schematic, except the validation scatter plots and stable-celltype count bars. Internal scatter plots use the original fold 4 Valid predictions corresponding to B/C (128 Fibroblast and 88 Endothelial samples). External scatter plots use the stable-feature model predictions underlying F (93 and 77 samples); these differ from the fixed-K External column in B/C. Validation scatter plots retain all finite original prediction pairs, including negative predictions. The downstream bar chart shows the original stable-feature count for every Celltype in Fig3 (28 Fibroblast and 24 Endothelial Celltypes), grouped by lineage. (B,C) Original R² and MAE matrices for all 14 benchmark models across Train, Valid and External splits in each lineage; model order and all original numeric values are retained. StromalClock is the displayed name for the ElasticNet-based clock; raw analysis keys and source files remain unchanged. (D,E) Original full-development, in-sample training fits of the final stable-feature source clocks; selected feature sets have 724 and 375 celltype–gene features, of which 645 and 338 have nonzero source-model coefficients, respectively. The displayed stable-feature counts are these nonzero counts. Original training predictions, fit statistics, visible-point policy and regression lines are retained. (F) Original complete external benchmark table with unchanged values, ranks, methods and visual encodings; ElasticNet is displayed as StromalClock. Scope: the original internal Valid set participated in tuning. The F/A-external StromalClock ALL100 evaluation includes the original 30% externally fitted samples and is exploratory, rather than an independent untouched external test. The adaptation process is omitted from the schematic only; no evaluation protocol or prediction values have been changed.\n''')
    (OUT/'README.md').write_text('Rebuild current Fig2 with code/render_fig2_revision.py. The existing A/D/E first row and B/C/F second row layout, panel dimensions and coordinates are retained. Titles are centered in B–E. A has a 7-column, 2-row model zoo and two validation frames, using actual matching Valid/F predictions. Raw model key ElasticNet is displayed as StromalClock; analytical inputs are read-only. The 724/375 selected feature sets have 645/338 nonzero source coefficients. See figure_caption.md and content_revision_validation.json for metric/evaluation scope and provenance.\n')
    code_paths=[Path(__file__).resolve()]+[HOME/'code'/f'{name}.py' for name in ['render_fig2_compact_two_rows','render_fig2_three_rows','render_fig2_balanced','render_fig2_workflow']]
    dump(OUT/'source_code_sha256.json',{str(p.relative_to(HOME)):sha(p) for p in code_paths})
    prior_path=OUT/'layout_typography_validation.json'
    if prior_path.exists():
        prior=json.loads(prior_path.read_text())
        prior.update(status='passed',layout=LAYOUT,current_entry_point=str(Path(__file__).resolve()),
                     content_revision_checks=AUDIT,content_revision_report=str(OUT/'content_revision_validation.json'))
        dump(prior_path,prior)
    audit_path=OUT/'heatmap_layout_audit.json'
    if audit_path.exists():
        previous=json.loads(audit_path.read_text());previous['display_model_alias']={'ElasticNet':'StromalClock'}
        dump(audit_path,previous)
    nbpath=OUT/'make_fig2.ipynb'
    if nbpath.exists():
        nb=json.loads(nbpath.read_text());nb['cells']=[dict(cell_type='markdown',metadata={},source=['# StromalClock Fig2\n','See adjacent figure_caption.md and content_revision_validation.json.\n']),
            dict(cell_type='code',metadata={},execution_count=None,outputs=[],source=[f'from pathlib import Path\nimport sys, subprocess\nHOME=Path({str(HOME)!r})\nREBUILD=False\nif REBUILD:\n    subprocess.run([sys.executable,str(HOME/"code/render_fig2_revision.py")],check=True)\n']),
            dict(cell_type='code',metadata={},execution_count=None,outputs=[],source=['from IPython.display import display, Image\ndisplay(Image(filename=str(HOME/"Main_Fig/Fig2/Fig2_StromalClock_ModelPerformance.png"),width=1200))\n'])];dump(nbpath,nb)
    files=sorted(p for root in [HOME/'Main_Fig',HOME/'ExtendedFig'] for p in root.rglob('*') if p.is_file())
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in files]).to_csv(HOME/'output_manifest.csv',index=False)
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size) for p in files]).to_csv(HOME/'current_directory_inventory.csv',index=False)

def main():
    r.setup();plt.rcParams.update({'font.family':'DejaVu Sans','font.weight':'normal'})
    protected={str(p):sha(p) for d in ['Fig1','Fig3','Fig4','Fig5'] for p in (HOME/'Main_Fig'/d).rglob('*') if p.is_file()}
    internal,external,metrics=load_sources()
    workflow(internal,external,metrics)
    old.OUT=STAGE;old.base.QA=STAGE;old.base.save=save_figure
    for p in [SOURCE/'data/Fig2_performance_long.csv',SOURCE/'data/Fig2_R2_matrix.csv',SOURCE/'data/Fig2_MAE_matrix.csv',
              SOURCE/'data/Fig2_scatter_predictions.csv',SOURCE/'data/Fig2_scatter_metrics.csv',SOURCE/'benchmark/benchmark.csv',
              SOURCE/'make_fig2.py',SOURCE/'benchmark/build_external_benchmark.py']:track(p)
    old.heatmaps();old.scatters(AH);old.benchmark()
    AUDIT['original_plot_checks']=old.AUDIT.copy()
    compose()
    with r.fitz.open(STAGE/'Fig2_StromalClock_ModelPerformance.pdf') as d:
        text=d[0].get_text()
        for s in ['ElasticNet','Final EN','EN regression','External adaptation','K = 20,000']:assert s not in text,s
        assert '645 stable features' in text and '338 stable features' in text
        assert all(s in text for s in ['Internal validation','External validation','Drug response','JungClock','Ensemble'])
    assert all(sha(p)==v for p,v in HASHES.items())
    assert all(sha(p)==v for p,v in protected.items())
    AUDIT.update(other_figure_files_unchanged=len(protected),all_sources_unchanged=True,composition_layout_unchanged=True)
    commit();print('PASS: Fig2 main and six panels updated; frozen values verified.',flush=True)

if __name__=='__main__':main()
