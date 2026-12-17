#!/usr/bin/env python3
"""Fig2: full-width A; B/C and a D/E stack; full-width F.

Reuses the complete workflow artwork and saved plotting data. No refitting.
"""
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp/stromal-fig2-three-rows-mpl')
from pathlib import Path
from collections import Counter
import ast
import gc
import json
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.patches import Rectangle
import render_original_style as r
from render_fig2_balanced import original_heatmap_namespace
from unified_palette import LINEAGE

OUT = r.F2
QA = Path('/tmp/fig2_three_rows_review')
QA.mkdir(exist_ok=True)
W, GAP = 22.2, .16
COL, SMALL_W, SMALL_H = 7.4, 7.08, 7.45
MID_H = SMALL_H * 2 + GAP
DPI = 300
INDEX, AUDIT = [], {}

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def spans(page):
    return [s for b in page.get_text('dict')['blocks']
            for l in b.get('lines',[]) for s in l['spans']]

def export_pdf(doc, stem):
    temp = QA / (stem.name + '.pdf')
    doc.save(temp, garbage=4, deflate=True)
    # Reopen after saving; cached Form-XObject pixmaps may otherwise be stale.
    with r.fitz.open(temp) as saved:
        saved.save(stem.with_suffix('.pdf'), garbage=4, deflate=True)
    with r.fitz.open(stem.with_suffix('.pdf')) as saved:
        p = saved[0]
        pix = p.get_pixmap(matrix=r.fitz.Matrix(DPI/72,DPI/72), alpha=False)
        pix.set_dpi(DPI,DPI)
        pix.save(stem.with_suffix('.png'))
        del pix
    gc.collect()

def record(stem, code, width, height):
    INDEX.append(dict(panel='Fig2'+code, path=str(stem), width_inches=width,
                      height_inches=height, description='Three-row layout; typography set at final display size; original scientific results'))

def save(fig, code, stem):
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    bad = []
    for text in fig.findobj(match=Text):
        if not text.get_visible() or not text.get_text().strip():
            continue
        box = text.get_window_extent(ren)
        # Ignore automatically-created tick labels outside the data interval.
        ignored = False
        for ax in fig.axes:
            for axis, limits in [(ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())]:
                lo, hi = sorted(limits)
                for tick in axis.get_major_ticks():
                    if text in [tick.label1,tick.label2] and not lo<=tick.get_loc()<=hi:
                        ignored=True
        if not ignored and (box.x0 < -2 or box.y0 < -2 or box.x1 > fig.bbox.width+2 or box.y1 > fig.bbox.height+2):
            bad.append(text.get_text())
    assert not bad, (code, bad)
    AUDIT[code+'_text_bounds'] = 'passed'
    fig.savefig(stem.with_suffix('.pdf'))
    fig.savefig(stem.with_suffix('.png'),dpi=DPI)
    record(stem,code,*fig.get_size_inches())
    plt.close(fig)
    gc.collect()

def workflow():
    stem = OUT / 'panels/Fig2A_workflow'
    with r.fitz.open(stem.with_suffix('.pdf')) as src:
        before = Counter(src[0].get_text().split())
        height = W * src[0].rect.height / src[0].rect.width
        d = r.fitz.open()
        p = d.new_page(width=W*72,height=height*72)
        p.show_pdf_page(p.rect,src,0,keep_proportion=True)
        export_pdf(d,stem)
        d.close()
    with r.fitz.open(stem.with_suffix('.pdf')) as src:
        assert Counter(src[0].get_text().split()) == before
    AUDIT['A_complete_workflow_text_preserved'] = True
    record(stem,'A',W,height)
    return stem, height

def heatmaps():
    ns = original_heatmap_namespace()
    data = pd.read_csv(r.OLD2/'data/Fig2_performance_long.csv')
    stems = []
    for metric,code in [('R2','B'),('MAE','C')]:
        fig=plt.figure(figsize=(COL,MID_H))
        ns['heatmap'](fig,data,metric,code,2.0,2.25,4.9,MID_H-3.75)
        # Every figure is composed at 1:1 physical scale; body text is 16–18 pt.
        for ax in fig.axes[:2]:
            for t in ax.texts:
                t.set_fontsize(17 if t.get_text() in LINEAGE else 16)
            for t in ax.get_xticklabels():
                t.set_fontsize(17)
            # FixedLocator labels must be explicitly reapplied after wrapping.
            if ax is fig.axes[0]:
                labs=[t.get_text().replace('IdealAge(', 'IdealAge\n(') for t in ax.get_yticklabels()]
                ax.set_yticklabels(labs,fontsize=17)
                for t in ax.get_yticklabels():
                    if t.get_text()=='ElasticNet':
                        t.set_color('#9B2C83')
                        t.set_fontweight('bold')
        fig.axes[2].tick_params(labelsize=16)
        fig.axes[2].set_position([2.0/COL,.95/MID_H,4.9/COL,.13/MID_H])
        for t in fig.texts:
            if t.get_text()==code:
                t.set_position((.08/COL,(MID_H-.08)/MID_H))
                t.set_fontsize(33)
                t.set_va('top')
            elif t.get_text() in ['R²','MAE (years)']:
                t.set_position((.62/COL,(MID_H-.12)/MID_H))
                t.set_fontsize(21)
                t.set_va('top')
            else:
                t.set_fontsize(16)
                tx,_=t.get_position()
                t.set_position((tx,(.10 if 'K = ' in t.get_text() else .40)/MID_H))
        matrix=data.pivot(index='model',columns=['lineage','split'],values=metric).reindex(
            index=ns['ORDER'],columns=pd.MultiIndex.from_product([ns['LINEAGES'],ns['SPLITS']])).to_numpy()
        drawn=np.concatenate([ax.images[0].get_array() for ax in fig.axes[:2]],axis=1)
        np.testing.assert_array_equal(drawn,matrix)
        saved=pd.read_csv(r.OLD2/f'data/Fig2_{metric}_matrix.csv',header=[0,1],index_col=0).reindex(ns['ORDER'])
        np.testing.assert_allclose(matrix,saved.to_numpy(),atol=1e-12,rtol=0)
        stem=OUT/f'panels/Fig2{code}_{metric}_heatmap'
        save(fig,code,stem)
        stems.append(stem)
        AUDIT[code+'_matrix_matches_original_14_by_6']=True
    return stems

def scatters():
    tree=ast.parse((r.OLD2/'make_fig2.py').read_text())
    nodes=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ['axes','text','final_fit_scatter']]
    ns=dict(np=np,plt=plt,LINEAGE_COLORS=LINEAGE)
    exec(compile(ast.Module(body=nodes,type_ignores=[]),'saved_scatter_helpers','exec'),ns)
    points=pd.read_csv(r.OLD2/'data/Fig2_scatter_predictions.csv')
    metrics=pd.read_csv(r.OLD2/'data/Fig2_scatter_metrics.csv')
    stems=[]
    for lin,code,tag in [('Fibroblast','D','Fibro'),('Endothelial','E','Endo')]:
        fig=plt.figure(figsize=(SMALL_W,SMALL_H))
        ns['final_fit_scatter'](fig,points,metrics,lin,code,1.15,1.05,5.43)
        ax=fig.axes[0]
        ax.xaxis.label.set_fontsize(18)
        ax.yaxis.label.set_fontsize(18)
        ax.tick_params(labelsize=16)
        for t in ax.texts:
            t.set_fontsize(17)
        for t in ax.get_legend().get_texts():
            t.set_fontsize(15.5)
        for t in fig.texts:
            if t.get_text()==code:
                t.set_position((.08/SMALL_W,.97))
                t.set_fontsize(33)
                t.set_va('top')
            elif t.get_text()==lin:
                t.set_position((.65/SMALL_W,.966))
                t.set_fontsize(21)
                t.set_va('top')
                t.set_color(LINEAGE[lin])
        q=points[points.lineage.eq(lin)]
        expected=((q.Age>=0)&(q.prediction>=0)).sum()
        assert len(ax.collections[0].get_offsets())==expected
        stem=OUT/f'panels/Fig2{code}_{tag}_squareplot'
        save(fig,code,stem)
        stems.append(stem)
        AUDIT[code+'_saved_scatter_points_preserved']=int(expected)
    return stems

def benchmark():
    path=r.OLD2/'benchmark/build_external_benchmark.py'
    selected=[]
    for n in ast.parse(path.read_text()).body:
        if isinstance(n,ast.FunctionDef) and n.name in ['lighten','model_name','benchmark_plot']:
            if n.name=='benchmark_plot':
                n.body=n.body[:-2]+[ast.Return(value=ast.Name(id='fig',ctx=ast.Load()))]
            selected.append(n)
    ns=dict(np=np,plt=plt,mpl=matplotlib,Rectangle=Rectangle,PAPER='JungClock',
            ROOTS=['Fibroblast','Endothelial'],METRICS=['R2','MAE','PCC','MAD'])
    exec(compile(ast.fix_missing_locations(ast.Module(body=selected,type_ignores=[])),str(path),'exec'),ns)
    table=pd.read_csv(r.OLD2/'benchmark/benchmark.csv')
    fig=ns['benchmark_plot'](table,None,DPI)
    fig.set_size_inches(W,10.1)
    fig.axes[0].set_position([.015,.025,.97,.90])
    for t in fig.findobj(match=Text):
        t.set_fontsize(21 if t.get_fontsize()>=13 else 18)
    fig.text(.005,.987,'F',fontsize=33,fontweight='bold',va='top')
    stem=OUT/'panels/Fig2F_external_benchmark'
    save(fig,'F',stem)
    AUDIT['F_original_function_full_table_preserved']=True
    return stem

def compose(a,ah,b,c,d,e,f):
    mid_y=ah+GAP
    f_y=mid_y+MID_H+GAP
    H=f_y+10.1
    placements=[(a,0,0,W,ah),(b,0,mid_y,COL,MID_H),
                (c,COL+GAP,mid_y,COL,MID_H),
                (d,2*(COL+GAP),mid_y,SMALL_W,SMALL_H),
                (e,2*(COL+GAP),mid_y+SMALL_H+GAP,SMALL_W,SMALL_H),
                (f,0,f_y,W,10.1)]
    doc=r.fitz.open()
    page=doc.new_page(width=W*72,height=H*72)
    boxes=[]
    for stem,x,y,w,h in placements:
        rect=r.fitz.Rect(x*72,y*72,(x+w)*72,(y+h)*72)
        with r.fitz.open(stem.with_suffix('.pdf')) as src:
            assert abs(src[0].rect.width/72-w)<1e-4 and abs(src[0].rect.height/72-h)<1e-4
            page.show_pdf_page(rect,src,0,keep_proportion=True)
        boxes.append(dict(panel_file=str(stem),box_pt=list(rect)))
    assert max(v['box_pt'][2] for v in boxes)<=W*72+.1
    stem=OUT/'Fig2_StromalClock_ModelPerformance'
    export_pdf(doc,stem)
    doc.close()
    with r.fitz.open(stem.with_suffix('.pdf')) as src:
        src[0].get_pixmap(matrix=r.fitz.Matrix(1800/src[0].rect.width,1800/src[0].rect.width),alpha=False).save(QA/'Fig2_preview.png')
    layout=dict(width_inches=W,height_inches=H,height_width_ratio=H/W,
                rows=['A','B C [D above E]','F'],panels=boxes,
                composition_scale='All panels placed at native physical size, 1:1',
                body_font_points='B–F: 15.5–18; headings 21; panel letters 33')
    r.dump(stem.with_name(stem.name+'_layout.json'),layout)
    return layout

def main():
    r.setup()
    protected={str(p):sha(p) for folder in r.OUT.iterdir() if folder.is_dir() and folder!=OUT
               for p in folder.rglob('*') if p.is_file()}
    source_files=list((r.OLD2/'data').glob('*'))+[r.OLD2/'benchmark/benchmark.csv']
    source_hashes={str(p):sha(p) for p in source_files if p.is_file()}
    old_text={}
    for code in 'ABCDEF':
        p=next((OUT/'panels').glob('Fig2'+code+'_*.pdf'))
        with r.fitz.open(p) as d:
            old_text[code]=Counter(d[0].get_text().split())
    a,ah=workflow()
    b,c=heatmaps()
    d,e=scatters()
    f=benchmark()
    layout=compose(a,ah,b,c,d,e,f)
    # Wrapping multi-word model names does not remove any letters or values.
    for code in 'ADEF':
        p=next((OUT/'panels').glob('Fig2'+code+'_*.pdf'))
        with r.fitz.open(p) as doc:
            assert Counter(doc[0].get_text().split())==old_text[code],('Panel text changed',code)
    assert all(sha(p)==digest for p,digest in source_hashes.items())
    assert all(sha(p)==digest for p,digest in protected.items())
    pd.DataFrame(INDEX).to_csv(OUT/'panel_index.csv',index=False)
    idx=pd.read_csv(r.HOME/'panel_index.csv')
    idx=pd.concat([idx[~idx.panel.str.startswith('Fig2')],pd.DataFrame(INDEX)],ignore_index=True)
    idx.to_csv(r.HOME/'panel_index.csv',index=False)
    for name in ['README.md','figure_caption.md','Fig2_legend_and_methods.md']:
        p=OUT/name
        if p.exists():
            text=p.read_text().split('\n\nCurrent layout:')[0]
            text=text.replace('B–C, original R² and MAE heatmaps; D–E, original final source-clock training fits. These four panel PDF/PNG files are unchanged.',
                              'B–C, original R² and MAE values in enlarged heatmaps; D–E, original final source-clock training fits with coordinated typography.')
            p.write_text(text+'\n\nCurrent layout: A occupies the full first row; B and C are side by side, with D above E to the right of C; F occupies the full final row. Canvas %.2f × %.2f inches. Body text in B–F is 15.5–18 pt, headings 21 pt and panel letters 33 pt. All panels are composed at 1:1 physical scale. Complete workflow art, original points, model order, numbers, palettes and statistics are retained. Rebuild: code/render_fig2_three_rows.py.\n'%(W,layout['height_inches']))
    r.dump(OUT/'layout_typography_validation.json',dict(status='passed',checks=AUDIT,
          original_data_hashes=source_hashes,other_figures_unchanged=len(protected),layout=layout))
    manifest=r.HOME/'output_manifest.csv'
    frame=pd.read_csv(manifest)
    for i,row in frame.iterrows():
        p=Path(row.path)
        if p.is_file() and (p.is_relative_to(OUT) or p.name=='panel_index.csv'):
            frame.loc[i,'sha256']=sha(p)
            if 'bytes' in frame:frame.loc[i,'bytes']=p.stat().st_size
    frame.to_csv(manifest,index=False)
    print(json.dumps(dict(status='passed',layout=layout,checks=AUDIT),indent=2))

if __name__=='__main__':
    main()
