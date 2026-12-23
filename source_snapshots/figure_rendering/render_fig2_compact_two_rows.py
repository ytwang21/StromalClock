#!/usr/bin/env python3
"""Compact Fig2: A (75%) plus D/E above B/C/F; saved results unchanged."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/stromal-fig2-two-rows-mpl')
import inspect
from pathlib import Path
from collections import Counter
import ast
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.text import Text
import render_fig2_three_rows as base
import render_fig2_workflow as flow
from render_fig2_balanced import original_heatmap_namespace
from unified_palette import LINEAGE

r=base.r
OUT=r.F2
W,GAP=22.2,.18
A_W=W*.75
SIDE_W=W-A_W-GAP
COL=6.4
F_W=W-2*COL-2*GAP
LOW_H=11.6
C_SHIFT_LEFT=.25
F_BODY_DOWN=.28
QA=Path('/tmp/fig2_compact_two_rows_review')
QA.mkdir(exist_ok=True)
base.QA=QA
INDEX,AUDIT=base.INDEX,base.AUDIT

def workflow():
    # Regenerate the original complete four-step artwork with slightly larger
    # model labels, wrapping GradientBoosting instead of shrinking its text.
    source=inspect.getsource(flow.make_workflow)
    source=source.replace("'GradientBoosting':'GradientBoosting'", "'GradientBoosting':'Gradient\\nBoosting'")
    source=source.replace("8.1 if model=='GradientBoosting' else 9", "10 if model=='GradientBoosting' else 10.5")
    ns=dict(flow.__dict__)
    exec(compile(source,'workflow_larger_model_labels','exec'),ns)
    old_export=r.export_pdf
    try:
        r.export_pdf=base.export_pdf
        stem=ns['make_workflow']()
    finally:
        r.export_pdf=old_export
    with r.fitz.open(stem.with_suffix('.pdf')) as src:
        h=A_W*src[0].rect.height/src[0].rect.width
        out=r.fitz.open()
        page=out.new_page(width=A_W*72,height=h*72)
        page.show_pdf_page(page.rect,src,0)
        base.export_pdf(out,stem)
        out.close()
    base.record(stem,'A',A_W,h)
    AUDIT['A_width_fraction']=A_W/W
    AUDIT['A_model_labels_enlarged_without_removing_models']=True
    return stem,h

def heatmaps():
    ns=original_heatmap_namespace()
    data=pd.read_csv(r.OLD2/'data/Fig2_performance_long.csv')
    result=[]
    for metric,letter in [('R2','B'),('MAE','C')]:
        f=plt.figure(figsize=(COL,LOW_H))
        ns['heatmap'](f,data,metric,letter,1.70,1.92,4.35,LOW_H-3.27)
        for ax in f.axes[:2]:
            for text in ax.texts:
                text.set_fontsize(14 if text.get_text() in LINEAGE else 13.5)
            ax.tick_params(axis='x',labelsize=14)
            ax.tick_params(axis='y',labelsize=14)
        f.axes[2].set_position([1.70/COL,.85/LOW_H,4.35/COL,.12/LOW_H])
        f.axes[2].tick_params(labelsize=13.5)
        for text in f.texts:
            value=text.get_text()
            if value==letter:
                text.set_position((.08/COL,(LOW_H-.08)/LOW_H))
                text.set_fontsize(27)
                text.set_va('top')
            elif value in ['R²','MAE (years)']:
                text.set_position((.58/COL,(LOW_H-.12)/LOW_H))
                text.set_fontsize(17)
                text.set_va('top')
            else:
                text.set_fontsize(13.5)
                x,_=text.get_position()
                text.set_position((x,(.09 if 'K = ' in value else .36)/LOW_H))
        mat=data.pivot(index='model',columns=['lineage','split'],values=metric).reindex(
            index=ns['ORDER'],columns=pd.MultiIndex.from_product([ns['LINEAGES'],ns['SPLITS']])).to_numpy()
        drawn=np.concatenate([ax.images[0].get_array() for ax in f.axes[:2]],axis=1)
        np.testing.assert_array_equal(drawn,mat)
        saved=pd.read_csv(r.OLD2/f'data/Fig2_{metric}_matrix.csv',header=[0,1],index_col=0).reindex(ns['ORDER'])
        np.testing.assert_allclose(saved.to_numpy(),mat,atol=1e-12,rtol=0)
        stem=OUT/f'panels/Fig2{letter}_{metric}_heatmap'
        base.save(f,letter,stem)
        AUDIT[letter+'_all_84_values_match_original']=True
        result.append(stem)
    return result

def scatters(top_h):
    h=(top_h-GAP)/2
    tree=ast.parse((r.OLD2/'make_fig2.py').read_text())
    ns=dict(np=np,plt=plt,LINEAGE_COLORS=LINEAGE)
    funcs=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ['axes','text','final_fit_scatter']]
    exec(compile(ast.Module(body=funcs,type_ignores=[]),'saved_scatter_helpers','exec'),ns)
    points=pd.read_csv(r.OLD2/'data/Fig2_scatter_predictions.csv')
    metrics=pd.read_csv(r.OLD2/'data/Fig2_scatter_metrics.csv')
    result=[]
    for lineage,letter,tag in [('Fibroblast','D','Fibro'),('Endothelial','E','Endo')]:
        f=plt.figure(figsize=(SIDE_W,h))
        ns['final_fit_scatter'](f,points,metrics,lineage,letter,.93,.94,SIDE_W-1.21)
        ax=f.axes[0]
        ax.xaxis.label.set_fontsize(14.5)
        ax.yaxis.label.set_fontsize(14.5)
        ax.tick_params(labelsize=13)
        for text in ax.texts:
            text.set_fontsize(13.5)
        for text in ax.get_legend().get_texts():
            text.set_fontsize(11.5)
        for text in f.texts:
            if text.get_text()==letter:
                text.set_position((.06/SIDE_W,.973))
                text.set_fontsize(27)
                text.set_va('top')
            elif text.get_text()==lineage:
                text.set_position((.56/SIDE_W,.97))
                text.set_fontsize(17)
                text.set_va('top')
                text.set_color(LINEAGE[lineage])
        q=points[points.lineage.eq(lineage)]
        n=int(((q.Age>=0)&(q.prediction>=0)).sum())
        assert len(ax.collections[0].get_offsets())==n
        AUDIT[letter+'_saved_scatter_points_preserved']=n
        stem=OUT/f'panels/Fig2{letter}_{tag}_squareplot'
        base.save(f,letter,stem)
        result.append(stem)
    return result,h

def benchmark():
    source=r.OLD2/'benchmark/build_external_benchmark.py'
    nodes=[]
    for node in ast.parse(source.read_text()).body:
        if isinstance(node,ast.FunctionDef) and node.name in ['lighten','model_name','benchmark_plot']:
            if node.name=='benchmark_plot':
                node.body=node.body[:-2]+[ast.Return(value=ast.Name(id='fig',ctx=ast.Load()))]
            nodes.append(node)
    # Give numeric values sufficient room beside their existing visual encodings.
    code=ast.unparse(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])))
    code=code.replace('method_w, overall_w = (2.08, 0.62)', 'method_w, overall_w = (2.05, 0.55)')
    code=code.replace('widths = [0.42, 0.74, 0.69, 0.68, 0.69]', 'widths = [0.40, 0.68, 0.62, 0.66, 0.62]')
    code=code.replace('number_x = x + 0.14', 'number_x = x + 0.08')
    code=code.replace('number_x = x + 0.22', 'number_x = x + 0.14')
    code=code.replace('s=8 + 42 * norm', 's=5 + 18 * norm')
    code=code.replace('ax.scatter(x + 0.1,', 'ax.scatter(x + 0.065,')
    code=code.replace('0.012 + 0.07 * norm', '0.009 + 0.035 * norm')
    ns=dict(np=np,plt=plt,mpl=base.matplotlib,Rectangle=base.Rectangle,PAPER='JungClock',
            ROOTS=['Fibroblast','Endothelial'],METRICS=['R2','MAE','PCC','MAD'])
    exec(compile(code,str(source),'exec'),ns)
    table=pd.read_csv(r.OLD2/'benchmark/benchmark.csv')
    f=ns['benchmark_plot'](table,None,base.DPI)
    f.set_size_inches(F_W,LOW_H)
    # Retain the table row height; add space below the panel letter.
    data_h=LOW_H-3.27
    data_scale=data_h/(.55*len(table))
    total_h=.12+.48+.40+len(table)*.55+.15
    bottom=1.92-.15*data_scale-F_BODY_DOWN
    f.axes[0].set_position([.015,bottom/LOW_H,.97,total_h*data_scale/LOW_H])
    for text in f.findobj(match=Text):
        value=text.get_text()
        if value in ['Methods','Fibroblast','Endothelial']:
            size=15
        elif value=='Overall':
            size=10.5
        elif value=='Rank':
            size=11.5
        elif text.get_fontsize()==10.5 and value not in ['R²','MAE','PCC','MAD']:
            size=12.5
        else:
            size=12
        text.set_fontsize(size)
    f.text(.005,.995,'F',fontsize=27,fontweight='bold',va='top')
    stem=OUT/'panels/Fig2F_external_benchmark'
    base.save(f,'F',stem)
    AUDIT['F_full_original_benchmark_preserved']=True
    return stem

def compose(a,ah,b,c,d,e,dh,f):
    y=ah+GAP
    H=y+LOW_H
    placements=[(a,0,0,A_W,ah),(d,A_W+GAP,0,SIDE_W,dh),
                (e,A_W+GAP,dh+GAP,SIDE_W,dh),
                (b,0,y,COL,LOW_H),(c,COL+GAP-C_SHIFT_LEFT,y,COL,LOW_H),
                (f,2*(COL+GAP),y,F_W,LOW_H)]
    doc=r.fitz.open()
    page=doc.new_page(width=W*72,height=H*72)
    boxes=[]
    for stem,x,yy,w,h in placements:
        rect=r.fitz.Rect(x*72,yy*72,(x+w)*72,(yy+h)*72)
        with r.fitz.open(stem.with_suffix('.pdf')) as src:
            assert abs(src[0].rect.width/72-w)<1e-4
            assert abs(src[0].rect.height/72-h)<1e-4
            page.show_pdf_page(rect,src,0)
        boxes.append(dict(panel_file=str(stem),box_pt=list(rect)))
    stem=OUT/'Fig2_StromalClock_ModelPerformance'
    base.export_pdf(doc,stem)
    doc.close()
    with r.fitz.open(stem.with_suffix('.pdf')) as saved:
        saved[0].get_pixmap(matrix=r.fitz.Matrix(2000/saved[0].rect.width,2000/saved[0].rect.width),alpha=False).save(QA/'Fig2_preview.png')
    layout=dict(width_inches=W,height_inches=H,height_width_ratio=H/W,
                rows=['A (75%) [D above E]','B C F'],panels=boxes,
                A_width_fraction=A_W/W,
                C_left_shift_inches=C_SHIFT_LEFT,F_body_down_shift_inches=F_BODY_DOWN,
                composition_scale='Native-size panels, 1:1; no aspect-ratio distortion',
                body_font_points='Main labels/numbers 12–15, scatter legend 11.5, headings 15–18, panel letters approximately 27')
    r.dump(stem.with_name(stem.name+'_layout.json'),layout)
    return layout

def main():
    r.setup()
    protected={str(p):base.sha(p) for folder in r.OUT.iterdir() if folder.is_dir() and folder!=OUT
               for p in folder.rglob('*') if p.is_file()}
    data_files=list((r.OLD2/'data').glob('*'))+[r.OLD2/'benchmark/benchmark.csv']
    inputs={str(p):base.sha(p) for p in data_files if p.is_file()}
    old={}
    for code in 'ABCDEF':
        with r.fitz.open(next((OUT/'panels').glob('Fig2'+code+'_*.pdf'))) as doc:
            old[code]=Counter(doc[0].get_text().split())
    with r.fitz.open(r.OLD2/'benchmark/benchmark_external_validation_compact.pdf') as doc:
        old['F']=Counter(doc[0].get_text().split())+Counter(['F'])
    a,ah=workflow()
    b,c=heatmaps()
    (d,e),dh=scatters(ah)
    f=benchmark()
    layout=compose(a,ah,b,c,d,e,dh,f)
    for code in 'ADEF':
        with r.fitz.open(next((OUT/'panels').glob('Fig2'+code+'_*.pdf'))) as doc:
            current=Counter(doc[0].get_text().split())
        if code=='A':
            # Only the displayed wrapping of this model name changed.
            if 'GradientBoosting' in old[code]:
                old[code]['GradientBoosting']-=1
                old[code]['Gradient']+=1
                old[code]['Boosting']+=1
            old[code]=+old[code]
        assert current==old[code],('Panel content changed',code,current-old[code],old[code]-current)
    assert all(base.sha(p)==v for p,v in inputs.items())
    assert all(base.sha(p)==v for p,v in protected.items())
    for row in INDEX:
        row['description']='Compact two-row layout; coordinated typography; all saved results preserved'
    pd.DataFrame(INDEX).to_csv(OUT/'panel_index.csv',index=False)
    idx=pd.read_csv(r.HOME/'panel_index.csv')
    pd.concat([idx[~idx.panel.str.startswith('Fig2')],pd.DataFrame(INDEX)],ignore_index=True).to_csv(r.HOME/'panel_index.csv',index=False)
    note=('\n\nCurrent layout: two rows. A occupies exactly 75%% of the canvas width, with D above E in the right column. '
          'B/C/F occupy the second row at widths %.2f/%.2f/%.2f inches. Canvas %.2f × %.2f inches. '
          'C shifts left by %.2f inches; the F table body shifts down by %.2f inches below its letter. Fonts are coordinated at native composition size. '
          'All panels and all original values, color scales, observations and statistical results are retained. '
          'Rebuild: code/render_fig2_compact_two_rows.py.\n')%(COL,COL,F_W,W,layout['height_inches'],C_SHIFT_LEFT,F_BODY_DOWN)
    for name in ['README.md','figure_caption.md','Fig2_legend_and_methods.md']:
        p=OUT/name
        if p.exists():p.write_text(p.read_text().split('\n\nCurrent layout:')[0]+note)
    r.dump(OUT/'layout_typography_validation.json',dict(status='passed',checks=AUDIT,layout=layout,
          original_data_hashes=inputs,other_figures_unchanged=len(protected)))
    manifest=r.HOME/'output_manifest.csv'
    frame=pd.read_csv(manifest)
    for i,row in frame.iterrows():
        p=Path(row.path)
        if p.is_file() and (p.is_relative_to(OUT) or p.name=='panel_index.csv'):
            frame.loc[i,'sha256']=base.sha(p)
            if 'bytes' in frame:frame.loc[i,'bytes']=p.stat().st_size
    frame.to_csv(manifest,index=False)
    print(json.dumps(dict(status='passed',layout=layout,checks=AUDIT),indent=2))

def spacing_only():
    """Recompose C and redraw F without touching A–E plot files or source data."""
    r.setup()
    audit_path=OUT/'layout_typography_validation.json'
    report=json.loads(audit_path.read_text())
    AUDIT.update(report['checks'])
    layout_path=OUT/'Fig2_StromalClock_ModelPerformance_layout.json'
    previous=json.loads(layout_path.read_text())
    parts={Path(p['panel_file']).name[4]:p for p in previous['panels']}
    protected={str(p):base.sha(p) for p in (OUT/'panels').glob('*')
               if p.suffix in ['.pdf','.png'] and not p.name.startswith('Fig2F_')}
    main_stem=OUT/'Fig2_StromalClock_ModelPerformance'
    with r.fitz.open(main_stem.with_suffix('.pdf')) as doc:
        before=Counter(doc[0].get_text().split())
    with r.fitz.open(OUT/'panels/Fig2F_external_benchmark.pdf') as doc:
        f_before=Counter(doc[0].get_text().split())
    f=benchmark()
    def stem(letter):return Path(parts[letter]['panel_file'])
    ah=(parts['A']['box_pt'][3]-parts['A']['box_pt'][1])/72
    dh=(parts['D']['box_pt'][3]-parts['D']['box_pt'][1])/72
    layout=compose(stem('A'),ah,stem('B'),stem('C'),stem('D'),stem('E'),dh,f)
    with r.fitz.open(main_stem.with_suffix('.pdf')) as doc:
        assert Counter(doc[0].get_text().split())==before
    with r.fitz.open(f.with_suffix('.pdf')) as doc:
        assert Counter(doc[0].get_text().split())==f_before
    assert all(base.sha(p)==v for p,v in protected.items())
    assert all(base.sha(p)==v for p,v in report['original_data_hashes'].items())
    AUDIT['spacing_only_all_scientific_text_preserved']=True
    AUDIT['A_to_E_plot_files_unchanged']=len(protected)
    report.update(layout=layout,checks=AUDIT,status='passed')
    r.dump(audit_path,report)
    for name in ['README.md','figure_caption.md','Fig2_legend_and_methods.md']:
        p=OUT/name
        if p.exists():
            text=p.read_text().replace('The benchmark and heatmap data rows align; fonts are coordinated at native composition size.',
                'C shifts left by 0.25 inches; the F table body shifts down by 0.28 inches below its letter. Fonts are coordinated at native composition size.')
            p.write_text(text)
    p=OUT/'panel_index.csv'
    idx=pd.read_csv(p)
    idx.loc[idx.panel.eq('Fig2F'),'description']='F table shifted down 0.28 inches; original dimensions, data and typography retained'
    idx.to_csv(p,index=False)
    p=r.HOME/'output_manifest.csv'
    idx=pd.read_csv(p)
    for i,row in idx.iterrows():
        local=Path(row.path)
        if local.is_file() and local.is_relative_to(OUT):
            idx.loc[i,'sha256']=base.sha(local)
            if 'bytes' in idx:idx.loc[i,'bytes']=local.stat().st_size
    idx.to_csv(p,index=False)
    print(json.dumps(dict(status='passed',C_left_shift_inches=C_SHIFT_LEFT,
                        F_body_down_shift_inches=F_BODY_DOWN,canvas_unchanged=True,
                        scientific_content_unchanged=True),indent=2))

if __name__=='__main__':
    import sys
    spacing_only() if '--spacing-only' in sys.argv else main()
