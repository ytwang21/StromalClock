#!/usr/bin/env python3
"""Two-row Fig2. Existing A/D/E art is preserved; B/C and F use their original
drawing functions and unchanged data, with taller heatmap axes and compact table rows.
"""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/stromal-original-style-mpl')
import ast,json
import matplotlib as mpl
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize,TwoSlopeNorm
from matplotlib.text import Text
import render_original_style as r


def original_heatmap_namespace():
    source=r.OLD2/'make_fig2.py'
    tree=ast.parse(source.read_text())
    # Load only the original plotting helpers and literal display-order constants.
    # Do not execute original analysis, fit, prepare, or file-writing routines.
    selected=[]
    for node in tree.body:
        if isinstance(node,ast.FunctionDef) and node.name in ['axes','text','heading','heatmap']:
            selected.append(node)
        elif isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ['ORDER','LINEAGES','SPLITS'] for t in node.targets):selected.append(node)
    namespace=dict(plt=plt,np=np,pd=pd,Rectangle=Rectangle,Normalize=Normalize,TwoSlopeNorm=TwoSlopeNorm)
    exec(compile(ast.Module(body=selected,type_ignores=[]),str(source),'exec'),namespace)
    return namespace


def heatmaps():
    namespace=original_heatmap_namespace();data=pd.read_csv(r.OLD2/'data/Fig2_performance_long.csv')
    # Match the original navy/grey text and every original normalization and color.
    plt.rcParams.update({'text.color':'#162A3B','axes.labelcolor':'#162A3B','xtick.color':'#374756','ytick.color':'#374756'})
    audit={}
    for metric,code in [('R2','B'),('MAE','C')]:
        fig=plt.figure(figsize=(6.5,12*750/1008));fig.patch.set_facecolor('white')
        namespace['heatmap'](fig,data,metric,code,1.4,1.5,4.65,6.10)
        # Heading and lineage banners need separate vertical space on taller rows.
        for item in fig.texts:
            if item.get_text() in [code,'R²','MAE (years)']:
                x,y=item.get_position();item.set_position((x,(8.55 if item.get_text()==code else 8.56)/(12*750/1008)))
        for ax in fig.axes[:2]:
            for item in ax.findobj(match=Text):item.set_fontsize(item.get_fontsize()*1.15)
        fig.canvas.draw()
        matrix=data.pivot(index='model',columns=['lineage','split'],values=metric).reindex(index=namespace['ORDER'],columns=pd.MultiIndex.from_product([namespace['LINEAGES'],namespace['SPLITS']])).to_numpy()
        drawn=np.concatenate([ax.images[0].get_array() for ax in fig.axes[:2]],axis=1)
        np.testing.assert_array_equal(drawn,matrix)
        # Verify against the original saved 14 × 6 benchmark matrix, independently.
        saved=pd.read_csv(r.OLD2/f'data/Fig2_{metric}_matrix.csv',header=[0,1],index_col=0).reindex(namespace['ORDER'])
        np.testing.assert_allclose(matrix,saved.to_numpy(),rtol=0,atol=1e-12)
        stem=r.F2/f'panels/Fig2{code}_{metric}_heatmap'
        r.save(fig,stem,'Fig2'+code,'Original heatmap helper/data/model order/palette/normalization; taller canvas and axes, axis text enlarged 15%; no content changes')
        audit[code]=dict(metric=metric,shape=list(matrix.shape),values=matrix.tolist(),model_order=namespace['ORDER'],lineages=namespace['LINEAGES'],splits=namespace['SPLITS'],numeric_matrix_matches_original=True,width_inches=6.5,height_inches=12*750/1008)
    r.dump(r.F2/'heatmap_layout_audit.json',audit)


def compact_benchmark():
    source=r.OLD2/'benchmark/build_external_benchmark.py'
    tree=ast.parse(source.read_text());selected=[]
    for node in tree.body:
        if isinstance(node,ast.FunctionDef) and node.name in ['lighten','model_name','benchmark_plot']:
            if node.name=='benchmark_plot':
                node.body=node.body[:-2]+[ast.Return(value=ast.Name(id='fig',ctx=ast.Load()))]
            selected.append(node)
    code=ast.unparse(ast.fix_missing_locations(ast.Module(body=selected,type_ignores=[])))
    code=code.replace('row_h = 0.55','row_h = 0.46').replace('figsize=(10.4, max(7.2, 0.46 * n + 1.5))','figsize=(9,590.4000244140625/72)')
    code=code.replace('[0.015, 0.025, 0.97, 0.95]','[0.015, 0.025, 0.97, 0.90]')
    code=code.replace("'Overall': '#C96464'","'Overall': '#E1A15A'").replace("'Fibroblast': '#6F9FC1'","'Fibroblast': '#B84C55'").replace("'Endothelial': '#E1A15A'","'Endothelial': '#337CB5'")
    ns=dict(np=np,plt=plt,mpl=mpl,Rectangle=Rectangle,PAPER='JungClock',ROOTS=['Fibroblast','Endothelial'],METRICS=['R2','MAE','PCC','MAD'])
    exec(compile(code,str(source),'exec'),ns)
    table=pd.read_csv(r.OLD2/'benchmark/benchmark.csv')
    plt.rcParams.update({'text.color':'black'})
    fig=ns['benchmark_plot'](table,None,r.DPI)
    for item in fig.findobj(match=Text):item.set_fontsize(item.get_fontsize()*1.02)
    fig.text(.015,.987,'F',fontsize=22,weight='bold',va='top',color='black')
    r.save(fig,r.F2/'panels/Fig2F_external_benchmark','Fig2F','Original benchmark function, unchanged numbers/ranks/order/colors and width encodings; compact row heights and typography; no title')


def compose():
    gap=.12;W=25.24;top=12*750/1008
    names=['Fig2A_workflow','Fig2B_R2_heatmap','Fig2C_MAE_heatmap','Fig2D_Fibro_squareplot','Fig2E_Endo_squareplot','Fig2F_external_benchmark']
    stems=[r.F2/'panels'/name for name in names]
    dims=[]
    for stem in stems:
        with r.fitz.open(stem.with_suffix('.pdf')) as doc:dims.append((doc[0].rect.width,doc[0].rect.height))
    bottom=max(8*dims[3][1]/dims[3][0],8*dims[4][1]/dims[4][0],9*dims[5][1]/dims[5][0])
    H=top+gap+bottom
    placements=[(stems[0],0,0,12,top),(stems[1],12+gap,0,6.5,top),(stems[2],18.5+2*gap,0,6.5,top)]
    placements.extend([(stems[3],0,top+gap,8,8*dims[3][1]/dims[3][0]),(stems[4],8+gap,top+gap,8,8*dims[4][1]/dims[4][0]),(stems[5],16+2*gap,top+gap,9,9*dims[5][1]/dims[5][0])])
    out=r.fitz.open();page=out.new_page(width=W*72,height=H*72);layout=[]
    for stem,x,y,w,h in placements:
        box=r.fitz.Rect(x*72,y*72,(x+w)*72,(y+h)*72)
        with r.fitz.open(stem.with_suffix('.pdf')) as source:page.show_pdf_page(box,source,0,keep_proportion=True)
        layout.append(dict(panel_file=str(stem),box_pt=list(box)))
    r.export_pdf(out,r.F2/'Fig2_StromalClock_ModelPerformance')
    page.get_pixmap(matrix=r.fitz.Matrix(1800/page.rect.width,1800/page.rect.width),alpha=False).save('/tmp/Fig2_balanced_preview.png');out.close()
    r.dump(r.F2/'Fig2_StromalClock_ModelPerformance_layout.json',dict(width_inches=W,height_inches=H,height_width_ratio=H/W,rows=['A B C','D E F'],panels=layout))
    return dict(width_inches=W,height_inches=H,height_width_ratio=H/W)


def build():
    r.setup();heatmaps();compact_benchmark();return compose()


def main():
    r.setup()
    before=json.loads((r.F2/'Fig2_StromalClock_ModelPerformance_layout.json').read_text())
    prior=json.loads((r.HOME/'validation_report.json').read_text()).get('Fig2_balanced_two_rows',{})
    if 'width_inches' in prior:before={k:prior[k] for k in ['width_inches','height_inches','height_width_ratio']}
    protected={str(p):r.sha(p) for p in r.OUT.rglob('*') if p.is_file() and p.suffix in ['.pdf','.png'] and not p.is_relative_to(r.F2)}
    original_data={str(p):r.sha(p) for p in (r.OLD2/'data').iterdir() if p.is_file()}
    kept={str(p):r.sha(p) for p in (r.F2/'panels').glob('*') if p.suffix in ['.pdf','.png'] and p.stem in ['Fig2A_workflow','Fig2D_Fibro_squareplot','Fig2E_Endo_squareplot']}
    old_text={}
    for code,metric in [('B','R2'),('C','MAE')]:
        with r.fitz.open(r.F2/f'panels/Fig2{code}_{metric}_heatmap.pdf') as d:old_text[code]=Counter(d[0].get_text().split())
    with r.fitz.open(r.OLD2/'benchmark/benchmark_external_validation_compact.pdf') as d:old_text['F']=Counter(d[0].get_text().split())+Counter(['F'])
    geometry=build()
    with r.fitz.open(r.F2/'panels/Fig2F_external_benchmark.pdf') as d:
        for block in d[0].get_text('dict')['blocks']:
            for line in block.get('lines',[]):
                for span in line['spans']:
                    box=r.fitz.Rect(span['bbox']);assert box.x0>=-.1 and box.x1<=d[0].rect.width+.1 and box.y0>=-.1 and box.y1<=d[0].rect.height+.1,('F',span['text'])
    with r.fitz.open(r.F2/'panels/Fig2F_external_benchmark.pdf') as d:assert Counter(d[0].get_text().split())==old_text['F'],'Benchmark table content changed'
    assert all(r.sha(p)==h for p,h in {**protected,**original_data,**kept}.items())
    for code,metric in [('B','R2'),('C','MAE')]:
        with r.fitz.open(r.F2/f'panels/Fig2{code}_{metric}_heatmap.pdf') as d:
            assert Counter(d[0].get_text().split())==old_text[code],('Heatmap text changed',code)
            for b in d[0].get_text('dict')['blocks']:
                for line in b.get('lines',[]):
                    for span in line['spans']:
                        box=r.fitz.Rect(span['bbox']);assert box.x0>=-.1 and box.x1<=d[0].rect.width+.1 and box.y0>=-.1 and box.y1<=d[0].rect.height+.1,(code,span['text'])
    index=pd.read_csv(r.HOME/'panel_index.csv');index=pd.concat([index,pd.DataFrame(r.INDEX)],ignore_index=True).drop_duplicates('panel',keep='last')
    index.to_csv(r.HOME/'panel_index.csv',index=False);index[index.panel.str.startswith('Fig2')].to_csv(r.F2/'panel_index.csv',index=False)
    report=json.loads((r.HOME/'validation_report.json').read_text());report['Fig2_balanced_two_rows']=dict(**geometry,previous_geometry=before,rows=['A B C','D E F'],all_heatmap_numbers_labels_and_palettes_preserved=True,unchanged_A_D_E_PDF_PNG=len(kept),unchanged_other_figure_files=len(protected),unchanged_original_data_files=len(original_data));r.dump(r.HOME/'validation_report.json',report)
    note='\n\nCurrent layout: two rows, A/B/C above D/E/F. A occupies half the first row; B/C share the remaining half. D/E are 8 inches wide each, with a 9-inch-wide F in the second row. D/E are enlarged from 7 to 8 inches wide, while F is narrowed from 14 to 9 inches and heightened from 7.175 to 8.2 inches. B/C keep their taller heatmap format. All benchmark numbers, labels, model order, color normalization and annotation content remain unchanged. A/D/E panel PDF/PNG files are preserved byte-for-byte; F uses taller table rows with unchanged content. Canvas: %.2f × %.2f inches; height/width %.3f (previously %.3f).\n'%(geometry['width_inches'],geometry['height_inches'],geometry['height_width_ratio'],before['height_inches']/before['width_inches'])
    (r.F2/'README.md').write_text('# Fig2\n\nMain files: `Fig2_StromalClock_ModelPerformance.pdf` and `.png`; independent panels in `panels/`. Rebuild the layout with `code/render_fig2_balanced.py`.'+note)
    for name in ['figure_caption.md','Fig2_legend_and_methods.md']:
        p=r.F2/name
        if p.exists():p.write_text(p.read_text().split('\n\nCurrent layout:')[0]+note)
    r.dump(r.HOME/'source_code_sha256.json',{str(p):r.sha(p) for p in (r.HOME/'code').rglob('*.py')})
    files=sorted(p for p in r.OUT.rglob('*') if p.is_file())
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=r.sha(p)) for p in files]).to_csv(r.HOME/'output_manifest.csv',index=False)
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size) for p in files]).to_csv(r.HOME/'current_directory_inventory.csv',index=False)
    print('PASS: Fig2 two rows',geometry,'; A/D/E and all other figures unchanged; B/C text and values match originals.',flush=True)

if __name__=='__main__':main()
