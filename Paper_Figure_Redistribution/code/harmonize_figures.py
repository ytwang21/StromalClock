#!/usr/bin/env python3
"""Semantic palette updates preserving source values; overwrite current delivery."""
from pathlib import Path
import json,re,sys,io,ast,gc
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib.pyplot as plt
import render_original_style as r
from unified_palette import LINEAGE,GENERAL,FINE,EXT
fitz=r.fitz

def replace_pdf_colors(path,mapping,dpi=300):
    """Replace PDF RGB paint operators only, retaining text, geometry and images."""
    triples=[(np.array(fitz.sRGB_to_pdf(int(a[1:],16))),fitz.sRGB_to_pdf(int(b[1:],16))) for a,b in mapping.items() if a.lower()!=b.lower()]
    pat=re.compile(rb'(?<![\d.])([0-9]*\.?[0-9]+)\s+([0-9]*\.?[0-9]+)\s+([0-9]*\.?[0-9]+)\s+(rg|RG)\b')
    changes=[0]
    def sub(m):
        vals=np.array([float(m.group(k)) for k in [1,2,3]])
        for old,new in triples:
            if np.max(np.abs(vals-old))<1.1e-5:
                changes[0]+=1;return ('%.8f %.8f %.8f '%new).encode()+m.group(4)
        return m.group(0)
    with fitz.open(path) as doc:
        for x in range(1,doc.xref_length()):
            if doc.xref_is_stream(x):
                # Exclude encoded image bytes; only page/Form content uses RGB operators.
                if doc.xref_get_key(x,'Subtype')[1]=='/Image':continue
                stream=doc.xref_stream(x);new=pat.sub(sub,stream)
                if new!=stream:doc.update_stream(x,new)
        write_doc(doc,path,dpi)
    return changes[0]

def write_doc(doc,path,dpi=300):
    path=Path(path);temp=path.with_name(path.stem+'.rendering.pdf')
    doc.save(temp,garbage=4,deflate=True);temp.replace(path)
    pix=doc[0].get_pixmap(matrix=fitz.Matrix(dpi/72,dpi/72),alpha=False);pix.set_dpi(dpi,dpi);pix.save(path.with_suffix('.png'));del pix;gc.collect()

def external_subtypes():
    palette=json.loads((EXT/'color_map.json').read_text());old=palette['general_colors']
    if all(old[k].lower()==GENERAL[k].lower() for k in GENERAL) and (EXT/'palette_update_validation.json').exists():
        print('Extend Fig1 already uses canonical subtype colors',flush=True);return
    paths=[EXT/'ExtendFig1_subtype_umap_composition.pdf']+sorted(EXT.glob('ExtendFig1_[A-F]_*.pdf'))
    report={p.name:replace_pdf_colors(p,{old[k]:GENERAL[k] for k in GENERAL}) for p in paths}
    palette['general_colors']=GENERAL;palette['lineage_colors']=LINEAGE
    (EXT/'color_map.json').write_text(json.dumps(palette,indent=2)+'\n')
    with fitz.open(paths[0]) as doc:doc[0].get_pixmap(matrix=fitz.Matrix(1400/doc[0].rect.width,1400/doc[0].rect.width),alpha=False).save(EXT/'ExtendFig1_subtype_umap_composition_preview.png')
    r.dump(EXT/'palette_update_validation.json',dict(changed_operators=report,celltype_colors_preserved=True,subtype_colors=GENERAL,lineage_colors=LINEAGE))
    src=EXT/'make_extendfig1_subtype.py';s=src.read_text()
    start=s.index('    import sys\n',s.index('def load_celltype_colors'))
    stop=s.index("    cfg['celltype_colors']",start)
    s=s[:start]+"    import sys\n    sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'Paper_Figure_Redistribution/code'))\n    from unified_palette import GENERAL,FINE\n    cfg['general_colors']=GENERAL.copy()\n    fine=FINE.copy()\n"+s[stop:]
    s=s.replace('<PROJECT_PARENT>/Paper_Figure_Redistribution/color_map_celltype.json',str(r.HOME/'color_map_celltype.json'))
    src.write_text(s)
    print('Extend Fig1 colors updated',report,flush=True)

def fig1_text():
    for path in [r.F1/'Fig1B_Fibroblast_Celltype_general.pdf',r.F1/'Fig1C_Endothelial_Celltype_general.pdf']:
        with fitz.open(path) as doc:
            page=doc[0];found=[]
            for block in page.get_text('dict')['blocks']:
                for line in block.get('lines',[]):
                    for span in line['spans']:
                        if abs(span['size']-24)<.1 and any(span['text'].endswith(v) for v in [' cells',' samples',' suffix Tissue labels',' studies']):found.append(span)
            if any(abs(v['size']-48)<.1 for b in page.get_text('dict')['blocks'] for l in b.get('lines',[]) for v in l['spans']):continue
            assert len(found)==4,[(v['text'],v['size']) for v in found]
            # Make this operation repeatable, rather than doubling on every rebuild.
            if abs(found[0]['size']-24)<.1:
                x=found[0]['origin'][0];top=found[0]['bbox'][1]
                box=fitz.Rect(x-12,top-12,x+540,top+224)
                page.draw_rect(box,color=(.8,.8,.8),fill=(1,1,1),width=1,overlay=True)
                for i,v in enumerate(found):page.insert_text((x,top+43+i*53.76),v['text'],fontname='helv',fontsize=48,color=(0,0,0))
                write_doc(doc,path)
    for path in [r.F1/'Fig1F_tissue_summary.pdf',r.F1/'Fig1G_age_summary.pdf']:
        with fitz.open(path) as doc:
            page=doc[0];found=[]
            for block in page.get_text('dict')['blocks']:
                for line in block.get('lines',[]):
                    for span in line['spans']:
                        if span['text'] in LINEAGE:found.append(span)
            if any(v['color']==int(LINEAGE[v['text']][1:],16) for v in found):continue
            for v in found:page.draw_rect(fitz.Rect(v['bbox']),color=None,fill=(1,1,1),overlay=True)
            for v in found:page.insert_text(v['origin'],v['text'],fontname='helv',fontsize=v['size'],color=fitz.sRGB_to_pdf(int(LINEAGE[v['text']][1:],16)))
            write_doc(doc,path)
    print('Fig1 B/C statistics font 48 pt; F/G lineage headings colored',flush=True)

def fig1():
    r.setup();r.workflow();fig1_text()
    r.trends('fibro','J',FINE);r.trends('endo','K',FINE)
    layout_path=r.F1/'Fig1_StromalAtlas_main_layout.json';layout=json.loads(layout_path.read_text())
    doc=fitz.open();page=doc.new_page(width=layout['width_inches']*72,height=layout['height_inches']*72)
    for item in layout['panels']:
        source=r.F1/Path(item['panel_file']).name;item['panel_file']=str(source)
        with fitz.open(source.with_suffix('.pdf')) as s:page.show_pdf_page(fitz.Rect(item['box_pt']),s,0)
    r.export_pdf(doc,r.F1/'Fig1_StromalAtlas_main');doc.close();r.dump(layout_path,layout)
    import render_full_general_trends as full
    import render_age_30_90_trends as age
    def children(lin):
        a=pd.read_csv(r.DATA/'celltype_annotation.csv');a=a[a.lineage.eq(lin)]
        return {s:sorted(a.loc[a.Celltype_general.eq(s),'Celltype'].unique()) for s in full.STATES[lin]}
    full.prepare=lambda lin:(children(lin),pd.read_csv(r.DATA/f'{lin}_full_hierarchy_trend_summary.csv'))
    audits=json.loads((r.DATA/'atlas_30_90_analysis.json').read_text())['analyses']
    age.prepare=lambda lin:(children(lin),pd.read_csv(r.DATA/f'{lin}_30_90_hierarchy_trend_summary.csv'),pd.read_csv(r.DATA/f'{lin}_30_90_all_trend_tests.csv'),audits[lin])
    for lin,letter in [('fibro','J'),('endo','K')]:full.render(lin,letter);age.render(lin,letter)
    r.dump(r.HOME/'color_map_lineage.json',LINEAGE);r.dump(r.HOME/'color_map_celltype_general.json',GENERAL);r.dump(r.HOME/'color_map_celltype.json',FINE)
    print('Fig1 and independent full/30–90 trends updated from saved statistics',flush=True)


def fig2_art_source():
    """Recolor lineage-only regions of embedded schematic; expression scale stays intact."""
    src=r.OLD2/'data/workflow_original_extracted.png';out=Path('/tmp/Fig2A_lineage_art.pdf')
    with fitz.open() as doc:
        page=doc.new_page(width=1008,height=734.4)
        a=np.array(Image.open(src).convert('RGB').resize((1325,884),Image.Resampling.LANCZOS));height,width=a.shape[:2]
        def region(x0,y0,x1,y1,mode='normal'):
            z=a[y0:y1,x0:x1];rgb=z.astype(float)/255;mx=rgb.max(2);mn=rgb.min(2);sat=mx-mn
            red=(rgb[:,:,0]>rgb[:,:,1]*1.12)&(rgb[:,:,0]>rgb[:,:,2]*1.12)&(sat>.13)
            blue=(rgb[:,:,2]>rgb[:,:,0]*1.12)&(rgb[:,:,2]>rgb[:,:,1]*1.02)&(sat>.13)
            green=(rgb[:,:,1]>rgb[:,:,0]*1.1)&(rgb[:,:,1]>rgb[:,:,2]*1.05)&(sat>.13)
            cyan=(rgb[:,:,2]>rgb[:,:,0]*1.2)&(rgb[:,:,1]>rgb[:,:,0]*1.15)&(sat>.13)
            masks=[(red,LINEAGE['Fibroblast']),(blue,LINEAGE['Endothelial'])]
            if mode=='trends':masks=[(blue|green|cyan,LINEAGE['Fibroblast']),(red,LINEAGE['Endothelial'])]
            elif mode=='umap':masks.append((green,LINEAGE['Fibroblast']))
            for mask,c in masks:
                target=np.array([int(c[i:i+2],16) for i in [1,3,5]])/255
                # Preserve antialiasing / light fills as a mix with white.
                alpha=np.clip(sat/(target.max()-target.min()),0,1)
                new=1-alpha[:,:,None]*(1-target)
                z[mask]=np.round(new[mask]*255).astype('uint8')
        region(740,8,1048,80)
        region(270,145,470,323,'umap')
        region(486,148,715,402)
        region(15,695,286,863,'trends')
        # Lineage labels in the legend were navy/black, rather than hue-coded.
        for (x0,y0,x1,y1),lin in [((825,38,880,57),'Fibroblast'),((984,38,1048,57),'Endothelial'),((489,193,608,207),'Fibroblast'),((413,224,463,238),'Fibroblast'),((489,210,608,345),'Fibroblast'),((619,210,715,402),'Endothelial'),((615,193,715,207),'Endothelial')]:
            z=a[y0:y1,x0:x1];mask=z.min(2)<170;target=np.array([int(LINEAGE[lin][i:i+2],16) for i in [1,3,5]])
            z[mask]=target
        buf=io.BytesIO();Image.fromarray(a).save(buf,format='PNG');doc[0].insert_image(fitz.Rect(21.6,75.72,975.6,712.2),stream=buf.getvalue());doc.save(out,garbage=4,deflate=True)
    return out

def fig2():
    import render_fig2_workflow as flow
    import render_fig2_balanced as balanced
    source=fig2_art_source();p=Path(flow.__file__);s=p.read_text()
    s=s.replace("source=r.OLD2/'panels/Fig2A_workflow.pdf';data=r.OLD2/'data'","source=Path('/tmp/Fig2A_lineage_art.pdf');data=r.OLD2/'data'")
    # Install repeatable recoloring into the workflow renderer, without changing source analysis art.
    s=s.replace("    source=Path('/tmp/Fig2A_lineage_art.pdf');data=r.OLD2/'data'","    from harmonize_figures import fig2_art_source\n    source=fig2_art_source();data=r.OLD2/'data'")
    old="        stem=r.F2/'panels/Fig2A_workflow';r.export_pdf(vector,stem)"
    new="""        # Solid lineage header bars keep the quantitative expression colors unchanged.
        for box,text,color in [(r.fitz.Rect(59,363,241,381),'Fibroblast lineage(Celltype_Gene)',RED),(r.fitz.Rect(243,363,398,381),'Endothelial lineage(Celltype_Gene)',CYAN)]:
            rgb=r.fitz.sRGB_to_pdf(int(color[1:],16));page.draw_rect(box,color=rgb,fill=rgb,width=1)
            fs=8 if text.startswith('Fibro') else 7.5
            tw=r.fitz.get_text_length(text,fontname='helv',fontsize=fs)
            page.insert_text((box.x0+(box.width-tw)/2,box.y0+11.5),text,fontname='helv',fontsize=fs,color=(1,1,1))
        stem=r.F2/'panels/Fig2A_workflow';r.export_pdf(vector,stem)"""
    if 'Solid lineage header bars' not in s:s=s.replace(old,new)
    p.write_text(s)
    import importlib;importlib.reload(flow);r.setup();flow.make_workflow()
    tree=ast.parse((r.OLD2/'make_fig2.py').read_text());nodes=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ['axes','text','final_fit_scatter']]
    code=ast.unparse(ast.Module(body=nodes,type_ignores=[])).replace("color='#2474B5'","color=LINEAGE[lineage]").replace("color='#D55E00'","color='#605475'")
    ns=dict(np=np,plt=plt,LINEAGE=LINEAGE,LINEAGE_COLORS=LINEAGE);exec(compile(code,'original_scatter_helpers','exec'),ns)
    points=pd.read_csv(r.OLD2/'data/Fig2_scatter_predictions.csv');metrics=pd.read_csv(r.OLD2/'data/Fig2_scatter_metrics.csv')
    for lin,letter,tag in [('Fibroblast','D','Fibro'),('Endothelial','E','Endo')]:
        fig=plt.figure(figsize=(8,8.2));ns['final_fit_scatter'](fig,points,metrics,lin,letter,1.4,1.2,6.05)
        for text in fig.texts:
            if text.get_text() in [lin,letter]:
                x,y=text.get_position();text.set_position((x,.98));text.set_va('top')
            if text.get_text()==lin:text.set_color(LINEAGE[lin])
        r.save(fig,r.F2/f'panels/Fig2{letter}_{tag}_squareplot','Fig2'+letter,'Original samples, saved metrics, regression and labels; unified lineage colors; regression purple')
    balanced.heatmaps();balanced.compact_benchmark();balanced.compose()
    print('Fig2 workflow, benchmark and scatter palettes synchronized',flush=True)

def external_response():
    import importlib.util
    root=r.PROJECT/'F5_durg_gwas/Drug/drug_response'
    spec=importlib.util.spec_from_file_location('response_plot',root/'plot_integrated_drug_response.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    stem=root/'Stromal_drug_response_integrated'
    info=pd.read_csv(str(stem)+'_columns.csv');rows=pd.read_csv(str(stem)+'_rows.csv');values=pd.read_csv(str(stem)+'_values.csv')
    matrix=pd.read_csv(str(stem)+'_matrix.csv',index_col=0).loc[rows['name'],info.Query].to_numpy()
    labels=[v['name']+(' | '+str(v.Label_targets) if pd.notna(v.Label_targets) else '') for _,v in rows.iterrows()]
    m.draw(root,info,rows,matrix,values,labels,.1,stem)
    p=Path(str(stem)+'_provenance.json');prov=json.loads(p.read_text());prov.update(Lineage_colors=LINEAGE,Subtype_colors=m.SUBTYPE);r.dump(p,prov)

if __name__=='__main__':
    for task in sys.argv[1:]:globals()[task]()
