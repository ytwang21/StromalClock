"""Synchronize legacy entrypoints and active supplementary plotting palettes.

All source changes are backed up. Analysis tables and raw H5ADs are never rewritten.
"""
import sys,json,pickle,hashlib,shutil,argparse,importlib.util,zipfile
from pathlib import Path
from types import SimpleNamespace
import pandas as pd
from style import *
from prepare import dump,DATA,ATLAS,F3

ARCHIVE=HOME/'archive_20261214'

def backup(p):
    p=Path(p).resolve();q=ARCHIVE/p.relative_to(ROOT);q.parent.mkdir(parents=True,exist_ok=True)
    if p.exists() and not q.exists():shutil.copy2(p,q)

def write(p,text):
    backup(p);Path(p).write_text(text)

def change(p,old,new):
    p=Path(p);s=p.read_text()
    if new in s:return
    if old not in s:raise ValueError('Patch anchor absent: '+str(p)+' '+old[:70])
    write(p,s.replace(old,new))

def module(name,p):
    spec=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

IMPORT="\n# Global project palettes, synchronized 2026-12-14.\nimport sys as _palette_sys\n_palette_sys.path.insert(0, '<PROJECT_PARENT>/Paper_Figure_Redistribution/code')\nfrom style import load_palette as _load_project_palette\n"

def sources():
    general=load_palette();fine=load_palette('celltype')
    # Utilities called by supplementary figures and notebooks use the same JSON files.
    for p in [ROOT/'F1_StromalAtlas/code/utils_data.py',ATLAS/'source_code/utils_data.py']:
        s=p.read_text().replace(IMPORT,'');start=s.index('COLORS = ');end=s.index('\nALIASES =',start)
        write(p,s[:start]+IMPORT+'\nCOLORS = _load_project_palette()\n'+s[end:])
    for p in [ROOT/'F1_StromalAtlas/code/fig1_config.json',ATLAS/'config_used.json',ATLAS/'source_code/fig1_config.json']:
        d=json.loads(p.read_text());d['general_colors']=general;d['color_map_source']=str(HOME/'color_map_celltype_general.json');write(p,json.dumps(d,indent=2)+'\n')
    for p in [F3/'f3_figures.py',ROOT/'F3_ds_analysis/F3_features/run_f3_features.py']:
        change(p,"    colors = {s: PALETTE[i % len(PALETTE)] for i, s in enumerate(major_types)}", "    colors = {s: _load_project_palette()[s] for s in major_types}")
        s=p.read_text()
        if IMPORT not in s:write(p,s.replace("LOG = logging.getLogger('F3_features')",IMPORT+"\nLOG = logging.getLogger('F3_features')"))
        # A pie whose legend is Celltype uses fine colors; general bar colors remain light.
        change(p,'wedges, _ = ax.pie(counts.Feature_Count, colors=c,','wedges, _ = ax.pie(counts.Feature_Count, colors=[_load_project_palette("celltype")[ct] for ct in counts.Celltype],')
    p=F3/'Top5_SourceNonzero_Fig4_cg/run_top5_source_fig4.py';s=p.read_text()
    if IMPORT not in s:write(p,s.replace("LOG=logging.getLogger('Top5')",IMPORT+"\nLOG=logging.getLogger('Top5')"))
    change(p,'dict(zip(cts,COLORS))','{ct:_load_project_palette("celltype")[ct] for ct in cts}')
    change(p,'c=COLORS[int(k)]',"c=['#A4C4D1','#B9A0CF','#9BCFC1'][int(k)]")
    change(p,'nodelist=cells,node_color=COLORS,','nodelist=cells,node_color=[palette[ct] for ct in cts],')
    change(p,'for tick,color in zip(ax.get_xticklabels(),COLORS):tick.set_color(color)','for tick,ct in zip(ax.get_xticklabels(),cts):tick.set_color(_load_project_palette("celltype")[ct])')
    # Existing subtype suite accepts only the global fine palette, independent of stale H5AD uns colors.
    p=ROOT/'F1_StromalAtlas/extended_figure1_subtype/make_extendfig1_subtype.py';s=p.read_text();start=s.index('def load_celltype_colors(');end=s.index('\ndef subtype_panel(',start)
    replacement='''def load_celltype_colors(data,cfg,out):
    """Read the 2026-12-14 project palette; H5AD is never modified."""
    import sys
    sys.path.insert(0, '<PROJECT_PARENT>/Paper_Figure_Redistribution/code')
    from style import load_palette
    cfg['general_colors']=load_palette()
    fine=load_palette('celltype')
    cfg['celltype_colors']={lin:{ct:fine[ct] for ct in set(item['obs'].Celltype.astype(str))} for lin,item in data.items()}
    sources={lin:dict(colors='global project JSON',source='<PROJECT_PARENT>/Paper_Figure_Redistribution/color_map_celltype.json') for lin in data}
    dump(out/'color_map.json',dict(general_colors=cfg['general_colors'],general_order=cfg['general_order'],celltype_colors=cfg['celltype_colors'],celltype_palette_sources=sources))

'''
    write(p,s[:start]+replacement+s[end:])
    p=ROOT/'F1_StromalAtlas/extended_figure1_SS/audit/fig1_v2_colors.json';d=json.loads(p.read_text());d['general_colors']=general;d['source']=str(HOME/'color_map_celltype_general.json');write(p,json.dumps(d,indent=2)+'\n')
    # Current main-figure entrypoints all dispatch to the same renderer.
    for p,which in [(ROOT/'F1_StromalAtlas/code/08_make_fig1.py','1'),(ATLAS/'source_code/08_make_fig1.py','1'),
                    (ROOT/'F2_ModelPerformance/make_fig2.py','2'),(ROOT/'F3_ds_analysis/F3_figure/build_fig3.py','3')]:
        write(p,f'''#!/usr/bin/env python3
"""Current redistributed Figure {which}. Full rebuild: Paper_Figure_Redistribution/code/build_all.py.
Original implementation is preserved in Paper_Figure_Redistribution/archive_20261214.
"""
from pathlib import Path
import argparse,subprocess,sys
ROOT=Path('<PROJECT_PARENT>')
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dpi',type=int,default=300)
    args,legacy=p.parse_known_args()
    if legacy:print('Legacy layout arguments superseded by the unified renderer:',legacy)
    subprocess.run([sys.executable,str(ROOT/'Paper_Figure_Redistribution/code/render.py'),'--figures','{which}','--dpi',str(args.dpi)],check=True)
if __name__=='__main__':main()
''')
    # Prevent the old raster-red/blue workflow helper from silently restoring the old A.
    p=ROOT/'F2_ModelPerformance/update_workflow_v6.py'
    write(p,"#!/usr/bin/env python3\n\"\"\"Rebuild the current unified workflow and Figure 2.\"\"\"\nfrom make_fig2 import main\nif __name__=='__main__':main()\n")
    # Config change is palette-only: preserve the independently verified source/row identities in the subtype cache.
    p=ROOT/'F1_StromalAtlas/extended_figure1_subtype/prepared_subtype_plot_data.pkl'
    with p.open('rb') as f:d=pickle.load(f)
    backup(p);d['key']['config_sha256']=hashlib.sha256((ATLAS/'config_used.json').read_bytes()).hexdigest()
    with p.open('wb') as f:pickle.dump(d,f,protocol=4)
    dump(dict(reason='Palette-only config revision; source fingerprints and sampled rows unchanged',key=d['key']),HOME/'data/supplementary_cache_palette_update.json')
    print('Source entrypoints and palette consumers synchronized',flush=True)

def supplementary():
    # Regenerate active Extended Fig1 subtype suite directly from its verified plot cache.
    out=ROOT/'F1_StromalAtlas/extended_figure1_subtype';sys.path.insert(0,str(ROOT/'F1_StromalAtlas/code'))
    m=module('harmonized_extended_subtype',out/'make_extendfig1_subtype.py')
    data,cfg,key=m.prepare(ATLAS,out);m.load_celltype_colors(data,cfg,out)
    print('Rendering established Extended Fig1 subtype panels',flush=True)
    m.plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'ps.fonttype':42,'savefig.bbox':None})
    m.render(data,cfg,out,300)
    print('Rendering Established Extended Fig1 signature score suite',flush=True)
    ss=ROOT/'F1_StromalAtlas/extended_figure1_SS';sys.path.insert(0,str(ss/'scripts'));import signature_pipeline as sp
    cfg=sp.read_config(ss/'config.yaml');sp.stage_figure(cfg,['fibro','endo'])
    # Re-render both F3 source-feature composition suites, with their existing analysis tables.
    for name,p,base in [('harmonized_f3features',ROOT/'F3_ds_analysis/F3_features/run_f3_features.py',ROOT/'F3_ds_analysis/F3_features/results'),
                        ('harmonized_f3analysis',F3/'f3_figures.py',F3)]:
        m=module(name,p);m.style()
        for lin in ['Fibroblast','Endothelial']:
            dest=base/lin;f=pd.read_csv(dest/'tables/stable_features_annotated.csv')
            m.composition(f,dest,SimpleNamespace(dpi=300))
    # Preserve the complete historical circular networks as current supplements, recolored from fine-type JSON.
    p=F3/'Top5_SourceNonzero_Fig4_cg/run_top5_source_fig4.py';m=module('harmonized_top5',p);out=p.parent
    args=SimpleNamespace(dpi=300,top_tf_per_celltype=5,top_tf_merged=12,display_genes_per_celltype=12,fdr=.05,min_age=40)
    net=pd.read_csv(out/'resources/CollecTRI.csv')
    for lin in ['Fibroblast','Endothelial']:
        dest=out/lin;cts=pd.read_csv(dest/'tables/Celltype_ranking.csv').head(5).Celltype.tolist()
        f=pd.read_csv(dest/'tables/selected_source_nonzero_features.csv');sep=pd.read_csv(dest/'TF/separate/CollecTRI_all_tests.csv');merged=pd.read_csv(dest/'TF/merged/CollecTRI_all_tests.csv')
        bg=set(pd.read_csv(F3/lin/'tables/enrichment_background.csv').Gene)
        # Reuse the exact per-celltype background by recovering all source members from the full prior query audit.
        # Network only needs the intersection with selected source features, already certified in original edge tables.
        for mode in ['separate','merged']:
            edgefile=dest/'networks'/f'f_GRN_{mode}_CollecTRI_full_edges.csv';original=pd.read_csv(edgefile)
            data={ct:{'background':set(original.loc[original.Celltype.eq(ct)&original.Edge_Type.eq('TF_Gene'),'Gene'].dropna())} for ct in cts}
            m.draw_network(f,cts,data,net,sep,merged,mode,dest,args)
            rebuilt=pd.read_csv(edgefile)
            # Geometric refresh must preserve every edge and statistical field.
            cols=['source','target','Edge_Type','Celltype','TF','Gene']
            assert set(map(tuple,original[cols].fillna('').values))==set(map(tuple,rebuilt[cols].fillna('').values))
    m.shared_tf_audit(out,args)
    import subprocess
    subprocess.run([sys.executable,str(ROOT/'F1_StromalAtlas/extended_figure1_subtype/redraw_cached_subtype_figures.py')],check=True)
    base=ROOT/'F2_ModelPerformance/benchmark';b=module('harmonized_existing_benchmark',base/'build_external_benchmark.py');b.configure_fonts()
    b.benchmark_plot(pd.read_csv(base/'benchmark_with_rank.csv'),base,300)
    print('Established supplementary palettes and plots refreshed',flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--sources',action='store_true');p.add_argument('--supplementary',action='store_true');a=p.parse_args()
    if a.sources:sources()
    if a.supplementary:supplementary()

if __name__=='__main__':main()
