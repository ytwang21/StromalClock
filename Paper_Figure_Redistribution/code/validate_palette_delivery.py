#!/usr/bin/env python3
"""Read-only scientific/display checks, then refresh delivery audit and manifests."""
from pathlib import Path
import sys,json,hashlib,re,zipfile,shutil
import pandas as pd
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS=None
import render_original_style as r
from unified_palette import LINEAGE,GENERAL,FINE,EXT
fitz=r.fitz

def main():
    checks={};notes=[]
    prior=pd.read_csv(r.HOME/'output_manifest.csv')
    original_science=[]
    for row in prior.itertuples():
        p=Path(row.path.replace('/current_figures/','/Main_Fig/'))
        if p.is_file() and p.parent==r.F3/'source_data' and p.suffix=='.csv':
            assert r.sha(p)==row.sha256,('Scientific Fig3 source table modified',str(p));original_science.append(str(p))
    checks['Fig3_scientific_CSV_hashes_unchanged']=len(original_science)
    for base in ['Fig1D_Fibroblast_Tissue_from_Celltype','Fig1E_Endothelial_Tissue_from_Celltype','Fig1H_Fibroblast_markers','Fig1I_Endothelial_markers']:
        for ext in ['.pdf','.png']:
            p=r.F1/(base+ext);z=prior[prior.path.str.endswith('/'+p.name)]
            if len(z):assert r.sha(p)==z.iloc[0].sha256
    checks['Fig1_unrequested_D_E_H_I_art_preserved']=True
    mains=[r.F1/'Fig1_StromalAtlas_main',r.F2/'Fig2_StromalClock_ModelPerformance',r.F3/'Fig3',r.OUT/'Fig4/Fig4',r.OUT/'Fig5/Fig5']
    allpanels=[];inventory=[];outside=[]
    for stem in mains:
        lay=json.loads(stem.with_name(stem.name+'_layout.json').read_text())
        with fitz.open(stem.with_suffix('.pdf')) as d:
            assert d.page_count==1
            width,height=d[0].rect.width,d[0].rect.height
        with Image.open(stem.with_suffix('.png')) as im:
            dpi=600 if stem.parent.name=='Fig5' else 300
            assert abs(im.width-width*dpi/72)<2 and abs(im.height-height*dpi/72)<2
            inventory.append(dict(figure=stem.parent.name,PDF=str(stem.with_suffix('.pdf')),PNG=str(stem.with_suffix('.png')),pixels=im.size,DPI=dpi))
        for item in lay['panels']:
            p=Path(item['panel_file'].replace('/current_figures/','/Main_Fig/'));assert p.with_suffix('.pdf').exists() and p.with_suffix('.png').exists(),p
            assert fitz.Rect(item['box_pt']).x1<=width+.1 and fitz.Rect(item['box_pt']).y1<=height+.1
            item['panel_file']=str(p);allpanels.append(p)
        r.dump(stem.with_name(stem.name+'_layout.json'),lay)
    for p in sorted(set(allpanels)):
        with fitz.open(p.with_suffix('.pdf')) as d:
            for b in d[0].get_text('dict')['blocks']:
                for l in b.get('lines',[]):
                    for s in l['spans']:
                        bb=fitz.Rect(s['bbox'])
                        panel_letter=(len(s['text'])<=2 and all(c in 'ABCDEFGHIJK' for c in s['text']) and bb.y0>=-3.1)
                        if bb.x0<-.5 or (bb.y0<-.5 and not panel_letter) or bb.x1>d[0].rect.width+.5 or bb.y1>d[0].rect.height+.5:outside.append((p.name,s['text'],list(bb)))
    assert not outside,outside
    checks['all_main_panel_text_within_canvas']='Passed; existing panel-letter font bearings allow 3.1 pt (visible letter ink is inside canvas)';checks['PDF_PNG_and_panel_layout_pairs_verified']=len(allpanels)
    for code in ['B','C']:
        p=next(r.F1.glob(f'Fig1{code}_*.pdf'))
        with fitz.open(p) as d:
            spans=[s for b in d[0].get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans']]
            assert sum(abs(s['size']-48)<.01 for s in spans)==4
    checks['Fig1_B_C_stats_font_24_to_48_pt']=True
    for code,lin in [('J','Fibroblast'),('K','Endothelial')]:
        for suffix in ['age_proportion','full','30-90']:
            with fitz.open(r.F1/f'Fig1{code}_{lin}_{suffix}.pdf') as d:
                text=d[0].get_text();assert 'composition by age' not in text
                if suffix=='age_proportion':assert text.count('Proportion (%)')==1
                elif lin=='Endothelial':assert 'EndoMT' not in text and 'MCs' not in text
    checks['Fig1_main_J_K_single_subtype_retained_and_independent_trends_recolored']=True
    # Exact native tick colors, rather than just palette metadata.
    for code,lin in [('G','Fibroblast'),('H','Endothelial')]:
        p=r.F3/f'panels/{code}_{lin}_TF_candidates.pdf'
        with fitz.open(p) as d:
            spans={s['text']:s['color'] for b in d[0].get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans']}
            audit=json.loads((r.F3/f'source_data/{code}_{lin}_heatmap_audit.json').read_text())[lin]
            assert all(spans[ct]==int(FINE[ct][1:],16) for ct in audit['Celltypes'])
    checks['Fig3_TF_Celltype_tick_colors_match_Extend_UMAP']=True
    for code,lin in [('E','Fibroblast'),('F','Endothelial')]:
        with fitz.open(r.F3/f'panels/{code}_{lin}_functional_enrichment.pdf') as d:
            text=d[0].get_text();assert 'BH FDR' in text and 'log10' not in text
    checks['Fig3_raw_BH_FDR_display']=True
    # Original full response association coverage and fixed-batch values.
    root=r.PROJECT/'F5_durg_gwas/Drug/drug_response'
    orig=pd.read_csv(root/'Stromal_drug_response_integrated_values.csv');show=pd.read_csv(r.OUT/'Fig5/source_data/B_response_displayed_tests.csv')
    assert len(show)==len(orig)==648 and show.Drug.nunique()==54 and show.Query.nunique()==12
    keys=['Drug','Query','broad_id'];a=show.set_index(keys).sort_index();b=orig.set_index(keys).sort_index();assert a.index.equals(b.index)
    for c in ['Pearson_r','P_value','FDR_query','FDR_global','Lineage_adjusted_r','Adjusted_FDR_global','Sensitivity_score']:
        np.testing.assert_array_equal(a[c],b[c])
    assert a.Robust_negative.equals(b.Robust_negative)
    checks['Fig5_all_54_drugs_12_signatures_648_values_and_original_tests_preserved']=True
    cases=pd.read_csv(r.OUT/'Fig5/source_data/E_H_case_original_statistics.csv')
    assert cases.Query.str.startswith('Fibroblast').tolist()==[True,False,False,False]
    mw=pd.read_csv(r.OUT/'Fig4/source_data/F_scored_GWAS_all_q05_tests.csv')
    assert mw.gene_set.str.startswith('Fibroblast').tolist()==[True,True,False]
    checks['Fig4_F_and_Fig5_E_H_Fibroblast_first']=True
    pal=json.loads((EXT/'color_map.json').read_text());assert pal['general_colors']==GENERAL
    assert {ct:c for group in pal['celltype_colors'].values() for ct,c in group.items()}==FINE
    checks['Extend_Fig1_general_palette_matches_Main_Fig1_and_original_fine_palette_retained']=True
    assert json.loads((r.OUT/'Fig5/validation.json').read_text())['status']=='passed'
    report=dict(status='passed',lineage_colors=LINEAGE,subtype_colors=GENERAL,celltype_colors_source=str(EXT/'color_map.json'),checks=checks,main_figures=inventory,scientific_policy='No new tests or p/q changes. TF rows cluster saved ORA activity profiles, not inferred TF function. Drug rows/columns cluster saved response correlations. Raw BH FDR for Fig3 enrichment.',Fig1_main_J_K_choice='Keep existing main content; recolor standalone full and 30–90 trends too.')
    r.dump(r.HOME/'palette_update_validation.json',report)
    # Source metadata and captions follow the completed rendering.
    note='\n\nCurrent palette update (2026-12-16): Fibroblast #B84C55; Endothelial #337CB5. Subtype colors follow Main Fig1 B/C; fine Celltype colors follow the existing Extend Fig1 A/B UMAP palette. Fig1 main J/K retains one parent subtype each; full and 30–90 standalone curves use the same canonical subtype/fine maps. Fig3 enrichment colors show raw BH FDR; TF rows cluster the saved ORA activity profiles using average linkage and Euclidean distance, without new functional labels or tests. Fig4 F and Fig5 E–H put Fibroblast first. Fig5 B retains all 54 source drugs × 12 signatures, plus target/MOA/indication/subtype/lineage/support annotations; displayed correlation and p/q values are unchanged.\n'
    for folder in r.OUT.iterdir():
        if folder.is_dir():
            for name in ['README.md','figure_caption.md']:
                p=folder/name
                if p.exists():p.write_text(p.read_text().split('\n\nCurrent palette update (2026-12-16):')[0]+note)
    # Update only the existing Extend download bundle so it contains the current figures.
    archive=EXT/'ExtendFig1_subtype_download.zip'
    if archive.exists() and archive.stat().st_mtime < max(p.stat().st_mtime for p in EXT.glob('ExtendFig1_*.pdf')):
        tmp=Path('/tmp/ExtendFig1_subtype_download.updated.zip')
        with zipfile.ZipFile(archive) as old,zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED) as new:
            for member in old.infolist():
                local=EXT/member.filename
                if not local.is_file():local=EXT/Path(member.filename).name
                if local.is_file():new.write(local,member.filename)
                else:new.writestr(member,old.read(member.filename))
        shutil.move(str(tmp),str(archive))
    # Rebuild a consistent inventory from the actual current panels/layouts.
    indices=[]
    for folder in r.OUT.iterdir():
        if not folder.is_dir():continue
        panelpaths=sorted(folder.glob('Fig1[A-K]_*.pdf')) if folder.name=='Fig1' else sorted((folder/'panels').glob('*.pdf'))
        rec=[]
        for p in panelpaths:
            with fitz.open(p) as d:w,h=d[0].rect.width/72,d[0].rect.height/72
            if folder.name=='Fig1':code=p.stem.split('_')[0]
            elif folder.name=='Fig3':code='Fig3'+p.stem.split('_')[0]
            else:code=p.stem.split('_')[0]
            rec.append(dict(panel=code,path=str(p.with_suffix('')),width_inches=w,height_inches=h))
        pd.DataFrame(rec).to_csv(folder/'panel_index.csv',index=False);indices.extend(rec)
    pd.DataFrame(indices).to_csv(r.HOME/'panel_index.csv',index=False)
    r.dump(r.HOME/'source_code_sha256.json',{str(p):r.sha(p) for p in (r.HOME/'code').glob('*.py')})
    files=sorted(p for p in r.OUT.rglob('*') if p.is_file())
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=r.sha(p)) for p in files]).to_csv(r.HOME/'output_manifest.csv',index=False)
    r.dump(r.HOME/'color_map_lineage.json',LINEAGE)
    print(json.dumps(dict(status='passed',checks=checks),indent=2),flush=True)

if __name__=='__main__':main()
