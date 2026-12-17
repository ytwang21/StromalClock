#!/usr/bin/env python3
"""Synchronize Fig1 and both Extended Fig1 sets after reviewed annotation writeback.

H5AD inputs remain read-only. Reuse expression caches only after the original
writeback provenance, unchanged-node snapshot, full row/annotation/UMAP alignment
and distributed real-expression probes have all been verified. Recompute score
arrays and aggregates from those verified expression caches, not from old labels.
"""
from pathlib import Path
import os
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'logs/matplotlib_cache'))
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
os.environ.setdefault('OMP_NUM_THREADS','2')
import argparse
import hashlib
import importlib.util
import json
import logging
import subprocess
import sys
import time
import gc
import pickle
import re
import shutil
import zipfile
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
sys.path.insert(0,str(ROOT/'code'))
import utils_data as ud
sys.path.insert(0,str(ROOT/'extended_figure1_SS/scripts'))
import signature_pipeline as ss
SS=ROOT/'extended_figure1_SS'
FIG1=ROOT/'results/fig1_20261103_v2'
SUB=ROOT/'extended_figure1_subtype'
WRITEBACK=ROOT/'CelltypeAnno/h5ad_update_20261121'
REPORT=ROOT/'logs/annotation_figure_refresh_20261121.json'
PYTHON=sys.executable


def load(p):return json.loads(Path(p).read_text())
def dump(p,x):ss.dump(p,x)
def strings(x):return np.asarray(x).astype(str)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def verify_source(cfg,lin):
    c=ss.cache(cfg,lin);path=Path(cfg['inputs'][lin]);fp=ss.fingerprint(path)
    manifest=load(WRITEBACK/'update_manifest.json')
    entry=next(e for e in manifest['entries'] if e['path']==str(path))
    folder=Path(entry['folder']);verified=load(folder/'verification.json')
    assert verified['status']=='PASS' and verified['all_three_fields_match']
    assert verified['cell_ids_and_order_unchanged'] and verified['leiden_unchanged']
    done=load(c/'extraction_complete.json');oldfp=done.get('expression_original_source_fingerprint',done['source_fingerprint'])
    assert oldfp['bytes']==entry['old_size'] and oldfp['mtime_ns']==entry['old_mtime_ns'],'Expression cache is not from the backed-up source'
    old=pd.read_parquet(c/'metadata.parquet')
    plan=pd.read_parquet(folder/'planned_annotations.parquet')
    sys.path.insert(0,str(ROOT/'CelltypeAnno/scripts'))
    import update_h5ad_annotations as wb
    with h5py.File(path,'r') as f:
        assert wb.untouched_snapshot(f)==load(folder/'untouched_before.json'),'Unmodified-node snapshot no longer matches'
        ids=ss.read_elem(f['obs'][f['obs'].attrs['_index']])
        np.testing.assert_array_equal(strings(ids),strings(old.cell_id))
        np.testing.assert_array_equal(strings(ids),strings(plan.cell_id))
        changed={}
        for col in ['Celltype','Celltype_sub','Celltype_general']:
            actual=strings(ss.read_elem(f['obs'][col]));new=strings(plan[col])
            np.testing.assert_array_equal(actual,new)
            changed[col]=int(np.count_nonzero(actual!=strings(plan[col+'_original'])))
            assert np.array_equal(strings(old[col]),new) or np.array_equal(strings(old[col]),strings(plan[col+'_original']))
        # Reuse is permitted only when labels used for expression grouping and
        # all non-target metadata are exactly unchanged for every source row.
        assert changed['Celltype_general']==0
        for col in ['Celltype_general','leiden','sample','GSE','GSM','tissue','Age_group']:
            actual=ss.clean(ss.read_elem(f['obs'][col]))
            np.testing.assert_array_equal(strings(actual),strings(old[col]))
        var=strings(ss.read_elem(f['var'][f['var'].attrs['_index']]))
        np.testing.assert_array_equal(var,np.load(c/'var_names.npy'))
        np.testing.assert_array_equal(f['obsm/X_umap'][:].astype(np.float32),np.load(c/'umap.npy',mmap_mode='r'))
        genes=np.load(c/'marker_genes.npy').tolist();lookup={g:i for i,g in enumerate(var)}
        xcache=np.load(c/'marker_expression.npy',mmap_mode='r')
        bg=np.load(c/'control_bin_means.npy',mmap_mode='r');controls=load(c/'controls.json')
        mainroot=ROOT/'results/runs/meta_full_20261031_232542_2002510'
        mainctr=load(mainroot/lin/'signature_controls.json');mainnames=np.load(mainroot/lin/'signature_names.npy').tolist()
        mainscores=np.load(mainroot/lin/'signature_scores.npy',mmap_mode='r')
        starts=np.unique(np.linspace(0,len(old)-64,32,dtype=int));nprobes=0
        for start in starts:
            stop=int(start)+64;block=ss.csr_rows(f['X'],int(start),stop)
            np.testing.assert_allclose(block[:,[lookup[g] for g in genes]].toarray(),xcache[start:stop],atol=0,rtol=0)
            for b in range(cfg['expression_bins']):
                exact=block[:,[lookup[g] for g in controls['controls_by_bin'][str(b)]]].toarray().mean(1)
                np.testing.assert_allclose(bg[start:stop,b],exact,rtol=2e-6,atol=2e-6)
            for j,state in enumerate(mainnames):
                exact=np.asarray(block[:,[lookup[g] for g in mainctr['markers'][state]]].mean(1)-block[:,[lookup[g] for g in mainctr['controls'][state]]].mean(1)).ravel()
                np.testing.assert_allclose(mainscores[start:stop,j],exact,rtol=1e-5,atol=3e-6)
            nprobes+=stop-int(start)
        del ids,plan,xcache,bg,mainscores,block
    assert ss.fingerprint(path)==fp,'Source changed while being verified'
    logging.info('%s verified: all row IDs, annotations, non-target fields, UMAP, unchanged-node snapshot; %d expression/control probes',lin,nprobes)
    del old;gc.collect()
    return {'lineage':lin,'source_fingerprint':fp,'changed_cells':changed,'n_cells':verified['n_cells'],
            'writeback_verification':str(folder/'verification.json'),'unchanged_nodes_resnapshot_matches':True,
            'expression_probed_cells':nprobes,'full_expression_rescanned':False,
            'cache_reuse_basis':'annotation-only writeback with original fingerprint + unchanged object addresses/attributes/sampled payload + full cell-ID/UMAP/non-target metadata alignment + distributed actual-expression/control probes',
            'expression_original_source_fingerprint':oldfp}


def refresh_cached_aggregates(cfg,lin,proof):
    c=ss.cache(cfg,lin);obs=pd.read_parquet(c/'metadata.parquet');genes=np.load(c/'marker_genes.npy').tolist()
    expected=sorted({g for s in load(c/'score_specs.json') for g in s['genes']})
    assert genes==expected,'Candidate universe changed: full extraction is required'
    x=np.load(c/'marker_expression.npy',mmap_mode='r');units=pd.MultiIndex.from_frame(obs[[cfg['group_column'],'Celltype_general']].astype(str))
    codes,uniques=pd.factorize(units,sort=True);meta=uniques.to_frame(index=False)
    meta.columns=[cfg['group_column'],'Celltype_general'];meta['unit_index']=np.arange(len(meta))
    splits=obs[[cfg['group_column'],'split']].drop_duplicates().set_index(cfg['group_column'])['split'].astype(str).to_dict()
    meta['split']=meta[cfg['group_column']].map(splits);meta.to_parquet(c/'gene_group_units.parquet',index=False)
    sums=np.zeros((len(meta),len(genes)),np.float64);detected=np.zeros_like(sums);counts=np.zeros(len(meta),np.int64)
    for start in range(0,len(obs),65536):
        stop=min(len(obs),start+65536);v=x[start:stop]
        assert np.isfinite(v).all() and np.min(v)>=0
        a=sparse.csr_matrix((np.ones(stop-start),(codes[start:stop],np.arange(stop-start))),shape=(len(meta),stop-start))
        sums+=a@v;detected+=a@(v>0);counts+=np.bincount(codes[start:stop],minlength=len(meta))
    np.savez_compressed(c/'gene_group_aggregates.npz',sums=sums,detected=detected,counts=counts)
    done=load(c/'extraction_complete.json');done['expression_original_source_fingerprint']=proof['expression_original_source_fingerprint']
    done['source_fingerprint']=proof['source_fingerprint'];done['annotation_refresh']=proof
    done['full_scan_predates_annotation_refresh']=True;dump(c/'extraction_complete.json',done)
    logging.info('%s recomputed full-cell GSE×subtype expression aggregates',lin)


def refresh_main_cache(cfg,proofs):
    root=ROOT/'results/runs/meta_full_20261031_232542_2002510';manifest=load(root/'run_manifest.json')
    original_inputs=manifest.get('annotation_refresh_original_inputs',manifest['inputs'])
    for lin in ['fibro','endo']:
        path=Path(cfg['inputs'][lin]);ud.audit(path,lin,manifest['config'],root)
        obs=pd.read_pickle(root/lin/'metadata.pkl');scores=np.load(root/lin/'signature_scores.npy',mmap_mode='r')
        names=np.load(root/lin/'signature_names.npy').tolist();codes=pd.Categorical(obs.general,categories=names).codes
        assert (codes>=0).all();counts=np.bincount(codes,minlength=len(names))
        sums=np.column_stack([np.bincount(codes,weights=scores[:,j],minlength=len(names)) for j in range(len(names))])
        pd.DataFrame(sums/counts[:,None],index=names,columns=names).to_csv(root/lin/'signature_mean.csv')
        old=pd.read_csv(root/lin/'marker_summary.csv');genes=list(dict.fromkeys(old.gene))
        x=np.load(ss.cache(cfg,lin)/'marker_expression.npy',mmap_mode='r');lookup={g:i for i,g in enumerate(np.load(ss.cache(cfg,lin)/'marker_genes.npy').tolist())}
        assert set(genes)<=set(lookup)
        groupmean={};groupdet={}
        for g in genes:
            v=x[:,lookup[g]]
            groupmean[g]=np.bincount(codes,weights=v,minlength=len(names))/counts
            groupdet[g]=np.bincount(codes,weights=v>0,minlength=len(names))/counts
        marker=old.copy()
        for i,row in marker.iterrows():
            j=names.index(row.subtype);marker.loc[i,['mean_expression','fraction_expressing','n_cells']]=[groupmean[row.gene][j],groupdet[row.gene][j],counts[j]]
        np.testing.assert_allclose(marker[['mean_expression','fraction_expressing']],old[['mean_expression','fraction_expressing']],rtol=2e-6,atol=1e-7)
        marker.to_csv(root/lin/'marker_summary.csv',index=False)
        stat=path.stat();manifest['inputs'][lin].update(path=str(path),size=stat.st_size,mtime_ns=stat.st_mtime_ns)
        logging.info('%s refreshed Fig1 full-cell marker and signature summaries',lin)
        del obs,scores,x;gc.collect()
    manifest['annotation_refresh_original_inputs']=original_inputs
    manifest['annotation_refresh']={'date':'2026-11-21','proof_report':str(REPORT),'scope':'Fig1 metadata and marker/signature aggregates; trajectory inputs unchanged'}
    dump(root/'run_manifest.json',manifest)


def prepare():
    cfg=ss.read_config(SS/'config.yaml');proofs={lin:verify_source(cfg,lin) for lin in ['fibro','endo']}
    dump(REPORT,{'status':'verified_sources','date':'2026-11-21','proofs':proofs})
    refresh_main_cache(cfg,proofs)
    ss.stage_audit(cfg,['fibro','endo'])
    for lin in ['fibro','endo']:refresh_cached_aggregates(cfg,lin,proofs[lin])
    dump(REPORT,{'status':'prepared','date':'2026-11-21','proofs':proofs})


def signature():
    cfg=ss.read_config(SS/'config.yaml')
    logging.getLogger().addHandler(logging.FileHandler(SS/'logs/pipeline.log'))
    # All candidate, baseline and chosen figure score arrays are recomputed from
    # verified per-cell expression; every metadata-dependent validation is rerun.
    ss.smoke_tests(cfg)
    for lin in ['fibro','endo']:ss.calculate_candidates(cfg,lin,resume=False)
    ss.stage_validate(cfg,['fibro','endo'])
    import marker_combination_search as ms
    for lin in ['fibro','endo']:ms.prepare(cfg,lin,resume=False)
    ss.stage_figure(cfg,['fibro','endo'])
    for script in ['05_check_deliverables.py','execute_notebook.py']:
        subprocess.run([PYTHON,str(SS/'scripts'/script)],cwd=SS,check=True)
    run=load(SS/'logs/run_complete.json');layout=load(SS/'logs/reference_layout_update.json')
    run.update(annotation_updated_at='2026-11-21',annotation_refresh_provenance=str(REPORT),cluster_concordance=layout['panels'],figure_updated_at=layout['updated_at'],figure_layout=layout['layout'],acceptance_checks_passed=load(SS/'logs/acceptance_checks.json')['n_checks'])
    run['figures']={p.name:{'bytes':p.stat().st_size,'sha256':sha(p)} for p in (SS/'figures/integrated').glob('ExtFig1_SignatureScore_Fibro_Endo.*') if p.suffix in ['.png','.pdf']}
    dump(SS/'logs/run_complete.json',run)
    subprocess.run([PYTHON,str(SS/'scripts/bundle_outputs.py')],cwd=SS,check=True)


def figures():
    subprocess.run([PYTHON,str(ROOT/'code/08_make_fig1.py'),'--refresh'],cwd=ROOT/'code',check=True)
    subprocess.run([PYTHON,str(SUB/'make_extendfig1_subtype.py'),'--refresh'],cwd=SUB,check=True)


def finalize():
    """Verify all three deliveries against the same two actual full Atlas files."""
    from PIL import Image
    from pypdf import PdfReader
    cfg=ss.read_config(SS/'config.yaml');report=load(REPORT)
    with (FIG1/'prepared_plot_data.pkl').open('rb') as f:main=pickle.load(f)['data']
    with (SUB/'prepared_subtype_plot_data.pkl').open('rb') as f:sub=pickle.load(f)['data']
    checks=[];source_counts={}
    signature_text=re.sub(r'\s+','',PdfReader(SS/'figures/integrated/ExtFig1_SignatureScore_Fibro_Endo.pdf').pages[0].extract_text())
    subtype_text=re.sub(r'\s+','',PdfReader(SUB/'ExtendFig1_subtype_umap_composition.pdf').pages[0].extract_text())
    colors=load(SUB/'color_map.json')['celltype_colors'];reference=load(SUB/'fine_palette_reference.json')['celltype_colors']
    for lin in ['fibro','endo']:
        path=Path(cfg['inputs'][lin]);fp=ss.fingerprint(path)
        assert fp==report['proofs'][lin]['source_fingerprint'],'Input changed during rendering'
        obs=pd.read_parquet(ss.cache(cfg,lin)/'metadata.parquet')
        full=pd.read_pickle(ROOT/f'results/runs/meta_full_20261031_232542_2002510/{lin}/metadata.pkl')
        mainrows=np.load(FIG1/f'{lin}_umap_plot_rows.npy')
        subrows=np.load(SUB/f'tables/{lin}_umap_plot_rows.npy')
        with h5py.File(path,'r') as f:
            n=int(f['X'].attrs['shape'][0]);assert n==len(f['obs'][f['obs'].attrs['_index']])==len(obs)==len(full)
            source_counts[lin]=n
            for field,alias in [('Celltype','celltype'),('Celltype_sub','subtype'),('Celltype_general','general')]:
                actual=strings(ss.read_elem(f['obs'][field]))
                np.testing.assert_array_equal(actual,strings(obs[field]))
                np.testing.assert_array_equal(actual,strings(full[alias]))
                np.testing.assert_array_equal(actual[subrows],strings(sub[lin]['obs'][field]))
                if field!='Celltype_sub':np.testing.assert_array_equal(actual[mainrows],strings(main[lin]['obs'][field]))
            assert main[lin]['record']['n_cells']==sub[lin]['record']['n_cells']==n
            assert main[lin]['record']['source']==str(path)
            assert sub[lin]['record']['source']['path']==str(path)
            fine=set(strings(ss.read_elem(f['obs/Celltype'])))
            assert fine==set(colors[lin])
            assert all(re.sub(r'\s+','',s) in subtype_text for s in fine),'A subtype UMAP label is missing or stale in PDF'
        mapping=pd.read_csv(ROOT/f'CelltypeAnno/{lin}/annotation_mapping.tsv',sep='\t')
        assert all(colors[lin][r.new_Celltype]==load(Path('<PROJECT_PARENT>/Paper_Figure_Redistribution/color_map_celltype.json'))[r.new_Celltype] for r in mapping.itertuples())
        plotted=pd.read_csv(SS/f'data/plot_reference_cluster_check_{lin}.csv',dtype={'leiden':str})
        actual=obs.groupby('leiden',observed=True).agg(Celltype=('Celltype','first'),Celltype_general=('Celltype_general','first'),n_cells=('row_id','size'))
        assert set(plotted.leiden)==set(actual.index.astype(str))
        for row in plotted.itertuples():
            a=actual.loc[row.leiden]
            assert row.Celltype==str(a.Celltype) and row.Celltype_general==str(a.Celltype_general) and row.n_cells==a.n_cells
            assert row.panel_title==str(a.Celltype)+'_C'+row.leiden
            assert re.sub(r'\s+','',row.panel_title) in signature_text,'A signature cluster title is stale in PDF'
        for kind in ['tissue','agegroup']:
            table=pd.read_csv(SUB/f'tables/{lin}_{kind}_counts.csv',index_col=0)
            assert table.to_numpy().sum()==n
        checks.append(f'{lin}: exact user-specified full Atlas, n_obs={n}; all 3 fields and displayed cells aligned; full counts, new PDF labels, cluster titles and original colors verified')
        del obs,full;gc.collect()
    assert load(FIG1/'validation_report.json')['status']=='passed'
    assert load(SUB/'validation_report.json')['status']=='passed'
    assert load(SS/'logs/acceptance_checks.json')['passed']
    annotation_info={'date':'2026-11-21','inputs':{k:ss.fingerprint(v) for k,v in cfg['inputs'].items()},'full_atlas_cells':source_counts,
        'display_sampling':'Original figure settings retained; display sample counts are not Atlas totals',
        'style':'Current manuscript category colors use the shared 2026-12-14 project palette; source annotations and coordinates are unchanged',
        'fields':['Celltype','Celltype_sub','Celltype_general'],'checks':checks,'status':'passed',
        'cache_verification_report':str(REPORT),'expression_recomputed_from_verified_marker_cache':True}
    for out in [FIG1,SUB,SS]:dump(out/'annotation_sync_validation.json',annotation_info)
    # Refresh preview images without altering the scientific exports.
    Image.MAX_IMAGE_PIXELS=400_000_000
    previews=[(FIG1/'Fig1_StromalAtlas_main.png',FIG1/'Fig1_StromalAtlas_main_preview.png',(1200,1400)),
              (SUB/'ExtendFig1_subtype_umap_composition.png',SUB/'ExtendFig1_subtype_umap_composition_preview.png',(1400,1600)),
              (SS/'figures/integrated/ExtFig1_SignatureScore_Fibro_Endo.png',SS/'figures/integrated/ExtFig1_SignatureScore_preview.png',(1800,1400)),
              (SS/'figures/integrated/ExtFig1_SignatureScore_Fibro_Endo.png',SS/'figures/integrated/preview.png',(2160,1620))]
    for lin in ['Fibroblast','Endothelial']:
        previews.append((SS/f'figures/panels/ExtFig1_SignatureScore_{lin}.png',SS/f'figures/panels/{lin}_sheet_preview.png',(1400,1680)))
    for src,dst,size in previews:
        with Image.open(src) as im:im.thumbnail(size);im.save(dst)
    # Save current pipeline-stage fingerprints after the explicit, verified refresh.
    provenance={'config':cfg,'inputs':{lin:ss.fingerprint(path) for lin,path in cfg['inputs'].items()},
                'notebooks':{lin:ss.fingerprint(path) for lin,path in cfg['notebooks'].items()},
                'prompt_sha256':sha(cfg['prompt_file'])}
    dump(SS/'logs/config_fingerprint.json',{'digest':hashlib.sha256(json.dumps(provenance,sort_keys=True).encode()).hexdigest(),'provenance':provenance})
    for stage in ['audit','markers','score','validate','figure']:
        dump(SS/f'logs/completed_{stage}_both.json',{'stage':stage,'lineages':['fibro','endo'],'version':ss.VERSION,'seed':cfg['seed'],
            'annotation_refresh_date':'2026-11-21','source_provenance':str(REPORT),
            'score_stage_note':'Verified annotation-only transition; candidates recomputed from original expression cache' if stage=='score' else 'Recomputed on current source annotations'})
    # Keep the synchronization entry point and evidence alongside the Fig1 code.
    shutil.copy2(Path(__file__),FIG1/'source_code'/Path(__file__).name)
    dump(FIG1/'source_code_sha256.json',{p.name:sha(p) for p in (FIG1/'source_code').iterdir() if p.is_file()})
    note=(f'\n\n## 2026-11-21 注释同步更新\n\n本次使用用户指定的完整Atlas：Fibroblast {source_counts["fibro"]:,}、Endothelial {source_counts["endo"]:,}个细胞。'
          'Celltype和Celltype_sub更新为审阅后的新名称；Celltype_general逐细胞核验后归属未变。图中抽样展示数与完整Atlas总数分别记录。'
          '保留上一版风格与排版，覆盖原有主图、独立panel、数据表、Notebook与下载包。精确核验见annotation_sync_validation.json。\n\n'
          f'同步重跑三套图：`{PYTHON} {Path(__file__).resolve()} --phase all`。\n')
    for out in [FIG1,SUB,SS]:
        p=out/'README.md';text=p.read_text();marker='\n\n## 2026-11-21 注释同步更新'
        if marker in text:text=text.split(marker,1)[0]
        p.write_text(text+note)
    report.update(status='completed',completed_at=time.strftime('%Y-%m-%d %H:%M:%S'),source_counts=source_counts,final_checks=checks,
                  figures={str(p.relative_to(ROOT)):{'bytes':p.stat().st_size,'sha256':sha(p)} for p in [FIG1/'Fig1_StromalAtlas_main.png',FIG1/'Fig1_StromalAtlas_main.pdf',SUB/'ExtendFig1_subtype_umap_composition.png',SUB/'ExtendFig1_subtype_umap_composition.pdf',SS/'figures/integrated/ExtFig1_SignatureScore_Fibro_Endo.png',SS/'figures/integrated/ExtFig1_SignatureScore_Fibro_Endo.pdf']})
    dump(REPORT,report)
    for out,archive,excluded in [(FIG1,'StromalAtlas_Fig1_Download.zip',{'prepared_plot_data.pkl'}),(SUB,'ExtendFig1_subtype_download.zip',{'prepared_subtype_plot_data.pkl'})]:
        dest=out/archive
        with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED) as z:
            for path in sorted(out.rglob('*')):
                if not path.is_file() or path==dest or path.name in excluded or {'tmp','__pycache__','logs'}&set(path.relative_to(out).parts):continue
                z.write(path,path.relative_to(out))
        with zipfile.ZipFile(dest) as z:assert z.testzip() is None
    subprocess.run([PYTHON,str(SS/'scripts/bundle_outputs.py')],cwd=SS,check=True)
    logging.info('All three deliveries passed current-source label/count/color verification and were bundled in place')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--phase',choices=['prepare','signature','figures','finalize','all'],default='all');args=p.parse_args()
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s',handlers=[logging.StreamHandler(),logging.FileHandler(ROOT/'logs/annotation_figure_refresh_20261121.log')])
    if args.phase in ['prepare','all']:prepare()
    if args.phase=='all':
        # Figure renderings and signature validation are independent once prepared.
        workers=[]
        for phase in ['figures','signature']:
            stream=(ROOT/f'logs/refresh_{phase}_20261121.log').open('w')
            process=subprocess.Popen([PYTHON,str(Path(__file__)), '--phase',phase],cwd=ROOT,stdout=stream,stderr=subprocess.STDOUT)
            workers.append((phase,process,stream))
        failed=[]
        for phase,process,stream in workers:
            code=process.wait();stream.close()
            if code:failed.append((phase,code))
        if failed:raise RuntimeError(f'Failed workers: {failed}; inspect logs/refresh_*_20261121.log')
        finalize()
    elif args.phase=='signature':signature()
    elif args.phase=='figures':figures()
    elif args.phase=='finalize':finalize()
    logging.info('Completed annotation refresh phase: %s',args.phase)


if __name__=='__main__':main()
