"""Minimal, lossless plotting inputs for SuppFig1; no full expression or cell-score arrays.
Coordinates, plotted IDs, reference labels, six selection masks and cluster scores are retained.
The source pickle is only used by --create during migration; routine redraw uses the NPZ.
"""
from pathlib import Path
import json,pickle
import numpy as np
import pandas as pd
DATA=Path(__file__).resolve().parents[1]/'data'
ARCHIVE=DATA/'plot_data.npz'
METADATA=DATA/'plot_data_metadata.json'
METHODS=['Marker','DEG(only)','DEG(like)']
LINEAGES=['Fibroblast','Endothelial']

def create():
 with (DATA/'plot_cache.pkl').open('rb') as f:old=pickle.load(f)
 arrays={};meta={'format_version':1,'cohorts':{}};counter=0
 for cohort,records in old.items():
  saved=[]
  for r in records:
   prefix=f'p{counter:02d}';counter+=1;obs=r['obs']
   m={k:v for k,v in r.items() if k not in ['obs','xy','bounds']};m['prefix']=prefix
   arrays[prefix+'_xy']=r['xy'];arrays[prefix+'_bounds']=np.asarray(r['bounds'])
   arrays[prefix+'_source_row']=obs.source_row.to_numpy(dtype=np.int32)
   arrays[prefix+'_cell_id']=obs.cell_id.to_numpy(dtype=str)
   for col in ['Reference','leiden']:
    codes,labels=pd.factorize(obs[col],sort=True);assert (codes>=0).all()
    arrays[prefix+'_'+col]=codes.astype(np.int16);m[col+'_categories']=labels.astype(str).tolist()
   for lin in LINEAGES:
    for method in METHODS:
     key=f'{lin}_{method}'
     arrays[prefix+'_'+key]=np.packbits(obs[key].to_numpy(dtype=bool))
     # Small repeated cluster means also permit future threshold displays.
     col=key+'_cluster_score'
     if col in obs:arrays[prefix+'_'+col]=obs[col].to_numpy()
   saved.append(m)
  meta['cohorts'][cohort]=saved
 np.savez_compressed(ARCHIVE,**arrays)
 METADATA.write_text(json.dumps(meta,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else x.tolist()))
 new=load()
 checked=0
 for cohort,records in old.items():
  for a,b in zip(records,new[cohort]):
   assert np.array_equal(a['xy'],b['xy']) and np.array_equal(a['bounds'],b['bounds'])
   for key in ['dataset','index','n_cells','n_plot_cells','reference_counts','n_reference','selected_counts']:assert a[key]==b[key]
   for col in b['obs']:assert np.array_equal(a['obs'][col].to_numpy(),b['obs'][col].to_numpy()),(cohort,a['dataset'],col)
   checked+=1
 print(f'Lossless plotting migration verified for {checked} datasets; NPZ {ARCHIVE.stat().st_size:,} bytes.')
 return old,new

def load():
 if not ARCHIVE.exists() or not METADATA.exists():
  raise FileNotFoundError('Missing plot_data.npz / plot_data_metadata.json. See cleanup_report.json and README.md; regenerate from original sources if needed.')
 meta=json.loads(METADATA.read_text());cohorts={}
 with np.load(ARCHIVE,allow_pickle=False) as arrays:
  for cohort,records in meta['cohorts'].items():
   saved=[]
   for m in records:
    r={k:v for k,v in m.items() if k not in ['prefix','Reference_categories','leiden_categories']}
    p=m['prefix'];n=r['n_plot_cells'];xy=arrays[p+'_xy'].copy();rows=arrays[p+'_source_row'].astype(np.int64)
    obs={'source_row':rows,'cell_id':arrays[p+'_cell_id'].astype(object)}
    for col in ['Reference','leiden']:obs[col]=np.array(m[col+'_categories'],dtype=object)[arrays[p+'_'+col]]
    obs['UMAP1']=xy[:,0];obs['UMAP2']=xy[:,1]
    for lin in LINEAGES:
     for method in METHODS:
      key=f'{lin}_{method}';obs[key]=np.unpackbits(arrays[p+'_'+key],count=n).astype(bool)
      col=key+'_cluster_score'
      if p+'_'+col in arrays:obs[col]=arrays[p+'_'+col].copy()
    r.update(obs=pd.DataFrame(obs,index=rows),xy=xy,bounds=arrays[p+'_bounds'].copy());saved.append(r)
   cohorts[cohort]=saved
 return cohorts

if __name__=='__main__':
 import sys
 if '--create' in sys.argv:create()
 else:print({k:len(v) for k,v in load().items()})
