"""Recompute the six requested gene sets on original scaled X and saved Leiden clusters.
The source pickle loader defers large arrays; dense X is read through a read-only memmap.
No clustering/embedding is recomputed and no ground truth is used to select a threshold.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import sys, types, json, pickle, hashlib, gc, importlib.metadata
from pathlib import Path
import numpy as np
import pandas as pd
from pickle_metadata import MetadataUnpickler
ROOT=next(parent for parent in Path(__file__).resolve().parents if (parent/'StromalClock/F1_StromalAtlas').is_dir())
OUT=Path(__file__).resolve().parents[1]
GENEDIR=ROOT/'data/scalex/fibro/human'
SOURCES={c:Path('<external-project>/project/LLM/LLM_Aging/small_file')/f'{c.lower()}_{n}dataset_marker_deg_aveExp.pkl' for c,n in [('TISCH',24),('HUSCH',32)]}
METHODS=['Marker','DEG(only)','DEG(like)']
SETS={
 'Fibroblast':{'Marker':sorted(set(['COL1A1','COL1A2','COL3A1','COL6A1','IL6','MCAM','MMP2','MYL9','MYLK','PDGFA']))},
 'Endothelial':{'Marker':['PECAM1','VWF','CHGB','CD144','CDH5','KDR','FLK1','CD54','CD105','CD62E','SELE']}}
for lin,short in [('Fibroblast','Fib'),('Endothelial','Endo')]:
 for mode,tag in [('only','Only'),('like','Like')]:
  SETS[lin][f'DEG({mode})']=pd.read_csv(GENEDIR/f'TISCH_HUSCH_{short}_degs_rank_{short}ro{tag}.tsv' if short=='Fib' else GENEDIR/f'TISCH_HUSCH_Endo_degs_rank_Endo{tag}.tsv',sep='\t')['names'].head(10).tolist()
# Compatibility with older pandas pickles. AnnData state is loaded into plain containers,
# avoiding version-specific AnnData file manager semantics; expressions remain read-only.
m=types.ModuleType('pandas.core.indexes.numeric')
for name in ['Int64Index','UInt64Index','Float64Index']:setattr(m,name,pd.Index)
sys.modules[m.__name__]=m
class Container:pass
class Reader(MetadataUnpickler):
 def find_class(self,module,name):
  if module.startswith('anndata.'):return Container
  return super().find_class(module,name)
 def mapped(self,array,path):
  spec=self.deferred_arrays.get(id(array))
  if spec is None:return np.asarray(array)
  _,shape,dtype,fort,buf=spec
  if buf.inline is not None:return np.frombuffer(buf.inline,dtype=dtype).reshape(shape,order='F' if fort else 'C')
  return np.memmap(path,dtype=dtype,mode='r',offset=buf.offset,shape=shape,order='F' if fort else 'C')
def metrics(truth,pred):
 tp=int(np.count_nonzero(truth & pred));fp=int(np.count_nonzero(~truth & pred));fn=int(np.count_nonzero(truth & ~pred));tn=len(truth)-tp-fp-fn
 return dict(TP=tp,FP=fp,FN=fn,TN=tn,Recall=tp/(tp+fn) if tp+fn else 0.,Accuracy=(tp+tn)/len(truth),Precision=tp/(tp+fp) if tp+fp else 0.,F1=2*tp/(2*tp+fp+fn) if 2*tp+fp+fn else 0.)
def cluster_scores(obs,score):
 return pd.Series(score,index=obs.index).groupby(obs.leiden,observed=True).transform('mean').to_numpy()
def score_set(X,var,genes,avg):
 # Implements installed Scanpy score_genes with its default parameters:
 # use_raw=False, ctrl_size=50, n_bins=25, random_state=0.
 lookup={}
 for i,g in enumerate(var):lookup.setdefault(str(g).upper(),i)
 indices=[lookup[g.upper()] for g in genes if g.upper() in lookup]
 present=[str(var[i]) for i in indices];missing=[g for g in genes if g.upper() not in lookup]
 if not indices:raise ValueError(f'No requested genes available: {genes}')
 obs_avg=pd.Series(avg,index=var);obs_avg=obs_avg[np.isfinite(obs_avg)]
 cuts=obs_avg.rank(method='min')//int(np.round(len(obs_avg)/24))
 controls=pd.Index([],dtype='string');np.random.seed(0)
 for cut in np.unique(cuts.loc[present]):
  pool=cuts[cuts==cut].index
  if len(pool)>50:pool=pool.to_series().sample(50).index
  controls=controls.union(pool.difference(present))
 if not len(controls):raise ValueError('No control genes')
 cidx=var.get_indexer(controls)
 score=np.nanmean(X[:,indices],axis=1,dtype='float64')-np.nanmean(X[:,cidx],axis=1,dtype='float64')
 return score,dict(requested=genes,present=present,missing=missing,control_genes=controls.tolist(),n_controls=len(controls))
def main():
 (OUT/'data').mkdir(exist_ok=True)
 (OUT/'data/gene_lists.json').write_text(json.dumps(SETS,indent=2))
 allrecords={};evals=[];counts=[];gene_audit=[];validation=[];cluster_tables=[];refs=[]
 for cohort,path in SOURCES.items():
  print('Loading',cohort,flush=True)
  with path.open('rb') as f:
   reader=Reader(f);raw=reader.load();records=[]
   for i,r in enumerate(raw):
    a=r['adata'];obs=a._obs;var=a._var.index;X=reader.mapped(a._X,path)
    assert X.shape==(len(obs),len(var))
    dataset=str(r['recall_df'].dataset.iloc[0]);ann='Celltype_curated' if cohort=='TISCH' else 'Celltype_level3'
    ref=obs[ann].astype('string').fillna('Unknown').astype(str)
    truth_fib=ref.eq('Fibroblasts' if cohort=='TISCH' else 'Fibroblast').to_numpy();truth_endo=ref.eq('Endothelial').to_numpy()
    # Independently reproduce every old curve and every saved UMAP label.
    maxerr=0.;label_errors=0
    oldmap={'Fibroblast':{'Marker':('MS_Fib_union','Fib_marker'),'DEG(only)':('MS_FibOnly_deg','FibOnly_deg'),'DEG(like)':('MS_FibLike_deg','FibLike_deg')},'Endothelial':{'Marker':('MS_Endo_union','Endo_marker'),'DEG':('MS_Endo_deg','Endo_deg')}}
    for lin,truth in [('Fibroblast',truth_fib),('Endothelial',truth_endo)]:
     for method,(scorecol,labelcol) in oldmap[lin].items():
      if scorecol not in obs:continue
      cs=cluster_scores(obs,obs[scorecol].to_numpy())
      label_errors+=int(np.count_nonzero((cs>.2)!=obs[labelcol].eq(lin).to_numpy()))
      for _,row in r['recall_df'].query('Celltype == @lin and Marker == @method').iterrows():
       got=metrics(truth,cs>row.thresh)
       maxerr=max(maxerr,max(abs(float(row[k])-got[k]) for k in ['Recall','Accuracy','Precision','F1']))
    validation.append(dict(cohort=cohort,dataset=dataset,old_metrics_max_abs_error=maxerr,old_saved_label_mismatches=label_errors))
    if maxerr>1e-10 or label_errors:raise ValueError(f'Old benchmark reproduction failed: {validation[-1]}')
    # Compute gene means once, using the same per-column float32 nanmean as Scanpy.
    avg=np.empty(len(var),dtype=X.dtype)
    for j in range(0,len(var),128):avg[j:j+128]=np.nanmean(X[:,j:j+128],axis=0)
    full=pd.DataFrame({'cell_id':obs.index.astype(str),'Reference':ref.to_numpy(),'leiden':obs.leiden.astype(str).to_numpy()})
    xy=reader.mapped(a._obsm._data['X_umap'],path).copy();assert xy.shape==(len(obs),2) and np.isfinite(xy).all()
    full['UMAP1']=xy[:,0];full['UMAP2']=xy[:,1]
    rec=dict(cohort=cohort,dataset=dataset,index=i,n_cells=len(obs),reference_counts={k:int(v) for k,v in ref.value_counts().items()},n_reference={'Fibroblast':int(truth_fib.sum()),'Endothelial':int(truth_endo.sum())},selected_counts={},bounds=[xy.min(axis=0),xy.max(axis=0)])
    for lin,truth in [('Fibroblast',truth_fib),('Endothelial',truth_endo)]:
     rec['selected_counts'][lin]={}
     for method in METHODS:
      score,audit=score_set(X,var,SETS[lin][method],avg);cs=cluster_scores(obs,score);pred=cs>.2
      key=f'{lin}_{method}';full[key]=pred;full[key+'_score']=score;full[key+'_cluster_score']=cs
      audit.update(cohort=cohort,dataset=dataset,lineage=lin,method=method);gene_audit.append(audit)
      nsel=int(pred.sum());rec['selected_counts'][lin][method]=nsel
      counts.append(dict(cohort=cohort,dataset=dataset,lineage=lin,method=method,n_cells=len(obs),n_reference=int(truth.sum()),n_selected=nsel,display_threshold=.2))
      for t in np.arange(1,10)/10:
       evals.append(dict(cohort=cohort,dataset=dataset,lineage=lin,method=method,threshold=t,**metrics(truth,cs>t)))
      group=pd.DataFrame({'leiden':obs.leiden.astype(str).to_numpy(),'score':score}).groupby('leiden',observed=True).agg(n_cells=('score','size'),mean_score=('score','mean')).reset_index()
      cluster_tables.append(group.assign(cohort=cohort,dataset=dataset,lineage=lin,method=method))
    # Retain original sampled IDs for direct visual comparison with the old figure.
    old=ROOT/'StromalClock/F1_StromalAtlas/extended_figure1_filtering_strategy/results/plot_cells'/f'{cohort}_{i+1:02d}.csv.gz'
    rows=pd.read_csv(old,usecols=['source_row']).source_row.to_numpy()
    assert np.array_equal(full.cell_id.iloc[rows].to_numpy(),pd.read_csv(old,usecols=['cell_id']).cell_id.to_numpy())
    rec['obs']=full.iloc[rows].copy();rec['xy']=xy[rows];rec['n_plot_cells']=len(rows)
    rec['obs'].insert(0,'source_row',rows)
    full.to_csv(OUT/'data'/f'{cohort}_{i+1:02d}_all_cells.csv.gz',index=False)
    refs.extend(dict(cohort=cohort,dataset=dataset,celltype=k,n_cells=v) for k,v in rec['reference_counts'].items())
    records.append(rec)
    print(cohort,i+1,dataset,'cells',len(obs),'reference',rec['n_reference'],'selected',rec['selected_counts'],flush=True)
    del X,full;gc.collect()
   allrecords[cohort]=records
  del raw,reader;gc.collect()
 pd.DataFrame(evals).to_csv(OUT/'data/benchmark_metrics.csv',index=False)
 pd.DataFrame(counts).to_csv(OUT/'data/selection_counts.csv',index=False)
 pd.DataFrame(refs).to_csv(OUT/'data/reference_counts.csv',index=False)
 pd.concat(cluster_tables).to_csv(OUT/'data/cluster_scores.csv',index=False)
 pd.DataFrame(validation).to_csv(OUT/'data/original_benchmark_reproduction.csv',index=False)
 (OUT/'data/gene_coverage_and_controls.json').write_text(json.dumps(gene_audit,indent=2))
 with (OUT/'data/plot_cache.tmp').open('wb') as f:pickle.dump(allrecords,f,protocol=4)
 (OUT/'data/plot_cache.tmp').replace(OUT/'data/plot_cache.pkl')
 versions={name:importlib.metadata.version(name) for name in ['numpy','pandas','scipy','scanpy','anndata','matplotlib','Pillow']}
 (OUT/'data/provenance.json').write_text(json.dumps(dict(sources={k:dict(path=str(v),bytes=v.stat().st_size,mtime_ns=v.stat().st_mtime_ns) for k,v in SOURCES.items()},gene_files={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in GENEDIR.glob('TISCH_HUSCH_*_degs_rank_*.tsv')},versions=versions,scoring='Scanpy score_genes; scaled X; use_raw=False; ctrl_size=50; n_bins=25; random_state=0',selection='Saved Leiden cluster mean score > threshold; UMAP threshold=0.2',ground_truth={'TISCH':'Celltype_curated: Fibroblasts / Endothelial','HUSCH':'Celltype_level3: Fibroblast / Endothelial'},display='Same cell IDs and UMAP coordinates as original figure; all metrics and counts use all cells'),indent=2))
 print('PREPARATION COMPLETE',flush=True)
if __name__=='__main__':main()
