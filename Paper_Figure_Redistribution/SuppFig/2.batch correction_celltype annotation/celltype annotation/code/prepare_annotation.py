"""Read-only atlas annotation figure data; no large h5ad copies.

UMAP: exact 300,000-cell hierarchical Celltype x spatial-bin sample.
Tissue composition: every atlas cell. Only required expression columns retained.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
os.environ.setdefault('NUMBA_NUM_THREADS','4')
from pathlib import Path
import ast,json,time,sys,hashlib
import h5py,numpy as np,pandas as pd
from numba import njit
from anndata._io.specs import read_elem

BASE=Path(__file__).resolve().parents[1]
ROOT=next(p for p in BASE.parents if (p/'wutongdao_StromalClock').is_dir())
DATA=BASE/'source_data'
SOURCES={
 'fibro':ROOT/'data/scalex/fibro/human/Fibro_human_FibDEG_count_notAge_0.2_10X_tissueB_bbknn_onlyFib.h5ad',
 'endo':ROOT/'data/scalex/endo/human/Endo_human_EndoDEG_count_notAge_0.2_10X_tissueB_bbknn_onlyEndo.h5ad'}
GENES={
 'fibro':['COL1A1','COL1A2','COL3A1','COL6A1','DCN','PDGFRA','PDPN','ACTA2'],
 'endo':['PECAM1','FLT1','RAMP2','GNG11','TM4SF1','ESAM','EGFL7','ENG']}
NK=['CD160','CD244','CHST12','CST7','GNLY','IL18RAP','IL2RB','KLRC1','KLRC3','KLRD1','KLRF1','PRF1','XCL2']
NK_REF='https://www.nature.com/articles/s41590-024-01883-0'
ORDER=['T','B','NK','Epi','MoMac','Fibro','Endo']

def save_json(path,value):
 tmp=Path(str(path)+'.tmp');tmp.write_text(json.dumps(value,indent=2,ensure_ascii=False));tmp.replace(path)

def log(*args):print(time.strftime('%F %T'),*args,flush=True)

def notebook_markers():
 result=[];provenance=[]
 for name in ['LLM_Fib_annotation.ipynb','LLM_Endo_annotation.ipynb','Fibro_Endo_analysis.ipynb']:
  p=ROOT/'wutongdao_StromalClock'/name;raw=p.read_bytes();nb=json.loads(raw)
  hits=[]
  for i,c in enumerate(nb['cells']):
   s=''.join(c.get('source',[]))
   if 'cell_lineage_dict =' not in s:continue
   try:tree=ast.parse(s)
   except SyntaxError:continue
   for node in ast.walk(tree):
    if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='cell_lineage_dict' for t in node.targets):
     result.append(ast.literal_eval(node.value));hits.append(i)
  provenance.append({'path':str(p),'sha256':hashlib.sha256(raw).hexdigest(),'lineage_dictionary_cells':hits,'n_cells_reviewed':len(nb['cells'])})
 assert len(result)>=2 and all(d==result[0] for d in result)
 d=result[0].copy();assert 'NK' not in d;d['NK']=NK
 return d,provenance

def allocation(counts,target):
 exact=counts.astype(float)*target/counts.sum();q=np.floor(exact).astype(np.int64)
 remainder=target-q.sum();q[np.argsort(-(exact-q),kind='stable')[:remainder]]+=1
 assert q.sum()==target and np.all(q<=counts)
 return q,exact

def sample_cells(labels,xy,target=300000,seed=20261219):
 assert np.isfinite(xy).all()
 rng=np.random.default_rng(seed);categories=np.array(sorted(set(labels.astype(str))))
 codes=pd.Categorical(labels,categories=categories).codes
 counts=np.bincount(codes,minlength=len(categories));q,exact=allocation(counts,target)
 assert (q>0).all()
 lo=xy.min(axis=0);span=xy.max(axis=0)-lo
 bins=np.minimum(((xy-lo)/np.maximum(span,1e-12)*48).astype(np.int32),47)
 spatial=bins[:,0]*48+bins[:,1]
 chosen=[];reports=[];spatial_reports=[]
 for c,cat in enumerate(categories):
  rows=np.flatnonzero(codes==c);key=spatial[rows];order=np.argsort(key,kind='stable');rows=rows[order];key=key[order]
  ids,start,n=np.unique(key,return_index=True,return_counts=True);quota,expected=allocation(n,int(q[c]))
  for b,st,num,take,ex in zip(ids,start,n,quota,expected):
   if take:chosen.append(rng.choice(rows[st:st+num],int(take),replace=False))
   spatial_reports.append((cat,int(b//48),int(b%48),int(num),int(take),float(ex)))
  reports.append((cat,int(counts[c]),int(q[c]),counts[c]/len(xy),q[c]/target,float(exact[c])))
 idx=np.sort(np.concatenate(chosen));assert len(idx)==target and len(np.unique(idx))==target
 return idx,pd.DataFrame(reports,columns=['Celltype','atlas_cells','plotted_cells','atlas_fraction','plotted_fraction','expected_plotted_cells']),pd.DataFrame(spatial_reports,columns=['Celltype','umap_bin_x','umap_bin_y','atlas_cells','plotted_cells','expected_plotted_cells']),{'grid':[48,48],'min':lo.tolist(),'span':span.tolist(),'seed':seed}

@njit
def extract(indptr,indices,values,rows,gene_map,n_genes):
 out=np.zeros((len(rows),n_genes),np.float32)
 for i in range(len(rows)):
  row=rows[i]
  for j in range(indptr[row],indptr[row+1]):
   col=gene_map[indices[j]]
   if col>=0:out[i,col]+=values[j]
 return out

def prepare(lin):
 DATA.mkdir(exist_ok=True);source=SOURCES[lin];st=source.stat();markers,notebooks=notebook_markers()
 status=BASE/(lin+'_preparation_status.json')
 state={'status':'running','lineage':lin,'stage':'metadata','source':{'path':str(source),'bytes':st.st_size,'mtime_ns':st.st_mtime_ns}}
 save_json(status,state)
 with h5py.File(source,'r',rdcc_nbytes=16*1024**2) as h:
  obs=pd.DataFrame({k:read_elem(h['obs/'+k]) for k in ['Celltype','Celltype_general','leiden','tissue']})
  xy=h['obsm/X_umap'][:];n=len(xy);assert len(obs)==n
  genes=np.asarray(read_elem(h['var/'+h['var'].attrs['_index']])).astype(str)
  present={k:[g for g in v if g in genes] for k,v in markers.items()}
  missing={k:[g for g in v if g not in genes] for k,v in markers.items()}
  assert all(present.values()),'No usable genes in a lineage; do not plot missing scores as zero'
  assert all(g in genes for g in GENES[lin])
  cluster_order=sorted(obs.leiden.unique().astype(str),key=lambda s:int(s))
  tissue_order=sorted(obs.tissue.unique().astype(str))
  counts=pd.crosstab(obs.leiden,obs.tissue).reindex(index=cluster_order,columns=tissue_order,fill_value=0)
  fractions=counts.div(counts.sum(axis=1),axis=0)
  counts.to_csv(DATA/(lin+'_leiden_tissue_counts.csv'));fractions.to_csv(DATA/(lin+'_leiden_tissue_fractions.csv'))
  ct=obs.groupby('leiden',observed=True).Celltype.agg(lambda x:';'.join(sorted(set(x.astype(str))))).reindex(cluster_order)
  assert (obs.groupby('leiden',observed=True).Celltype.nunique()==1).all()
  major=fractions.idxmax(axis=1).astype(str);maxp=fractions.max(axis=1);derived=major.where(maxp>.7,'pan')
  existing=ct.str.rsplit('_',n=1).str[-1]
  audit=pd.DataFrame({'leiden':cluster_order,'n_cells':counts.sum(axis=1).values,'dominant_tissue':major.values,'dominant_fraction':maxp.values,'rule_suffix':derived.values,'Celltype':ct.values,'stored_suffix':existing.values,'suffix_matches_rule':(existing==derived).values})
  audit.to_csv(DATA/(lin+'_annotation_suffix_audit.csv'),index=False)
  log(lin,'FULL tissue composition',n,'cells',len(counts),'leiden; suffix matches',int(audit.suffix_matches_rule.sum()))
  idx,rep,spatial,grid=sample_cells(obs.Celltype,xy)
  rep.to_csv(DATA/(lin+'_sampling_by_celltype.csv'),index=False);spatial.to_csv(DATA/(lin+'_sampling_by_umap_bin.csv'),index=False)
  selected=obs.iloc[idx].reset_index(drop=True).copy();selected.insert(0,'atlas_row',idx)
  selected['cell_id']=read_elem(h['obs/'+h['obs'].attrs['_index']])[idx]
  selected['UMAP1']=xy[idx,0];selected['UMAP2']=xy[idx,1]
  required=sorted(set(GENES[lin]).union(*present.values()));gene_map=np.full(len(genes),-1,np.int32)
  for j,g in enumerate(required):gene_map[np.flatnonzero(genes==g)[0]]=j
  expr=np.zeros((len(idx),len(required)),np.float32);indptr=h['X/indptr'][:]
  state.update(stage='expression_stream',n_atlas_cells=n,n_plotted_cells=len(idx),n_required_genes=len(required),full_tissue_composition=True,sampling=grid,marker_genes_present=present,marker_genes_missing=missing)
  save_json(status,state)
  # Sequential bounded CSR I/O; only sampled rows and requested genes survive.
  # Blocks are read once, avoiding hundreds of thousands of tiny HDF5 reads.
  block=16384
  for begin in range(0,n,block):
   end=min(begin+block,n);a=np.searchsorted(idx,begin);b=np.searchsorted(idx,end)
   if a==b:continue
   first=int(indptr[begin]);last=int(indptr[end]);ptr=indptr[begin:end+1]-first
   indices=h['X/indices'][first:last];values=h['X/data'][first:last]
   assert np.isfinite(values).all() and values.min()>=0,'Expected nonnegative normalized expression'
   expr[a:b]=extract(ptr,indices,values,idx[a:b]-begin,gene_map,len(required))
   if begin%(block*8)==0 or end==n:
    state.update(rows_streamed=end,expression_sample_rows=int(b));save_json(status,state);log(lin,'expression rows',end,'/',n,'sampled',b)
   del indices,values
  for j,g in enumerate(required):selected['gene_'+g]=expr[:,j]
  for key in ORDER:
   cols=[required.index(g) for g in present[key]]
   selected['score_'+key]=expr[:,cols].mean(axis=1)
  assert len(selected)==300000 and not selected.filter(regex='^(score|gene)_').isna().any().any()
  temp=DATA/(lin+'_umap_plot.parquet.tmp');selected.to_parquet(temp,index=False,compression='zstd');temp.replace(DATA/(lin+'_umap_plot.parquet'))
  limits={'min':xy.min(axis=0).tolist(),'max':xy.max(axis=0).tolist()}
  metadata={'lineage':lin,'source':state['source'],'n_atlas_cells':n,'n_plotted_cells':len(idx),'sampling':grid,'umap_limits':limits,'marker_dictionary':markers,'present':present,'missing':missing,'classical_markers':GENES[lin],'notebooks':notebooks,'NK_reference':NK_REF,'score_method':'Per-cell arithmetic mean of available marker genes in saved nonnegative X; no control-gene subtraction, no new normalization. Original obs scores are not reused.','composition_uses_full_atlas':True,'suffix_threshold':'> 0.7 (strict)','n_leiden':len(counts),'all_stored_suffixes_match':bool(audit.suffix_matches_rule.all()),'saved_log1p_parameters':str(read_elem(h['uns/log1p'])) if 'log1p' in h['uns'] else None}
  save_json(DATA/(lin+'_provenance.json'),metadata)
 assert source.stat().st_size==st.st_size and source.stat().st_mtime_ns==st.st_mtime_ns
 state.update(status='complete',stage='complete',source_unchanged=True);save_json(status,state);log(lin,'COMPLETE')

if __name__=='__main__':prepare(sys.argv[1])
