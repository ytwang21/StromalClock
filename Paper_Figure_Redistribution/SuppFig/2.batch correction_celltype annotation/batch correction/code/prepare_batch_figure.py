"""Read-only atlas audit; matched-cell graph evaluation and compact figure inputs.

Reuses validated PCA/BBKNN graphs, optionally runs Scanorama on those exact cells.
Never evaluates unchanged PCA as a corrected BBKNN representation.
"""
import os
for key,value in {'OPENBLAS_NUM_THREADS':'4','OMP_NUM_THREADS':'4','NUMBA_NUM_THREADS':'8','MPLCONFIGDIR':'/tmp/suppfig3_mpl','NUMBA_CACHE_DIR':'/tmp/suppfig3_numba'}.items():
    os.environ.setdefault(key,value)
from pathlib import Path
import json,hashlib,time,gc,argparse,shutil,importlib.metadata
import numpy as np
import pandas as pd
import h5py
from scipy import sparse

OUT=Path(__file__).resolve().parents[1]
PROJECT=next(p for p in OUT.parents if (p/'wutongdao_StromalClock').is_dir())
PRIOR=PROJECT/'StromalClock/F1_StromalAtlas/batchRemove'
DATA=OUT/'source_data'
METHODS=['PCA','BBKNN','Scanorama']

def digest(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def log(*args):print(time.strftime('%H:%M:%S'),*args,flush=True)

def visualization_graph(a,k=30):
    """Same deterministic strongest-edge visualization rule for every method.

    Metrics are computed BEFORE pruning. Avoid dense 390-neighbor spectral
    decomposition solely for the 2D display; never evaluate this display graph.
    """
    g=a.obsp['connectivities'].tocsr();indices=[];values=[];indptr=[0]
    for i in range(g.shape[0]):
        start,stop=g.indptr[i:i+2];ix=g.indices[start:stop];v=g.data[start:stop]
        take=np.argsort(-v,kind='stable')[:k]
        indices.extend(ix[take]);values.extend(v[take]);indptr.append(len(indices))
    g=sparse.csr_matrix((np.asarray(values,np.float32),np.asarray(indices,np.int32),np.asarray(indptr,np.int32)),shape=g.shape)
    a.obsp['connectivities']=g.maximum(g.T).tocsr()
    a.uns['neighbors']['params']['n_neighbors']=k

def embedding_graph(a,representation,n_neighbors=390):
    from annoy import AnnoyIndex
    from scanpy.neighbors._connectivity import umap as connectivities
    from concurrent.futures import ThreadPoolExecutor
    x=np.asarray(a.obsm[representation],dtype=np.float32)
    index=AnnoyIndex(x.shape[1],'euclidean');index.set_seed(42)
    for j,v in enumerate(x):index.add_item(j,v)
    index.build(20,n_jobs=8)
    def query(j):
        ix,ds=index.get_nns_by_item(j,n_neighbors,search_k=30000,include_distances=True)
        keep=[m for m,v in enumerate(ix) if v!=j][:n_neighbors-1]
        return np.asarray([j]+[ix[m] for m in keep],np.int32),np.asarray([0.]+[ds[m] for m in keep],np.float32)
    with ThreadPoolExecutor(max_workers=8) as pool:res=list(pool.map(query,range(len(x))))
    ids=np.stack([r[0] for r in res]);dist=np.stack([r[1] for r in res])
    a.obsp['connectivities']=connectivities(ids,dist,n_obs=len(x),n_neighbors=n_neighbors)
    a.obsp['distances']=sparse.csr_matrix((dist[:,1:].ravel(),ids[:,1:].ravel(),np.arange(0,len(x)*(n_neighbors-1)+1,n_neighbors-1)),shape=(len(x),len(x)))
    a.uns['neighbors']=dict(connectivities_key='connectivities',distances_key='distances',params=dict(n_neighbors=n_neighbors,n_pcs=30,method='umap',metric='euclidean',use_rep=representation,random_state=42))

def run(include_scanorama=True):
    import scanpy as sc
    import anndata as ad
    import scib
    DATA.mkdir(exist_ok=True)
    provenance={'reference_pipeline':str(PROJECT/'wutongdao_StromalClock/code/Fib_Endo_batch_removal_eval_scvi.py'),'sources':{},'prior_inputs':{},'new_runs':{},'methods':{'PCA':'cached before-BBKNN graph baseline','BBKNN':'cached matched-subset rerun of tissue BBKNN, 10 neighbors/tissue, 30 PCs, trim=0','Scanorama':'NEW matched-cell tissue integration via Scanpy scanorama_integrate on saved PCA; not historical recovered results'},'metrics':'Official scIB graph iLISI/cLISI/connectivity; no UMAP-coordinate metrics','UMAP':{'seed':42,'min_dist':.4,'epochs':150,'independent_layouts':True,'visualization_edges':'strongest 30 connectivities per cell, then symmetric maximum; metrics use the complete unpruned graphs','initialization':'common first two saved PCA coordinates, independently optimized'},'versions':{p:importlib.metadata.version(p) for p in ['scanpy','anndata','scib','bbknn','scanorama','umap-learn']}}
    if (DATA/'provenance.json').exists():
        provenance['new_runs']=json.loads((DATA/'provenance.json').read_text()).get('new_runs',{})
    all_metrics=[];availability=[];inventory=[]
    for lin in ['fibro','endo']:
        label='Fibroblast' if lin=='fibro' else 'Endothelial'
        audit=json.loads((PRIOR/f'audit/{lin}_audit.json').read_text())
        source=Path(audit['source']['path']);stat=source.stat()
        assert stat.st_size==audit['source']['bytes'] and stat.st_mtime_ns==audit['source']['mtime_ns'],'Atlas changed since existing graph audit'
        provenance['sources'][lin]=audit['source']
        with h5py.File(source,'r') as h:
            assert set(h['obsm'])=={'X_pca','X_umap'}
            from anndata._io.specs import read_elem
            neighbors=read_elem(h['uns/neighbors'])
            assert neighbors['params']['bbknn']['batch_key']=='tissue'
            batch_counts={}
            for key in ['tissue','GSE','GSM','sample']:
                node=h['obs'][key]
                if isinstance(node,h5py.Group):
                    codes=node['codes'][:];valid=codes[codes>=0];n=int(len(np.unique(valid)));del codes,valid
                else:n=len(np.unique(node.asstr()[:]))
                batch_counts[key]=n
                inventory.append(dict(lineage=label,batch_key=key,n_batches=n,n_cells=audit['n_cells'],n_genes=audit['n_genes']))
        for name in ['full_graph_summary','calibration_summary','paired_effects','scib_matched_sample']:
            path=PRIOR/f'tables/{lin}_{name}.csv'
            shutil.copy2(path,DATA/path.name)
            provenance['prior_inputs'][str(path)]=digest(path)
        old=pd.read_csv(PRIOR/f'tables/{lin}_scib_matched_sample.csv')
        old=old[~old.metric.str.startswith('n_')].copy()
        old['method']=old.method.map({'PCA_sample':'PCA','BBKNN_tissue_sample_rerun':'BBKNN'})
        old['batch_key']=old.method.map({'PCA':'none','BBKNN':'tissue'})
        old['origin']='existing_matched_graph_benchmark'
        all_metrics.append(old)
        baseline=PRIOR/f'cache/{lin}_PCA_sample.h5ad'
        corrected=PRIOR/f'cache/{lin}_BBKNN_tissue_sample_rerun.h5ad'
        rows=pd.read_csv(PRIOR/f'audit/{lin}_benchmark_sample.csv').row_id.to_numpy()
        # Metadata and saved graph cache fingerprints are retained without duplicating graphs.
        for p in [baseline,corrected]:
            st=p.stat();provenance['prior_inputs'][str(p)]={'bytes':st.st_size,'mtime_ns':st.st_mtime_ns}
        for method,path in [('PCA',baseline),('BBKNN',corrected),('Scanorama',None)]:
            if method=='Scanorama' and not include_scanorama:continue
            plot_path=DATA/f'{lin}_{method}_plot.parquet'
            metrics_path=DATA/f'{lin}_Scanorama_metrics.csv'
            if plot_path.exists() and (method!='Scanorama' or metrics_path.exists()):
                log(lin,method,'reuse compact coordinates')
                if method=='Scanorama':all_metrics.append(pd.read_csv(metrics_path))
                continue
            log(lin,method,'load matched sample')
            a=ad.read_h5ad(path or baseline)
            assert len(a)==len(rows) and np.array_equal(a.obs_names.astype(str),rows.astype(str))
            for c in ['Celltype_general','Celltype','tissue','GSE','sample','leiden']:
                a.obs[c]=a.obs[c].astype('category').cat.remove_unused_categories()
            if method=='Scanorama':
                t0=time.time()
                order=np.argsort(a.obs.tissue.astype(str).to_numpy(),kind='stable');inverse=np.argsort(order)
                # Scanorama only reads PCA and obs; do not reorder two large
                # irrelevant sparse neighbor matrices through AnnData slicing.
                ordered=ad.AnnData(X=sparse.csr_matrix((len(a),1)),obs=a.obs.iloc[order].copy())
                ordered.obsm['X_pca']=a.obsm['X_pca'][order].copy()
                log(lin,'NEW Scanorama tissue integration',len(a),'cells')
                np.random.seed(42)
                sc.external.pp.scanorama_integrate(ordered,'tissue',basis='X_pca',adjusted_basis='X_scanorama',knn=20,sigma=15,alpha=.1,approx=True,batch_size=5000,verbose=0)
                a.obsm['X_scanorama']=ordered.obsm['X_scanorama'][inverse].astype(np.float32);del ordered
                assert np.isfinite(a.obsm['X_scanorama']).all()
                embedding_graph(a,'X_scanorama')
                records=[]
                for c in ['Celltype_general','Celltype']:
                    records.append(dict(metric='graph_connectivity_'+c,value=float(scib.me.graph_connectivity(a,c))))
                    records.append(dict(metric='cLISI_'+c,value=float(scib.me.clisi_graph(a,label_key=c,type_='knn',k0=90,subsample=10,n_cores=8))))
                for key in ['GSE','tissue']:
                    records.append(dict(metric='iLISI_'+key,value=float(scib.me.ilisi_graph(a,batch_key=key,type_='knn',k0=90,subsample=10,n_cores=8))))
                df=pd.DataFrame(records);df['lineage']=lin;df['method']=method;df['batch_key']='tissue';df['origin']='new_matched_graph_benchmark'
                df.to_csv(metrics_path,index=False);all_metrics.append(df)
                provenance['new_runs'][lin]={'method':'Scanorama','batch_key':'tissue','n_cells':len(a),'seconds':time.time()-t0,'random_seed':42}
            log(lin,method,'calculate graph UMAP')
            visualization_graph(a)
            sc.tl.umap(a,min_dist=.4,random_state=42,maxiter=150,init_pos=a.obsm['X_pca'][:,:2].copy())
            cells=a.obs[['tissue','GSE','sample','Celltype_general','Celltype','leiden']].copy()
            cells['source_row']=rows;cells['UMAP1']=a.obsm['X_umap'][:,0];cells['UMAP2']=a.obsm['X_umap'][:,1]
            assert np.isfinite(cells[['UMAP1','UMAP2']]).all().all()
            cells.to_parquet(plot_path,index=False)
            del a;gc.collect();log(lin,method,'saved compact plot table')
        for method in ['BBKNN','Scanorama','scPoli','SCALEX']:
            for key in ['tissue','GSE','GSM','sample']:
                status='historical_result_not_located'
                detail='No aligned historical embedding/graph or attributable method-by-key metric table located.'
                if key!='tissue':status='historical_key_result_unavailable';detail='Other keys were mentioned in the initial history; attributable results and logs are unavailable. The selected atlas uses tissue.'
                if method=='BBKNN' and key=='tissue':status='available_existing';detail='Original tissue graph and matched-cell rerun graph audited against supplied atlas.'
                if method=='Scanorama' and key=='tissue' and include_scanorama:status='available_new';detail='New integration on exactly the historical matched PCA/BBKNN evaluation cells; not a recovered historical result.'
                if method=='scPoli':status='attempt_only_not_formal_benchmark';detail='User confirmed scPoli was attempted but not formally benchmarked. scarches is not installed; no historical model supplied.'
                if method=='SCALEX':status='attempt_only_not_formal_benchmark';detail='User confirmed SCALEX was attempted but not formally benchmarked. No historical model/preprocessing settings supplied.'
                if method in ['scPoli','SCALEX']:detail+=' Specific method-by-key trial combinations were not recovered.'
                if key=='GSE':detail+=' User reports full-atlas GSE run could not complete due to batch count; no method-specific failure log was located.'
                availability.append(dict(lineage=label,method=method,batch_key=key,n_batches=batch_counts[key],status=status,detail=detail))
    pd.concat(all_metrics,ignore_index=True).to_csv(DATA/'graph_benchmark.csv',index=False)
    pd.DataFrame(availability).to_csv(DATA/'method_batch_availability.csv',index=False)
    pd.DataFrame(inventory).to_csv(DATA/'atlas_batch_inventory.csv',index=False)
    provenance['scope']='Final annotated lineage atlases. Cannot reconstruct pre-annotation candidate population from these final objects.'
    provenance['user_clarification']='Formal benchmark included Scanorama and BBKNN; scPoli/SCALEX were exploratory. The selected atlas uses tissue. Historical objects and attributable results for other batch keys are unavailable; current matched comparison uses tissue for both methods.'
    (DATA/'provenance.json').write_text(json.dumps(provenance,indent=2))
    log('complete: compact figure inputs and method/batch audit saved')

if __name__=='__main__':
    if os.environ.get('SUPPFIG3_DEBUG_TRACEBACKS')=='1':
        import faulthandler
        faulthandler.dump_traceback_later(90,repeat=True)
    parser=argparse.ArgumentParser();parser.add_argument('--without-scanorama',action='store_true');args=parser.parse_args()
    run(not args.without_scanorama)
