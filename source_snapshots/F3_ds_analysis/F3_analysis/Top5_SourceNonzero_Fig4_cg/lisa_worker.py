#!/usr/bin/env python
"""Mercury Python3.7 LISA2; limited independent-process parallelism and exact-query resume."""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ.setdefault(key,'2')
import sys,json,traceback,csv,hashlib,time,contextlib
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
import pkg_resources
from lisa import FromGenes
from lisa.core.data_interface import DataInterface
from lisa.core.gene_selection import GeneSet
from lisa.core.utils import Log
import lisa
_ENGINE=None

def slug(s):
    import re
    return re.sub(r'[^A-Za-z0-9_.-]+','_',s)

def write_csv(path,rows,fields=None):
    rows=list(rows);fields=(fields or list(rows[0])) if rows else (fields or [])
    path=Path(path);temp=path.with_suffix(path.suffix+'.tmp')
    with temp.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    temp.replace(path)

def bh(p):
    p=np.asarray(p,float);order=np.argsort(p);values=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    q=np.empty(len(p));q[order]=np.minimum(values,1);return q

def predict_one(job):
    global _ENGINE
    record,mapped,params,destination=job;dest=Path(destination);started=time.time()
    try:
        with (dest/'LISA2_execution.log').open('a') as log,contextlib.redirect_stderr(log),contextlib.redirect_stdout(log):
            DataInterface.data_path=str(Path(params['data_path']).parent if str(params['data_path']).endswith('.h5') else params['data_path'])
            if _ENGINE is None:_ENGINE=FromGenes('hg38',rp_map=params['rp_map'],assays=params['assays'],verbose=3,log=Log(target=log,verbose=3))
            else:_ENGINE.log.target=log
            results,metadata=_ENGINE.predict(mapped,background_strategy=params['background_strategy'],num_background_genes=params['num_background_genes'],seed=params['seed'])
            raw=results.to_dict();fields=list(raw);n=len(raw[fields[0]])
            write_csv(dest/'LISA2_full_result.csv',({key:raw[key][i] for key in fields} for i in range(n)),fields)
            (dest/'LISA2_metadata.json').write_text(json.dumps(metadata,indent=2,default=lambda x:x.tolist() if hasattr(x,'tolist') else str(x)))
            by_tf=defaultdict(list)
            for factor,p in zip(raw['factor'],raw['summary_p_value']):by_tf[str(factor)].append(float(np.clip(p,0,1)))
            rows=[{'TF':tf,'P_value':min(1.,min(ps)*len(ps)),'Best_dataset_P':min(ps),'n_ChIP_datasets':len(ps),'Celltype':record['Celltype']} for tf,ps in sorted(by_tf.items())]
            qs=bh([r['P_value'] for r in rows])
            for r,q in zip(rows,qs):r['FDR']=float(q)
            rows.sort(key=lambda r:(r['P_value'],r['TF']))
            for i,r in enumerate(rows):r['Rank']=i+1
            write_csv(dest/'TF_ranking.csv',rows)
            record.update(Status='complete',Reason='',n_TFs=len(rows),elapsed_seconds=time.time()-started)
    except Exception as error:
        record.update(Status='failed',Reason=str(error));
        with (dest/'LISA2_execution.log').open('a') as log:traceback.print_exc(file=log)
    (dest/'status.json').write_text(json.dumps(record,indent=2));return record

def main():
    import fcntl
    params=json.loads(Path(sys.argv[1]).read_text());out=Path(sys.argv[2]);data=Path(params['data_path'])
    if data.suffix=='.h5':data=data.parent
    if not (data/'hg38_1000_2.0.h5').is_file():raise FileNotFoundError(str(data/'hg38_1000_2.0.h5'))
    lock=(out/'.lisa_execution.lock').open('w')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:raise RuntimeError('A LISA2 worker already owns this output directory')
    lock.write(str(os.getpid()));lock.flush();DataInterface.data_path=str(data)
    package=Path(lisa.__file__).resolve().parent
    genes=GeneSet.from_refseq(str(package/'genomes/hg38.refseq'),DataInterface.load_genome('hg38',1000))
    status={};jobs_by_lineage={}
    for lineage,celltypes in params['lineages'].items():
        jobs_by_lineage[lineage]=[]
        for ct,query in celltypes.items():
            dest=out/lineage/'celltypes'/slug(ct);dest.mkdir(parents=True,exist_ok=True)
            mapped=sorted(set(genes.match_user_provided_genes(query).get_symbols()));mapping=[]
            for g in query:
                match=genes.match_user_provided_genes([g]);mapping.append({'Input_gene':g,'Mapped_symbols':';'.join(sorted(set(match.get_symbols()))),'Mapped':len(match)>0})
            write_csv(dest/'gene_mapping.csv',mapping);(dest/'mapped_genes.txt').write_text('\n'.join(mapped)+'\n')
            signature=hashlib.sha256(json.dumps({'mapped':mapped,'assays':params['assays'],'seed':params['seed'],'rp_map':params['rp_map'],'data':str(data),'species':'hg38','background_strategy':params['background_strategy'],'num_background_genes':params['num_background_genes'],'worker_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},sort_keys=True).encode()).hexdigest()
            record={'Lineage':lineage,'Celltype':ct,'n_input_genes':len(query),'n_mapped_genes':len(mapped),'mapping_rate':sum(x['Mapped'] for x in mapping)/len(query),'Minimum_mapped_genes':20,'signature':signature}
            previous=json.loads((dest/'status.json').read_text()) if (dest/'status.json').exists() else {}
            if len(mapped)<20:record.update(Status='insufficient_genes',Reason='LISA2 requires >=20 mapped protein-coding genes; no genes added')
            elif previous.get('Status')=='complete' and previous.get('signature')==signature and (dest/'TF_ranking.csv').exists():
                record.update(Status='complete',Reason='Matching completed result reused',n_TFs=previous['n_TFs'],elapsed_seconds=previous.get('elapsed_seconds',0))
            else:
                record.update(Status='pending',Reason='Queued for full LISA2 assays');jobs_by_lineage[lineage].append((record,mapped,params,str(dest)))
            status[(lineage,ct)]=record;(dest/'status.json').write_text(json.dumps(record,indent=2))
    def save_status():
        records=list(status.values());write_csv(out/'celltype_run_status.csv',records,sorted(set().union(*(r.keys() for r in records))))
    save_status();jobs=[]
    while any(jobs_by_lineage.values()):
        for lineage in jobs_by_lineage:
            if jobs_by_lineage[lineage]:jobs.append(jobs_by_lineage[lineage].pop(0))
    max_workers=max(1,min(int(params.get('jobs',4)),len(jobs)))
    print('Eligible unfinished LISA2 queries:',len(jobs),'parallel workers:',max_workers,flush=True)
    if jobs:
        with ProcessPoolExecutor(max_workers=max_workers) as executor:
            tasks={executor.submit(predict_one,j):(j[0]['Lineage'],j[0]['Celltype']) for j in jobs}
            for future in as_completed(tasks):
                key=tasks[future]
                try:record=future.result()
                except Exception as error:record={**status[key],'Status':'failed','Reason':str(error)}
                status[key]=record;save_status();print(record,flush=True)
    versions={p:pkg_resources.get_distribution(p).version for p in ['lisa2','numpy','scipy','h5py','scikit-learn']}
    (out/'lisa_environment.json').write_text(json.dumps({'python':sys.version,'versions':versions,'lisa_module':str(package),'data_path':str(data),'parameters':params,'worker_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},indent=2))

if __name__=='__main__':main()
