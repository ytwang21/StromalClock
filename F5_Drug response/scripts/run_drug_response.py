#!/usr/bin/env python3
"""StromalClock stable-gene signatures versus measured PRISM drug response.
Adapted from MetroTIME/aliyun/drug_response.ipynb: ssGSEA -> pairwise Pearson
correlation with drug AUC -> negative-correlation candidates -> drug metadata.
All fits use independent CCLE cancer lines, never claim stromal clinical efficacy.
"""
from pathlib import Path
from collections import defaultdict
from datetime import datetime
from concurrent.futures import ThreadPoolExecutor
import shlex
import argparse,json,hashlib,logging,sys,os,re,time,shutil,urllib.request,platform
import numpy as np
import pandas as pd
from scipy.stats import rankdata,pearsonr,spearmanr,t as tdist,norm
import joblib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
PARENT=Path(__file__).resolve().parents[1]
REPO=PARENT.parent
DEFAULT=REPO/'outputs/drug_response'
FEATURE_SOURCES={lin:REPO/'F3_Model features/tables'/short/'current_performance_first/performance_first_features.csv' for lin,short in [('Fibroblast','Fibro'),('Endothelial','Endo')]}
SOURCE_BUNDLES={}
TOP5={'Fibroblast':['eFibro_COL6A3_pan','Myfibro_TAGLN_pan','Myfibro_CALD1_pan','qFibro_CLU_pan','Myfibro_FMN1_eye'],
'Endothelial':['VenEC_DKK3_eye','EndoMT_CFD_pan','CapEC_ESAM_pan','ArtEC_ABCB1_brain','ArtEC_LDB2_pan']}
REFERENCE=None
SOURCES={24667905:['OmicsExpressionProteinCodingGenesTPMLogp1.csv','Model.csv'],9393293:['secondary-screen-dose-response-curve-parameters.csv','secondary-screen-cell-line-info.csv','secondary-screen-readme.txt']}
LINKS={'CCLE':'https://plus.figshare.com/articles/dataset/DepMap_23Q4_Public/24667905','PRISM':'https://doi.org/10.6084/m9.figshare.9393293.v4','GSVA':'https://bioconductor.org/packages/release/bioc/vignettes/GSVA/inst/doc/GSVA.html','PRISM study':'https://doi.org/10.1038/s43018-019-0018-6'}
LOG=logging.getLogger('drug_response')

def sha(path,algorithm='sha256'):
 h=hashlib.new(algorithm)
 with Path(path).open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def dump(data,path):
 path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(data,indent=2,ensure_ascii=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+'\n')
def csv(data,path):
 path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);data.to_csv(path,index=False)
def bh(p):
 p=np.asarray(p,float);good=np.isfinite(p);out=np.full(len(p),np.nan);v=p[good]
 if len(v):
  idx=np.argsort(v);q=np.minimum.accumulate((v[idx]*len(v)/np.arange(1,len(v)+1))[::-1])[::-1];z=np.empty(len(v));z[idx]=np.minimum(q,1);out[good]=z
 return out

def fetch(out,offline=False,workers=8):
 res=out/'resources';res.mkdir(parents=True,exist_ok=True);records=[]
 for article,names in SOURCES.items():
  snap=res/f'figshare_article_{article}.json'
  if snap.exists():obj=json.loads(snap.read_text())
  elif offline:raise FileNotFoundError(snap)
  else:
   with urllib.request.urlopen(f'https://api.figshare.com/v2/articles/{article}',timeout=120) as r:obj=json.load(r)
   dump(obj,snap)
  for name in names:
   f=next(v for v in obj['files'] if v['name']==name);dest=res/name
   if not dest.exists() or dest.stat().st_size!=f['size']:
    if offline:raise FileNotFoundError('Offline: missing or incomplete '+str(dest))
    LOG.info('Downloading %s (%d bytes)',name,f['size'])
    # Resumable ranges; each range must be explicitly confirmed by the server.
    if f['size']>32*1024**2:
     req=urllib.request.Request(f['download_url']+'?probe='+str(time.time_ns()),headers={'Range':'bytes=0-0'})
     with urllib.request.urlopen(req,timeout=180) as r:
      if r.status!=206:raise RuntimeError('Range request unsupported; provide complete official file locally')
      url=r.url
     chunk=8*1024**2;tasks=[]
     for i,start in enumerate(range(0,f['size'],chunk)):
      end=min(start+chunk,f['size'])-1;part=res/(name+f'.range{i:03d}')
      if not part.exists() or part.stat().st_size!=end-start+1:tasks.append((start,end,part))
     def get(task):
      start,end,part=task
      for attempt in range(4):
       try:
        request=urllib.request.Request(f['download_url']+'?range='+str(start)+'&v='+str(time.time_ns()),headers={'Range':f'bytes={start}-{end}'})
        with urllib.request.urlopen(request,timeout=180) as r,part.with_suffix(part.suffix+'.tmp').open('wb') as w:
         if r.status!=206 or not r.headers.get('Content-Range','').startswith(f'bytes {start}-{end}/'):raise RuntimeError('Wrong Content-Range')
         shutil.copyfileobj(r,w,1024*1024)
        temp=part.with_suffix(part.suffix+'.tmp');assert temp.stat().st_size==end-start+1;temp.replace(part);return
       except Exception:
        if attempt==3:raise
        time.sleep(2)
     with ThreadPoolExecutor(max_workers=workers) as pool:list(pool.map(get,tasks))
     temp=dest.with_suffix(dest.suffix+'.part')
     with temp.open('wb') as w:
      for i in range((f['size']+chunk-1)//chunk):
       with (res/(name+f'.range{i:03d}')).open('rb') as r:shutil.copyfileobj(r,w,1024*1024)
     temp.replace(dest)
    else:
     with urllib.request.urlopen(f['download_url']+'?v='+str(time.time_ns()),timeout=180) as r,dest.open('wb') as w:shutil.copyfileobj(r,w)
   assert sha(dest,'md5')==f['computed_md5'],'Official MD5 mismatch: '+name
   records.append(dict(File=name,Article=article,Version=obj['version'],URL=f['download_url'],Bytes=dest.stat().st_size,MD5=f['computed_md5'],SHA256=sha(dest),DOI=obj.get('doi','')))
 csv(pd.DataFrame(records),res/'resource_manifest.csv');return res

class Symbols:
 def __init__(self,path):
  d=pd.read_csv(path,sep='\t',dtype=str).fillna('');d=d[d.status.eq('Approved')];self.approved=set(d.symbol.str.upper());a=defaultdict(set)
  for r in d.itertuples():
   for v in (r.alias_symbol+'|'+r.prev_symbol).split('|'):
    if v:a[v.upper()].add(r.symbol.upper())
  self.alias={k:next(iter(v)) for k,v in a.items() if len(v)==1}
 def __call__(self,g):
  g=re.sub(r'\s*\([^)]*\)\s*$','',str(g)).strip().upper()
  return g if g in self.approved else self.alias.get(g,g)

def gene_sets(out,symbols):
 sets={};info=[];audit=[];features=[];inputs=[]
 for lin,src in FEATURE_SOURCES.items():
  f=pd.read_csv(src)
  expected=724 if lin=='Fibroblast' else 375
  if len(f)!=expected or f.feature.duplicated().any():raise ValueError('Invalid current stable feature table: '+lin)
  verified=False;bundle_path=SOURCE_BUNDLES.get(lin);bundle={}
  if bundle_path:
   bundle=joblib.load(bundle_path)
   assert f.feature.tolist()==bundle['selected_features']
   np.testing.assert_allclose(f.source_model_coefficient,bundle['model'].coef_,rtol=1e-12,atol=1e-12)
   verified=True;inputs.append(bundle_path)
  f['Canonical_gene']=f.Gene.map(symbols);f['Lineage']=lin;features.append(f)
  counts=f.groupby('Celltype').size().sort_values(ascending=False);chosen=TOP5[lin]
  assert all(ct in counts for ct in chosen);assert min(counts.loc[chosen])>=max(counts.drop(chosen))
  inputs.append(src)
  audit.append(dict(Lineage=lin,Feature_table_schema_verified=True,Feature_order_verified=verified,Source_coefficients_verified=verified,N_features=len(f),N_genes=f.Canonical_gene.nunique(),N_zero_weight=int(f.source_model_coefficient.eq(0).sum()),Model=str(bundle_path) if bundle_path else 'not supplied; no model-object verification claimed',Model_ID=bundle.get('model_id'),Scope='ALL selected stable features, including zero source coefficients; no TF filtering'))
  for i,ct in enumerate(['Global']+chosen):
   d=f if ct=='Global' else f[f.Celltype.eq(ct)];key=lin+'__'+ct;sets[key]=set(d.Canonical_gene)
   info.append(dict(Query=key,Lineage=lin,Scope='global' if ct=='Global' else 'celltype',Celltype=ct,Rank=i,N_features=len(d),N_genes=len(sets[key]),N_source_nonzero_features=int(d.source_model_coefficient.ne(0).sum())))
   path=out/lin/('global' if ct=='Global' else 'celltypes/'+ct);(path/'gene_sets').mkdir(parents=True,exist_ok=True)
   (path/'gene_sets/stable_aging_genes.txt').write_text('\n'.join(sorted(sets[key]))+'\n');csv(d,path/'tables/stable_features.csv')
 csv(pd.DataFrame(info),out/'tables/query_gene_sets.csv');csv(pd.concat(features),out/'tables/stable_features.csv');csv(pd.DataFrame(audit),out/'audit/model_verification.csv')
 csv(pd.DataFrame([dict(Path=str(p),Bytes=p.stat().st_size,SHA256=sha(p)) for p in inputs]),out/'audit/input_manifest.csv')
 return sets,pd.DataFrame(info)

def responses(res,out):
 file=res/'secondary-screen-dose-response-curve-parameters.csv';use=['broad_id','depmap_id','screen_id','auc','name','moa','target','disease.area','indication','phase','passed_str_profiling']
 raw=pd.read_csv(file,usecols=use,low_memory=False);raw['auc']=pd.to_numeric(raw.auc,errors='coerce');passed=raw.passed_str_profiling.astype(str).str.upper().eq('TRUE')
 ok=passed&raw.auc.notna()&np.isfinite(raw.auc)&raw.auc.ge(0)&raw.depmap_id.notna()&raw.broad_id.notna();d=raw[ok].copy()
 # Notebook used maximum AUC per cell-line/drug, not mean. Retain this as primary.
 grouped=d.groupby(['depmap_id','broad_id'],sort=False);maxauc=grouped.auc.max().unstack();median=grouped.auc.median().unstack()
 prefer=d.assign(screen_priority=d.screen_id.eq('MTS010').astype(int)).sort_values(['screen_priority','auc'],ascending=[False,False]).drop_duplicates(['depmap_id','broad_id']);recommended=prefer.pivot(index='depmap_id',columns='broad_id',values='auc').reindex(index=maxauc.index,columns=maxauc.columns)
 def join(v):return '; '.join(sorted(set(str(x).strip() for x in v if pd.notna(x) and str(x).strip())))
 annot=d.groupby('broad_id',sort=False).agg({k:join for k in ['name','moa','target','disease.area','indication','phase']}).reset_index()
 def cat(x):
  vals=str(x).lower();cancer=any(s in vals for s in ['cancer','carcinoma','malign','leukemia','lymphoma','myeloma','sarcoma','tumor','melanoma'])
  return 'Cancer indication annotated' if cancer else 'Other indication annotated' if vals and vals!='nan' else 'Unannotated'
 annot['Indication_category']=annot['disease.area'].map(cat);csv(annot,out/'resources/drug_annotations.csv')
 qc=dict(N_raw_rows=len(raw),N_QC_rows=len(d),N_excluded_STR=int((~passed).sum()),N_excluded_other=int((passed&~ok).sum()),N_cell_lines=maxauc.shape[0],N_drug_batch_IDs=maxauc.shape[1],Primary_duplicate_policy='max AUC per depmap_id/broad_id, matching reference notebook',Sensitivity_policies=['median duplicate AUC','prefer MTS010 per official PRISM README; otherwise maximal AUC'],AUC_above_1_retained=True,Negative_AUC_excluded=True)
 dump(qc,out/'audit/PRISM_quality_control.json');csv(d.groupby(['depmap_id','broad_id']).size().rename('N_records').reset_index(),out/'audit/duplicate_measurements.csv')
 for name,table in [('primary_max_AUC',maxauc),('median_AUC',median),('MTS010_preferred_AUC',recommended)]:table.to_csv(out/'intermediate'/(name+'.csv.gz'))
 return maxauc,median,recommended,annot

def expression(res,cellids,symbols,out):
 path=res/'OmicsExpressionProteinCodingGenesTPMLogp1.csv';blocks=[]
 for chunk in pd.read_csv(path,index_col=0,chunksize=100):
  d=chunk.loc[chunk.index.isin(cellids)]
  if len(d):blocks.append(d)
 X=pd.concat(blocks);assert not X.index.duplicated().any();original=X.columns.tolist();X.columns=[symbols(v) for v in X.columns]
 # Merge duplicate canonical symbols by their mean on the supplied log2(TPM+1) scale.
 X=X.T.groupby(level=0,sort=True).mean().T
 finite=np.isfinite(X.to_numpy()).all(0);variable=X.std(axis=0,ddof=1).gt(1e-10).to_numpy();keep=finite&variable
 audit=pd.DataFrame(dict(Gene=X.columns,Finite_all_cells=finite,Variable=variable,Retained=keep));csv(audit,out/'audit/expression_gene_filter.csv')
 X=X.loc[:,keep];csv(pd.DataFrame(dict(Original_header=original,Canonical_gene=[symbols(v) for v in original])),out/'audit/CCLE_gene_symbol_mapping.csv');X.to_pickle(out/'intermediate/CCLE_expression_matched.pkl.gz',compression='gzip')
 model=pd.read_csv(res/'Model.csv').set_index('ModelID');meta=model.reindex(X.index).copy();meta['ModelID']=meta.index;meta['OncotreeLineage']=meta.OncotreeLineage.fillna('Unknown');csv(meta,out/'intermediate/matched_cell_line_metadata.csv')
 assert meta.OncotreeLineage.notna().all();return X,meta

def ss_es(values,gene_indices,tau=.25):
 """Integrated weighted hit-minus-miss empirical CDF, equivalent to ssGSEA.
 Gene ranks are ascending (1=lowest expression); order is descending. Average
 ranks handle ties, with deterministic symbol order as the secondary key.
 """
 ranks=rankdata(values,method='average');order=np.argsort(-ranks,kind='stable');position=np.empty(len(values),int);position[order]=np.arange(len(values));N=len(values);scores=[]
 for idx in gene_indices:
  k=len(idx)
  if k==0 or k==N:scores.append(np.nan);continue
  distance=N-position[idx];w=ranks[idx]**tau
  scores.append(np.sum(w*distance)/np.sum(w)-(N*(N+1)/2-np.sum(distance))/(N-k))
 return scores

def validate_ssgsea():
 rng=np.random.default_rng(20261215);v=np.round(rng.normal(size=80),1);idx=np.array([2,5,10,11,25]);observed=ss_es(v,[idx])[0]
 ranks=rankdata(v);order=np.argsort(-ranks,kind='stable');hit=np.isin(order,idx);w=ranks[order]**.25;expected=np.cumsum(hit*w/np.sum(hit*w)-(~hit)/(len(v)-len(idx))).sum();np.testing.assert_allclose(observed,expected,rtol=1e-11,atol=1e-11)
 try:
  from gseapy.algorithm import enrichment_score
  check=enrichment_score(order.astype(str),ranks[order],idx.astype(str),weighted_score_type=.25,nperm=0,single=True,scale=False)[0];np.testing.assert_allclose(observed,check,rtol=1e-10,atol=1e-10);engine_check=True
 except ImportError:engine_check=None
 return dict(Explicit_CDF_agreement=True,GSEApy_ssGSEA_ES_agreement=engine_check,Tie_rule='average rank, deterministic gene-symbol secondary ordering',Tau=.25)

def scores(X,sets,info,out,args):
 genes=pd.Index(X.columns);mapped={key:sorted(gs&set(genes)) for key,gs in sets.items()};indices=[genes.get_indexer(mapped[k]) for k in sets];coverage=[]
 for row in info.itertuples():
  ng=len(mapped[row.Query]);coverage.append(dict(Query=row.Query,Requested_genes=len(sets[row.Query]),Measured_genes=ng,Coverage=ng/len(sets[row.Query]),Missing_genes=';'.join(sorted(sets[row.Query]-set(genes))),Coverage_eligible=ng>=args.min_genes and ng/len(sets[row.Query])>=args.min_coverage))
 csv(pd.DataFrame(coverage),out/'audit/gene_set_coverage.csv')
 raw=np.array([ss_es(v,indices,args.tau) for v in X.to_numpy()]);span=np.nanmax(raw)-np.nanmin(raw);assert span>0;sc=pd.DataFrame(raw/span,index=X.index,columns=list(sets))
 # One common range normalization, as GSVA ssGSEA; correlation invariant to this positive constant.
 pd.DataFrame(raw,index=X.index,columns=list(sets)).to_csv(out/'intermediate/ssGSEA_raw_ES.csv');sc.to_csv(out/'intermediate/ssGSEA_normalized_scores.csv');dump(dict(Method='ssGSEA integrated empirical CDF; not GSVA kernel method',Tau=args.tau,Normalization='Divide by global ES range across all 12 sets and matched cancer lines',ES_range=float(span),Background_genes=len(genes),Max_set_size='No truncation: retain full Global signatures above the reference 500-gene cap',Score_interpretation='Relative abundance of stable genes; NOT chronological age, senescence, or predicted drug efficacy'),out/'audit/ssGSEA_parameters.json');return sc,pd.DataFrame(coverage)

def corr(x,y,minimum=30):
 valid=np.isfinite(x)&np.isfinite(y);x=np.asarray(x)[valid];y=np.asarray(y)[valid];n=len(x)
 if n<minimum or np.std(x)<1e-12 or np.std(y)<1e-12:return np.nan,np.nan,n
 r=float(np.corrcoef(x,y)[0,1]);p=float(2*tdist.sf(abs(r)*np.sqrt((n-2)/max(1e-15,1-r*r)),n-2));return r,p,n

def partial(x,y,groups,minimum=30):
 valid=np.isfinite(x)&np.isfinite(y);x=np.asarray(x)[valid];y=np.asarray(y)[valid];g=np.asarray(groups)[valid];n=len(x);codes,classes=pd.factorize(g);ng=len(classes);df=n-ng-1
 if n<minimum or df<10:return np.nan,np.nan,n,ng,df
 counts=np.bincount(codes);a=x-np.bincount(codes,weights=x)[codes]/counts[codes];b=y-np.bincount(codes,weights=y)[codes]/counts[codes]
 if np.std(a)<1e-12 or np.std(b)<1e-12:return np.nan,np.nan,n,ng,df
 r=float(np.corrcoef(a,b)[0,1]);p=float(2*tdist.sf(abs(r)*np.sqrt(df/max(1e-15,1-r*r)),df));return r,p,n,ng,df

def correlations(sc,auc,median,recommended,meta,annot,coverage,args,out):
 rows=[];groups=meta.OncotreeLineage.to_numpy();cov=coverage.set_index('Query')
 for query in sc:
  LOG.info('Drug associations: %s',query);x=sc[query].to_numpy();eligible=bool(cov.loc[query,'Coverage_eligible'])
  for drug in auc:
   y=auc[drug].to_numpy();r,p,n=corr(x,y,args.min_lines)
   if not eligible:r=p=np.nan
   valid=np.isfinite(x)&np.isfinite(y);rho,sp=(spearmanr(x[valid],y[valid]) if n>=args.min_lines and np.std(y[valid])>1e-12 else (np.nan,np.nan))
   pr,pp,_,nt,df=partial(x,y,groups,args.min_lines);rm,pm,_=corr(x,median[drug].to_numpy(),args.min_lines);rr,ppref,_=corr(x,recommended[drug].to_numpy(),args.min_lines)
   low=high=np.nan
   if np.isfinite(r) and n>3:
    z=np.arctanh(np.clip(r,-.999999999,.999999999));delta=norm.ppf(.975)/np.sqrt(n-3);low,high=np.tanh([z-delta,z+delta])
   rows.append(dict(Query=query,broad_id=drug,N_cell_lines=n,N_lineages=nt,Pearson_r=r,P_value=p,Pearson_CI_low=low,Pearson_CI_high=high,Spearman_rho=rho,Spearman_P=sp,Lineage_adjusted_r=pr,Lineage_adjusted_P=pp,Adjusted_df=df,Median_AUC_r=rm,MTS010_preferred_r=rr,Median_AUC_P=pm,MTS010_preferred_P=ppref,Coverage_eligible=eligible))
 d=pd.DataFrame(rows)
 for p,q in [('P_value','FDR_query'),('Lineage_adjusted_P','Adjusted_FDR_query'),('Spearman_P','Spearman_FDR_query')]:d[q]=d.groupby('Query')[p].transform(lambda v:bh(v))
 d['FDR_global']=bh(d.P_value);d['Adjusted_FDR_global']=bh(d.Lineage_adjusted_P);d['FDR05']=d.FDR_query.lt(.05);d['FDR10']=d.FDR_query.lt(.10)
 d['Negative_candidate']=d.Pearson_r.lt(0)&d.FDR_query.lt(args.fdr)&d.Coverage_eligible
 d['Robust_negative']=d.Negative_candidate&d.FDR_global.lt(args.fdr)&d.Lineage_adjusted_r.lt(0)&d.Adjusted_FDR_global.lt(args.fdr)&d.Spearman_rho.lt(0)&d.Median_AUC_r.lt(0)&d.MTS010_preferred_r.lt(0)
 d=d.merge(annot,on='broad_id',how='left',validate='many_to_one');csv(d,out/'tables/all_drug_signature_tests.csv');csv(d[d.Robust_negative],out/'tables/robust_negative_candidates.csv');return d

def sensitivity(query,chosen,sc,auc,meta,args,out):
 rows=[];groups=meta.OncotreeLineage.to_numpy();x=sc[query].to_numpy()
 for row in chosen.itertuples():
  y=auc[row.broad_id].to_numpy()
  for tissue in sorted(set(groups)):
   ix=groups!=tissue;r,p,n=corr(x[ix],y[ix],args.min_lines);rows.append(dict(Query=query,broad_id=row.broad_id,Excluded_lineage=tissue,Pearson_r=r,P_value=p,N_cell_lines=n,Same_negative_direction=r<0 if np.isfinite(r) else np.nan))
  for tissue in sorted(set(groups)):
   ix=groups==tissue;r,p,n=corr(x[ix],y[ix],10)
   if np.isfinite(r):rows.append(dict(Query=query,broad_id=row.broad_id,Within_lineage=tissue,Pearson_r=r,P_value=p,N_cell_lines=n))
 table=pd.DataFrame(rows);csv(table,out/'tables/selected_drug_lineage_sensitivity.csv');return table

def style():
 plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Liberation Sans','DejaVu Sans'],'font.size':9,'axes.titlesize':11,'axes.labelsize':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'pdf.fonttype':42,'ps.fonttype':42,'figure.facecolor':'white'})
 logging.getLogger('fontTools').setLevel(logging.WARNING)
def save(fig,stem):
 stem.parent.mkdir(parents=True,exist_ok=True)
 for ext in ['.png','.pdf']:fig.savefig(stem.with_suffix(ext),dpi=320,bbox_inches='tight',pad_inches=.12)
 plt.close(fig)

def plotting(query,info,d,sc,auc,X,meta,sets,symbols,args,out):
 path=out/info.Lineage/('global' if info.Celltype=='Global' else 'celltypes/'+info.Celltype);table=d[d.Query.eq(query)].copy();table=table.sort_values(['FDR_query','Pearson_r']);csv(table,path/'tables/drug_response_all_tests.csv');csv(table[table.Negative_candidate],path/'tables/negative_candidates.csv');csv(table[table.Robust_negative],path/'tables/robust_negative_candidates.csv')
 negative=table[table.Pearson_r.lt(0)].sort_values(['FDR_query','Pearson_r']).drop_duplicates('name');top=negative.head(args.top_drugs).copy();top['Display_status']=np.where(top.Negative_candidate,'FDR-passing candidate','Exploratory; does not pass query FDR');csv(top,path/'tables/displayed_drugs.csv')
 fig,ax=plt.subplots(figsize=(8.5,max(3,len(top)*.30+1)))
 if len(top):
  yy=np.arange(len(top));colors=['#3B7C9F' if v else '#D2D9DE' for v in top.Negative_candidate];ax.barh(yy,top.Pearson_r,color=colors,height=.72)
  ax.errorbar(top.Pearson_r,yy,xerr=[top.Pearson_r-top.Pearson_CI_low,top.Pearson_CI_high-top.Pearson_r],fmt='none',ecolor='#3D3D3D',lw=.65)
  ax.set_yticks(yy,[str(v.name)+' | '+str(v.target)[:65]+('…' if len(str(v.target))>65 else '') for v in top.itertuples()],fontsize=8);ax.invert_yaxis();ax.axvline(0,color='#555555',lw=.6);ax.set_xlabel('Pearson r: ssGSEA score vs measured drug AUC')
  ax.legend(handles=[Line2D([],[],color='#3B7C9F',lw=6,label=f'Query FDR < {args.fdr:g}'),Line2D([],[],color='#D2D9DE',lw=6,label='Exploratory')],frameon=False,loc='lower right',fontsize=7)
 else:ax.axis('off');ax.text(.05,.5,'No evaluable negative drug association')
 ax.set_title(info.Lineage+' | '+info.Celltype,pad=12);save(fig,path/'figures/drug_response_top_candidates')
 fig,ax=plt.subplots(figsize=(5.8,4.6));v=table[table.Pearson_r.notna()&table.Lineage_adjusted_r.notna()];ax.scatter(v.Pearson_r,v.Lineage_adjusted_r,s=8,c=np.where(v.Robust_negative,'#BF5D66','#BAC4CB'),alpha=.65,rasterized=True);ax.axhline(0,c='#888888',lw=.6);ax.axvline(0,c='#888888',lw=.6);ax.plot([-.7,.7],[-.7,.7],ls='--',c='#999999',lw=.7);ax.set_xlabel('Unadjusted Pearson r');ax.set_ylabel('Cancer-lineage-adjusted Pearson r');ax.set_title(info.Celltype+' | tissue confounding check');save(fig,path/'figures/drug_response_robustness')
 selected=top.head(10);sens=sensitivity(query,selected,sc,auc,meta,args,path)
 if len(top):
  v=top.iloc[0];x=sc[query].to_numpy();y=auc[v.broad_id].to_numpy();valid=np.isfinite(x)&np.isfinite(y);fig,ax=plt.subplots(figsize=(6.6,4.8));groups=meta.OncotreeLineage;counts=groups.value_counts();major=set(counts.head(8).index);colors=plt.get_cmap('tab10')
  cats=list(counts.head(8).index)+['Other']
  for j,c in enumerate(cats):
   ix=valid&((groups.eq(c)) if c!='Other' else ~groups.isin(major)).to_numpy()
   if ix.any():ax.scatter(x[ix],y[ix],s=13,c=[colors(j%10)],alpha=.65,label=c,ec='none')
  if valid.sum()>=3:
   b=np.polyfit(x[valid],y[valid],1);xx=np.linspace(x[valid].min(),x[valid].max(),80);ax.plot(xx,np.polyval(b,xx),c='#333333',lw=1)
  ax.set_xlabel('Stable-gene ssGSEA score');ax.set_ylabel('Measured PRISM AUC');ax.set_title(f'{v["name"]} | r={v.Pearson_r:.2f}, q={v.FDR_query:.3g}, n={int(v.N_cell_lines)}');ax.legend(bbox_to_anchor=(1.02,1),loc='upper left',frameon=False,fontsize=7);save(fig,path/'figures/drug_response_score_vs_AUC')
 # Post-selection gene drivers: descriptive, never used to select the signature.
 genes=sorted(sets[query]&set(X.columns));drivers=[]
 for v in selected.itertuples():
  y=auc[v.broad_id].to_numpy();targets={symbols(g) for g in re.split(r'[,;|]',str(v.target)) if g and g!='nan'}
  for gene in genes:
   r,p,n=corr(X[gene].to_numpy(),y,args.min_lines);loading,_,_=corr(X[gene].to_numpy(),sc[query].to_numpy(),args.min_lines)
   drivers.append(dict(Query=query,broad_id=v.broad_id,Drug=v.name,Gene=gene,Pearson_r=r,P_value=p,N=n,Signature_loading_r=loading,Annotated_drug_target=gene in targets,Inference='Descriptive post-selection gene follow-up; not independent validation'))
 dr=pd.DataFrame(drivers)
 if len(dr):
  dr['FDR_postselection']=bh(dr.P_value);csv(dr,path/'tables/candidate_drug_gene_drivers.csv')
  hit=dr[dr.Annotated_drug_target].drop_duplicates(['broad_id','Gene']);csv(hit,path/'tables/candidate_stable_gene_target_annotation.csv')
  pick=dr.groupby('Gene').Signature_loading_r.first().abs().nlargest(25).index;mat=dr[dr.Gene.isin(pick)].pivot_table(index='Gene',columns='Drug',values='Pearson_r').reindex(pick);fig,ax=plt.subplots(figsize=(max(5,len(mat.columns)*.65+2),max(4,len(mat)*.23)));im=ax.imshow(mat,aspect='auto',cmap='RdBu_r',vmin=-.6,vmax=.6);ax.set_xticks(range(len(mat.columns)),mat.columns,rotation=55,ha='right',fontsize=7);ax.set_yticks(range(len(mat)),mat.index,fontsize=8);ax.set_title(info.Celltype+' | stable-gene response correlates');fig.colorbar(im,ax=ax,label='Gene expression–AUC Pearson r',fraction=.04);save(fig,path/'figures/drug_gene_response_heatmap')
 return dict(Query=query,Lineage=info.Lineage,Celltype=info.Celltype,N_tested=int(table.P_value.notna().sum()),N_negative_FDR=int(table.Negative_candidate.sum()),N_robust=int(table.Robust_negative.sum()),Top_drug=top.iloc[0]['name'] if len(top) else '',Top_r=top.iloc[0].Pearson_r if len(top) else np.nan,Top_query_FDR=top.iloc[0].FDR_query if len(top) else np.nan)

def overview(lin,info,d,args,out):
 queries=info[info.Lineage.eq(lin)].Query.tolist();z=d[d.Query.isin(queries)&d.Pearson_r.lt(0)];balanced=pd.concat([z[z.Query.eq(q)].sort_values(['FDR_query','Pearson_r']).drop_duplicates('name').head(5) for q in queries]);drugids=balanced.sort_values(['FDR_query','Pearson_r']).drop_duplicates('name').broad_id.tolist();matrix=d[d.Query.isin(queries)&d.broad_id.isin(drugids)].pivot(index='broad_id',columns='Query',values='Pearson_r').reindex(index=drugids,columns=queries);flags=d.set_index(['broad_id','Query']).FDR_query.to_dict();names=d.drop_duplicates('broad_id').set_index('broad_id')['name'];fig,ax=plt.subplots(figsize=(9,max(4,len(matrix)*.25+1)));im=ax.imshow(matrix,aspect='auto',cmap='RdBu_r',vmin=-.6,vmax=.6)
 ax.set_xticks(range(len(queries)),[q.split('__')[1] for q in queries],rotation=40,ha='right',fontsize=8);ax.set_yticks(range(len(matrix)),[names.loc[v] for v in matrix.index],fontsize=8)
 for i,drug in enumerate(matrix.index):
  for j,q in enumerate(queries):
   if flags.get((drug,q),1)<args.fdr:ax.text(j,i,'•',ha='center',va='center',fontsize=8)
 ax.set_title(lin+' | Global and Top5 stable-gene signatures');fig.colorbar(im,ax=ax,label='ssGSEA score–AUC Pearson r',fraction=.03);save(fig,out/lin/'figures/global_top5_drug_response_heatmap');csv(matrix.reset_index(),out/lin/'tables/global_top5_drug_response_heatmap.csv')

def report(out,summary,info,coverage,args):
 lines=['# StromalClock：stable aging gene sets 的药物响应关联','','## 方法与边界','','本流程按参考 notebook 的 ssGSEA→CCLE/PRISM AUC相关→药物注释流程实现，而不是药物靶基因交集筛选。分析单位是外部癌细胞系；癌细胞系的药敏不能直接等同正常Fibroblast/Endothelial衰老干预效果。','','### 基因集与输入','','两个细胞系分别使用全部stable features对应的去重基因（保留模型系数为0的feature），并按用户提供图片中总stable feature数排名取Top5，逐一分析。全局集合超过500基因时不截断，取消参考脚本的max.sz=500限制。不从Celltype名字推测marker或额外补入基因。', '',info.to_markdown(index=False),'','### 外部数据与评分','','DepMap 23Q4 v2全蛋白编码基因log2(TPM+1)表达，以及PRISM 19Q4 v4实测药物AUC；同一DepMap ModelID对齐。表达背景为匹配细胞系中有变化的全部检测基因，不只保留stable genes。标准化HGNC符号，重复符号取已提供log表达均值。平均秩与tau=.25计算ssGSEA经验CDF积分，再除以全部评分范围；与显式CDF计算及可用的GSEApy实现数值核对。所有模块均使用同一全转录组背景。','','### 相关与稳健性','','主要相关为参考代码的pairwise-complete Pearson：相同cell line–drug多次AUC取最大值。额外提供中位数AUC、优先MTS010（官方README推荐）的敏感性分析、Spearman和OncotreeLineage调整后的partial Pearson。STR失败、缺失/非有限/负AUC排除，>1 AUC不截断。至少'+str(args.min_lines)+'个细胞系；至少'+str(args.min_genes)+'个可测成员且基因覆盖率≥'+str(args.min_coverage)+'。','','BH校正包含所有正负相关药物：FDR_query为每个签名全部可检验药物，FDR_global跨全部12签名×药物；组织校正结果另有完整BH家族。候选阈值q<'+str(args.fdr)+'，同时保留q<.05标记。Robust_negative同时要求全局和校正全局FDR通过、Pearson/partial/Spearman及两种AUC汇总方向一致为负。该标签仍是外部癌细胞系中的候选，不是药物有效性验证。','','负相关：签名评分较高的癌细胞系AUC较低（更敏感）；正相关相反。签名由混合方向的stable genes组成，因此ssGSEA高分不等于年龄更老，也不能把负相关叫抗衰老。对筛出药物的逐基因和LOLO分析属于post-selection描述，P/FDR不当作独立验证。Broad phase=Launched不是已核实FDA批准；药物适应症沿用历史Broad注释，不推定当前审批状态。','','## 结果概览','',pd.DataFrame(summary).to_markdown(index=False),'','## 基因覆盖率','',coverage.to_markdown(index=False),'','## 图表与逐Celltype结果','']
 for lin in TOP5:
  lines+=['### '+lin,'','![综合热图]('+lin+'/figures/global_top5_drug_response_heatmap.png'+')','']
  for row in info[info.Lineage.eq(lin)].itertuples():
   folder=lin+('/global' if row.Celltype=='Global' else '/celltypes/'+row.Celltype);lines+=['#### '+row.Celltype,'','![药物排序]('+folder+'/figures/drug_response_top_candidates.png'+')','','[全量检验]('+folder+'/tables/drug_response_all_tests.csv)；[稳健候选]('+folder+'/tables/robust_negative_candidates.csv)。图中灰色条为未达query FDR门槛的探索结果。','']
 lines+=['## 与参考notebook的具体差异','','保留核心ssGSEA与Pearson逻辑，不再复制“相同代谢基因关联的模块”以扩大结果行数，因为此处12个签名定义明确。原Conpound_information.csv不存在，用原始PRISM自身name/target/moa/disease.area/indication/phase标注；不臆造chemo/targeted等手工分类。参考未计算P/FDR，本版补充全检验校正和组织混杂诊断。','','## 资源出处','']+[f'- [{k}]({v})' for k,v in LINKS.items()]+['','## 复现','','`run_drug_response.py --output <本目录> --offline` 使用已下载校验过的官方快照重算；去掉--offline可自动下载缺失资源。`drug_response_pipeline.ipynb`包含完整同源函数和执行入口。图均保存PNG/PDF，全量表不截断。']
 robust=pd.read_csv(out/'tables/robust_negative_candidates.csv')
 lines+=['## 优先核对的稳健关联（每个签名最多5项）','','以下为癌细胞系中的signature–AUC关联；历史phase/indication沿用PRISM原注释。相关不等于干预能逆转正常基质细胞衰老。','']
 for row in info.itertuples():
  chosen=robust[robust.Query.eq(row.Query)].sort_values(['Adjusted_FDR_global','FDR_global']).head(5)
  lines+=['### '+row.Query,'']
  if len(chosen):lines+=[chosen[['name','target','moa','phase','Pearson_r','FDR_global','Lineage_adjusted_r','Adjusted_FDR_global']].to_markdown(index=False),'']
  else:lines+=['没有通过预设全部稳健性条件的候选，未放宽阈值补充。','']
 (out/'Drug_response_results.md').write_text('\n'.join(lines)+'\n');(out/'README.md').write_text('# StromalClock drug response\n\n完整流程和结果见[Drug_response_results.md](Drug_response_results.md)。\n\n不是靶基因交集，也不是正常基质细胞抗衰老疗效预测。两个global与用户指定的10个Top5 Celltype分开分析。代码、资源快照、基因覆盖、相关全表和PNG/PDF均保存在本目录。\n')

def replay_arguments(out,args):
 command=['--output',str(out),'--hgnc',str(out/'resources/hgnc_complete_set.tsv'),'--fibro-features',str(FEATURE_SOURCES['Fibroblast']),'--endo-features',str(FEATURE_SOURCES['Endothelial']),'--offline']
 for flag,attribute in [('min-lines','min_lines'),('min-genes','min_genes'),('min-coverage','min_coverage'),('tau','tau'),('fdr','fdr'),('top-drugs','top_drugs')]:command+=['--'+flag,str(getattr(args,attribute))]
 for lin,flag in [('Fibroblast','fibro-source-bundle'),('Endothelial','endo-source-bundle')]:
  if lin in SOURCE_BUNDLES:command+=['--'+flag,str(SOURCE_BUNDLES[lin])]
 return command

def documents(out,args):
 import nbformat
 script=Path(__file__).resolve();code=script.read_text().rsplit("if __name__=='__main__':",1)[0]
 setup=f'from pathlib import Path\n__file__={str(script)!r}\n'
 nb=nbformat.v4.new_notebook(cells=[nbformat.v4.new_markdown_cell('# StromalClock measured drug-response pipeline\n\nComplete source and configured replay. These are cancer-cell associations, not stromal treatment effects.'),nbformat.v4.new_code_cell(setup),nbformat.v4.new_code_cell(code),nbformat.v4.new_code_cell(f'main({replay_arguments(out,args)!r})')])
 nb.metadata={'kernelspec':{'name':'python3','display_name':'Python 3','language':'python'}};nbformat.write(nb,out/'drug_response_pipeline.ipynb')
 (out/'requirements.txt').write_text('numpy\npandas\nscipy\nmatplotlib\njoblib\nscikit-learn\nnbformat\ntabulate\n# Optional cross-check: gseapy\n')
 command=shlex.join([sys.executable,str(script)]+replay_arguments(out,args))
 (out/'run_nohup.sh').write_text('#!/usr/bin/env bash\nset -euo pipefail\nnohup '+command+' > '+shlex.quote(str(out/'run.nohup.log'))+' 2>&1 &\necho "PID=$!"\n')

def main(argv=None):
 global REFERENCE
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--fibro-features',type=Path,default=FEATURE_SOURCES['Fibroblast']);ap.add_argument('--endo-features',type=Path,default=FEATURE_SOURCES['Endothelial']);ap.add_argument('--hgnc',type=Path,required=True);ap.add_argument('--fibro-source-bundle',type=Path);ap.add_argument('--endo-source-bundle',type=Path);ap.add_argument('--reference-notebook',type=Path);ap.add_argument('--check-inputs',action='store_true');ap.add_argument('--output',type=Path,default=DEFAULT);ap.add_argument('--offline',action='store_true');ap.add_argument('--download-workers',type=int,default=8);ap.add_argument('--min-lines',type=int,default=30);ap.add_argument('--min-genes',type=int,default=5);ap.add_argument('--min-coverage',type=float,default=.5);ap.add_argument('--tau',type=float,default=.25);ap.add_argument('--fdr',type=float,default=.10);ap.add_argument('--top-drugs',type=int,default=20);args=ap.parse_args(argv);out=args.output.resolve()
 FEATURE_SOURCES.update(Fibroblast=args.fibro_features.resolve(),Endothelial=args.endo_features.resolve());SOURCE_BUNDLES.clear()
 for lin,bundle in [('Fibroblast',args.fibro_source_bundle),('Endothelial',args.endo_source_bundle)]:
  if bundle:SOURCE_BUNDLES[lin]=bundle.resolve()
 REFERENCE=args.reference_notebook.resolve() if args.reference_notebook else None
 for path in list(FEATURE_SOURCES.values())+[args.hgnc]+list(SOURCE_BUNDLES.values()):
  if not path.is_file():ap.error('Required input is unavailable: '+str(path))
 if args.check_inputs:
  print(json.dumps(dict(feature_tables={lin:str(path) for lin,path in FEATURE_SOURCES.items()},hgnc=str(args.hgnc),downloads_performed=False,source_bundle_verification=bool(SOURCE_BUNDLES)),indent=2));return
 for name in ['resources','audit','tables','intermediate']: (out/name).mkdir(parents=True,exist_ok=True)
 style();logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s',handlers=[logging.StreamHandler(),logging.FileHandler(out/'pipeline.log')]);dump(dict(state='running',started=datetime.now().isoformat()),out/'run_status.json');dump(vars(args),out/'parameters.json');documents(out,args)
 try:
  if REFERENCE is not None and REFERENCE.exists():shutil.copy2(REFERENCE,out/'resources/reference_drug_response.ipynb')
  import scipy
  dump(dict(Python=sys.version,Numpy=np.__version__,Pandas=pd.__version__,Scipy=scipy.__version__,Matplotlib=matplotlib.__version__,Joblib=joblib.__version__,Platform=platform.platform()),out/'audit/environment.json')
  res=fetch(out,args.offline,args.download_workers);hgnc=args.hgnc.resolve()
  if not (res/hgnc.name).exists():shutil.copy2(hgnc,res/hgnc.name)
  symbols=Symbols(res/hgnc.name)
  sets,info=gene_sets(out,symbols);dump(validate_ssgsea(),out/'audit/ssGSEA_validation.json');LOG.info('12 signatures constructed from reviewed feature tables; optional model-object checks are recorded separately')
  auc,median,recommended,annot=responses(res,out);X,meta=expression(res,set(auc.index),symbols,out);ids=X.index.intersection(auc.index,sort=False);assert len(ids)>=args.min_lines
  X=X.loc[ids];meta=meta.loc[ids];auc=auc.reindex(ids);median=median.reindex(ids);recommended=recommended.reindex(ids);LOG.info('Matched %d cancer lines, %d expression genes, %d drugs',len(ids),X.shape[1],auc.shape[1])
  sc,coverage=scores(X,sets,info,out,args);d=correlations(sc,auc,median,recommended,meta,annot,coverage,args,out);summary=[]
  for row in info.itertuples():summary.append(plotting(row.Query,row,d,sc,auc,X,meta,sets,symbols,args,out))
  for lin in TOP5:overview(lin,info,d,args,out)
  sys.path.insert(0,str(Path(__file__).resolve().parent))
  import plot_integrated_drug_response
  plot_integrated_drug_response.main(['--input',str(out)])
  csv(pd.DataFrame(summary),out/'tables/analysis_summary.csv');report(out,summary,info,coverage,args)
  assert len(info)==12 and len(d)==12*auc.shape[1];assert d.N_cell_lines.le(len(ids)).all();assert d.FDR_query.dropna().between(0,1).all()
  validations=dict(Feature_tables_checked=True,Model_checks=bool(SOURCE_BUNDLES) and len(SOURCE_BUNDLES)==2,ssGSEA=validate_ssgsea(),N_requested_gene_sets=12,N_result_gene_sets=d.Query.nunique(),N_matched_cell_lines=len(ids),N_drug_IDs=auc.shape[1],N_pairs=len(d),N_tests=int(d.P_value.notna().sum()),N_untestable=int(d.P_value.isna().sum()),Pairwise_missingness_preserved=True,Positive_correlations_included_in_BH=True,All_outputs_observational=True)
  dump(validations,out/'audit/validation.json');documents(out,args);csv(pd.DataFrame([dict(File=str(p.relative_to(out)),Bytes=p.stat().st_size) for p in sorted(out.rglob('*')) if p.is_file()]),out/'output_manifest.csv');dump(dict(state='complete',finished=datetime.now().isoformat(),**validations,N_negative=int(d.Negative_candidate.sum()),N_robust=int(d.Robust_negative.sum())),out/'run_status.json');LOG.info('COMPLETE: %d tests, %d negative candidates, %d robust candidates',int(d.P_value.notna().sum()),d.Negative_candidate.sum(),d.Robust_negative.sum())
 except Exception as e:dump(dict(state='failed',error=repr(e),finished=datetime.now().isoformat()),out/'run_status.json');LOG.exception('Drug response failed');raise
if __name__=='__main__':main()
