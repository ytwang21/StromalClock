#!/usr/bin/env python3
"""Validate the public five-figure release from real aggregate evidence.

Full clinical prediction pairs remain outside this repository. Their local metric
recalculation receipt is reported separately from checks actually rerun here.
"""
from pathlib import Path
import hashlib,json,re
from zipfile import ZipFile
import numpy as np,pandas as pd
from scipy.stats import hypergeom,pearsonr,spearmanr,mannwhitneyu,t as student_t
from statsmodels.stats.multitest import multipletests
ROOT=Path(__file__).resolve().parents[1]
F=ROOT/'Paper_Figure_Redistribution/Main_Fig'
CHECKS=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p,**kw):return pd.read_csv(ROOT/p if isinstance(p,str) else p,**kw)
def check(name,a,b=True,tol=1e-8):
 a=np.asarray(a);b=np.asarray(b)
 ok=a.shape==b.shape and (np.allclose(a,b,rtol=tol,atol=tol,equal_nan=True) if a.dtype.kind in 'biuf' and b.dtype.kind in 'biuf' else np.array_equal(a,b))
 CHECKS.append(dict(check=name,passed=bool(ok),n_values=int(a.size)))
 if not ok:raise AssertionError(name)
def family(d,group,p,q,label):
 for key,g in d.groupby(group,dropna=False,sort=False):
  g=g[g[p].notna()]
  if len(g):check(label+' '+str(key),multipletests(g[p],method='fdr_bh')[1],g[q].values)
def main():
 release=json.loads((ROOT/'audit/current_release.json').read_text());check('Five current figures',release['figure_count'],5)
 assets=read('audit/released_assets.csv').fillna('');masters=read('audit/figure_manifest.csv')
 for r in masters.to_dict('records'):
  p=ROOT/r['figure_file'];check('Master hash '+r['figure_file'],sha(p),r['sha256'])
  a=assets[assets.repository_file.eq(r['figure_file'])].iloc[0];check('Master unchanged '+r['figure_file'],r['sha256'],a.source_sha256)
 check('Ten master PNG/PDF files',len(masters),10)
 for r in assets[assets.get('edition',pd.Series('',index=assets.index)).eq(release['date'])].to_dict('records'):
  p=ROOT/r['repository_file'];check('Current asset hash '+r['repository_file'],sha(p),r['sha256'])
  check('Current asset size '+r['repository_file'],p.stat().st_size,int(r['bytes']))
  if r['kind']=='figure':check('Original image bytes '+r['repository_file'],r['sha256'],r['source_sha256'])
 evidence=read('evidence/evidence_registry.csv').fillna('');check('Evidence count',len(evidence),278);check('Evidence IDs unique',evidence.claim_id.nunique(),278)
 for path in evidence.public_evidence_file.unique():
  if path:check('Public evidence resolves '+path,(ROOT/path).is_file())
 check('No clinical record IDs in evidence',not bool(re.search(r'\bGSM\d+|sample_id=|cellid=',evidence.to_csv(index=False))))
 s=read('results/current_clock_summary.csv');fit=read(F/'Fig2/source_data/ElasticNet_final_fit_metrics.csv');ext=read(F/'Fig2/source_data/external_metrics_long.csv')
 for lin,short,n,ng,nstates,nz in [('Fibroblast','Fibro',724,662,28,645),('Endothelial','Endo',375,360,24,338)]:
  d=read(f'TabulaStromal_Rebenchmark_2026/tables/{short}/current_performance_first/performance_first_features.csv')
  check(lin+' feature identities/counts',[len(d),d.Gene.nunique(),d.Celltype.nunique(),int(d.source_nonzero.sum())],[n,ng,nstates,nz])
  check(lin+' bootstrap denominator',d.bootstrap_n.to_numpy(),np.full(n,1500));check(lin+' bootstrap frequency',d.selection_frequency,d.selection_count/1500)
  a=s[s.lineage.eq(lin)].iloc[0];f=fit[fit.lineage.eq(lin)].iloc[0];e=ext[ext.lineage.eq(lin)&ext.model.eq('ElasticNet')].iloc[0]
  check(lin+' current source metric table',[a.development_n,a.development_R2,a.development_MAE],[f['n'],f.R2,f.MAE]);check(lin+' current external metric table',[a.external_n,a.external_R2,a.external_MAE],[e['n'],e.R2,e.MAE])
  genes=read(F/f'Fig3/source_data/C_{lin}_gene_AgingSets_membership.csv');cols=['SenMayo','CellAge','SigRS','SenUp','AgingAtlas','ASIG','GenAge'];check(lin+' seven-set memberships',genes[cols].sum(axis=1),genes.n_sets);check(lin+' annotated union',int(genes.n_sets.gt(0).sum()),174 if short=='Fibro' else 77)
 check('Fourteen methods × two lineages',len(ext),28);check('External sample counts',ext.groupby('lineage')['n'].unique().map(list).to_dict(),{'Fibroblast':[93],'Endothelial':[77]})
 check('EN alone adapted',set(ext[ext.n_adapt.gt(0)].model),{'ElasticNet'})
 d=read('Paper_Figure_Redistribution/data/overall_enrichment_all_tests.csv.gz')
 check('Pathway hypergeometric',hypergeom.sf(d.Overlap-1,d.Universe_size,d.Set_size,d.Query_size),d.P_value)
 family(d,['lineage','Database'],'P_value','FDR','Pathway BH')
 d=read(F/'Fig3/source_data/Fig3E_all_TF_tests.csv');check('TF hypergeometric',hypergeom.sf(d.n_overlap-1,d.n_background,d.n_targets,d.n_query),d.P_value);family(d,['lineage'],'P_value','FDR','TF BH')
 sig=d[d.FDR<.05];check('Only two separate TF discoveries',sorted(zip(sig.TF,sig.Celltype)),[('BMAL1','eFibro_COL6A3_pan'),('CLOCK','eFibro_COL6A3_pan')])
 for lin in ['fibro','endo']:
  d=read(f'Paper_Figure_Redistribution/data/{lin}_all_trend_tests.csv');family(d,['cohort','Level'],'P_adjusted','FDR_adjusted','Composition adjusted BH '+lin)
 src='F5_durg_gwas/GWAS/tables/expanded_traits/GWASCatalog/all_results.csv.gz'
 d=read(src,usecols=['gene_set','aging_explicit','N_background','M_input_in_background','n_trait_genes','Inter','strict_p_value','FDR_all_testable']);z=d[d.strict_p_value.notna()]
 check('Catalog strict hypergeometric',hypergeom.sf(z.Inter-1,z.N_background,z.n_trait_genes,z.M_input_in_background),z.strict_p_value);family(d,['gene_set'],'strict_p_value','FDR_all_testable','Catalog BH')
 counts=read(F/'Fig4/source_data/A_gene_set_evidence_counts.csv')
 for r in counts.to_dict('records'):check('Catalog labels '+r['gene_set'],int((d.gene_set.eq(r['gene_set'])&d.FDR_all_testable.lt(.05)).sum()),r['Catalog_q05'])
 check('No corrected explicit-aging Catalog result',int((d.aging_explicit&d.FDR_all_testable.lt(.05)).sum()),0)
 d=read(F/'Fig4/source_data/C_iFibro_all_significant_tests.csv');check('FADS2 concentration',int(d.inter_genes.fillna('').str.split(';').map(lambda x:'FADS2' in x).sum()),1622)
 d=read('F5_durg_gwas/GWAS/tables/gwas_enrichment/sc2GWAS_all_results.csv.gz');d=d[d.method.eq('mannwhitney')];family(d,['gene_set'],'strict_p_value','FDR_all_testable','Scored-GWAS MW BH');check('Three scored-GWAS discoveries',int(d.FDR_all_testable.lt(.05).sum()),3)
 points=read(F/'Fig4/source_data/F_gene_ZSTAT_displayed_distributions.csv')
 for r in read(F/'Fig4/source_data/F_scored_GWAS_all_q05_tests.csv').to_dict('records'):
  g=points[points.GWAS_ID.eq(r['GWAS_ID'])&points.gene_set.eq(r['gene_set'])];check('Measured MW '+r['GWAS_ID'],mannwhitneyu(g[g.Group.eq('Stable genes')].ZSTAT,g[g.Group.eq('Other genes')].ZSTAT,alternative='greater').pvalue,r['p_value'])
 d=read('F5_durg_gwas/Drug/drug_response/tables/all_drug_signature_tests.csv');check('Export rows and finite tests',[len(d),int(d.P_value.notna().sum())],[18024,18012]);check('Ineligible profile coverage',d[d.P_value.isna()].N_cell_lines.to_numpy(),np.full(12,27));d=d[d.P_value.notna()].copy()
 family(d,['Query'],'P_value','FDR_query','Drug per-query BH');check('Drug raw global BH',multipletests(d.P_value,method='fdr_bh')[1],d.FDR_global);check('Drug adjusted global BH',multipletests(d.Lineage_adjusted_P,method='fdr_bh')[1],d.Adjusted_FDR_global)
 flag=(d.FDR_query<.1)&(d.FDR_global<.1)&(d.Adjusted_FDR_global<.1)&d.Coverage_eligible
 for col in ['Pearson_r','Lineage_adjusted_r','Spearman_rho','Median_AUC_r','MTS010_preferred_r']:flag&=d[col]<0
 check('Robust-negative exact flags',flag.to_numpy(),d.Robust_negative.to_numpy());check('Fifty-six robust pairs',int(flag.sum()),56)
 for letter in 'EFGH':
  g=read(F/f'Fig5/source_data/{letter}_measured_cell_line_points.csv');r=d[d.Query.eq(g.Query.iloc[0])&d.broad_id.eq(g.broad_id.iloc[0])].iloc[0];raw=pearsonr(g.Score,g.AUC);z=np.column_stack([np.ones(len(g)),pd.get_dummies(g.OncotreeLineage,drop_first=True,dtype=float).values]);x=g.Score-z@np.linalg.lstsq(z,g.Score,rcond=None)[0];y=g.AUC-z@np.linalg.lstsq(z,g.AUC,rcond=None)[0]
  check('Measured drug case '+letter,[len(g),raw.statistic,raw.pvalue,pearsonr(x,y).statistic,spearmanr(g.Score,g.AUC).statistic],[r.N_cell_lines,r.Pearson_r,r.P_value,r.Lineage_adjusted_r,r.Spearman_rho])
  ci=np.tanh(np.arctanh(raw.statistic)+np.array([-1,1])*1.959963984540054/np.sqrt(len(g)-3));check('Drug case CI '+letter,ci,r[['Pearson_CI_low','Pearson_CI_high']].to_numpy(dtype=float))
 render=json.loads((ROOT/'audit/docx_rendering_report.json').read_text());check('Five public Word render receipts',len(render['documents']),5)
 for r in render['documents']:
  check('Word receipt '+r['docx'],sha(ROOT/r['docx']),r['docx_sha256']);check('PDF receipt '+r['pdf'],sha(ROOT/r['pdf']),r['pdf_sha256']);check('Source text recovered '+r['docx'],r['source_text_blocks_found'],r['source_text_blocks_checked']);check('No out-of-page text '+r['docx'],r['out_of_page_text_spans'],0);check('Rendered hyperlinks '+r['docx'],r['hyperlink_targets_found'],r['hyperlink_targets_checked']);check('Visual review '+r['docx'],r['visual_review'],'all pages inspected; no clipping or table overflow observed')
  with ZipFile(ROOT/r['docx']) as z:check('Editable Word package '+r['docx'],z.testzip() is None)
 report=dict(status='passed',edition=release['date'],public_checks=len(CHECKS),local_private_source_checks_reported_separately=release['local_statistical_checks'],main_figures=5,evidence_records=len(evidence),raw_clinical_predictions_exported=False,word_rendering='current hash-bound Word/PDF receipts; visual review completed')
 (ROOT/'audit/results_release_validation.json').write_text(json.dumps(report,indent=2)+'\n');pd.DataFrame(CHECKS).to_csv(ROOT/'audit/results_release_checks.csv',index=False);print(json.dumps(report,indent=2))
if __name__=='__main__':main()
