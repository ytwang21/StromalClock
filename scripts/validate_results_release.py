#!/usr/bin/env python3
"""Validate the public five-figure release from real aggregate evidence.

Full clinical prediction pairs remain outside this repository. Their local metric
recalculation receipt is reported separately from checks actually rerun here.
"""
from pathlib import Path
import hashlib,json,re
from zipfile import ZipFile
from urllib.parse import unquote
import numpy as np,pandas as pd
from scipy.stats import hypergeom,pearsonr,spearmanr,mannwhitneyu,t as student_t
from statsmodels.stats.multitest import multipletests
ROOT=Path(__file__).resolve().parents[1]
P=ROOT
from release_layout import figure_dir as fig, MODULES
CHECKS=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p,**kw):return pd.read_csv(ROOT/p if isinstance(p,str) else p,**kw)
def check(name,a,b=True,source=None,tol=1e-8):
 a=np.asarray(a);b=np.asarray(b)
 ok=a.shape==b.shape and (np.allclose(a,b,rtol=tol,atol=tol,equal_nan=True) if a.dtype.kind in 'biuf' and b.dtype.kind in 'biuf' else np.array_equal(a,b))
 CHECKS.append(dict(check=name,passed=bool(ok),n_values=int(a.size)))
 if not ok:raise AssertionError(name)
def family(d,group,p,q,label,*source):
 for key,g in d.groupby(group,dropna=False,sort=False):
  g=g[g[p].notna()]
  if len(g):check(label+' '+str(key),multipletests(g[p],method='fdr_bh')[1],g[q].values)
def main():
 release=json.loads((ROOT/'audit/current_release.json').read_text());check('Five current figures',release['figure_count'],5)
 for name in MODULES.values():check('Current figure module '+name,(ROOT/name).is_dir())
 for name in ['Paper_Figure_Redistribution','F3_ds_analysis','F5_durg_gwas','F5_drug_gwas','StromalClock_Rebenchmark_2026']:check('Retired root absent '+name,not (ROOT/name).exists())
 homepage=(ROOT/'README.md').read_text()
 for heading,expected in [('Model Overview','F2_ModelPerformance/figures/panels/Fig2A_workflow.png'),('Model Performance','F2_ModelPerformance/figures/panels/Fig2F_external_benchmark.png')]:
  section=homepage.split('## '+heading+'\n',1)[1].split('\n## ',1)[0]
  images=re.findall(r'!\[[^]]*\]\(([^)]+)\)',section)
  check('Homepage '+heading+' image',[unquote(x) for x in images],[expected])
 check('Requested stable-aging labels','| Stable aging genes | 662 | 360 |' in homepage and '| Stable aging celltypes | 28 | 24 |' in homepage)
 assets=read('audit/released_assets.csv').fillna('');masters=read('audit/figure_manifest.csv')
 for r in masters.to_dict('records'):
  p=ROOT/r['figure_file'];check('Master hash '+r['figure_file'],sha(p),r['sha256'])
  a=assets[assets.repository_file.eq(r['figure_file'])].iloc[0];check('Master unchanged '+r['figure_file'],r['sha256'],a.source_sha256)
 check('Ten master PNG/PDF files',len(masters),10)
 for r in assets[assets.get('edition',pd.Series('',index=assets.index)).eq(release.get('packaging_date',release['date']))].to_dict('records'):
  p=ROOT/r['repository_file'];check('Current asset hash '+r['repository_file'],sha(p),r['sha256'])
  check('Current asset size '+r['repository_file'],p.stat().st_size,int(r['bytes']))
  if r['kind']=='figure':check('Original image bytes '+r['repository_file'],r['sha256'],r['source_sha256'])
 evidence=read('evidence/evidence_registry.csv').fillna('');check('Evidence count',len(evidence),release['evidence_records']);check('Evidence IDs unique',evidence.claim_id.nunique(),release['evidence_records'])
 for path in evidence.public_evidence_file.unique():
  if path:check('Public evidence resolves '+path,(ROOT/path).is_file())
 check('No clinical record IDs in evidence',not bool(re.search(r'\bGSM\d+|sample_id=|cellid=',evidence.to_csv(index=False))))
 s=read('results/current_clock_summary.csv');fit=read(fig(2)/'source_data/ElasticNet_final_fit_metrics.csv');ext=read(fig(2)/'source_data/external_metrics_long.csv')
 for lin,short,n,ng,nstates,nz in [('Fibroblast','Fibro',724,662,28,645),('Endothelial','Endo',375,360,24,338)]:
  d=read(f'F3_Model features/tables/{short}/current_performance_first/performance_first_features.csv')
  check(lin+' feature identities/counts',[len(d),d.Gene.nunique(),d.Celltype.nunique(),int(d.source_nonzero.sum())],[n,ng,nstates,nz])
  check(lin+' bootstrap denominator',d.bootstrap_n.to_numpy(),np.full(n,1500));check(lin+' bootstrap frequency',d.selection_frequency,d.selection_count/1500)
  a=s[s.lineage.eq(lin)].iloc[0];f=fit[fit.lineage.eq(lin)].iloc[0];e=ext[ext.lineage.eq(lin)&ext.model.eq('ElasticNet')].iloc[0]
  check(lin+' current source metric table',[a.development_n,a.development_R2,a.development_MAE],[f['n'],f.R2,f.MAE]);check(lin+' current external metric table',[a.external_n,a.external_R2,a.external_MAE],[e['n'],e.R2,e.MAE])
  genes=read(fig(3)/f'source_data/C_{lin}_gene_AgingSets_membership.csv');cols=['SenMayo','CellAge','SigRS','SenUp','AgingAtlas','ASIG','GenAge'];check(lin+' seven-set memberships',genes[cols].sum(axis=1),genes.n_sets);check(lin+' annotated union',int(genes.n_sets.gt(0).sum()),174 if short=='Fibro' else 77)
 check('Fourteen methods × two lineages',len(ext),28);check('External sample counts',ext.groupby('lineage')['n'].unique().map(list).to_dict(),{'Fibroblast':[93],'Endothelial':[77]})
 check('EN alone adapted',set(ext[ext.n_adapt.gt(0)].model),{'ElasticNet'})
 d=read('F3_Model features/data/overall_enrichment_all_tests.csv.gz')
 check('Pathway hypergeometric',hypergeom.sf(d.Overlap-1,d.Universe_size,d.Set_size,d.Query_size),d.P_value)
 family(d,['lineage','Database'],'P_value','FDR','Pathway BH')
 d=read(fig(3)/'source_data/Fig3E_all_TF_tests.csv');check('TF hypergeometric',hypergeom.sf(d.n_overlap-1,d.n_background,d.n_targets,d.n_query),d.P_value);family(d,['lineage'],'P_value','FDR','TF BH')
 sig=d[d.FDR<.05];check('Only two separate TF discoveries',sorted(zip(sig.TF,sig.Celltype)),[('BMAL1','eFibro_COL6A3_pan'),('CLOCK','eFibro_COL6A3_pan')])
 for lin in ['fibro','endo']:
  d=read(f'F1_StromalAtlas/data/{lin}_all_trend_tests.csv');family(d,['cohort','Level'],'P_adjusted','FDR_adjusted','Composition adjusted BH '+lin)
 # Current GWAS edition: preserve reference-mode families and audit sensitivity separately.
 src=P/'F4_GWAS analysis/tables/gwas_enrichment/all_results.csv.gz';d=read(src)
 family(d,['gene_set','method'],'p_value','FDR','Full-score reference BH',src)
 family(d,['gene_set','method'],'strict_p_value','FDR_all_testable','Full-score all-testable BH',src)
 hg=d[d.method.eq('hypergeom')&d.p_value.notna()]
 check('Full-score reference hypergeometric',hypergeom.sf(hg.Inter-1,hg.N_background,hg.n_trait_genes,hg.M_input),hg.p_value,src)
 hg=d[d.method.eq('hypergeom')&d.strict_p_value.notna()]
 check('Full-score background-restricted hypergeometric',hypergeom.sf(hg.Inter-1,hg.N_background,hg.n_trait_genes,hg.M_input_in_background),hg.strict_p_value,src)
 check('Scored GWAS datasets',d.GWAS_ID.nunique(),830,src)
 for row in read(fig(4)/'source_data/B_gene_set_evidence_counts.csv').to_dict('records'):
  for method,col in [('hypergeom','HG_q25'),('mannwhitney','MW_q25')]:
   n=int((d.gene_set.eq(row['gene_set'])&d.method.eq(method)&d.FDR.le(.25)).sum());check('GWAS count '+row['gene_set']+method,n,row[col],src)
 for lin in ['Fibroblast','Endothelial']:
  src=P/f'F4_GWAS analysis/tables/expanded_traits/GWASCatalog/by_gene_set/{lin}__all/hypergeom_all.csv.gz';c=read(src)
  family(c,['gene_set'],'p_value','FDR','Catalog reference BH',src);family(c,['gene_set'],'strict_p_value','FDR_all_testable','Catalog all-testable BH',src)
  check('Catalog label coverage '+lin,len(c),54745,src)
  z=c[c.p_value.notna()];check('Catalog HG '+lin,hypergeom.sf(z.Inter-1,z.N_background,z.n_trait_genes,z.M_input),z.p_value,src)
  z=c[c.strict_p_value.notna()];check('Catalog sensitivity HG '+lin,hypergeom.sf(z.Inter-1,z.N_background,z.n_trait_genes,z.M_input_in_background),z.strict_p_value,src)
  disp=read(fig(4)/'source_data/G_Catalog_aging_displayed_tests.csv');disp=disp[disp.gene_set.eq(lin+'__all')]
  for row in disp.to_dict('records'):
   g=c[c.trait.eq(row['trait'])].iloc[0]
   for k in ['Inter','p_value','FDR','FDR_all_testable']:check('Catalog plotted '+lin+row['trait']+k,g[k],row[k],src)
 src=fig(4)/'source_data/D_all_shared_genes.csv';shared=read(src);check('Shared blood-trait genes',len(shared),179,src)
 shown=read(fig(4)/'source_data/D_shared_genes_displayed.csv');check('Blood-trait displayed genes',len(shown),18,src)
 for row in shown.to_dict('records'):
  for k in shared.columns[1:]:check('Blood gene '+row['Gene']+k,shared.set_index('Gene').loc[row['Gene'],k],row[k],src)
 src=fig(4)/'source_data/E_MW_lineage_effects.csv';z=read(src)
 effect=z.statistic/(z.n_measured_rows*z.n_background_rows)
 if 'probability_superiority' in z:check('MW probability effect',effect,z.probability_superiority,src)
 pt=read(fig(4)/'source_data/F_displayed_gene_statistics.csv');tests=read(fig(4)/'source_data/F_displayed_MW_tests.csv')
 for row in tests.to_dict('records'):
  g=pt[pt.GWAS_ID.eq(row['GWAS_ID'])&pt.gene_set.eq(row['gene_set'])];a=g[g['group'].eq('Stable')].ZSTAT;b=g[g['group'].eq('Other')].ZSTAT
  check('Measured MW '+row['GWAS_ID'],mannwhitneyu(a,b,alternative='greater').pvalue,row['p_value'],fig(4)/'source_data/F_displayed_gene_statistics.csv')
  original=d[d.GWAS_ID.eq(row['GWAS_ID'])&d.gene_set.eq(row['gene_set'])&d.method.eq('mannwhitney')].iloc[0];check('MW plotted q '+row['GWAS_ID'],row['FDR'],original.FDR,src)
 for row in read(fig(4)/'source_data/C_displayed_full_score_tests.csv').to_dict('records'):
  g=d[d.GWAS_ID.eq(row['GWAS_ID'])&d.gene_set.eq(row['gene_set'])&d.method.eq('hypergeom')].iloc[0]
  check('Landscape HG '+row['gene_set']+row['GWAS_ID'],row['FDR_HG'],g.FDR,src)
  q=d[d.GWAS_ID.eq(row['GWAS_ID'])&d.gene_set.eq(row['gene_set'])&d.method.eq('mannwhitney')].iloc[0].FDR
  check('Landscape MW '+row['gene_set']+row['GWAS_ID'],row['FDR_MW'],q,src)
 d=read('F5_Drug response/tables/all_drug_signature_tests.csv');check('Export rows and finite tests',[len(d),int(d.P_value.notna().sum())],[18024,18012]);check('Ineligible profile coverage',d[d.P_value.isna()].N_cell_lines.to_numpy(),np.full(12,27));d=d[d.P_value.notna()].copy()
 family(d,['Query'],'P_value','FDR_query','Drug per-query BH');check('Drug raw global BH',multipletests(d.P_value,method='fdr_bh')[1],d.FDR_global);check('Drug adjusted global BH',multipletests(d.Lineage_adjusted_P,method='fdr_bh')[1],d.Adjusted_FDR_global)
 flag=(d.FDR_query<.1)&(d.FDR_global<.1)&(d.Adjusted_FDR_global<.1)&d.Coverage_eligible
 for col in ['Pearson_r','Lineage_adjusted_r','Spearman_rho','Median_AUC_r','MTS010_preferred_r']:flag&=d[col]<0
 check('Robust-negative exact flags',flag.to_numpy(),d.Robust_negative.to_numpy());check('Fifty-six robust pairs',int(flag.sum()),56)
 for letter in 'FGHI':
  g=read(fig(5)/f'source_data/{letter}_measured_cell_line_points.csv');r=d[d.Query.eq(g.Query.iloc[0])&d.broad_id.eq(g.broad_id.iloc[0])].iloc[0];raw=pearsonr(g.Score,g.AUC);z=np.column_stack([np.ones(len(g)),pd.get_dummies(g.OncotreeLineage,drop_first=True,dtype=float).values]);x=g.Score-z@np.linalg.lstsq(z,g.Score,rcond=None)[0];y=g.AUC-z@np.linalg.lstsq(z,g.AUC,rcond=None)[0]
  check('Measured drug case '+letter,[len(g),raw.statistic,raw.pvalue,pearsonr(x,y).statistic,spearmanr(g.Score,g.AUC).statistic],[r.N_cell_lines,r.Pearson_r,r.P_value,r.Lineage_adjusted_r,r.Spearman_rho])
  ci=np.tanh(np.arctanh(raw.statistic)+np.array([-1,1])*1.959963984540054/np.sqrt(len(g)-3));check('Drug case CI '+letter,ci,r[['Pearson_CI_low','Pearson_CI_high']].to_numpy(dtype=float))
 supp=read('audit/supplementary_figure_manifest.csv');check('Eight supporting PNG/PDF masters',len(supp),8)
 for row in supp.to_dict('records'):
  check('Supporting master hash '+row['figure_file'],sha(ROOT/row['figure_file']),row['sha256'])
  receipt=assets[assets.repository_file.eq(row['figure_file'])].iloc[0]
  check('Supporting original bytes '+row['figure_file'],row['sha256'],receipt.source_sha256)
 S=ROOT/'F1_StromalAtlas/supplementary_figures';sf=S/'1.data_filtering/data';m=read(sf/'benchmark_metrics.csv')
 check('Filtering benchmark row count',len(m),3024)
 for col,got in [('Recall',m.TP/(m.TP+m.FN)),('Accuracy',(m.TP+m.TN)/(m.TP+m.FP+m.FN+m.TN)),('Precision',m.TP/(m.TP+m.FP)),('F1',2*m.TP/(2*m.TP+m.FP+m.FN))]:check('Supp1 '+col,got.fillna(0),m[col])
 comp=read(sf/'supp_fig2/proportion_comparison.csv');summ=read(sf/'supp_fig2/summary_by_cohort_lineage_method.csv')
 for row in summ.to_dict('records'):
  g=comp[comp.cohort.eq(row['cohort'])&comp.lineage.eq(row['lineage'])&comp.method.eq(row['method'])]
  for col in ['difference_pp','predicted_to_reference_ratio']:check('Supp2 '+row['cohort']+row['lineage']+row['method']+col,g[col].median(),row['median_'+col])
 graph=read(S/'2.batch correction_celltype annotation/batch correction/source_data/graph_benchmark.csv')
 check('Three integration methods',graph.method.nunique(),3)
 for lin in ['fibro','endo']:
  annotation=read(S/f'2.batch correction_celltype annotation/celltype annotation/source_data/{lin}_annotation_suffix_audit.csv')
  check('Suffix cluster count '+lin,len(annotation),55 if lin=='fibro' else 44);check('Suffix rule '+lin,annotation.suffix_matches_rule.to_numpy(),np.full(len(annotation),True))
  # The source retains all cluster annotations; no per-cell cache is exported.
 recheck=read('audit/source_recheck.csv');check('Scientific source hashes stable at export',recheck.loc[recheck.role.ne('background runtime status'),'changed'].astype(bool).sum(),0)
 render=json.loads((ROOT/'audit/docx_rendering_report.json').read_text());check('Five public Word render receipts',len(render['documents']),5)
 for r in render['documents']:
  check('Word receipt '+r['docx'],sha(ROOT/r['docx']),r['docx_sha256']);check('PDF receipt '+r['pdf'],sha(ROOT/r['pdf']),r['pdf_sha256']);check('Source text recovered '+r['docx'],r['source_text_blocks_found'],r['source_text_blocks_checked']);check('No out-of-page text '+r['docx'],r['out_of_page_text_spans'],0);check('Rendered hyperlinks '+r['docx'],r['hyperlink_targets_found'],r['hyperlink_targets_checked']);check('Visual review '+r['docx'],r['visual_review'],'all pages inspected; no clipping or table overflow observed')
  with ZipFile(ROOT/r['docx']) as z:check('Editable Word package '+r['docx'],z.testzip() is None)
 report=dict(packaging_date=release.get('packaging_date',release['date']),status='passed',edition=release['date'],public_checks=len(CHECKS),local_private_source_checks_reported_separately=release['local_statistical_checks'],main_figures=5,supplementary_figures=4,evidence_records=len(evidence),raw_clinical_predictions_exported=False,word_rendering='current hash-bound Word/PDF receipts; visual review completed')
 (ROOT/'audit/results_release_validation.json').write_text(json.dumps(report,indent=2)+'\n');pd.DataFrame(CHECKS).to_csv(ROOT/'audit/results_release_checks.csv',index=False);print(json.dumps(report,indent=2))
if __name__=='__main__':main()
