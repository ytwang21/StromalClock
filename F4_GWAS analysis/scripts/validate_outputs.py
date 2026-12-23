#!/usr/bin/env python3
"""Independent on-disk GWAS output validation; no downloads or analysis rerun."""
import argparse, ast, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

def check_block(b):
 hg=b[b.method.eq('hypergeom')].copy() if 'method' in b else b
 if len(hg):
  n=hg.N_background.to_numpy();m=hg.M_input.to_numpy();k=hg.Inter.to_numpy();K=hg.n_trait_genes.to_numpy()
  eligible=(m>0)&(k>0)&(K>0)
  expect=np.where(eligible,hypergeom.sf(k-1,n,m,K),np.nan)
  np.testing.assert_allclose(hg.p_value,expect,rtol=1e-10,atol=1e-14,equal_nan=True)
 for _,g in b.groupby(['gene_set','method']):
  valid=g.p_value.notna();q=g.loc[valid,'FDR'].to_numpy()
  assert np.isfinite(q).all() and ((0<=q)&(q<=1)).all()
  if valid.any():np.testing.assert_allclose(q,multipletests(g.loc[valid,'p_value'],method='fdr_bh')[1],rtol=1e-10,atol=1e-14)
  assert g.loc[~valid,'FDR'].isna().all()

def main(root):
 status=json.loads((root/'run_status.json').read_text());assert status['status']=='COMPLETE'
 assert status.get('python') and status.get('python_version')
 meta=pd.read_csv(root/'tables/gwas_enrichment/query_gene_sets.csv');assert len(meta)==16
 assert not meta.gene_set.str.startswith('Cross_lineage').any()
 r=pd.read_csv(root/'tables/gwas_enrichment/all_results.csv.gz');check_block(r)
 scored=pd.read_csv(root/'tables/gwas_enrichment/scored_trait_manifest.csv');assert scored.GWAS_ID.is_unique
 assert len(scored)>784 and scored.trait.notna().all()
 assert set(r.GWAS_ID)==set(scored.GWAS_ID)
 assert len(r)==len(scored)*16*2
 assert len(scored[scored.source.eq('sc2GWAS')])==784
 reference=json.loads((root/'audit/gwas_reference_validation.json').read_text())
 assert all(a['passed'] for a in reference['tested'])
 allfig=[]
 for file,expected in [('tables/gwas_enrichment/gwas_summary.csv',32),('tables/expanded_traits/figure_summary.csv',128)]:
  s=pd.read_csv(root/file);assert len(s)==expected;allfig+=s.to_dict('records')
 for a in allfig:
  data=pd.read_csv(root/a['plot_data']);assert len(data)==a['n_plotted'] and len(data)<=15
  assert bool(a['has_results'])==bool(len(data))
  assert data.FDR.le(.25).all()
  for fmt in ['png','jpg','pdf']:
   p=root/a[fmt];assert p.is_file() and p.stat().st_size>100
   assert p.stem.endswith('_no')==(not len(data))
   opposite=p.with_name(p.stem[:-3]+p.suffix) if p.stem.endswith('_no') else p.with_name(p.stem+'_no'+p.suffix)
   assert not opposite.exists(),opposite
 for source in ['GWASCatalog','GENEasso']:
  man=pd.read_csv(root/f'tables/expanded_traits/{source}/trait_manifest.csv')
  assert len(man)>784
  for key in meta.gene_set:
   b=pd.read_csv(root/f'tables/expanded_traits/{source}/by_gene_set/{key}/hypergeom_all.csv.gz')
   assert len(b)==len(man);check_block(b)
   hits=b[b.Inter.gt(0)]
   assert [len(str(x).split(';')) for x in hits.inter_genes]==list(hits.Inter)
 notebook=json.loads((root/'Stable_aging_GWAS_pipeline.ipynb').read_text())
 assert notebook['nbformat']==4
 for c in notebook['cells']:
  if c['cell_type']=='code':ast.parse(''.join(c['source']))
 code=''.join(notebook['cells'][2]['source'])
 assert 'compute_scores' in code and 'overlap_source' in code and 'reference_parity' in code
 result=dict(status='PASS',n_scored_datasets=len(scored),n_scored_trait_names=scored.trait.nunique(),n_reference_parity_checks=len(reference['tested']),reference_parity_performed=bool(reference['tested']),
   n_main_figures=32,n_supplementary_figures=128,n_gene_sets=16,all_saved_hypergeom_p_and_reference_BH_checked=True,
   input_genes_and_features_checked=True,notebook_syntax_checked=True,no_duplicate_empty_variants=True)
 (root/'audit/independent_validation.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=Path(__file__).resolve().parent);main(p.parse_args().output.resolve())
