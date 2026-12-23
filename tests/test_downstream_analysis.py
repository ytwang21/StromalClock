"""Exercise the portable downstream algorithms without external downloads.

The small scored-GWAS inputs below are synthetic and are never study results.
Current public feature CSVs separately verify exact signature construction.
"""
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
import numpy as np
import pandas as pd
from scipy.stats import hypergeom,pearsonr

ROOT=Path(__file__).resolve().parents[1]

def load(name,relative):
    path=ROOT/relative;sys.path.insert(0,str(path.parent))
    try:
        spec=importlib.util.spec_from_file_location(name,path);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module
    finally:sys.path.pop(0)

class DownstreamAnalysisTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.gwas=load('portable_gwas','F4_GWAS analysis/scripts/run_gwas.py')
        cls.drug=load('portable_drug','F5_Drug response/scripts/run_drug_response.py')

    def test_exact_sixteen_gwas_gene_sets_from_public_features(self):
        with tempfile.TemporaryDirectory() as tmp:
            sets,meta=self.gwas.build_sets(Path(tmp))
        self.assertEqual(len(sets),16)
        self.assertEqual(len(sets['Fibroblast__all']),662)
        self.assertEqual(len(sets['Endothelial__all']),360)
        self.assertEqual(meta.n_features[meta.gene_set.eq('Fibroblast__all')].item(),724)

    def test_hypergeom_zero_overlap_and_measured_row_rules(self):
        gwas=self.gwas
        scores=pd.DataFrame({'GENE':list('ABCDEFGH'),'P':[.001,.01,.02,.3,.5,.6,.7,.8],'ZSTAT':[4.,3.,2.,0.,-.5,-1.,.1,.2]})
        metadata=pd.DataFrame([dict(GWAS_ID='SYNTHETIC_ONLY',trait='Synthetic test',domain='synthetic',source='synthetic',aging_explicit=False,aging_broad_proxy=False,eye_disease=False,brain_disease=False)])
        sets={'measured':{'A','B','C','OUTSIDE'},'zero_overlap':{'F','G','H'},'too_small':{'A'}}
        with tempfile.TemporaryDirectory() as tmp:
            result=gwas.compute_scores(Path(tmp),sets,{'SYNTHETIC_ONLY':scores},metadata,set(scores.GENE),SimpleNamespace(gene_p_cutoff=.05,zstat_cutoff=1.5))
        a=result[(result.gene_set=='measured')&(result.method=='hypergeom')].iloc[0]
        self.assertAlmostEqual(a.p_value,hypergeom.sf(2,8,4,3))
        self.assertAlmostEqual(a.strict_p_value,hypergeom.sf(2,8,3,3))
        z=result[(result.gene_set=='zero_overlap')&(result.method=='hypergeom')].iloc[0]
        self.assertTrue(np.isnan(z.p_value));self.assertTrue(np.isnan(z.FDR));self.assertEqual(z.strict_p_value,1.)
        small=result[(result.gene_set=='too_small')&(result.method=='mannwhitney')].iloc[0]
        self.assertTrue(np.isnan(small.p_value));self.assertEqual(small.status,'FEWER_THAN_3_MEASURED_ROWS')

    def test_exact_drug_signatures_retain_zero_weight_features(self):
        with tempfile.TemporaryDirectory() as tmp:
            sets,info=self.drug.gene_sets(Path(tmp),lambda gene:gene)
            audit=pd.read_csv(Path(tmp)/'audit/model_verification.csv')
        self.assertEqual(len(sets),12)
        self.assertEqual(len(sets['Fibroblast__Global']),662)
        self.assertEqual(len(sets['Endothelial__Global']),360)
        self.assertEqual(audit.N_zero_weight.tolist(),[79,37])
        self.assertFalse(audit.Source_coefficients_verified.any())
        self.assertEqual(info[info.Scope=='global'].N_source_nonzero_features.tolist(),[645,338])

    def test_drug_ssgsea_matches_explicit_integration(self):
        report=self.drug.validate_ssgsea()
        self.assertIsInstance(report,dict)
        values=np.array([.1,2.,.3,4.,1.5])
        self.assertTrue(np.isfinite(self.drug.ss_es(values,[np.array([0,3])],.25)).all())

    def test_pairwise_drug_correlation_excludes_missing_pairs(self):
        x=np.arange(40,dtype=float);y=2*x+np.sin(x);y[3]=np.nan
        actual=self.drug.corr(x,y,minimum=30)
        expected=pearsonr(x[np.isfinite(y)],y[np.isfinite(y)])
        self.assertEqual(actual[2],39)
        self.assertAlmostEqual(actual[0],expected.statistic)
        self.assertAlmostEqual(actual[1],expected.pvalue)

    def test_generated_replay_artifacts_include_configured_inputs(self):
        import ast,json
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)
            self.gwas.build_notebook(out,SimpleNamespace(source_base=out))
            args=SimpleNamespace(min_lines=30,min_genes=5,min_coverage=.5,tau=.25,fdr=.1,top_drugs=20)
            self.drug.documents(out,args)
            for name in ['Stable_aging_GWAS_pipeline.ipynb','drug_response_pipeline.ipynb']:
                nb=json.loads((out/name).read_text())
                for cell in nb['cells']:
                    if cell['cell_type']=='code':ast.parse(''.join(cell['source']))
                self.assertIn('--hgnc',''.join(nb['cells'][-1]['source']))
            self.assertIn('--source-base',''.join(json.loads((out/'Stable_aging_GWAS_pipeline.ipynb').read_text())['cells'][-1]['source']))
            subprocess.run(['bash','-n',str(out/'run_nohup.sh')],check=True)

    def test_portable_clis_load_from_another_working_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            for relative in ['F4_GWAS analysis/scripts/run_gwas.py','F5_Drug response/scripts/run_drug_response.py']:
                run=subprocess.run([sys.executable,str(ROOT/relative),'--help'],cwd=tmp,text=True,capture_output=True)
                self.assertEqual(run.returncode,0,run.stderr)
                self.assertIn('--fibro-features',run.stdout);self.assertIn('--hgnc',run.stdout)

if __name__=='__main__':unittest.main()
