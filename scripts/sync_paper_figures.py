#!/usr/bin/env python3
"""Export the reviewed five-figure edition from an existing source project.

Copies original scientific PNG/PDF bytes and aggregate evidence only. Clinical
sample predictions, cell matrices, fitted models and unpublished full manuscript
sections are not exported. Rebuilding the scientific analyses requires the source
project and its separately governed inputs; this is a publication/export helper.
"""
from pathlib import Path
import argparse,csv,gzip,hashlib,json,re,shutil
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
DATE='2026-12-17'
EXCLUSIONS=['VenEC_CLU_eye_audit','F3_features/Age10_20_audit_20261117']
NAMES={1:'Fig1_StromalAtlas_main',2:'Fig2_StromalClock_ModelPerformance',3:'Fig3',4:'Fig4',5:'Fig5'}
TITLES={1:'Human stromal atlas and exploratory age composition',2:'StromalClock overview and chronological-age performance',3:'Stable features and functional/regulatory context',4:'Genetic trait context',5:'Measured cancer-cell drug-response associations'}
ASSETS={};MAPPING={}

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,text):
 p=ROOT/p;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(text.rstrip()+'\n')
def relative(p,project):
 try:return str(Path(p).resolve().relative_to(project.resolve()))
 except ValueError:
  try:return str(Path(p).resolve().relative_to(project.parent.resolve()))
  except ValueError:return re.sub(r'/(?:fs|data)/home/[^/]+/','<external-project>/',str(p))
def clean(text,project):
 for base,label in [(str(project.resolve()),'<PROJECT_ROOT>'),(str(project.parent.resolve()),'<PROJECT_PARENT>')]:text=text.replace(base,label)
 return re.sub(r'/(?:fs|data)/home/[^/]+/','<external-project>/',text)
def exported(src,dst,project,kind=None):
 src=Path(src);dst=ROOT/dst;assert src.is_file(),src
 assert not any(x in str(src) for x in EXCLUSIONS)
 dst.parent.mkdir(parents=True,exist_ok=True)
 binary=src.suffix.lower() in ['.png','.pdf','.jpg','.gz']
 if binary:shutil.copyfile(src,dst)
 else:
  text=clean(src.read_text(),project)
  if src.suffix=='.py':text=re.sub(r'^sys\.path\.insert\(0,[^\n]*tabulastromal-document-deps[^\n]*\)\s*\n','',text,flags=re.M)
  dst.write_text(text)
 k=kind or ('figure' if src.suffix in ['.png','.pdf','.jpg'] else 'aggregate_table' if src.suffix in ['.csv','.gz','.json'] else 'source_code' if src.suffix=='.py' else 'documentation')
 rel=str(dst.relative_to(ROOT));ASSETS[rel]=dict(module='Paper_Figure_Redistribution',repository_file=rel,source_file=relative(src,project),bytes=dst.stat().st_size,sha256=digest(dst),source_sha256=digest(src),kind=k,figure_id='',panels='',evaluation_scope='current five-figure edition; see figure captions and protocol table',source_tables='',transformation='original scientific bytes unchanged' if binary else 'personal server paths generalized; scientific values retained',edition=DATE)
 MAPPING[str(src.resolve())]=rel
 return rel

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--source-root',type=Path,default=ROOT.parent)
 parser.add_argument('--benchmark-root',type=Path)
 args=parser.parse_args();p=args.source_root.resolve();r=p/'Paper_Figure_Redistribution';m=p/'Manuscript'
 b=args.benchmark_root or p.parent/'AgePrediction/GeneModel/TabulaStromal_Rebenchmark_2026'
 assert r.is_dir() and m.is_dir()
 # Preserve prior asset receipts so historical artifacts remain checksum-verifiable.
 old=pd.read_csv(ROOT/'audit/released_assets.csv').fillna('')
 previous=json.loads((ROOT/'audit/current_release.json').read_text())
 if previous.get('date')!=DATE:write(Path('audit/historical_release_20261125.json'),json.dumps(previous,indent=2))
 for n in range(1,6):
  folder=r/'Main_Fig'/f'Fig{n}'
  for src in sorted(folder.rglob('*')):
   if not src.is_file() or '__pycache__' in str(src):continue
   if src.suffix not in ['.png','.pdf','.csv','.json','.md','.txt']:continue
   if src.suffix in ['.csv','.json'] and src.name not in ['panel_index.csv','input_provenance.json'] and 'source_data' not in src.parts and 'data' not in src.parts:continue
   exported(src,Path('Paper_Figure_Redistribution/Main_Fig')/f'Fig{n}'/src.relative_to(folder),p)
  caption=(folder/'figure_caption.md').read_text() if (folder/'figure_caption.md').exists() else (folder/'Fig3_legend_and_methods.md').read_text()
  stem=NAMES[n]
  write(Path(f'Paper_Figure_Redistribution/Main_Fig/Fig{n}/README.md'),f'''# Figure {n} — {TITLES[n]}

Current edition: {DATE}. [All five figures](../../README.md) · [English Results](../../../docs/results/README.md)

![Figure {n}]({stem}.png)

[Original vector PDF]({stem}.pdf) · [Original PNG]({stem}.png) · [Source caption](figure_caption.md) · [Panel/source manifest](../../../audit/figure_manifest.csv)

The source PNG/PDF bytes are copied unchanged. Independent panels and available source tables are retained in this directory. See the source caption for panel lettering and inference units. Figure 2 was updated on 17 December to distinguish StromalClock (the clock workflow) from TabulaStromal (the associated webserver/database extension); its scientific values are unchanged.

{clean(caption,p)}
''')
 # Figure 3 uses a source caption filename different from the other composites.
 src=r/'Main_Fig/Fig3/Fig3_legend_and_methods.md'
 exported(src,Path('Paper_Figure_Redistribution/Main_Fig/Fig3/figure_caption.md'),p)
 for src in sorted((r/'code').rglob('*.py')):
  if '__pycache__' not in str(src):exported(src,Path('Paper_Figure_Redistribution/code')/src.relative_to(r/'code'),p)
 for src in sorted((r/'data').iterdir()):
  if src.is_file() and (src.name.startswith(('overall_enrichment','enrichment_','celltype_annotation','Fibroblast_overall','Endothelial_overall')) or any(x in src.name for x in ['all_trend_tests','trend_summary','composition_audit'])):
   exported(src,Path('Paper_Figure_Redistribution/data')/src.name,p)
 for name in ['color_map_lineage.json','color_map_celltype_general.json','color_map_celltype.json']:
  exported(r/name,Path('Paper_Figure_Redistribution')/name,p)
 # Exact aggregate support for Figures 1 and 2; no sample/cell predictions.
 atlas=p/'F1_StromalAtlas/results/fig1_20261103_v2'
 for lin in ['fibro','endo']:
  for suffix in ['Age_group_summary','Tissue_from_Celltype_summary','Celltype_to_Tissue_mapping']:
   exported(atlas/f'{lin}_{suffix}.csv',Path('Paper_Figure_Redistribution/Main_Fig/Fig1/source_data')/f'{lin}_{suffix}.csv',p)
 exported(atlas/'data_provenance.json',Path('Paper_Figure_Redistribution/Main_Fig/Fig1/source_data/atlas_provenance.json'),p)
 f2=p/'F2_ModelPerformance'
 for src in [f2/'data/Fig2_performance_long.csv',f2/'data/Fig2_R2_matrix.csv',f2/'data/Fig2_MAE_matrix.csv',f2/'benchmark/data/external_metrics_long.csv',f2/'benchmark/final_model/ElasticNet_final_fit_metrics.csv',f2/'benchmark/models/ElasticNet/source_noadapt_external_metrics.csv',f2/'benchmark/benchmark.csv',f2/'benchmark/benchmark_with_rank.csv']:
  exported(src,Path('Paper_Figure_Redistribution/Main_Fig/Fig2/source_data')/src.name,p)
 for short,sub in [('Fibro','Fibro_Accelerated_20261102/results/Fibro'),('Endo','Endo')]:
  folder=b/sub/'stable_clock_optimization'
  for name in ['performance_first_features.csv','current_protocol.json']:
   exported(folder/name,Path(f'TabulaStromal_Rebenchmark_2026/tables/{short}/current_performance_first')/name,p)
  exported(b/sub/'enrichment/provided_gene_sets_cleaned.json',Path(f'Paper_Figure_Redistribution/Main_Fig/Fig3/source_data/{short}_aging_sets_cleaned.json'),p)
 # Complete aggregate correction families make public statistical checks reproducible.
 for rel in ['GWAS/tables/expanded_traits/GWASCatalog/all_results.csv.gz','GWAS/tables/gwas_enrichment/sc2GWAS_all_results.csv.gz','Drug/drug_response/tables/all_drug_signature_tests.csv']:
  exported(p/'F5_durg_gwas'/rel,Path('F5_durg_gwas')/rel,p)
 # Compatibility URLs now point to current artwork, not the obsolete November overview.
 for src,dests in [(r/'Main_Fig/Fig2/panels/Fig2A_workflow.png',['docs/assets/TabulaStromal_Workflow_V6.png','F2_ModelPerformance/figures/TabulaStromal_Workflow_V6.png']), (r/'Main_Fig/Fig1/Fig1_StromalAtlas_main.png',['F1_StromalAtlas/figures/Fig1_StromalAtlas_main.png']), (r/'Main_Fig/Fig1/Fig1_StromalAtlas_main.pdf',['F1_StromalAtlas/figures/Fig1_StromalAtlas_main.pdf']), (r/'Main_Fig/Fig2/Fig2_StromalClock_ModelPerformance.png',['F2_ModelPerformance/figures/Fig2_StromalClock_ModelPerformance.png']), (r/'Main_Fig/Fig2/Fig2_StromalClock_ModelPerformance.pdf',['F2_ModelPerformance/figures/Fig2_StromalClock_ModelPerformance.pdf'])]:
  for dst in dests:exported(src,Path(dst),p)
 for letter,name in [('B','R2_heatmap'),('C','MAE_heatmap')]:
  exported(r/f'Main_Fig/Fig2/panels/Fig2{letter}_{name}.png',Path(f'docs/assets/Fig2{letter}_{name}.png'),p)
 # Current quantitative summaries are deliberately separate from historical final-EN tables.
 fit=pd.read_csv(f2/'benchmark/final_model/ElasticNet_final_fit_metrics.csv');ext=pd.read_csv(f2/'benchmark/data/external_metrics_long.csv');ext=ext[ext.model.eq('ElasticNet')]
 rows=[]
 for label,sub,short in [('Fibroblast','Fibro_Accelerated_20261102/results/Fibro','Fibro'),('Endothelial','Endo','Endo')]:
  cfg=json.loads((b/sub/'stable_clock_optimization/current_protocol.json').read_text())['selected'];ff=pd.read_csv(b/sub/'stable_clock_optimization/performance_first_features.csv');a=fit[fit.lineage.eq(label)].iloc[0];e=ext[ext.lineage.eq(label)].iloc[0]
  rows.append(dict(lineage=label,n_features=len(ff),n_unique_genes=ff.Gene.nunique(),n_states=ff.Celltype.nunique(),source_nonzero=int(ff.source_nonzero.sum()),development_n=int(a['n']),development_R2=a.R2,development_MAE=a.MAE,external_n=int(e['n']),external_R2=e.R2,external_MAE=e.MAE,external_MedAE=e.MAD,n_adapt=int(e.n_adapt),reused70_n=cfg['REUSED70_n'],reused70_R2=cfg['REUSED70_R2'],reused70_MAE=cfg['REUSED70_MAE'],external_scope='ALL100; includes adaptation and selection reuse; not independent'))
 pd.DataFrame(rows).to_csv(ROOT/'results/current_clock_summary.csv',index=False)
 # Public evidence retains exact original selectors and explicitly separates private-pair checks.
 log=pd.read_csv(m/'content_read_log.csv').set_index('path');evidence=pd.read_csv(m/'evidence_registry.csv').fillna('');registry=[]
 for row in evidence.to_dict('records'):
  original=row['source'];pub=MAPPING.get(str(Path(original).resolve()),'');kind='exact exported aggregate table'
  if not pub and 'predictions.csv' in original:
   pub='Paper_Figure_Redistribution/Main_Fig/Fig2/source_data/'+('ElasticNet_final_fit_metrics.csv' if 'final_fit_predictions' in original else 'external_metrics_long.csv');kind='public aggregate; pair-level recalculation recorded locally, clinical sample predictions not exported'
  registry.append(dict(claim_id=row['evidence_id'],figure=f"Figure {row['figure']}",claim=row['claim'],value=row['value'],source_project_file=relative(original,p),public_evidence_file=pub,selector=row['selector'],scope=row['interpretation'],support_type=kind if pub else 'local-source receipt only',source_sha256=log.loc[original,'sha256'] if original in log.index else ''))
 reg=pd.DataFrame(registry);reg.to_csv(ROOT/'evidence/evidence_registry.csv',index=False);reg.to_csv(ROOT/'audit/claim_to_evidence_report.csv',index=False)
 for name in ['numeric_and_statistical_checks.csv','manuscript_numeric_consistency.csv','references_verified.csv','content_read_log.csv','file_inventory.csv','figure_inventory.csv']:
  exported(m/name,Path('audit')/name,p)
 receipt=json.loads((m/'audited_results.json').read_text());receipt.pop('table_summaries',None);write(Path('audit/local_scientific_audit.json'),clean(json.dumps(receipt,indent=2),p))
 # Recheck all registered source inputs; only Figure-2 text should differ from the 16 December audit.
 recheck=[]
 for path,row in log.iterrows():
  src=Path(path);h=digest(src);recheck.append(dict(source_project_file=relative(src,p),previous_sha256=row.sha256,current_sha256=h,changed=h!=row.sha256))
 pd.DataFrame(recheck).to_csv(ROOT/'audit/source_recheck.csv',index=False)
 # Results text follows the reviewed manuscript; figure links are added for GitHub navigation.
 for n,name in [(1,'StromalAtlas'),(2,'ClockPerformance_CellAge'),(3,'StableFeatures_Mechanisms')]:
  source=next(m.glob(f'{n+2:02}_*.md'));text=source.read_text()
  for i in range(1,6):
   stem=NAMES[i];path=f'../../Paper_Figure_Redistribution/Main_Fig/Fig{i}/{stem}'
   text=text.replace('{{FIGURE_'+str(i)+'}}',f'![Figure {i}: {TITLES[i]}]({path}.png)\n\n[Vector PDF]({path}.pdf) · [Figure {i} source tables](../../Paper_Figure_Redistribution/Main_Fig/Fig{i}/README.md)')
  text+='\n\n[Current evidence register](../../evidence/evidence_registry.csv) · [Figure legends](Figure_Legends.md) · [References](References.md)\n'
  write(Path(f'docs/results/Results_Part{n}_{name}.md'),text)
 for src,dst in [('08_Figure_Legends.md','Figure_Legends.md'),('09_References.md','References.md')]:exported(m/src,Path('docs/results')/dst,p)
 # Keep old branch readmes visibly historical, without rewriting their numerical results.
 banner='> **Historical snapshot (25 November 2026).** Panel numbers and results below belong to that snapshot. [Current five-figure edition](https://github.com/ytwang21/TabulaStromal/tree/main/Paper_Figure_Redistribution/Main_Fig) is the current scientific entry point.\n\n'
 for module in ['F1_StromalAtlas','F2_ModelPerformance','F3_ds_analysis','CellAge_Exploration','results']:
  for file in (ROOT/module).rglob('README.md'):
   if file==ROOT/module/'README.md':continue
   text=file.read_text()
   if not text.startswith('> **Historical snapshot'):file.write_text(banner+text)
 # Five master figures and a small explicit protocol table govern the current release.
 fig=[]
 for n in range(1,6):
  for suffix in ['png','pdf']:
   path=ROOT/f'Paper_Figure_Redistribution/Main_Fig/Fig{n}/{NAMES[n]}.{suffix}'
   fig.append(dict(figure=f'Figure {n}',figure_file=str(path.relative_to(ROOT)),preview_file=str(path.relative_to(ROOT)).replace('.pdf','.png'),sha256=digest(path),source_project_file=f'Paper_Figure_Redistribution/Main_Fig/Fig{n}/{path.name}',title=TITLES[n],edition=DATE))
 pd.DataFrame(fig).to_csv(ROOT/'audit/figure_manifest.csv',index=False)
 for n in range(1,6):
  subset=reg[reg.figure.eq(f'Figure {n}')];target=ROOT/f'Paper_Figure_Redistribution/Main_Fig/Fig{n}/evidence_registry.csv';subset.to_csv(target,index=False)
 # Merge current asset receipts into historical receipts. Every overwritten path gets a new hash.
 merged={x['repository_file']:x for x in old.to_dict('records')};merged.update(ASSETS)
 # Newly generated public documents/tables are registered after Word/PDF building by finalize_release.py.
 pd.DataFrame(merged.values()).fillna('').to_csv(ROOT/'audit/released_assets.csv',index=False)
 for module,num in [('F1_StromalAtlas',1),('F2_ModelPerformance',2),('F3_ds_analysis',3)]:
  stem=NAMES[num]
  write(Path(module)/'README.md',f'''# {module}

## Current Figure {num}: {TITLES[num]}

![Current Figure {num}](../Paper_Figure_Redistribution/Main_Fig/Fig{num}/{stem}.png)

[Vector PDF](../Paper_Figure_Redistribution/Main_Fig/Fig{num}/{stem}.pdf) · [Current panels and source data](../Paper_Figure_Redistribution/Main_Fig/Fig{num}/README.md) · [Current evidence](../evidence/evidence_registry.csv)

The current edition is dated {DATE}. The current Figure {num} supersedes older panel numbering. Current Figure 3 uses CollecTRI prior-target ORA, not LISA2; genetic context and drug-response associations are now Figures 4 and 5. Read [the three updated English Results sections](../docs/results/README.md).

## Historical assets

Other files retained in this module, including older tables, extended figures and presentations, preserve the 25 November snapshot. They have their own definitions and do not describe the current compact 724/375-feature clocks. Refer to their source/date before comparing values. Raw expression inputs and fitted weights are not bundled.
''')
 write(Path('F5_durg_gwas/GWAS/README.md'),'''# Current Figure 4 — genetic trait context

![Figure 4](../../Paper_Figure_Redistribution/Main_Fig/Fig4/Fig4.png)

[Panels, caption and selected source tables](../../Paper_Figure_Redistribution/Main_Fig/Fig4/README.md). Complete aggregate Catalog and scored-GWAS testing families are under tables/. The Catalog release is 8 December 2026. Reported labels are dependent; FADS2 occurs in 1,622/1,629 significant iFibro labels. No explicit aging-related comparison meets all-testable q<0.05. Positional annotation does not establish causal genes or a stromal site of action.
''')
 write(Path('F5_durg_gwas/Drug/README.md'),'''# Current Figure 5 — external cancer-cell drug response

![Figure 5](../../Paper_Figure_Redistribution/Main_Fig/Fig5/Fig5.png)

[Panels, caption and selected source tables](../../Paper_Figure_Redistribution/Main_Fig/Fig5/README.md). Complete aggregate correlations are in drug_response/tables/. Twelve unsigned signatures are evaluated against 1,501 eligible profiles: 18,012 tests and 56 robust profile–signature pairs. Fifty-four drug names are displayed using a fixed representative batch per drug. Export rows with fewer than 30 cell lines have missing P values and are not tests. CCLE/PRISM cancer-cell associations do not validate efficacy or rejuvenation in normal stromal cells. Public ModelID rows refer to cancer cell lines, not human cohort participants.
''')
 release=dict(date=DATE,edition='current five-figure paper redistribution',figure_count=5,modules=['F1_StromalAtlas','F2_ModelPerformance','F3_ds_analysis','F5_durg_gwas/GWAS','F5_durg_gwas/Drug','TabulaStromal_Rebenchmark_2026','CellAge_Exploration'],evidence_records=len(reg),source_reads_reverified=len(log),local_statistical_checks=receipt['checks'],exclusions=EXCLUSIONS,raw_clinical_predictions_exported=False,full_unsubmitted_manuscript_exported=False,source_figure_bytes_preserved=True,current_feature_counts=[724,375],unique_gene_counts=[662,360],model_families=14,previous_release_commit='c09c390479d2340a3438c4ccf2f1c9f5c591a900')
 write(Path('audit/current_release.json'),json.dumps(release,indent=2))
 print(json.dumps(dict(current_export_assets=len(ASSETS),evidence_records=len(reg),masters=len(fig),scope='five figures; aggregate-only evidence'),indent=2))

if __name__=='__main__':main()
