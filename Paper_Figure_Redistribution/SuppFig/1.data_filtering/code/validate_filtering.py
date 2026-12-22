"""Audit full-data counts, metric consistency, sample alignment and PDF resources."""
import json,hashlib
from pathlib import Path
from compact_plot_data import load as load_plot_data
import numpy as np
import pandas as pd
from pypdf import PdfReader
from PIL import Image
OUT=Path(__file__).resolve().parents[1]
ROOT=next(parent for parent in Path(__file__).resolve().parents if (parent/'StromalClock/F1_StromalAtlas').is_dir())
def main():
 metrics=pd.read_csv(OUT/'data/benchmark_metrics.csv');counts=pd.read_csv(OUT/'data/selection_counts.csv');ref=pd.read_csv(OUT/'data/reference_counts.csv');old=pd.read_csv(OUT/'data/original_benchmark_reproduction.csv')
 assert len(metrics)==56*2*3*9 and len(counts)==56*2*3 and len(old)==56
 assert metrics[['Recall','Accuracy','Precision','F1']].ge(0).all().all() and metrics[['Recall','Accuracy','Precision','F1']].le(1).all().all()
 assert old.old_metrics_max_abs_error.max()<1e-10 and old.old_saved_label_mismatches.sum()==0
 assert not metrics.duplicated(['cohort','dataset','lineage','method','threshold']).any()
 for _,r in counts.iterrows():
  m=metrics[(metrics.cohort==r.cohort)&(metrics.dataset==r.dataset)&(metrics.lineage==r.lineage)&(metrics.method==r.method)&np.isclose(metrics.threshold,.2)].iloc[0]
  assert m.TP+m.FP==r.n_selected and m.TP+m.FN==r.n_reference
  assert m[['TP','FP','FN','TN']].sum()==r.n_cells
  rr=ref[(ref.cohort==r.cohort)&(ref.dataset==r.dataset)]
  assert rr.n_cells.sum()==r.n_cells
  label=('Fibroblasts' if r.cohort=='TISCH' else 'Fibroblast') if r.lineage=='Fibroblast' else 'Endothelial'
  assert rr.loc[rr.celltype==label,'n_cells'].sum()==r.n_reference
 cache=load_plot_data()
 full_recounted=True
 total=0
 for cohort,records in cache.items():
  assert len(records)==(24 if cohort=='TISCH' else 32)
  for i,r in enumerate(records):
   full_path=OUT/'data'/f'{cohort}_{i+1:02d}_all_cells.csv.gz'
   full=pd.read_csv(full_path) if full_path.exists() else None
   full_recounted=full_recounted and full is not None
   sample=r['obs'];total+=r['n_cells']
   original=pd.read_csv(ROOT/'StromalClock/F1_StromalAtlas/extended_figure1_filtering_strategy/results/plot_cells'/f'{cohort}_{i+1:02d}.csv.gz')
   assert len(sample)==len(original)
   if full is not None:assert len(full)==r['n_cells']
   assert np.array_equal(sample.cell_id.to_numpy(),original.cell_id.to_numpy())
   assert np.allclose(sample[['UMAP1','UMAP2']].to_numpy(),original[['UMAP1','UMAP2']].to_numpy(dtype=r['xy'].dtype),rtol=0,atol=1e-12)
   labels=sample if full is None else full
   assert np.array_equal(labels['Endothelial_DEG(only)'],labels['Endothelial_DEG(like)'])
   for lineage in ['Fibroblast','Endothelial']:
    for method in ['Marker','DEG(only)','DEG(like)']:
     row=counts[(counts.cohort==cohort)&(counts.dataset==r['dataset'])&(counts.lineage==lineage)&(counts.method==method)].iloc[0]
     assert row.n_selected==r['selected_counts'][lineage][method] and row.n_reference==r['n_reference'][lineage]
     if full is not None:assert int(full[f'{lineage}_{method}'].sum())==row.n_selected
 stem=OUT/'supp_fig1_filtering strategy determination'
 reader=PdfReader(str(stem)+'.pdf');assert len(reader.pages)==1
 page=reader.pages[0];unit=int(page.get('/UserUnit',1));assert unit>=1
 assert max(float(page.mediabox.width),float(page.mediabox.height))<=14400
 images=[];fonts=[];visited=set()
 def check(resources):
  resources=resources.get_object()
  for item in resources.get('/Font',{}).get_object().values() if '/Font' in resources else []:
   font=item.get_object();assert font.get('/Subtype')!='/Type3'
   for child in font.get('/DescendantFonts',[font]):
    child=child.get_object();desc=child.get('/FontDescriptor');assert desc and any(k in desc.get_object() for k in ['/FontFile','/FontFile2','/FontFile3'])
   fonts.append(str(font.get('/BaseFont')))
  for item in resources.get('/XObject',{}).get_object().values() if '/XObject' in resources else []:
   obj=item.get_object();identifier=(getattr(item,'idnum',None),getattr(item,'generation',None))
   if identifier in visited:continue
   visited.add(identifier)
   if obj.get('/Subtype')=='/Image':images.append(identifier)
   if '/Resources' in obj:check(obj['/Resources'])
 check(page['/Resources']);assert not images and fonts
 report=json.loads((OUT/'validation_report.json').read_text())
 forms=page['/Resources']['/XObject'];assert len(forms)==len(report['blocks'])
 for index,block in enumerate(report['blocks']):
  if not Path(block['pdf']).exists():continue
  source=PdfReader(block['pdf']).pages[0];form=forms[f'/Block{index}'].get_object()
  assert np.allclose([float(v) for v in form['/BBox']],[float(v) for v in source.mediabox])
  assert hashlib.sha256(form.get_data()).digest()==hashlib.sha256(source.get_contents().get_data()).digest()
 assert np.allclose([float(page.mediabox.width)*unit/72,float(page.mediabox.height)*unit/72],report['pdf_inches'])
 report['current_full_cell_labels_recounted']=full_recounted
 report['current_temporary_vector_blocks_available']=all(Path(b['pdf']).exists() for b in report['blocks'])
 report['prior_full_audit_archive']='data/cleanup_validation_history.json'
 if report['current_temporary_vector_blocks_available']:report['pdf_vector_block_contents_identical_to_source']=True
 report.update(total_source_cells=total,old_metric_reproduction_max_abs_error=float(old.old_metrics_max_abs_error.max()),old_saved_label_mismatches=int(old.old_saved_label_mismatches.sum()),metric_rows=len(metrics),selection_rows=len(counts),all_counts_and_confusion_matrices_consistent=True,plot_cell_ids_and_coordinates_match_original=True,endothelial_only_like_selections_identical=True,pdf_image_xobjects=0,pdf_fonts_embedded=True,pdf_font_names=sorted(set(fonts)),pdf_user_unit=unit)
 Image.MAX_IMAGE_PIXELS=None
 with Image.open(str(stem)+'.png') as im:
  assert im.size==tuple(report['png_pixels']);im.verify()
 report['files']={p.name:dict(bytes=p.stat().st_size,sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest()) for p in [Path(str(stem)+'.pdf'),Path(str(stem)+'.png')]}
 (OUT/'validation_report.json').write_text(json.dumps(report,indent=2))
 print(json.dumps({k:v for k,v in report.items() if k not in ['blocks','files']},indent=2))
if __name__=='__main__':main()
