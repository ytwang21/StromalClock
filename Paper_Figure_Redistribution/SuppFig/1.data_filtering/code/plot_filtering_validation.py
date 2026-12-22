#!/usr/bin/env python
"""Supplementary Figure 2: full-dataset fractions at the frozen SuppFig1 setting.
A=TISCH, B=HUSCH. Ground-truth-anchored connected dots replace grouped bars.
No result-dependent subset, tolerance band, or threshold optimization is used.
"""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/suppfig2_matplotlib')
import json, hashlib, sys, re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
Image.MAX_IMAGE_PIXELS=None
from pypdf import PdfReader

OUT=Path(__file__).resolve().parents[1]
ROOT=next(parent for parent in Path(__file__).resolve().parents if (parent/'StromalClock/F1_StromalAtlas').is_dir())
DATA=OUT/'data'
RESULT=DATA/'supp_fig2'
STEM='supp_fig2_filtering strategy validation'
METHODS=['Marker','DEG(only)','DEG(like)']
LINEAGES=['Fibroblast','Endothelial']
COLORS={'Marker':'#2CA02C','DEG(only)':'#1F77B4','DEG(like)':'#FF7F0E'}
SHAPES={'Marker':'o','DEG(only)':'s','DEG(like)':'^'}
OFFSETS={'Marker':-.26,'DEG(only)':0.,'DEG(like)':.26}
LINC={'Fibroblast':'#B84C55','Endothelial':'#337CB5'}
WIDTH=33.5;ROW=.65;HEADER=2.55;AXFOOT=1.2;GAP=1.;TOP=3.15;FOOT=.35
FONT_SCALE=2.
DPI=300

def digest(path):
 with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

FULL_CELL_RECOUNTED=False

def prepare():
 global FULL_CELL_RECOUNTED
 RESULT.mkdir(exist_ok=True)
 provenance=json.loads((DATA/'provenance.json').read_text())
 for cohort,spec in provenance['sources'].items():
  stat=Path(spec['path']).stat()
  assert stat.st_size==spec['bytes'] and stat.st_mtime_ns==spec['mtime_ns'],f'{cohort}: source changed since SuppFig1'
 for path,sha in provenance['gene_files'].items():assert digest(path)==sha,f'Changed gene list: {path}'
 counts=pd.read_csv(DATA/'selection_counts.csv')
 audit=pd.read_csv(ROOT/'StromalClock/F1_StromalAtlas/extended_figure1_filtering_strategy/results/dataset_audit.csv')
 assert len(counts)==336 and not counts.duplicated(['cohort','dataset','lineage','method']).any()
 assert set(counts.lineage)==set(LINEAGES) and set(counts.method)==set(METHODS)
 assert np.allclose(counts.display_threshold,.2)
 counts=counts.merge(audit[['cohort','dataset','source_position','n_cells']].rename(columns={'n_cells':'source_n_cells'}),on=['cohort','dataset'],validate='many_to_one')
 assert counts.n_cells.eq(counts.source_n_cells).all()
 evaluations=pd.read_csv(DATA/'benchmark_metrics.csv')
 evaluations=evaluations[np.isclose(evaluations.threshold,.2)]
 counts=counts.merge(evaluations[['cohort','dataset','lineage','method','TP','FP','FN','TN','Recall','Precision','F1','Accuracy']],on=['cohort','dataset','lineage','method'],validate='one_to_one')
 assert counts.n_selected.eq(counts.TP+counts.FP).all()
 assert counts.n_reference.eq(counts.TP+counts.FN).all()
 assert counts[['TP','FP','FN','TN']].sum(axis=1).eq(counts.n_cells).all()
 # All full-population counts remain checked against reference totals and confusion matrices.
 reference=pd.read_csv(DATA/'reference_counts.csv')
 for _,r in counts.iterrows():
  rr=reference[(reference.cohort==r.cohort)&(reference.dataset==r.dataset)]
  target=('Fibroblasts' if r.cohort=='TISCH' else 'Fibroblast') if r.lineage=='Fibroblast' else 'Endothelial'
  assert int(rr.n_cells.sum())==r.n_cells
  assert int(rr.loc[rr.celltype==target,'n_cells'].sum())==r.n_reference
 FULL_CELL_RECOUNTED='--recount-full-cells' in sys.argv
 if FULL_CELL_RECOUNTED:
  for _,row in audit.iterrows():
   cohort=row.cohort;pos=int(row.source_position)
   cols=['Reference']+[f'{lin}_{method}' for lin in LINEAGES for method in METHODS]
   full=pd.read_csv(DATA/f'{cohort}_{pos:02d}_all_cells.csv.gz',usecols=cols,keep_default_na=False)
   assert len(full)==row.n_cells
   group=counts[(counts.cohort==cohort)&(counts.dataset==row.dataset)]
   assert len(group)==6
   for _,r in group.iterrows():
    target=('Fibroblasts' if cohort=='TISCH' else 'Fibroblast') if r.lineage=='Fibroblast' else 'Endothelial'
    assert int(full.Reference.eq(target).sum())==r.n_reference
    labels=full[f'{r.lineage}_{r.method}']
    if labels.dtype!=bool:raise ValueError('Expected boolean selected-cell labels')
    assert int(labels.sum())==r.n_selected
 counts['reference_fraction']=counts.n_reference/counts.n_cells
 counts['predicted_fraction']=counts.n_selected/counts.n_cells
 counts['reference_pct']=100*counts.reference_fraction
 counts['predicted_pct']=100*counts.predicted_fraction
 counts['difference_pp']=counts.predicted_pct-counts.reference_pct
 counts['predicted_to_reference_ratio']=counts.n_selected/counts.n_reference.replace(0,np.nan)
 counts['absolute_difference_pp']=counts.difference_pp.abs()
 assert counts[['reference_fraction','predicted_fraction']].ge(0).all().all()
 assert counts[['reference_fraction','predicted_fraction']].le(1).all().all()
 counts=counts.sort_values(['cohort','source_position','lineage','method'])
 counts.to_csv(RESULT/'proportion_comparison.csv',index=False)
 summaries=[]
 for (cohort,lineage,method),g in counts.groupby(['cohort','lineage','method'],sort=False):
  summaries.append(dict(cohort=cohort,lineage=lineage,method=method,n_datasets=len(g),
   median_difference_pp=float(g.difference_pp.median()),mean_absolute_difference_pp=float(g.absolute_difference_pp.mean()),
   median_absolute_difference_pp=float(g.absolute_difference_pp.median()),
   median_predicted_to_reference_ratio=float(g.predicted_to_reference_ratio.median()),
   minimum_difference_pp=float(g.difference_pp.min()),maximum_difference_pp=float(g.difference_pp.max()),
   n_above_reference=int((g.n_selected>g.n_reference).sum()),n_equal_reference=int((g.n_selected==g.n_reference).sum()),
   n_below_reference=int((g.n_selected<g.n_reference).sum()),
   median_recall=float(g.Recall.median()),median_precision=float(g.Precision.median()),median_f1=float(g.F1.median())))
 summary=pd.DataFrame(summaries);summary.to_csv(RESULT/'summary_by_cohort_lineage_method.csv',index=False)
 (RESULT/'source_provenance.json').write_text(json.dumps(dict(original_sources=provenance['sources'],
  input_hashes={str(p):digest(p) for p in [DATA/'selection_counts.csv',DATA/'benchmark_metrics.csv',DATA/'gene_lists.json',DATA/'provenance.json']},
  raw_cell_labels_recounted=FULL_CELL_RECOUNTED,
  validation_basis="Retained full-dataset counts and confusion matrices; prior full-cell audit in data/cleanup_validation_history.json",denominator='All QC-passing source cells in each original benchmark pickle, shared by predictions and reference',
  setting='Same as SuppFig1: saved Leiden cluster mean of Scanpy score_genes (use_raw=False, ctrl_size=50, n_bins=25, random_state=0) > 0.2',
  reference_annotations={'TISCH':'Celltype_curated: Fibroblasts / Endothelial','HUSCH':'Celltype_level3: Fibroblast / Endothelial'},
  genes=json.loads((DATA/'gene_lists.json').read_text()),no_logfc_recomputation=True),indent=2))
 print('Validated 56 datasets and 336 predictions against full-dataset aggregates; full-cell recount: '+str(FULL_CELL_RECOUNTED),flush=True)
 return counts,summary

def signed(value):return '0.00' if abs(value)<.005 else f'{value:+.2f}'

def draw(counts,summary):
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':15,'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.7})
 height=TOP+2*(HEADER+AXFOOT)+56*ROW+GAP+FOOT
 fig=plt.figure(figsize=(WIDTH,height),dpi=70)
 fig.text(.55/WIDTH,(height-.32)/height,'Filtering strategy validation',fontsize=27,va='top')
 handles=[Line2D([],[],ls='',marker='|',color='#202124',ms=17,mew=1.7,label='Ground truth')]
 for method in METHODS:
  handles.append(Line2D([],[],ls='',marker=SHAPES[method],ms=8 if method=='DEG(only)' else 7,
   markerfacecolor=COLORS[method] if method!='DEG(like)' else 'white',markeredgecolor=COLORS[method],mew=1.5,
   label=method+(' (chosen strategy)' if method=='DEG(only)' else '')))
 fig.legend(handles=handles,ncol=4,loc='upper right',bbox_to_anchor=(.982,(height-1.50)/height),
  frameon=False,fontsize=17,handlelength=1.,handletextpad=.5,columnspacing=1.6)
 panel_top=height-TOP
 layout=[]
 for panel,cohort,n in [('A','TISCH',24),('B','HUSCH',32)]:
  part=counts[counts.cohort==cohort]
  datasets=part[['dataset','source_position','n_cells']].drop_duplicates().sort_values('source_position')
  assert len(datasets)==n
  plot_top=panel_top-HEADER;plot_height=n*ROW;bottom=plot_top-plot_height
  fig.text(.32/WIDTH,(panel_top-.02)/height,panel,fontsize=31,fontweight='bold',va='top')
  fig.text(1.50/WIDTH,(panel_top-.08)/height,f'{cohort} | {n} datasets',fontsize=24,va='top')
  fig.text(.65/WIDTH,(plot_top+.18)/height,'Dataset',fontsize=15,va='bottom')
  fig.text(10.80/WIDTH,(plot_top+.18)/height,'Total cells',fontsize=14,ha='right',va='bottom')
  for i,r in enumerate(datasets.itertuples()):
   y=plot_top-(i+.5)*ROW
   fig.text(.65/WIDTH,y/height,r.dataset,fontsize=15,va='center')
   fig.text(10.80/WIDTH,y/height,f'{r.n_cells:,}',fontsize=14,ha='right',va='center',color='#50565E')
  for lineage,x,delta_x in [('Fibroblast',11.15,19.60),('Endothelial',22.15,31.60)]:
   w=7.1
   ax=fig.add_axes([x/WIDTH,bottom/height,w/WIDTH,plot_height/height])
   for i in range(n):
    if i%2==0:ax.axhspan(i-.5,i+.5,facecolor='#F2F4F6',edgecolor='none',zorder=0)
   for i,r in enumerate(datasets.itertuples()):
    g=part[(part.dataset==r.dataset)&(part.lineage==lineage)].set_index('method')
    truth=float(g.reference_pct.iloc[0]);assert g.reference_pct.nunique()==1
    ax.vlines(truth,i-.36,i+.36,color='#202124',lw=1.6,zorder=3)
    for method in METHODS:
     y=i+OFFSETS[method];pred=float(g.loc[method,'predicted_pct']);chosen=method=='DEG(only)'
     ax.plot([truth,pred],[y,y],color=COLORS[method],lw=1.35 if chosen else .85,alpha=.8 if chosen else .48,zorder=2)
     ax.scatter([pred],[y],marker=SHAPES[method],s=52 if chosen else 34,
      facecolor=COLORS[method] if method!='DEG(like)' else 'white',edgecolor=COLORS[method],linewidth=1.15,zorder=5 if chosen else 4)
    yfig=plot_top-(i+.5)*ROW
    fig.text(delta_x/WIDTH,yfig/height,signed(float(g.loc['DEG(only)','difference_pp'])),ha='center',va='center',fontsize=15,color='#30363C')
   ax.set_xlim(-.8,70.5);ax.set_ylim(n-.5,-.5)
   ax.set_xticks(np.arange(0,71,10));ax.set_yticks([]);ax.tick_params(axis='x',labelsize=17,length=4,pad=4)
   ax.set_xlabel('Fraction of dataset cells (%)',fontsize=18,labelpad=6)
   ax.grid(axis='x',color='#D8DDE2',lw=.7,zorder=1);ax.set_axisbelow(True)
   ax.spines[['top','left','right']].set_visible(False);ax.spines['bottom'].set_color('#8D949C')
   fig.text((x+w/2)/WIDTH,(plot_top+1.50)/height,lineage,color=LINC[lineage],fontsize=23,ha='center',va='bottom')
   row=summary[(summary.cohort==cohort)&(summary.lineage==lineage)&(summary.method=='DEG(only)')].iloc[0]
   fig.text((x+w/2)/WIDTH,(plot_top+.36)/height,
    f'DEG(only): median Δ {signed(row.median_difference_pp)} pp;\nmedian ratio {row.median_predicted_to_reference_ratio:.2f}×',
    fontsize=15,ha='center',va='bottom',color='#50565E',linespacing=1.3)
   fig.text(delta_x/WIDTH,(plot_top+1.40)/height,'DEG(only) − GT\n(pp)',fontsize=14,ha='center',va='bottom',linespacing=1.3)
  layout.append(dict(panel=panel,cohort=cohort,n_datasets=n,datasets=datasets.dataset.tolist()))
  panel_top=bottom-AXFOOT-GAP
 for text_artist in fig.findobj(matplotlib.text.Text):text_artist.set_fontsize(text_artist.get_fontsize()*FONT_SCALE)
 fig.canvas.draw();renderer=fig.canvas.get_renderer();clipped=[]
 for t in fig.findobj(matplotlib.text.Text):
  if t.get_visible() and t.get_text():
   bb=t.get_window_extent(renderer)
   if bb.x0<-.5 or bb.y0<-.5 or bb.x1>fig.bbox.width+.5 or bb.y1>fig.bbox.height+.5:clipped.append(t.get_text())
 assert not clipped,f'Text outside canvas: {clipped}'
 fig.savefig(OUT/f'{STEM}.pdf',dpi=DPI,facecolor='white')
 physical=fig.get_size_inches().copy();fig.set_size_inches(np.nextafter(np.rint(physical*DPI)/DPI,np.inf))
 fig.savefig(OUT/f'{STEM}.png',dpi=DPI,facecolor='white');fig.set_size_inches(physical)
 fig.savefig('/tmp/suppfig2_filtering_validation_preview.png',dpi=75,facecolor='white')
 plt.close(fig)
 return dict(layout=layout,canvas_inches=[WIDTH,height],dpi=DPI,text_clipping_count=0,text_font_scale=FONT_SCALE,removed_setting_annotations=True)

def validate_figure(layout):
 pdf=OUT/f'{STEM}.pdf';png=OUT/f'{STEM}.png'
 doc=PdfReader(pdf);assert len(doc.pages)==1
 text=doc.pages[0].extract_text()
 assert 'TISCH | 24 datasets' in text and 'HUSCH | 32 datasets' in text
 assert 'Mono/Macro' not in text and 'MoMac' not in text
 assert 'AveExp setting:' not in text and 'Setting: threshold' not in text
 for cohort in ['TISCH','HUSCH']:
  for dataset in next(x['datasets'] for x in layout['layout'] if x['cohort']==cohort):assert dataset in text
 compact=re.sub(r'\s+','',text)
 assert compact.count('Totalcells')==2 and text.count('Fraction of dataset cells (%)')==4
 assert text.count('median ratio')==4
 resources=doc.pages[0]['/Resources'];font_names=[]
 for font in resources['/Font'].values():
  font=font.get_object();assert font['/Subtype']!='/Type3'
  for child in font.get('/DescendantFonts',[font]):
   desc=child.get_object().get('/FontDescriptor');assert desc and any(k in desc.get_object() for k in ['/FontFile','/FontFile2','/FontFile3'])
  font_names.append(str(font['/BaseFont']))
 if '/XObject' in resources:
  assert all(v.get_object()['/Subtype']!='/Image' for v in resources['/XObject'].values())
 with Image.open(png) as im:size=im.size;resolution=im.info['dpi'];im.verify()
 assert size==tuple(round(v*DPI) for v in layout['canvas_inches'])
 report=dict(status='passed',**layout,png_pixels=size,png_dpi=resolution,pdf_pages=1,
  pdf_fonts_embedded=True,pdf_font_names=font_names,pdf_image_xobjects=0,
  source_datasets=56,source_lineages=2,methods=METHODS,comparisons=336,ground_truth_fractions=112,
  source_files_unchanged=True,full_cell_labels_recounted=FULL_CELL_RECOUNTED,confusion_matrix_counts_match=True,
  no_datasets_excluded=True,no_threshold_or_score_recalculation=True,
  files={p.name:dict(bytes=p.stat().st_size,sha256=digest(p)) for p in [pdf,png]})
 (RESULT/'validation_report.json').write_text(json.dumps(report,indent=2))
 print(json.dumps({k:v for k,v in report.items() if k!='layout'},indent=2),flush=True)

def main():
 counts,summary=prepare();layout=draw(counts,summary);validate_figure(layout)
if __name__=='__main__':main()
