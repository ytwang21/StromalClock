"""Eight datasets across, A/B/C/D stacked in one tall PDF page and matching PNG."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/suppfig1_matplotlib')
import json,textwrap,gc,math,argparse,sys,hashlib
from pathlib import Path
from compact_plot_data import load as load_plot_data
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties
from PIL import Image
Image.MAX_IMAGE_PIXELS=None
from pypdf import PdfReader,PdfWriter,PageObject,Transformation
from pypdf.generic import NameObject,NumberObject,FloatObject,ArrayObject,DictionaryObject,DecodedStreamObject
HERE=Path(__file__).resolve().parents[1]
ROOT=next(parent for parent in Path(__file__).resolve().parents if (parent/'StromalClock/F1_StromalAtlas').is_dir())
TMP=Path('/tmp/suppfig1_filtering_build');TMP.mkdir(exist_ok=True)
STEM='supp_fig1_filtering strategy determination'
WIDTH=28.;DPI=300
FONT_SCALE=1.2
def font_size(points):return points*FONT_SCALE
UMAP_SIDE=2.4;COLUMN_STEP=3.25;COLUMN_LEFT=1.70
METHODS=['Marker','DEG(only)','DEG(like)']
COLORS={'Marker':'#2CA02C','DEG(only)':'#1F77B4','DEG(like)':'#FF7F0E'}
STYLES={'Marker':'-.','DEG(only)':'-','DEG(like)':'--'}
LINEAGE_COLORS={'Fibroblast':'#B84C55','Endothelial':'#337CB5'}
METRICS=['Recall','Accuracy','Precision','F1']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':18,'axes.titlesize':19,'axes.labelsize':19,'xtick.labelsize':17,'ytick.labelsize':17,'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.8})
for key in ['font.size','axes.titlesize','axes.labelsize','xtick.labelsize','ytick.labelsize']:
 plt.rcParams[key]=font_size(plt.rcParams[key])
FP=FontProperties(family='DejaVu Sans',size=font_size(17))
def twidth(s,size=17):
 return TextPath((0,0),s,prop=FontProperties(family='DejaVu Sans',size=font_size(size))).get_extents().width/72

def legend_rows(labels):
 rows=[[]];x=0
 for label in labels:
  width=twidth(label)+.65
  if x+width>WIDTH-3.1:rows.append([]);x=0
  rows[-1].append((x,label));x+=width
 return rows

def curve(ax,df,metric):
 for method in METHODS:
  part=df[df.method.eq(method)].sort_values('threshold')
  assert len(part)==9
  ax.plot(part.threshold,part[metric],color=COLORS[method],ls=STYLES[method],lw=2.1,marker='o',ms=4)
 ax.set(xlim=(.075,.925),ylim=(-.04,1.04),xticks=[.1,.5,.9],yticks=[0,.5,1])
 ax.set_xlabel('Threshold',labelpad=1.0);ax.set_ylabel('F1 score' if metric=='F1' else metric,labelpad=4)
 ax.tick_params(pad=2,length=3,width=.8)
 ax.grid(color='#DDE1E5',lw=.65);ax.spines[['top','right']].set_visible(False)

def umap(ax,r,lineage,field,palette,short):
 xy=r['xy'];obs=r['obs'];rng=np.random.default_rng(42+r['index']);order=rng.permutation(len(xy))
 if field=='Reference':
  values=obs.Reference.to_numpy();c=[palette[v] for v in values[order]]
  ax.scatter(xy[order,0],xy[order,1],c=c,s=1.05,linewidths=0,alpha=.95,rasterized=False)
  title=f'{r["n_reference"][lineage]:,} {short} cells'
 else:
  selected=obs[f'{lineage}_{field}'].to_numpy(dtype=bool)
  for mask,color in [(~selected,'#D9DEE3'),(selected,LINEAGE_COLORS[lineage])]:
   idx=order[mask[order]];ax.scatter(xy[idx,0],xy[idx,1],s=1.05,c=color,linewidths=0,alpha=.95,rasterized=False)
  title=f'{field}: {r["selected_counts"][lineage][field]:,}\nselected {short}'
 ax.set_title(title,pad=3,fontsize=font_size(19))
 low,high=np.array(r['bounds']);span=np.maximum(high-low,1e-6)
 # Square physical axes and identical x/y units; pad the shorter coordinate
 # range instead of cropping or stretching the saved embedding.
 center=(low+high)/2;half=.53*float(span.max())
 ax.set_xlim(center[0]-half,center[0]+half);ax.set_ylim(center[1]-half,center[1]+half)
 ax.set_aspect('equal',adjustable='box')
 ax.set_box_aspect(1)
 ax.set_xticks([]);ax.set_yticks([])
 ax.set_xlabel('UMAP-1',fontsize=font_size(18),labelpad=2);ax.set_ylabel('UMAP-2',fontsize=font_size(18),labelpad=3)
 for sp in ax.spines.values():sp.set_color('#6F7479');sp.set_linewidth(.7)

def section(fig,top,bottom,label,color,height):
 x=.45;w=.39
 fig.patches.append(Rectangle((x/WIDTH,bottom/height),w/WIDTH,(top-bottom)/height,transform=fig.transFigure,color=color,lw=0))
 fig.text((x+w/2)/WIDTH,(top+bottom)/2/height,label,fontsize=font_size(19),rotation=90,ha='center',va='center')

def make_block(records,cohort,lineage,panel,block_i,metrics,palette,preview_only=False):
 short='Fibro' if lineage=='Fibroblast' else 'Endo';first=block_i==0
 labels=sorted({v for r in records for v in r['reference_counts']})
 lr=legend_rows(labels);legend_h=.60+len(lr)*.384
 header_h=3.05 if first else 1.85
 metric_step=3.15; umap_step=3.65; umap_start=4*metric_step+.75
 height=header_h+umap_start+4*umap_step+legend_h+.16
 fig=plt.figure(figsize=(WIDTH,height),dpi=70)
 top=height
 if first:
  fig.text(.35/WIDTH,(height-.25)/height,panel,fontsize=font_size(38),fontweight='bold',va='top')
  fig.text(1.4/WIDTH,(height-.27)/height,f'{lineage} | {cohort}',fontsize=font_size(28),va='top')
  handles=[Line2D([],[],color=COLORS[m],ls=STYLES[m],lw=2.4,marker='o',ms=5,label=m) for m in METHODS]
  handles += [Line2D([],[],color=LINEAGE_COLORS[lineage],marker='o',ls='',ms=8,label=f'Selected {short}'),Line2D([],[],color='#D9DEE3',marker='o',ls='',ms=8,label='Other cells')]
  header_legend=fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(COLUMN_LEFT/WIDTH,(height-.85)/height),ncol=5,frameon=False,fontsize=font_size(19),columnspacing=1.2,handlelength=1.8,borderaxespad=0)
 start_y=height-header_h
 dataset_titles=[];umap_axes=[];metric_axes=[]
 for col,r in enumerate(records):
  x=COLUMN_LEFT+col*COLUMN_STEP;w=UMAP_SIDE
  if '_GSE' in r['dataset']:
   head,tail=r['dataset'].rsplit('_GSE',1);parts=[head,'GSE'+tail]
  else:parts=[r['dataset']]
  wrap=29
  while True:
   title='\n'.join(textwrap.fill(part,width=wrap,break_long_words=True,break_on_hyphens=False) for part in parts)
   if max(twidth(line,size=20) for line in title.splitlines())<=COLUMN_STEP-.25:break
   wrap-=1
   assert wrap>8
  dataset_titles.append(fig.text((x+w/2)/WIDTH,(start_y+.16)/height,title,fontsize=font_size(20),ha='center',va='bottom',linespacing=1.0))
  sub=metrics[(metrics.cohort==cohort)&(metrics.lineage==lineage)&(metrics.dataset==r['dataset'])]
  for row,metric in enumerate(METRICS):
   upper=start_y-row*metric_step
   ax=fig.add_axes([x/WIDTH,(upper-UMAP_SIDE)/height,w/WIDTH,UMAP_SIDE/height]);curve(ax,sub,metric);ax.set_box_aspect(1);metric_axes.append(ax)
  for row,field in enumerate(['Reference',*METHODS]):
   upper=start_y-umap_start-row*umap_step
   ax=fig.add_axes([x/WIDTH,(upper-UMAP_SIDE)/height,w/WIDTH,UMAP_SIDE/height]);umap(ax,r,lineage,field,palette,short);umap_axes.append(ax)
 section(fig,start_y,start_y-3*metric_step-UMAP_SIDE,'Gene-set score benchmark','#E9ECF0',height)
 section(fig,start_y-umap_start,start_y-umap_start-UMAP_SIDE,'Reference','#F2E9D4',height)
 section(fig,start_y-umap_start-umap_step,start_y-umap_start-3*umap_step-UMAP_SIDE,'Filtering (score > 0.2)','#E2EEE9',height)
 legend_top=start_y-umap_start-4*umap_step
 fig.text(1.95/WIDTH,(legend_top+.08)/height,'Reference cell types',fontsize=font_size(19),va='top')
 for row,entries in enumerate(lr):
  y=legend_top-.456-row*.384
  for x,label in entries:
   fig.add_artist(Line2D([(1.98+x)/WIDTH],[(y+.02)/height],transform=fig.transFigure,marker='o',ms=6.5,color=palette[label],ls=''))
   fig.text((2.15+x)/WIDTH,y/height,label,fontsize=font_size(17),va='center')
 # Detect text running outside the canvas and column-to-column title collisions.
 fig.canvas.draw();renderer=fig.canvas.get_renderer();bad=[]
 for text in fig.findobj(matplotlib.text.Text):
  if not text.get_visible() or not text.get_text():continue
  box=text.get_window_extent(renderer)
  if box.x0 < -1 or box.y0 < -1 or box.x1>fig.bbox.width+1 or box.y1>fig.bbox.height+1:bad.append(text.get_text())
 for ax in metric_axes:
  pos=ax.get_position();assert np.isclose(pos.width*WIDTH,pos.height*height,rtol=0,atol=1e-8)
 for ax in umap_axes:
  pos=ax.get_position();assert np.isclose(pos.width*WIDTH,pos.height*height,rtol=0,atol=1e-8)
  assert np.isclose(np.diff(ax.get_xlim())[0],np.diff(ax.get_ylim())[0],rtol=0,atol=1e-8)
 if bad:raise ValueError(f'Clipped text in {panel} block {block_i+1}: {bad}')
 if first:
  box=header_legend.get_window_extent(renderer)
  if any(box.overlaps(t.get_window_extent(renderer)) for t in dataset_titles):raise ValueError('Header legend overlaps dataset title')
 name=f'{panel}_{block_i:02d}';pdf=TMP/f'{name}.pdf';png=TMP/f'{name}.png'
 if preview_only:
  fig.savefig(TMP/f'{name}_preview.png',dpi=70,facecolor='white');plt.close(fig)
  print('PREVIEW',name,f'{height:.2f} inches; {len(umap_axes)} square UMAPs, {len(metric_axes)} square benchmark plots',flush=True);return
 fig.savefig(pdf,dpi=DPI,facecolor='white')
 physical=fig.get_size_inches().copy();fig.set_size_inches(np.nextafter(np.rint(physical*DPI)/DPI,np.inf))
 fig.savefig(png,dpi=DPI,facecolor='white');fig.set_size_inches(physical)
 fig.savefig(TMP/f'{name}_preview.png',dpi=45,facecolor='white')
 plt.close(fig);gc.collect()
 print('Rendered',name,f'{height:.2f} inches',flush=True)
 return dict(panel=panel,cohort=cohort,lineage=lineage,datasets=[r['dataset'] for r in records],height=height,pdf=str(pdf),png=str(png),legend_rows=len(lr))

def compose(blocks):
 height=sum(b['height'] for b in blocks)
 writer=PdfWriter();writer.pdf_header=b'%PDF-1.6'
 # Adapt UserUnit to keep both page coordinates below the PDF 14400-point limit.
 unit=max(2,int(math.ceil(max(WIDTH,height)/200)))
 page=writer.add_blank_page(width=WIDTH*72/unit,height=height*72/unit);page[NameObject('/UserUnit')]=NumberObject(unit);top=height*72
 xobjects=DictionaryObject();commands=[];readers=[]
 for index,b in enumerate(blocks):
  reader=PdfReader(b['pdf']);readers.append(reader);src=reader.pages[0];top-=float(src.mediabox.height)
  form=DecodedStreamObject();form.set_data(src.get_contents().get_data())
  form.update({NameObject('/Type'):NameObject('/XObject'),NameObject('/Subtype'):NameObject('/Form'),NameObject('/FormType'):NumberObject(1),NameObject('/BBox'):ArrayObject([FloatObject(v) for v in src.mediabox]),NameObject('/Resources'):src['/Resources'].clone(writer)})
  name=NameObject(f'/Block{index}')
  xobjects[name]=writer._add_object(form.flate_encode())
  commands.append(f'q {1/unit} 0 0 {1/unit} 0 {top/unit:.10f} cm {name} Do Q\n'.encode())
 page[NameObject('/Resources')]=DictionaryObject({NameObject('/XObject'):xobjects})
 stream=DecodedStreamObject();stream.set_data(b''.join(commands));page[NameObject('/Contents')]=writer._add_object(stream)
 writer.add_metadata({'/Title':'Supplementary Figure 1 | Filtering strategy determination','/Subject':'A Fibroblast TISCH; B Fibroblast HUSCH; C Endothelial TISCH; D Endothelial HUSCH; eight datasets across','/Author':'StromalClock'})
 with (HERE/f'{STEM}.pdf').open('wb') as f:writer.write(f)
 Image.MAX_IMAGE_PIXELS=None
 sizes=[]
 for b in blocks:
  with Image.open(b['png']) as im:sizes.append(im.size)
 canvas=Image.new('RGB',(sizes[0][0],sum(h for w,h in sizes)),'white');y=0
 for b in blocks:
  with Image.open(b['png']) as im:canvas.paste(im,(0,y));y+=im.height
 canvas.save(HERE/f'{STEM}.png',dpi=(DPI,DPI),compress_level=6)
 canvas.thumbnail((1600,15000));canvas.save(TMP/'whole_figure_preview.png');canvas.close()
 return height,sizes

def report_existing(cache,blocks,height):
 palette=json.loads((HERE/'data/reference_palette.json').read_text())
 doc=PdfReader(HERE/f'{STEM}.pdf');assert len(doc.pages)==1
 try:
  import pymupdf
 except ImportError:
  sys.path.insert(0,'/tmp/tabulastromal-document-deps');import pymupdf
 digest=hashlib.file_digest((HERE/f'{STEM}.pdf').open('rb'),'sha256').hexdigest()
 text_file=TMP/f'pdf_text_{digest}.txt'
 if text_file.exists():text=text_file.read_text()
 else:
  with pymupdf.open(HERE/f'{STEM}.pdf') as rendered:text=rendered[0].get_text()
  text_file.write_text(text)
 assert 'Datasets 01' not in text
 for title in ['Fibroblast | TISCH','Fibroblast | HUSCH','Endothelial | TISCH','Endothelial | HUSCH']:assert title in text
 assert text.count('selected Fibro')==56*3 and text.count('selected Endo')==56*3
 assert text.count(' Fibro cells')==56 and text.count(' Endo cells')==56
 with Image.open(HERE/f'{STEM}.png') as im:pngsize=im.size;im.verify()
 report=dict(status='passed',panels={p:{'lineage':lin,'cohort':co,'datasets':len(cache[co]),'dataset_rows':math.ceil(len(cache[co])/8)} for p,lin,co in [('A','Fibroblast','TISCH'),('B','Fibroblast','HUSCH'),('C','Endothelial','TISCH'),('D','Endothelial','HUSCH')]},datasets_per_row=8,umap_box_inches=[UMAP_SIDE,UMAP_SIDE],umap_width_height_ratio=1.0,umap_coordinate_units_equal=True,square_umap_count=112*4,benchmark_box_inches=[UMAP_SIDE,UMAP_SIDE],benchmark_width_height_ratio=1.0,square_benchmark_count=112*4,pdf_pages=1,pdf_inches=[WIDTH,height],pdf_user_unit=int(doc.pages[0].get('/UserUnit',1)),png_pixels=pngsize,png_dpi=DPI,font_scale_from_previous=FONT_SCALE,font_sizes={'dataset_titles':font_size(20),'umap_titles':font_size(19),'axes':font_size(19),'umap_axes':font_size(18),'ticks':font_size(17),'reference_legend':font_size(17),'panel_titles':font_size(28),'panel_letters':font_size(38),'default':font_size(18)},reference_count_titles=112,selection_count_titles=336,canvas_text_clipping=0,blocks=blocks)
 (HERE/'validation_report.json').write_text(json.dumps(report,indent=2))
 (HERE/'data/reference_palette.json').write_text(json.dumps(palette,indent=2))
 print('FIGURE COMPLETE',pngsize,'inches',WIDTH,height,flush=True)

def main():
 cache=load_plot_data()
 if '--validate-existing' in sys.argv or '--compose-existing' in sys.argv:
  blocks=[]
  for lineage,cohort,panel in [('Fibroblast','TISCH','A'),('Fibroblast','HUSCH','B'),('Endothelial','TISCH','C'),('Endothelial','HUSCH','D')]:
   for offset in range(0,len(cache[cohort]),8):
    records=cache[cohort][offset:offset+8];name=f'{panel}_{offset//8:02d}';pdf=TMP/f'{name}.pdf';png=TMP/f'{name}.png'
    if pdf.exists():height=float(PdfReader(pdf).pages[0].mediabox.height)/72
    else:
     if '--compose-existing' in sys.argv:raise FileNotFoundError('Temporary blocks were cleaned; run without --compose-existing to regenerate them.')
     previous=json.loads((HERE/'validation_report.json').read_text())
     height=next(b['height'] for b in previous['blocks'] if b['panel']==panel and b['datasets']==[r['dataset'] for r in records])
    labels=sorted({v for r in records for v in r['reference_counts']})
    blocks.append(dict(panel=panel,cohort=cohort,lineage=lineage,datasets=[r['dataset'] for r in records],height=height,pdf=str(pdf),png=str(png),legend_rows=len(legend_rows(labels))))
  if '--compose-existing' in sys.argv:compose(blocks)
  report_existing(cache,blocks,sum(b['height'] for b in blocks));return
 metrics=pd.read_csv(HERE/'data/benchmark_metrics.csv')
 palette=json.loads((HERE/'data/reference_palette.json').read_text())
 if '--preview-first' in sys.argv:
  for cohort,lineage,panel in [('TISCH','Fibroblast','A'),('HUSCH','Endothelial','D')]:
   make_block(cache[cohort][:8],cohort,lineage,panel,0,metrics,palette,preview_only=True)
  return
 blocks=[]
 for lineage,cohort,panel in [('Fibroblast','TISCH','A'),('Fibroblast','HUSCH','B'),('Endothelial','TISCH','C'),('Endothelial','HUSCH','D')]:
  for start in range(0,len(cache[cohort]),8):
   blocks.append(make_block(cache[cohort][start:start+8],cohort,lineage,panel,start//8,metrics,palette))
 height,sizes=compose(blocks)
 report_existing(cache,blocks,height)
if __name__=='__main__':main()
