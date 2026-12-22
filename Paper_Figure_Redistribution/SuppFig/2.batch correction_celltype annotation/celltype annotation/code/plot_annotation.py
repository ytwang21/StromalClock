"""Paired long-form annotation figure from compact, reproducible plot data."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/fib_endo_annotation_mpl')
os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
from pathlib import Path
import json,time,hashlib
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from PIL import Image
from pypdf import PdfReader

BASE=Path(__file__).resolve().parents[1];DATA=BASE/'source_data';STEM='supp_fig4_Fib_Endo_celltype_annotation'
W,H=32,72;BLOCK=36
PALETTE_PATH=BASE.parents[3]/'F1_StromalAtlas/extended_figure1_subtype/color_map.json'
LABELS={'T':'T','B':'B','NK':'NK','Epi':'Epithelial','MoMac':'Mono/Macro','Fibro':'Fibroblast','Endo':'Endothelial'}
ORDER=list(LABELS)
CONTINUOUS_COLORS=['#FFFFFF','#FEE0D2','#FC9272','#EF3B2C','#CB181D']
CMAP=LinearSegmentedColormap.from_list('marker_expression',CONTINUOUS_COLORS)
TISSUE_CMAP=LinearSegmentedColormap.from_list('tissue_fraction',CONTINUOUS_COLORS)

def axes(fig,left,top,width,height):return fig.add_axes([left/W,1-(top+height)/H,width/W,height/H])
def text(fig,x,y,s,**kw):return fig.text(x/W,1-y/H,s,va='top',**kw)

def map_panel(fig,frame,values,meta,x,y,width,height,title,vmax,subtitle=None,show_ylabel=True):
 ax=axes(fig,x,y,width-.42,height)
 xy=frame[['UMAP1','UMAP2']].to_numpy();order=np.argsort(values,kind='stable')
 ax.scatter(xy[order,0],xy[order,1],c=values[order],vmin=0,vmax=vmax,cmap=CMAP,s=.35,linewidths=0,rasterized=True)
 limits=meta['umap_limits'];low=np.array(limits['min']);high=np.array(limits['max']);pad=(high-low)*.025
 ax.set_xlim(low[0]-pad[0],high[0]+pad[0]);ax.set_ylim(low[1]-pad[1],high[1]+pad[1]);ax.set_aspect('equal',adjustable='box')
 ax.set_xticks([]);ax.set_yticks([]);ax.spines[['top','right','bottom','left']].set_visible(False)
 ax.set_xlabel('UMAP 1',fontsize=20,labelpad=3)
 if show_ylabel:ax.set_ylabel('UMAP 2',fontsize=20,labelpad=3)
 ax.set_title(title,fontsize=26,pad=24 if subtitle else 12,fontweight='medium')
 if subtitle:ax.text(.5,1.015,subtitle,transform=ax.transAxes,ha='center',va='bottom',fontsize=18,color='#5A6571')
 # Align color bar to the actual square UMAP drawing region.
 pos=ax.get_position();cax=fig.add_axes([pos.x1+.05/W,pos.y0+.10*pos.height,.12/W,.80*pos.height])
 cb=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(0,vmax),cmap=CMAP),cax=cax)
 cb.set_ticks([0,vmax/2,vmax]);cb.set_ticklabels([f'{v:.2g}' for v in [0,vmax/2,vmax]])
 cb.ax.tick_params(labelsize=18,length=2,pad=3);cb.outline.set_visible(False)

def main(preview_lineage=None):
 global H
 if preview_lineage:H=BLOCK
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':22,'axes.labelsize':24,'xtick.labelsize':20,'ytick.labelsize':20,'pdf.fonttype':42,'ps.fonttype':42})
 frames={lin:pd.read_parquet(DATA/(lin+'_umap_plot.parquet')) for lin in ([preview_lineage] if preview_lineage else ['fibro','endo'])}
 meta={lin:json.loads((DATA/(lin+'_provenance.json')).read_text()) for lin in frames}
 palette=json.loads(PALETTE_PATH.read_text())
 used_colors={}
 for lin,frame in frames.items():
  labels=set(frame['Celltype'].astype(str));colors=palette['celltype_colors'][lin]
  assert labels==set(colors),f'{lin}: reference palette labels differ: {labels ^ set(colors)}'
  used_colors[lin]={label:colors[label] for label in colors}
 assert all(len(f)==300000 for f in frames.values())
 # One shared expression scale across all seven lineages and both atlases.
 score_vmax=max(float(np.quantile(f['score_'+k],.995)) for f in frames.values() for k in ORDER)
 assert score_vmax>0
 fig=plt.figure(figsize=(W,H),dpi=35,facecolor='white');limits={};reported={}
 for block,(lin,frame) in enumerate(frames.items()):
  top=block*BLOCK;m=meta[lin];name='Fibroblast' if lin=='fibro' else 'Endothelial';letters='BCDE' if block==0 else 'GHIJ'
  text(fig,.65,top+.35,f'{name} Atlas',fontsize=38,fontweight='bold',color='#142C43')
  text(fig,10.6,top+.52,f"{m['n_atlas_cells']:,} total cells  |  300,000 cells shown per UMAP",fontsize=25)
  text(fig,.65,top+1.20,'A' if block==0 else 'F',fontsize=33,fontweight='bold')
  text(fig,1.45,top+1.22,'Celltype annotation',fontsize=28)
  colors=used_colors[lin];labels=list(colors)
  ax=axes(fig,1.1,top+2.0,7.2,5.6)
  xy=frame[['UMAP1','UMAP2']].to_numpy()
  point_colors=frame['Celltype'].astype(str).map(colors)
  assert point_colors.notna().all()
  ax.scatter(xy[:,0],xy[:,1],c=point_colors.to_numpy(),s=.6,linewidths=0,rasterized=True)
  low=np.array(m['umap_limits']['min']);high=np.array(m['umap_limits']['max']);pad=(high-low)*.025
  ax.set_xlim(low[0]-pad[0],high[0]+pad[0]);ax.set_ylim(low[1]-pad[1],high[1]+pad[1]);ax.set_aspect('equal',adjustable='box')
  ax.set_xticks([]);ax.set_yticks([]);ax.spines[['top','right','bottom','left']].set_visible(False)
  ax.set_xlabel('UMAP 1',fontsize=23);ax.set_ylabel('UMAP 2',fontsize=23)
  # Fixed explicit legend coordinates keep long Celltype names readable.
  nrows=int(np.ceil(len(labels)/3))
  for j,label in enumerate(labels):
   col,row=divmod(j,nrows);x=9.1+col*7.45;y=top+2.0+row*.43
   fig.add_artist(Line2D([x/W],[1-(y+.12)/H],marker='o',markersize=10,linestyle='',color=colors[label],transform=fig.transFigure))
   text(fig,x+.24,y,label,fontsize=20)
  top+=7.2
  text(fig,.65,top+1.20,letters[0],fontsize=33,fontweight='bold');text(fig,1.45,top+1.22,'Lineage marker expression',fontsize=28)
  text(fig,1.45,top+1.71,'Mean saved expression; common scale. Titles show retained / requested genes; T/NK coverage is limited.',fontsize=21,color='#526171')
  for j,key in enumerate(ORDER):
   map_panel(fig,frame,frame['score_'+key].to_numpy(),m,1.1+j*4.35,top+2.90,3.75,2.7,LABELS[key],score_vmax,f"{len(m['present'][key])}/{len(m['marker_dictionary'][key])} genes",show_ylabel=j==0)
  text(fig,.65,top+6.28,letters[1],fontsize=33,fontweight='bold');text(fig,1.45,top+6.30,f'{name} markers',fontsize=28)
  text(fig,1.45,top+6.78,'Expression in saved X; color limits are set separately for each gene (99th percentile of positive cells).',fontsize=21,color='#526171')
  limits[lin]={}
  for j,gene in enumerate(m['classical_markers']):
   values=frame['gene_'+gene].to_numpy();positive=values[values>0];vmax=float(np.quantile(positive,.99)) if len(positive) else 1.
   limits[lin][gene]={'vmin':0,'vmax':vmax,'n_clipped':int((values>vmax).sum()),'n_positive':int(len(positive))}
   map_panel(fig,frame,values,m,1.05+j*3.83,top+7.88,3.25,2.65,gene,vmax,show_ylabel=j==0)
  text(fig,.65,top+11.02,letters[2],fontsize=33,fontweight='bold');text(fig,1.45,top+11.04,'Tissue composition within each Leiden cluster',fontsize=28)
  text(fig,1.45,top+11.52,'All Atlas cells; each column sums to 100%. Outlined cell: dominant tissue in that cluster.',fontsize=21,color='#526171')
  frac=pd.read_csv(DATA/(lin+'_leiden_tissue_fractions.csv'),index_col=0);frac.index=frac.index.astype(str)
  audit=pd.read_csv(DATA/(lin+'_annotation_suffix_audit.csv'),dtype={'leiden':str})
  assert np.allclose(frac.sum(axis=1),1) and int(audit.n_cells.sum())==m['n_atlas_cells']
  arr=frac.T.to_numpy();ncl=len(frac);nt=len(frac.columns)
  ax=axes(fig,3.15,top+12.12,26.3,10.9)
  im=ax.pcolormesh(np.arange(ncl+1)-.5,np.arange(nt+1)-.5,arr,cmap=TISSUE_CMAP,vmin=0,vmax=1,edgecolors='none',antialiased=False)
  ax.set_xlim(-.5,ncl-.5);ax.set_ylim(nt-.5,-.5)
  ax.set_yticks(range(nt),frac.columns,fontsize=20);ax.set_xticks(range(ncl),frac.index,fontsize=19,rotation=90)
  ax.tick_params(axis='both',length=0,pad=7);ax.set_xlabel('Leiden cluster',fontsize=24,labelpad=8);ax.set_ylabel('Tissue',fontsize=24,labelpad=14)
  for j in range(ncl):
   row=int(np.argmax(arr[:,j]));ax.add_patch(Rectangle((j-.5,row-.5),1,1,fill=False,edgecolor='#172D43',lw=1.15))
  for spine in ax.spines.values():spine.set_visible(False)
  cax=axes(fig,29.90,top+14.0,.25,6.6);cb=fig.colorbar(im,cax=cax);cb.set_ticks([0,.25,.5,.75,1]);cb.set_ticklabels(['0','25','50','75','100']);cb.set_label('Within-cluster tissue fraction (%)',fontsize=23,labelpad=12);cb.ax.tick_params(labelsize=21);cb.outline.set_visible(False)
  text(fig,.65,top+23.95,letters[3],fontsize=33,fontweight='bold');text(fig,1.45,top+23.97,'Dominant tissue fraction and annotation suffix',fontsize=28)
  ax=axes(fig,3.15,top+24.65,26.3,1.4);p=audit.dominant_fraction.to_numpy()*100;is_specific=p>70
  ax.axhline(70,color='#B64A4A',ls='--',lw=2,zorder=1)
  ax.vlines(np.arange(ncl),0,p,color=np.where(is_specific,'#247E93','#A4AEB8'),lw=2,zorder=2)
  ax.scatter(np.arange(ncl),p,c=np.where(is_specific,'#00657D','#7D8792'),s=55,zorder=3)
  ax.set_xlim(-.5,ncl-.5);ax.set_ylim(0,106);ax.set_yticks([0,70,100],['0','70','100'],fontsize=20)
  ax.set_ylabel('Largest tissue\nfraction (%)',fontsize=20,rotation=0,ha='right',va='center',labelpad=25)
  ax.set_xticks(np.arange(ncl),audit.rule_suffix,fontsize=19,rotation=90);ax.tick_params(axis='x',length=0,pad=10)
  for tick,specific in zip(ax.get_xticklabels(),is_specific):tick.set_color('#00657D' if specific else '#65717E')
  ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',color='#E7EBEF',lw=.7)
  handles=[Line2D([],[],marker='o',ls='',color='#00657D',label='>70%: tissue suffix'),Line2D([],[],marker='o',ls='',color='#7D8792',label='≤70%: pan')]
  ax.legend(handles=handles,loc='upper right',bbox_to_anchor=(1,1.65),ncol=2,frameon=False,fontsize=21,handletextpad=.4,columnspacing=1.1)
  reported[lin]={'n_atlas_cells':m['n_atlas_cells'],'n_plotted_cells':len(frame),'n_leiden':ncl,'tissue_composition_cells':int(audit.n_cells.sum()),'all_suffixes_match':bool(audit.suffix_matches_rule.all()),'tissue_specific_clusters':int(is_specific.sum()),'pan_clusters':int((~is_specific).sum())}
  print(time.strftime('%F %T'),'rendered panels',lin,flush=True)
 if preview_lineage:
  fig.savefig('/tmp/'+STEM+'_'+preview_lineage+'_preview.png',dpi=60,facecolor='white');plt.close(fig);return
 fig.savefig(BASE/(STEM+'.pdf'),dpi=200,facecolor='white')
 print(time.strftime('%F %T'),'PDF saved',flush=True)
 fig.savefig(BASE/(STEM+'.png'),dpi=300,facecolor='white')
 # A small, disposable preview assists visual inspection without duplicating data.
 fig.savefig('/tmp/Fib_Endo_celltype_annotation_preview.png',dpi=45,facecolor='white')
 plt.close(fig)
 report={'status':'complete','sampling_applies_to':'UMAP only; hierarchical Celltype x 48x48 UMAP bins','lineages':reported,'score_color_scale':{'vmin':0,'vmax':score_vmax,'setting':'maximum per-lineage/atlas 99.5th percentile; shared across 14 score maps'},'gene_color_limits':limits,'continuous_colormaps':{'panels':['B','C','D','G','H','I'],'colors_low_to_high':CONTINUOUS_COLORS,'expression_panels':['B','C','G','H'],'tissue_fraction_panels':['D','I']},'celltype_palette':{'source':str(PALETTE_PATH.resolve()),'sha256':hashlib.sha256(PALETTE_PATH.read_bytes()).hexdigest(),'colors':used_colors,'all_labels_match_reference':True},'pdf_point_layer_dpi':200,'png_dpi':300,'files':{}}
 assert len(PdfReader(BASE/(STEM+'.pdf')).pages)==1
 Image.MAX_IMAGE_PIXELS=None
 with Image.open(BASE/(STEM+'.png')) as im:
  report['png_pixels']=list(im.size);assert im.size==(9600,21600);im.verify()
 for ext in ['pdf','png']:
  p=BASE/(STEM+'.'+ext)
  with p.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
  report['files'][p.name]={'bytes':p.stat().st_size,'sha256':sha}
 (BASE/'figure_validation.json').write_text(json.dumps(report,indent=2))
 print(time.strftime('%F %T'),'COMPLETE',json.dumps(reported),flush=True)

if __name__=='__main__':
 import argparse
 parser=argparse.ArgumentParser();parser.add_argument('--preview-lineage',choices=['fibro','endo']);args=parser.parse_args();main(args.preview_lineage)
