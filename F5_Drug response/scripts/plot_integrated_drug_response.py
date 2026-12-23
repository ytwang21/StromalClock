#!/usr/bin/env python3
"""Publication-style annotated drug x stromal-signature association heatmap.
Uses existing tests without refitting. Fixed drug-batch representative across all
columns, no cellwise best-batch picking. Red = negative score-AUC Pearson r.
"""
from pathlib import Path
import argparse,json,hashlib,re,sys
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage,leaves_list
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,TwoSlopeNorm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[2]/'outputs/drug_response'
PROJECT=ROOT.parents[2]
LINEAGE={'Fibroblast':'#B84C55','Endothelial':'#337CB5'}
SUBTYPE={'Global':'#CFD3D5','Myfibro':'#BC788E','eFibro':'#619BC2','qFibro':'#66A88D','ArtEC':'#AD7FA8','CapEC':'#65AC9E','VenEC':'#7497C5','EndoMT':'#D19A62'}
INDICATION={'Cancer indication':'#E9A06C','Other indication':'#7B9DBB','Unannotated':'#D6D6D6'}
MOA={'DNA / cell cycle':'#CF85AA','Kinase signaling':'#8D82BD','Receptor / channel':'#6AB8A6','Metabolic / enzyme':'#D1B56C','Other / unannotated':'#D6D6D6'}

def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()

def moa_class(s):
 t=str(s).lower()
 for label,pattern in [('DNA / cell cycle',r'parp|topoisomer|dna |dna-|rna synthesis|microtubul|tubulin|cdk inhibitor|chk inhibitor|aurora'),('Kinase signaling',r'kinase|mtor|fgfr|vegfr|pdgfr|mek inhibitor|raf inhibitor|pi3k|src inhibitor|syk inhibitor|jak inhibitor'),('Receptor / channel',r'receptor|ion channel|channel blocker|sodium channel|calcium channel|potassium channel'),('Metabolic / enzyme',r'reductase|phosphodiesterase|converting enzyme|phosphatase|oxygenase|oxidase|dehydrogenase|atpase|synthase')]:
  if re.search(pattern,t):return label
 return 'Other / unannotated'

def prepare(root,top_per_signature):
 source=root/'tables/all_drug_signature_tests.csv';d=pd.read_csv(source);info=pd.read_csv(root/'tables/query_gene_sets.csv').sort_values(['Lineage','Rank'])
 info=pd.concat([info[info.Lineage.eq(lin)].sort_values('Rank') for lin in LINEAGE],ignore_index=True);queries=info.Query.tolist();assert len(queries)==12
 for col in ['Negative_candidate','Robust_negative']:
  if d[col].dtype!=bool:d[col]=d[col].astype(str).str.lower().eq('true')
 names=set(d.loc[d.Robust_negative,'name'])
 for query in queries:
  subset=d[d.Query.eq(query)&d.Negative_candidate].sort_values(['FDR_query','Pearson_r']).drop_duplicates('name').head(top_per_signature);names.update(subset['name'])
 selected=[]
 for name in sorted(names):
  z=d[d['name'].eq(name)];strong=z[z.Robust_negative]
  representative=(strong.sort_values(['Adjusted_FDR_global','FDR_global','broad_id']) if len(strong) else z[z.Negative_candidate].sort_values(['FDR_query','broad_id'])).iloc[0]
  fixed=z[z.broad_id.eq(representative.broad_id)].set_index('Query').reindex(queries);assert len(fixed)==12 and fixed.Pearson_r.notna().all()
  support=fixed[fixed.Negative_candidate].copy();support['Lineage']=[q.split('__')[0] for q in support.index]
  best=support.groupby('Lineage').Pearson_r.min().reindex(list(LINEAGE));preferred=best.idxmin()
  record=representative.to_dict();record.update(Preferred_lineage=preferred,Selection_basis='Robust-negative support' if len(strong) else 'Query-FDR support only',All_batch_IDs=';'.join(sorted(set(z.broad_id))),Representative_policy='One fixed batch: best adjusted-global-FDR robust association; otherwise best query-FDR negative association; same batch for all columns',MOA_class=moa_class(representative.moa))
  record['Indication_class']={'Cancer indication annotated':'Cancer indication','Other indication annotated':'Other indication'}.get(representative.Indication_category,'Unannotated');selected.append(record)
 rows=pd.DataFrame(selected);query_index=d.set_index(['broad_id','Query']);ordered=[]
 for lin in LINEAGE:
  group=rows[rows.Preferred_lineage.eq(lin)];profiles=np.array([[query_index.loc[(drug,q),'Pearson_r'] for q in queries] for drug in group.broad_id])
  order=leaves_list(linkage(profiles,method='average',metric='euclidean',optimal_ordering=True)) if len(group)>1 else np.arange(len(group))
  ordered.extend(group.iloc[order].to_dict('records'))
 rows=pd.DataFrame(ordered).reset_index(drop=True);rows['Row']=np.arange(1,len(rows)+1)
 features=pd.read_csv(root/'tables/stable_features.csv');genes=set(features.Canonical_gene.str.upper());labels=[]
 for v in rows.itertuples():
  targets=[t.strip() for t in re.split('[,;|]',str(v.target)) if t.strip() and t.strip()!='nan'];hits=[g for g in targets if g.upper() in genes];targets=hits+[g for g in targets if g not in hits];label=', '.join(targets[:3])+('…' if len(targets)>3 else '')
  labels.append(str(v.name)+(' | '+label if label else ''));rows.loc[v.Index,'Label_targets']=label;rows.loc[v.Index,'Stable_target_hits']=';'.join(hits)
 matrix=np.zeros((len(rows),len(info)));long=[]
 for i,v in rows.iterrows():
  for j,q in enumerate(queries):
   cell=query_index.loc[(v.broad_id,q)].to_dict();cell.update(Row=i+1,Column=j+1,Query=q,Drug=v['name'],broad_id=v.broad_id,Sensitivity_score=-float(cell['Pearson_r']),Representative_batch=True);matrix[i,j]=cell['Sensitivity_score'];long.append(cell)
 info['Column']=np.arange(1,len(info)+1);info['Subtype']=info.Celltype.map(lambda s:'Global' if s=='Global' else s.split('_')[0]);assert info.Subtype.isin(SUBTYPE).all()
 return d,info,rows,matrix,pd.DataFrame(long),labels

def draw(root,info,rows,matrix,values,labels,fdr,stem):
 plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Liberation Sans','DejaVu Sans'],'font.size':9,'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.6,'savefig.facecolor':'white'})
 n=len(rows);height=max(11,n*.235+3.2);fig=plt.figure(figsize=(16,height));bottom=.15;top=.855;hh=top-bottom
 axes=[];vmax=max(.3,np.ceil(np.abs(matrix).max()*10)/10);norm=TwoSlopeNorm(vmin=-vmax,vcenter=0,vmax=vmax)
 for k,lin in enumerate(LINEAGE):
  start=6*k;left=.08+k*.178;ax=fig.add_axes([left,bottom,.166,hh]);axes.append(ax)
  im=ax.imshow(matrix[:,start:start+6],aspect='auto',cmap='RdBu_r',norm=norm,interpolation='nearest')
  ax.set_xticks(range(6),info.iloc[start:start+6].Celltype,rotation=65,ha='right',rotation_mode='anchor',fontsize=9);ax.tick_params(axis='x',length=0,pad=8);ax.set_yticks([]);ax.set_ylim(n-.5,-.5)
  for spine in ax.spines.values():spine.set_linewidth(.65);spine.set_color('#555555')
  sub=values[values.Column.between(start+1,start+6)]
  for v in sub.itertuples():
   if v.Robust_negative:ax.text(v.Column-start-1,v.Row-1,'*',ha='center',va='center',fontsize=8,color='#191919')
   elif v.FDR_query<fdr:ax.plot(v.Column-start-1,v.Row-1,'o',ms=1.6,color='#242424',mew=0)
  for barid,(col,palette) in enumerate([('Lineage',LINEAGE),('Subtype',SUBTYPE)]):
   bar=fig.add_axes([left,top+.007+(1-barid)*.018,.166,.014]);colors=[palette[s] for s in info.iloc[start:start+6][col]];bar.imshow(np.arange(6)[None,:],aspect='auto',cmap=ListedColormap(colors),vmin=-.5,vmax=5.5);bar.axis('off')
  fig.text(left+.083,top+.062,lin,ha='center',va='bottom',fontsize=13,color=LINEAGE[lin],weight='normal')
 axes[1].set_yticks(range(n),labels,fontsize=8.3);axes[1].yaxis.tick_right();axes[1].tick_params(axis='y',length=0,pad=6)
 fig.text(.08,.968,'Stable aging signatures and drug response',fontsize=17,weight='bold',ha='left',va='top')
 fig.text(.08,.944,'CCLE / PRISM cancer-cell-line associations',fontsize=10,color='#555555',ha='left',va='top')
 fig.text(.427,top+.036,'Lineage',fontsize=8,va='center');fig.text(.427,top+.018,'Subtype',fontsize=8,va='center')
 # Left-side annotation tracks in the style of the supplied reference.
 for k,(col,palette,label) in enumerate([('Indication_class',INDICATION,'Indication'),('MOA_class',MOA,'MOA')]):
  ax=fig.add_axes([.047+k*.013,bottom,.010,hh]);names=list(palette);codes=[names.index(s) for s in rows[col]];ax.imshow(np.array(codes)[:,None],aspect='auto',cmap=ListedColormap(list(palette.values())),vmin=-.5,vmax=len(names)-.5);ax.axis('off');fig.text(.052+k*.013,bottom-.008,label,rotation=90,ha='right',va='top',fontsize=8)
  axes.append(ax)
 boundary=int(rows.Preferred_lineage.eq('Fibroblast').sum())
 for ax in axes:
  if boundary and boundary<n:ax.axhline(boundary-.5,c='white',lw=3)
 for lin in LINEAGE:
  indices=np.flatnonzero(rows.Preferred_lineage.eq(lin));mid=(indices[0]+indices[-1]+1)/2 if len(indices) else 0
  if len(indices):fig.text(.032,top-mid/n*hh,'Strongest association: '+lin,rotation=90,va='center',ha='center',fontsize=8,color=LINEAGE[lin])
 # Right legends sit beyond the complete drug/target labels, not on the matrix.
 def legend(palette,title,y,ncol=1):
  handles=[Patch(fc=c,ec='none',label=label) for label,c in palette.items()];leg=fig.legend(handles=handles,title=title,loc='upper left',bbox_to_anchor=(.70,y),frameon=False,fontsize=8,title_fontsize=9,ncol=ncol,handlelength=1.2,labelspacing=.7,borderaxespad=0);leg.set_alignment('left')
 legend({s:SUBTYPE[s] for s in ['Global','eFibro','Myfibro','qFibro','VenEC','EndoMT','CapEC','ArtEC']},'Signature subtype',.89)
 legend(INDICATION,'Drug indication (PRISM)',.70)
 legend(MOA,'Drug MOA (keyword groups)',.59)
 fig.legend(handles=[Line2D([],[],marker='*',ls='',c='#222222',label='Robust negative association',ms=7),Line2D([],[],marker='o',ls='',c='#222222',label=f'Query FDR < {fdr:g}',ms=3)],title='Statistical support',loc='upper left',bbox_to_anchor=(.70,.43),frameon=False,fontsize=8,title_fontsize=9,borderaxespad=0)
 cax=fig.add_axes([.70,.31,.155,.014]);cb=fig.colorbar(im,cax=cax,orientation='horizontal');cb.set_ticks([-vmax,0,vmax]);cb.ax.tick_params(length=2,labelsize=8);cb.set_label('Sensitivity association (−Pearson r)',fontsize=9,labelpad=7)
 fig.text(.70,.345,'Higher AUC',ha='left',fontsize=8,color='#315C86');fig.text(.855,.345,'Lower AUC',ha='right',fontsize=8,color='#A43343')
 fig.text(.70,.255,'Red: higher signature score\nassociates with lower AUC.\nBlue: higher AUC association.\n\nDrug | annotated targets (≤3).\nFull targets and statistics: CSV.',fontsize=8,va='top',linespacing=1.5,color='#444444')
 fig.text(.08,.025,'Rows: all robust candidates plus the top two significant negative drugs per signature. Fixed drug batch across columns.\nRow blocks reflect the strongest negative association; they do not establish differential efficacy or stromal anti-aging benefit.',fontsize=8,color='#555555',ha='left',va='bottom',linespacing=1.6)
 fig.canvas.draw();renderer=fig.canvas.get_renderer();right=max(t.get_window_extent(renderer).transformed(fig.transFigure.inverted()).x1 for t in axes[1].get_yticklabels())
 assert right<.69,f'Drug labels overlap legends ({right:.3f}); increase canvas width or shorten targets'
 for ext in ['.png','.pdf']:fig.savefig(stem.with_suffix(ext),dpi=350,bbox_inches='tight',pad_inches=.12)
 plt.close(fig)

def main(argv=None):
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input',type=Path,default=ROOT);ap.add_argument('--top-per-signature',type=int,default=2);args=ap.parse_args(argv);root=args.input.resolve();parameters=json.loads((root/'parameters.json').read_text());fdr=float(parameters.get('fdr',.1));d,info,rows,matrix,values,labels=prepare(root,args.top_per_signature)
 stem=root/'Stromal_drug_response_integrated';draw(root,info,rows,matrix,values,labels,fdr,stem)
 rows.to_csv(root/(stem.name+'_rows.csv'),index=False);info.to_csv(root/(stem.name+'_columns.csv'),index=False);values.to_csv(root/(stem.name+'_values.csv'),index=False)
 pd.DataFrame(matrix,index=rows['name'],columns=info.Query).rename_axis('Drug').to_csv(root/(stem.name+'_matrix.csv'))
 provenance=dict(Input=str(root/'tables/all_drug_signature_tests.csv'),Input_SHA256=sha(root/'tables/all_drug_signature_tests.csv'),N_drugs=len(rows),N_queries=len(info),Query_order=info.Query.tolist(),FDR_threshold=fdr,Row_selection='All drug names with robust-negative support in any signature, union top two query-FDR-passing negative drugs per signature; no weak candidates added',Representative_policy='One original batch per drug name, fixed across all 12 columns; no pooled statistics or cellwise best-batch selection',Color_value='-Pearson_r, unadjusted primary score-AUC correlation, no per-row zscoring or clipping to zero',Markers='*: pre-existing Robust_negative; dot: original query FDR below configured threshold, either sign',Row_blocks='Lineage with strongest original significant negative correlation; descriptive, not a formal between-lineage difference test',Column_annotations=['Lineage','Subtype'],Row_annotations=['PRISM historical indication category','MOA keyword display group'],Drug_category_policy='No fabricated chemo/noncancer/targeted classes; preserve historical PRISM indication metadata; MOA groups are keyword-derived display annotations',Clinical_scope='Cancer-cell-line signature association, not measured drug efficacy in normal stromal cells',Target_label_policy='Prefer annotated targets present among stable genes, then other original PRISM targets; up to 3; full targets retained in rows CSV',MOA_colors=MOA,Subtype_colors=SUBTYPE)
 (root/(stem.name+'_provenance.json')).write_text(json.dumps(provenance,indent=2,ensure_ascii=False)+'\n');print(json.dumps({k:provenance[k] for k in ['N_drugs','N_queries','FDR_threshold']},ensure_ascii=False),flush=True)
if __name__=='__main__':main()
