#!/usr/bin/env python3
"""Fig3 typography, FDR markers and categorical GRN modules; frozen analyses."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/fig3-content-mpl')
from pathlib import Path
import sys,json,hashlib,shutil,textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text
import networkx as nx
import render_fig3_balanced as previous
from unified_palette import LINEAGE,FINE
from render_fig4_updated_gwas import _write_high_resolution_png

r=previous.r;HOME=r.HOME;OUT=r.F3;SOURCE=OUT/'source_data'
STAGE=Path('/tmp/fig3-content-revision');(STAGE/'panels').mkdir(parents=True,exist_ok=True)
W=34.;GAP=.12;TOP_H=12.;PREVIOUS_MID_H=7.5;MID_H=PREVIOUS_MID_H*1.30;NET_H=13.5
CW=16.96;EW=9.7;HW=7.12;NW=16.94
SHARED='#8B1E2D';HEATMAP_SHARED='#6A7078';LETTER=33.
INDEX=[];AUDIT={};INPUTS={};FONT=[];NODE_CLASSES=[];EDGE_CLASSES=[]

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def track(p):p=Path(p);INPUTS[str(p)]=sha(p);return p
def read(p):return pd.read_csv(track(p))
def js(p):return json.loads(track(p).read_text())
def dump(p,v):Path(p).write_text(json.dumps(v,indent=2,ensure_ascii=False,default=str)+'\n')
def figure(code,w,h):
    f=plt.figure(figsize=(w,h));f.text(.015,.987,code,fontsize=LETTER,weight='bold',va='top');return f

def save(fig,code,slug):
    fig.canvas.draw();renderer=fig.canvas.get_renderer();bad=[]
    for t in fig.findobj(match=Text):
        if not t.get_visible() or not t.get_text().strip():continue
        ignored=False
        for ax in fig.axes:
            for axis,limits in [(ax.xaxis,ax.get_xlim()),(ax.yaxis,ax.get_ylim())]:
                lo,hi=sorted(limits)
                for tick in axis.get_major_ticks():
                    if t in [tick.label1,tick.label2] and not lo<=tick.get_loc()<=hi:ignored=True
        box=t.get_window_extent(renderer)
        if not ignored and (box.x0<-.5 or box.y0<-.5 or box.x1>fig.bbox.width+.5 or box.y1>fig.bbox.height+.5):bad.append(t.get_text())
        FONT.append(dict(panel=code,text=t.get_text(),font_pt=t.get_fontsize()))
    assert not bad,(code,'Clipped text',bad)
    stem=STAGE/'panels'/f'{code}_{slug}'
    fig.savefig(stem.with_suffix('.pdf'));w,h=fig.get_size_inches();plt.close(fig)
    with r.fitz.open(stem.with_suffix('.pdf')) as doc:
        _write_high_resolution_png(doc[0],stem.with_suffix('.png'),300)
        doc[0].get_pixmap(matrix=r.fitz.Matrix(.65,.65),alpha=False).save(f'/tmp/Fig3{code}_revision.png')
    INDEX.append(dict(panel='Fig3'+code,path=str(OUT/'panels'/stem.name),width_inches=w,height_inches=h))
    print('Rendered',code,flush=True);return stem

def counts(lin,code):
    track(r.OLD3/f'source_data/B_{lin}_stable_celltypes.csv')
    oldsave=r.save
    def capture(fig,stem,panel,description):
        fig.set_size_inches(8.4,TOP_H)
        return save(fig,code,f'{lin}_stable_features')
    try:r.save=capture;previous.counts(lin,code)
    finally:r.save=oldsave

def intersections(lin,code):
    info=js(SOURCE/'C_seven_set_audit.json')[lin]
    patterns=read(SOURCE/f'C_{lin}_exact_intersections.csv')
    totals=read(SOURCE/f'C_{lin}_AgingSet_overlap.csv').set_index('AgingSet').Stable_gene_overlap
    sets=previous.SETS;n=len(patterns)
    fig=figure(code,CW,6.)
    fig.text(.5,.96,f'{lin} · {info["annotated"]}/{info["total_genes"]}',fontsize=33,color=LINEAGE[lin],ha='center',va='top')
    ax=fig.add_axes([.34,.20/6,.64,3.05/6]);ax.set(xlim=(-.65,n-.35),ylim=(len(sets)-.4,-.6))
    for i in range(len(sets)):
        if i%2==0:ax.axhspan(i-.47,i+.47,color='#F1F3F4',zorder=0)
        ax.scatter(range(n),[i]*n,s=10,c='#DBDFE2')
    for j,row in patterns.iterrows():
        yy=[sets.index(s) for s in row.Pattern.split(';')]
        ax.plot([j,j],[min(yy),max(yy)],c=LINEAGE[lin],lw=1.2);ax.scatter([j]*len(yy),yy,s=18,c=LINEAGE[lin],zorder=3)
    ax.set_xticks([]);ax.set_yticks(range(len(sets)),sets,fontsize=27);ax.tick_params(length=0,pad=5)
    for sp in ax.spines.values():sp.set_visible(False)
    left=fig.add_axes([.055,.20/6,.14,3.05/6]);vals=totals.reindex(sets).tolist()
    left.barh(range(len(sets)),vals,color=LINEAGE[lin],height=.65)
    left.set(ylim=(len(sets)-.4,-.6),xlim=(max(vals)*1.4,0),xticks=[],yticks=[])
    for y,v in enumerate(vals):left.text(v+.7,y,str(v),fontsize=25.5,ha='right',va='center')
    for sp in left.spines.values():sp.set_visible(False)
    bar=fig.add_axes([.34,3.6/6,.64,1.4/6]);vals=patterns.n_genes.tolist()
    bar.bar(range(n),vals,color=LINEAGE[lin],width=.67)
    bar.set(xlim=(-.65,n-.35),ylim=(0,max(vals)*1.55),xticks=[],yticks=[])
    for j,v in enumerate(vals):bar.text(j,v+.15,str(v),fontsize=19.2 if n>=24 else 21,rotation=90,ha='center',va='bottom')
    for sp in bar.spines.values():sp.set_visible(False)
    AUDIT[code]=dict(title_pt=33,aging_set_pt=27,set_count_pt=25.5,intersection_count_pt=19.2 if n>=24 else 21,body_scale=2.,patterns=n)
    save(fig,code,f'{lin}_AgingSets_intersections')

def enrichment(lin,code):
    df=read(SOURCE/'D_merged_enrichment_displayed.csv');df=df[df.lineage.eq(lin)].sort_values(['FDR','P_value']).reset_index(drop=True)
    for row in df.itertuples():assert len(set(row.Genes.split(';')))==row.Overlap
    fig=figure(code,EW,MID_H);fig.text(.5,.965,lin,fontsize=39.78,color=LINEAGE[lin],ha='center',va='top')
    ax=fig.add_axes([.615,2.15/PREVIOUS_MID_H,.34,4.25/PREVIOUS_MID_H])
    norm=plt.Normalize(0,.1)
    for y,row in df.iterrows():
        c=plt.cm.viridis_r(norm(row.FDR))
        ax.scatter(row.Gene_ratio,y,s=18+7*row.Overlap,fc=c if row.FDR<.05 else 'white',ec='#555555' if row.FDR<.05 else c,lw=1.0)
        ax.annotate(f'n={int(row.Overlap)}',(row.Gene_ratio,y),xytext=(10,0),textcoords='offset points',fontsize=18,ha='left',va='center')
    # The existing left gutter fits every full term at 18 pt. Avoid gratuitous
    # line wrapping so the original text remains legible with half-height panels.
    labels=df.Display_term.tolist()
    ax.set_yticks(range(len(df)),labels,fontsize=18)
    ax.set_ylim(len(df)-.4,-.6);ax.set_xlim(0,df.Gene_ratio.max()*1.65)
    ax.set_xlabel('Gene ratio',fontsize=21,labelpad=10)
    ax.set_xticks(np.linspace(0,df.Gene_ratio.max()*1.5,3));ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v,p:f'{v:.3f}'))
    ax.tick_params(axis='x',labelsize=18);ax.tick_params(axis='y',length=0,pad=7);ax.spines['left'].set_visible(False)
    cax=fig.add_axes([.24,.82/PREVIOUS_MID_H,.52,.12/PREVIOUS_MID_H])
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap='viridis_r'),cax=cax,orientation='horizontal')
    cb.set_ticks([0,.025,.05,.075,.1]);cb.ax.tick_params(labelsize=16.5);cb.set_label('BH FDR',fontsize=18,labelpad=8);cb.ax.xaxis.set_label_position('top')
    leg=fig.legend(handles=[Line2D([],[],ls='',marker='o',mfc=plt.cm.viridis(.6),mec='#555555',label='FDR < 0.05'),
        Line2D([],[],ls='',marker='o',mfc='white',mec=plt.cm.viridis(.6),label='0.05 ≤ FDR < 0.10')],
        loc='lower center',bbox_to_anchor=(.5,.012),ncol=2,frameon=False,fontsize=16.5,columnspacing=1.3,handletextpad=.5)
    fig.canvas.draw();ren=fig.canvas.get_renderer()
    assert len({round(t.get_window_extent(ren).y0,1) for t in leg.get_texts()})==1
    AUDIT[code]=dict(title_pt=39.78,title_scale=2.,pathway_pt=18,x_label_pt=21,tick_pt=18,legend_pt=16.5,body_scale=1.5,
                    pathway_gene_counts=dict(zip(df.Display_term,df.Overlap.astype(int))),FDR_color='Raw original per-library BH FDR; original representative retained',significance_legend_rows=1,
                    previous_panel_height_inches=PREVIOUS_MID_H,panel_height_inches=MID_H,height_ratio=1.30,current_fonts_retained=True,pathway_labels='Full unchanged terms, single lines')
    save(fig,code,f'{lin}_functional_enrichment')

def tf_data(lin,code):
    original=js(SOURCE/f'{code}_{lin}_heatmap_audit.json')[lin]
    tests=read(SOURCE/'Fig3E_all_TF_tests.csv');tests=tests[tests.lineage.eq(lin)]
    rows=original['TFs'];cts=original['Celltypes'];pairs=original['top_pairs']
    memberships={tf:sorted({ct for factor,ct in pairs if factor==tf}) for tf in rows}
    shared={tf for tf,ct in memberships.items() if len(ct)>=2}
    return rows,cts,pairs,memberships,shared,tests

def heatmap(lin,code):
    rows,cts,pairs,owners,shared,tests=tf_data(lin,code)
    P=tests.pivot(index='TF',columns='Celltype',values='P_value').reindex(index=rows,columns=cts)
    H=tests.pivot(index='TF',columns='Celltype',values='n_overlap').reindex(index=rows,columns=cts)
    Q=tests.pivot(index='TF',columns='Celltype',values='FDR').reindex(index=rows,columns=cts)
    values=(-np.log10(P.clip(lower=1e-12))).mask(H.lt(2))
    fig=figure(code,HW,MID_H);fig.text(.14,.955,lin,fontsize=19.89,color=LINEAGE[lin],va='top')
    ax=fig.add_axes([.16,2.15/PREVIOUS_MID_H,.63,4.30/PREVIOUS_MID_H]);cm=plt.cm.YlGnBu.copy();cm.set_bad('#EEEEEE')
    im=ax.imshow(np.ma.masked_invalid(values.to_numpy()),aspect='auto',cmap=cm,vmin=0,vmax=6)
    stars=[]
    for i,tf in enumerate(rows):
        for j,ct in enumerate(cts):
            if pd.notna(Q.loc[tf,ct]) and Q.loc[tf,ct]<.05:
                ax.text(j,i,'*',ha='center',va='center',fontsize=19.89);stars.append([tf,ct])
    ax.set_yticks(range(len(rows)),rows,fontsize=12);ax.set_xticks(range(5),cts,rotation=45,ha='right',fontsize=12)
    ax.tick_params(length=0,pad=4)
    for t,ct in zip(ax.get_xticklabels(),cts):t.set_color(FINE[ct])
    for t,tf in zip(ax.get_yticklabels(),rows):t.set_color(HEATMAP_SHARED if tf in shared else FINE[owners[tf][0]])
    cax=fig.add_axes([.835,.40,.025,.32]);cb=fig.colorbar(im,cax=cax)
    cb.set_label('−log10(ORA P); descriptive rank',fontsize=12.5);cb.ax.tick_params(labelsize=11)
    fig.legend(handles=[Line2D([],[],marker='*',ls='',c='black',ms=12,label='BH FDR < 0.05')],loc='lower center',bbox_to_anchor=(.5,.025),frameon=False,fontsize=12)
    AUDIT[code]=dict(TFs=rows,Celltypes=cts,stars=stars,n_stars=len(stars),star_meaning='BH FDR < 0.05',top5_circle_removed=True,
                    matrix_values_and_order_unchanged=True,shared_candidate_TFs=sorted(shared),sharing_rule='Top5 candidate in at least two displayed Celltypes; not a joint FDR claim',
                    previous_panel_height_inches=PREVIOUS_MID_H,panel_height_inches=MID_H,height_ratio=1.30,current_fonts_retained=True)
    save(fig,code,f'{lin}_TF_candidates')

def network(lin,code,heatcode):
    rows,cts,pairs,tfowners,shared,tests=tf_data(lin,heatcode)
    n=read(SOURCE/'Fig3F_displayed_nodes.csv');n=n[n.lineage.eq(lin)].copy()
    e=read(SOURCE/'Fig3F_displayed_edges.csv');e=e[e.lineage.eq(lin)].copy()
    assert e.duplicated(['source','target']).sum()==0
    G=nx.from_pandas_edgelist(e,'source','target',edge_attr=True,create_using=nx.DiGraph)
    G.add_nodes_from(n.Node)
    pos={row.Node:np.array([row.x,row.y]) for row in n.itertuples()}
    nodeinfo=n.set_index('Node');classes={};colors={}
    shared_targets=set(e.loc[e.Edge_Type.eq('TF_Gene')&e.TF.isin(shared),'target'])
    cells_with_shared=set(e.loc[e.Edge_Type.eq('TF_Cell')&e.TF.isin(shared),'Celltype'])
    for row in n.itertuples():
        if row.Node_Type=='Celltype':category='Celltype-specific';owner=row.Label
        elif row.Node_Type=='TF':
            category='Celltype-shared' if row.Label in shared else 'Celltype-specific';owner=tfowners[row.Label][0]
        else:
            own=set(e.loc[e.target.eq(row.Node),'Celltype'].dropna())
            category='Celltype-shared' if len(own)>=2 or row.Node in shared_targets else 'Celltype-specific'
            assert own,(lin,row.Node);owner=sorted(own)[0]
        classes[row.Node]=category;colors[row.Node]=SHARED if category=='Celltype-shared' else FINE[owner]
        NODE_CLASSES.append(dict(lineage=lin,Node=row.Node,Label=row.Label,Node_Type=row.Node_Type,category=category,color=colors[row.Node],owner_celltype=owner,
            sharing_basis='Celltype retains identity; shared-module participation is outlined' if row.Node_Type=='Celltype' else ('Top5 candidate membership' if row.Node_Type=='TF' else 'Multiple celltype supports or a target of shared candidate TF')))
    widths={'Cell_Gene':1.5,'TF_Cell':2.2,'TF_Gene':1.8};styles={'Cell_Gene':'solid','TF_Cell':'dashed','TF_Gene':'dotted'}
    for row in e.itertuples():
        color=colors[row.source] if row.Edge_Type in ['TF_Cell','TF_Gene'] else colors[row.target]
        G.edges[row.source,row.target]['display_color']=color
        EDGE_CLASSES.append(dict(lineage=lin,source=row.source,target=row.target,Edge_Type=row.Edge_Type,color=color,width_pt=widths[row.Edge_Type]))
    fig=figure(code,NW,NET_H);ax=fig.add_axes([.005,.025,.78,.95]);ax.set_aspect('equal');ax.axis('off')
    for typ in ['Cell_Gene','TF_Cell','TF_Gene']:
        links=[(u,v) for u,v,d in G.edges(data=True) if d['Edge_Type']==typ]
        nx.draw_networkx_edges(G,pos,edgelist=links,ax=ax,edge_color=[G.edges[u,v]['display_color'] for u,v in links],
            style=styles[typ],width=widths[typ],alpha=.45 if typ=='Cell_Gene' else .7,arrows=typ=='TF_Gene',arrowsize=9,node_size=170)
    for typ,shape,size in [('Celltype','s',1200),('TF','^',480),('Gene','o',190)]:
        subset=n[n.Node_Type.eq(typ)]
        edges=[SHARED if typ=='Celltype' and label in cells_with_shared else 'white' for label in subset.Label]
        nx.draw_networkx_nodes(G,pos,nodelist=subset.Node.tolist(),node_color=[colors[k] for k in subset.Node],node_shape=shape,node_size=size,
            edgecolors=edges,linewidths=2.8 if typ=='Celltype' else .6,ax=ax)
    for row in n.itertuples():
        angle=np.arctan2(row.y,row.x);right=np.cos(angle)>=0
        if row.Node_Type=='Gene':
            ax.text(row.x*1.035,row.y*1.035,row.Label,fontsize=21,color=colors[row.Node],ha='right' if right else 'left',va='center',
                rotation=np.degrees(angle)+(0 if right else 180),rotation_mode='anchor',zorder=6,bbox=dict(fc='white',ec='none',alpha=.8,pad=.03))
        elif row.Node_Type=='TF':
            ax.text(.79*np.cos(angle),.79*np.sin(angle),row.Label,fontsize=21,color=colors[row.Node],ha='left' if right else 'right',va='center',
                rotation=np.degrees(angle)+(0 if right else 180),rotation_mode='anchor',zorder=9,bbox=dict(fc='white',ec='none',alpha=.85,pad=.1))
        else:
            a,b=row.Label.split('_',1);label=a+'_\n'+b
            above=row.y>0
            ax.text(row.x,row.y+(.17 if above else -.17),label,fontsize=31.5,color=colors[row.Node],ha='center',va='bottom' if above else 'top',
                zorder=10,linespacing=1.05,bbox=dict(fc='white',ec='none',alpha=.88,pad=.1))
    ax.set(xlim=(-2.91,2.91),ylim=(-2.91,2.91))
    def legend(handles,title,y):
        lg=fig.legend(handles=handles,title=title,loc='upper left',bbox_to_anchor=(.81,y),bbox_transform=fig.transFigure,
            frameon=False,fontsize=12,title_fontsize=12,borderaxespad=0,borderpad=0,handletextpad=.5,handlelength=1.3,labelspacing=.6)
        lg.set_alignment('left')
    legend([Line2D([],[],marker=shape,ls='',mfc='white',mec='#59636C',label=label,ms=size) for shape,label,size in [('s','Celltype',10),('o','Gene',8),('^','TF',9)]],'Node category',.95)
    handles=[]
    for row in n[n.Node_Type.eq('Celltype')].itertuples():
        a,b=row.Label.split('_',1);handles.append(Patch(fc=FINE[row.Label],label=a+'_\n'+b))
    handles.append(Patch(fc=SHARED,label='Celltype-shared'))
    legend(handles,'Celltype identity',.80)
    legend([Line2D([],[],color='#59636C',ls=styles[t],lw=widths[t],label=t) for t in ['TF_Cell','TF_Gene','Cell_Gene']],'Edge category',.45)
    AUDIT[code]=dict(nodes=len(n),edges=len(e),node_positions_and_edges_unchanged=True,gene_TF_font_pt=21,Celltype_font_pt=31.5,
        gene_TF_font_scale=1.5,Celltype_vs_gene_TF_font_ratio=1.5,edge_width_pt=widths,shared_candidate_TFs=sorted(shared),
        shared_color=SHARED,specific_color_source='Canonical fine Celltype palette used in G/H x-axis labels',
        shared_gene_rule='Gene has multiple supporting Celltypes or is a target in the shared-candidate-TF module',
        celltype_identity_rule='Fine Celltype fill/label retained; shared-module participation receives shared-color outline',
        gene_score_colorbar_removed='Node fill now encodes module identity; unchanged gene scores remain in the source table')
    save(fig,code,f'{lin}_TF_target_GRN')

def compose():
    h=TOP_H+MID_H+NET_H+2*GAP
    specs=[('A',0,0,8.4,TOP_H),('B',8.4+GAP,0,8.4,TOP_H),('C',16.8+2*GAP,0,CW,6),('D',16.8+2*GAP,6,CW,6)]
    x=0
    for code,width in [('E',EW),('F',EW),('G',HW),('H',HW)]:specs.append((code,x,TOP_H+GAP,width,MID_H));x+=width+GAP
    specs.extend([('I',0,TOP_H+MID_H+2*GAP,NW,NET_H),('J',NW+GAP,TOP_H+MID_H+2*GAP,NW,NET_H)])
    doc=r.fitz.open();page=doc.new_page(width=W*72,height=h*72);layout=[]
    for code,x,y,width,height in specs:
        row=next(p for p in INDEX if p['panel']=='Fig3'+code);stem=Path(row['path']).name
        rect=r.fitz.Rect(x*72,y*72,(x+width)*72,(y+height)*72)
        with r.fitz.open(STAGE/'panels'/f'{stem}.pdf') as source:
            assert np.allclose([width*72,height*72],[source[0].rect.width,source[0].rect.height],atol=.01)
            page.show_pdf_page(rect,source,0)
        layout.append(dict(panel_file=row['path'],box_pt=list(rect)))
    p=STAGE/'Fig3.pdf';doc.save(p,garbage=4,deflate=True);doc.close()
    with r.fitz.open(p) as d:
        _write_high_resolution_png(d[0],p.with_suffix('.png'),300)
        d[0].get_pixmap(matrix=r.fitz.Matrix(1800/d[0].rect.width,1800/d[0].rect.width),alpha=False).save('/tmp/Fig3_revision_overview.png')
    dump(STAGE/'Fig3_layout.json',dict(width_inches=W,height_inches=h,panels=layout,rows=['A B [C above D]','E F G H','I J'],composition_scale='Native size; 1:1',uniform_panel_letter_pt=33))

def commit():
    for p in STAGE.rglob('*'):
        if p.suffix in ['.pdf','.png'] or p.name=='Fig3_layout.json':shutil.copy2(p,OUT/p.relative_to(STAGE))
    oldidx=pd.read_csv(OUT/'panel_index.csv');extra=oldidx[~oldidx.panel.isin([p['panel'] for p in INDEX])]
    index=pd.concat([pd.DataFrame(INDEX),extra],ignore_index=True);index.to_csv(OUT/'panel_index.csv',index=False)
    idx=pd.read_csv(HOME/'panel_index.csv');pd.concat([idx[~idx.panel.str.startswith('Fig3')],index],ignore_index=True).to_csv(HOME/'panel_index.csv',index=False)
    pd.DataFrame(NODE_CLASSES).to_csv(SOURCE/'revision_network_node_classes.csv',index=False)
    pd.DataFrame(EDGE_CLASSES).to_csv(SOURCE/'revision_network_edge_classes.csv',index=False)
    pd.DataFrame(FONT).to_csv(OUT/'font_audit.csv',index=False)
    dump(OUT/'content_revision_validation.json',dict(status='passed',checks=AUDIT,source_sha256=INPUTS))
    (OUT/'figure_caption.md').write_text('''Figure 3. Stable aging features, aging-set overlap, functional enrichment and candidate regulatory networks. (A,B) Existing stable-feature counts per fine Celltype in Fibroblast and Endothelial. (C,D) Exact stable-gene intersections with the seven original aging sets; all original nonempty intersections and counts are retained and SASP is excluded. Titles and body text are twice their previous sizes. (E,F) Original integrated lineage-specific enrichment results. Each n= annotation is the number of query genes overlapping the displayed representative pathway, verified against its saved Genes list. Gene ratios, P values and original per-library BH FDR values are unchanged. Merged pathways retain their original representative statistics; n does not represent a new union or pooled test. Filled/open markers show FDR < 0.05 and 0.05 ≤ FDR < 0.10 in a single-row legend; color represents raw BH FDR. Previously enlarged title, pathway, axis and legend font sizes are retained. E–H panels are increased from 7.5 to 9.75 inches in height (130% of the preceding compact version), with font sizes unchanged; complete pathway terms fit on single lines without removing content. (G,H) Original TF target-overlap ORA heatmaps, retaining their previous values, masking, clustering and row/column order. Only * for BH FDR < 0.05 is overlaid; original Top5 hollow circles are removed. There are two significant pairs in Fibroblast (BMAL1 and CLOCK in eFibro_COL6A3_pan) and none in Endothelial. The color intensity remains the descriptive −log10(ORA P) activity proxy, not BH FDR. (I,J) Original displayed Celltype–TF–gene networks with unchanged nodes, positions and edge evidence. Celltype-shared identifies a TF selected among the original Top5 candidates in at least two of the five displayed Celltypes, irrespective of significance; it is not a claim of shared FDR-significant regulation. Shared candidate TFs and their target-module genes use a common deep-red color (#8B1E2D); genes with multiple Celltype supports also use this color. Other TFs/genes use their corresponding fine Celltype colors, matching G/H. Specific TF edges inherit that TF identity, and Celltype–gene edges inherit the gene-module identity. Fine Celltype squares retain their identity color, with a shared-color outline for participation in a shared candidate module. The Celltype identity legend includes Celltype-shared. Node shapes and edge types retain their original meanings; edges are thicker. TF and gene labels are 21pt (1.5× previous); Celltype labels are 31.5pt (1.5× TF/gene labels) and wrap for readability. Node colors now encode module identity, so the obsolete continuous gene-score colorbar is removed; original scores remain unchanged in source data. These exploratory ORA/prior-supported networks do not establish direct TF activity, causal regulation or replicated age effects.\n''')
    (OUT/'README.md').write_text('Current Fig3 rebuild: code/render_fig3_revision.py. Native-size A B [C over D] / E F G H / I J layout. C/D typography retained. E–H height is 130% of the preceding compact version (7.5 → 9.75 inches), with all text sizes retained. I/J shared modules use deep red #8B1E2D; G/H label colors are retained. Pathway n values are saved Overlap counts. G/H stars mean BH FDR<.05 only; Top5 circles are removed. Network sharing uses original Top5-candidate support across displayed Celltypes, independently of significance. See figure_caption.md, content_revision_validation.json and source_data/revision_network_*_classes.csv for definitions. Original scientific CSV inputs are read-only.\n')
    (OUT/'Fig3_legend_and_methods.md').write_text((OUT/'figure_caption.md').read_text())
    pd.DataFrame(INDEX).assign(description='Current native-size panel; see content_revision_validation.json for typography and categorical GRN rules').to_csv(OUT/'panel_sources.csv',index=False)
    dump(OUT/'current_figure_files.json',dict(main_pdf=str(OUT/'Fig3.pdf'),main_png=str(OUT/'Fig3.png'),panels=INDEX,
        renderer=str(Path(__file__).resolve()),layout=str(OUT/'Fig3_layout.json')))
    notebook=OUT/'Fig3_redistributed.ipynb'
    if notebook.exists():
        nb=json.loads(notebook.read_text())
        nb['cells']=[dict(cell_type='markdown',metadata={},source=['# Fig3 stable features, enrichment and candidate regulatory modules\n','See figure_caption.md and content_revision_validation.json.\n']),
            dict(cell_type='code',metadata={},execution_count=None,outputs=[],source=[f'from pathlib import Path\nimport sys, subprocess\nHOME=Path({str(HOME)!r})\nREBUILD=False\nif REBUILD:\n    subprocess.run([sys.executable,str(HOME/"code/render_fig3_revision.py")],check=True)\n']),
            dict(cell_type='code',metadata={},execution_count=None,outputs=[],source=['from IPython.display import display, Image\ndisplay(Image(filename=str(HOME/"Main_Fig/Fig3/Fig3.png"),width=1200))\n'])]
        dump(notebook,nb)
    codepaths=[Path(__file__).resolve(),HOME/'code/render_fig3_balanced.py',HOME/'code/unified_palette.py']
    dump(OUT/'source_code_sha256.json',{str(p.relative_to(HOME)):sha(p) for p in codepaths})
    files=sorted(p for root in [HOME/'Main_Fig',HOME/'ExtendedFig'] for p in root.rglob('*') if p.is_file())
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in files]).to_csv(HOME/'output_manifest.csv',index=False)
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size) for p in files]).to_csv(HOME/'current_directory_inventory.csv',index=False)

def main():
    r.setup();protected={str(p):sha(p) for d in ['Fig1','Fig2','Fig4','Fig5'] for p in (HOME/'Main_Fig'/d).rglob('*') if p.is_file()}
    counts('Fibroblast','A');counts('Endothelial','B')
    intersections('Fibroblast','C');intersections('Endothelial','D')
    enrichment('Fibroblast','E');enrichment('Endothelial','F')
    heatmap('Fibroblast','G');heatmap('Endothelial','H')
    network('Fibroblast','I','G');network('Endothelial','J','H')
    compose()
    assert all(sha(p)==v for p,v in INPUTS.items())
    assert all(sha(p)==v for p,v in protected.items())
    assert AUDIT['G']['n_stars']==2 and AUDIT['H']['n_stars']==0
    AUDIT.update(other_figure_files_unchanged=len(protected),input_scientific_files_unchanged=True,panel_letters_pt=33)
    commit();print('PASS: Fig3 and A–J panels updated; original scientific inputs unchanged.',flush=True)

if __name__=='__main__':main()
