"""Readable TF heatmaps and circular GRNs from unchanged saved source tables."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import TwoSlopeNorm
import networkx as nx
import render_original_style as r

COLS=['#0072B2','#D55E00','#009E73','#CC79A7','#E69F00']

def tf_heatmaps():
    alltests=pd.read_csv(r.F3/'source_data/Fig3E_all_TF_tests.csv')
    fig=plt.figure(figsize=(14,8));fig.text(.015,.987,'E',fontsize=33,weight='bold',va='top')
    audits={}
    for col,lin in enumerate(['Fibroblast','Endothelial']):
        base=r.PROJECT/f'F3_ds_analysis/F3_analysis/Top5_SourceNonzero_Fig4_cg/{lin}'
        cts=pd.read_csv(base/'tables/Celltype_ranking.csv').head(5).Celltype.tolist()
        sep=alltests[alltests.lineage.eq(lin)]
        chosen=pd.concat([sep[sep.Celltype.eq(ct)&sep.n_overlap.ge(2)].sort_values(['P_value','TF']).head(5) for ct in cts],ignore_index=True)
        pairs=set(zip(chosen.TF,chosen.Celltype));S=pd.read_csv(base/'TF/shared_TF_statistics_all.csv')
        rows=S[S.TF.isin(set(chosen.TF))].TF.tolist()
        P=sep.pivot(index='TF',columns='Celltype',values='P_value').reindex(index=rows,columns=cts)
        H=sep.pivot(index='TF',columns='Celltype',values='n_overlap').reindex(index=rows,columns=cts)
        Q=sep.pivot(index='TF',columns='Celltype',values='FDR').reindex(index=rows,columns=cts)
        values=(-np.log10(P.clip(lower=1e-12))).mask(H.lt(2))
        ax=fig.add_axes([.07+col*.50,.28,.36,.58]);cm=plt.cm.YlGnBu.copy();cm.set_bad('#EEEEEE')
        im=ax.imshow(np.ma.masked_invalid(values.to_numpy()),aspect='auto',cmap=cm,vmin=0,vmax=6)
        for i,tf in enumerate(rows):
            for j,ct in enumerate(cts):
                if (tf,ct) in pairs:ax.plot(j-.18,i,'o',mfc='none',mec='black',ms=5,mew=.8)
                if pd.notna(Q.loc[tf,ct]) and Q.loc[tf,ct]<.05:ax.text(j+.18,i,'*',ha='center',va='center',fontsize=19.89)
        fs=(7.14 if col==0 else 7.73)*1.5
        ax.set_yticks(range(len(rows)),rows,fontsize=fs);ax.set_xticks(range(5),cts,rotation=45,ha='right',fontsize=fs)
        ax.tick_params(length=0,pad=4)
        for t,c in zip(ax.get_xticklabels(),COLS):t.set_color(c)
        fig.text(.07+col*.50,.935,lin,fontsize=19.89,va='top')
        cax=fig.add_axes([.445+col*.50,.40,.012,.32]);cb=fig.colorbar(im,cax=cax)
        cb.set_label('−log10(ORA P); descriptive rank',fontsize=16.575);cb.ax.tick_params(labelsize=13.26)
        audits[lin]={'TFs':rows,'Celltypes':cts,'top_pairs':sorted(list(pairs)),'matrix_values_unchanged':True}
    stem=r.F3/'panels/E_TF_shared_lineage_candidates';r.save(fig,stem,'Fig3E','Original TF matrix values/order/symbols/colors; text 150%; no prose footer')
    # Trim only the empty space below the longest diagonal Celltype label.
    with r.fitz.open(stem.with_suffix('.pdf')) as document:
        pix=document[0].get_pixmap(alpha=False)
        pixels=np.frombuffer(pix.samples,np.uint8).reshape(pix.height,pix.width,pix.n)
        ink=np.where((pixels[:,:,:3]<245).any(axis=2).any(axis=1))[0]
        bottom=min(document[0].rect.height,float(ink[-1]+11))
        document[0].set_cropbox(r.fitz.Rect(0,0,document[0].rect.width,bottom))
        temp=stem.with_name(stem.name+'_spacing_tmp');r.export_pdf(document,temp)
    for ext in ['.pdf','.png']:temp.with_suffix(ext).replace(stem.with_suffix(ext))
    for entry in r.INDEX:
        if entry['path']==str(stem):entry['height_inches']=bottom/72
    r.dump(r.F3/'source_data/E_large_text_heatmap_audit.json',audits)
    return stem

def networks():
    nodes=pd.read_csv(r.F3/'source_data/Fig3F_displayed_nodes.csv');edges=pd.read_csv(r.F3/'source_data/Fig3F_displayed_edges.csv')
    fig=plt.figure(figsize=(14,6.4));fig.text(.015,.987,'F',fontsize=33,weight='bold',va='top');audits={}
    for col,lin in enumerate(['Fibroblast','Endothelial']):
        n=nodes[nodes.lineage.eq(lin)];e=edges[edges.lineage.eq(lin)]
        G=nx.DiGraph()
        for row in n.itertuples():G.add_node(row.Node)
        for row in e.itertuples():
            if not G.has_edge(row.source,row.target):G.add_edge(row.source,row.target,Edge_Type=row.Edge_Type)
        assert set(G.edges)==set(zip(e.source,e.target))
        pos={row.Node:np.array([row.x,row.y]) for row in n.itertuples()}
        ax=fig.add_axes([.015+col*.5,.035,.395,.93]);ax.set_aspect('equal');ax.axis('off')
        for typ,color,ls,width,alpha in [('Cell_Gene','#B0B0B0','solid',.55,.35),('TF_Cell','#626262','dashed',.8,.6),('TF_Gene','#A56A8C','dotted',.65,.55)]:
            links=[(u,v) for u,v,data in G.edges(data=True) if data['Edge_Type']==typ]
            nx.draw_networkx_edges(G,pos,edgelist=links,ax=ax,edge_color=color,style=ls,width=width,alpha=alpha,arrows=typ=='TF_Gene',arrowsize=6,node_size=100)
        cells=n[n.Node_Type.eq('Celltype')];genes=n[n.Node_Type.eq('Gene')];tfs=n[n.Node_Type.eq('TF')]
        nx.draw_networkx_nodes(G,pos,nodelist=cells.Node.tolist(),node_color=cells.Color.tolist(),node_shape='s',node_size=462,edgecolors='white',linewidths=.7,ax=ax)
        nx.draw_networkx_nodes(G,pos,nodelist=tfs.Node.tolist(),node_color='#F0C541',node_shape='^',node_size=163,edgecolors='white',linewidths=.4,ax=ax)
        vmax=max(.01,float(genes.Gene_score.abs().max()));norm=TwoSlopeNorm(vmin=-vmax,vcenter=0,vmax=vmax)
        nx.draw_networkx_nodes(G,pos,nodelist=genes.Node.tolist(),node_color=genes.Gene_score.tolist(),cmap=plt.cm.RdBu_r,vmin=-vmax,vmax=vmax,node_size=57,edgecolors='white',linewidths=.3,ax=ax)
        # Radial labels sit inside the outer gene ring: larger text stays clear
        # of the legend column and does not collide across the upper/lower poles.
        labels=[]
        for row in genes.itertuples():
            angle=np.arctan2(row.y,row.x);right=np.cos(angle)>=0
            x,y=row.x*1.035,row.y*1.035
            ax.text(x,y,row.Label,fontsize=10.5,color='black',ha='right' if right else 'left',va='center',
                rotation=np.degrees(angle)+(0 if right else 180),rotation_mode='anchor',zorder=6,
                bbox=dict(fc='white',ec='none',alpha=.75,pad=.05))
            labels.append(dict(lineage=lin,Node=row.Node,x=x,y=y,fontsize=10.5))
        for row in cells.itertuples():
            ax.text(row.x,row.y-.14,row.Label,fontsize=6.2,color='black',ha='center',va='top',zorder=8,bbox=dict(fc='white',ec='none',alpha=.8,pad=.5))
        for row in tfs.itertuples():
            angle=np.arctan2(row.y,row.x);right=np.cos(angle)>=0
            ax.text(.77*np.cos(angle),.77*np.sin(angle),row.Label,fontsize=10.5,color='black',ha='left' if right else 'right',va='center',rotation=np.degrees(angle)+(0 if right else 180),rotation_mode='anchor',zorder=9,bbox=dict(fc='white',ec='none',alpha=.8,pad=.15))
        ax.set(xlim=(-2.91,2.91),ylim=(-2.91,2.91))
        # All four legend blocks use precisely the same figure-coordinate left edge.
        left=.42+col*.5
        def legend(handles,title,y):
            leg=fig.legend(handles=handles,title=title,loc='upper left',bbox_to_anchor=(left,y),bbox_transform=fig.transFigure,frameon=False,fontsize=9,title_fontsize=9,borderaxespad=0,borderpad=0,handletextpad=.45,handlelength=1.25,labelspacing=.5)
            leg.set_alignment('left');return leg
        legend([Line2D([],[],marker=m,ls='',color=c,label=l,markersize=s) for m,c,l,s in [('s','#888888','Celltype',8),('o','#BF7777','Gene',6),('^','#F0C541','TF',7)]],'Node category',.91)
        labels_cells=[]
        for row in cells.itertuples():
            label=row.Label
            if len(label)>13:
                a,b=label.split('_',1);label=a+'_\n'+b
            labels_cells.append(Patch(fc=row.Color,label=label))
        legend(labels_cells,'Celltype identity',.77)
        legend([Line2D([],[],color=c,ls=ls,label=t) for t,c,ls in [('TF_Cell','#626262','--'),('TF_Gene','#A56A8C',':'),('Cell_Gene','#B0B0B0','-')]],'Edge category',.48)
        cax=fig.add_axes([left,.15,.014,.17]);cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap='RdBu_r'),cax=cax)
        cb.set_label('Σ(source coefficient\n× frequency)',fontsize=9,labelpad=5);cb.ax.tick_params(labelsize=9,length=2)
        audits[lin]=dict(nodes=len(n),edges=len(G.edges),node_positions_unchanged=True,legend_left_edges=[left]*4,gene_TF_fontsize=10.5,celltype_fontsize=6.2,legend_fontsize=9,network_xlim=[-2.91,2.91],network_diameter_inches=5.56/5.82*(.395*14),legend_stack_height_inches=(.91-.15)*6.4,network_equal_aspect=True,source_gene_score_scale=vmax)
    stem=r.F3/'panels/F_TF_target_GRN';r.save(fig,stem,'Fig3F','Original circular graph nodes/edges/scores unchanged; enlarged network and text; four legend blocks aligned vertically per lineage')
    r.dump(r.F3/'source_data/F_aligned_legend_audit.json',audits)
    return stem
