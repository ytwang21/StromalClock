#!/usr/bin/env python3
"""Ten-panel Fig3: counts + stacked intersections; ORA/TF row; large GRN row.
Scientific inputs and original statistical tests are preserved.
"""
import json,textwrap
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import TwoSlopeNorm
import networkx as nx
import render_original_style as r
import render_fig3_compact as old
from render_fig3_compact import SETS,LC,enlarged_text,letter
from unified_palette import LINEAGE,FINE
from scipy.cluster.hierarchy import linkage,leaves_list
LC=LINEAGE
PANEL_DIR=r.F3/'panels'
def counts(lin,code):
    df=pd.read_csv(r.OLD3/f'source_data/B_{lin}_stable_celltypes.csv')
    fig=plt.figure(figsize=(7,9));letter(fig,code)
    ax=fig.add_axes([.51,.18,.42,.75]);yy=np.arange(len(df))
    ax.barh(yy,df.n_features,height=.73,color=df.Celltype_general.map(r.COLORS),ec='none')
    ax.set_yticks(yy,df.Celltype,fontsize=10.5);ax.set_ylim(len(df)-.35,-.65)
    ax.set_xlim(0,104 if lin=='Fibroblast' else 80);ax.set_xticks([0,40,80] if lin=='Fibroblast' else [0,30,60])
    ax.set_xlabel('Stable features',fontsize=11);ax.tick_params(axis='x',labelsize=10);ax.tick_params(axis='y',length=0,pad=3);ax.spines['left'].set_visible(False)
    for y,row in zip(yy,df.itertuples()):ax.text(row.n_features+1.1,y,str(row.n_features),fontsize=9.5,va='center')
    states=[state for state in r.COLORS if state in set(df.Celltype_general)]
    fig.legend(handles=[Patch(fc=r.COLORS[s],label=s) for s in states],title='Subtype',loc='lower center',bbox_to_anchor=(.54,.015),ncol=2 if lin=='Fibroblast' else 3,frameon=False,fontsize=10,title_fontsize=11,columnspacing=1,handlelength=1)
    stem=PANEL_DIR/f'{code}_{lin}_stable_features'
    enlarged_text(fig)
    r.save(fig,stem,'Fig3'+code,'Original stable-feature counts/colors; compact spacing; no descriptive title')
    return stem

def intersection(lin,code,data):
    fig=plt.figure(figsize=(12,4.5));letter(fig,code)
    for lin,offset in [(lin,0)]:
        info=data[lin];pats=info['patterns'];n=len(pats);color=LC[lin]
        fig.text(.08,.94,f'{lin} · {info["annotated"]}/{info["total_genes"]}',fontsize=11,color=LC[lin],va='top')
        ma=fig.add_axes([.32,.08,.65,.46]);ma.set_xlim(-.65,n-.35);ma.set_ylim(len(SETS)-.4,-.6)
        for row in range(len(SETS)):
            if row%2==0:ma.axhspan(row-.47,row+.47,color='#F1F3F4',zorder=0)
            ma.scatter(range(n),[row]*n,s=10,color='#DBDFE2')
        for j,(key,genes) in enumerate(pats):
            yy=[SETS.index(s) for s in key];ma.plot([j,j],[min(yy),max(yy)],c=color,lw=1);ma.scatter([j]*len(yy),yy,s=14,c=color,zorder=3)
        ma.set_xticks([]);ma.set_yticks(range(len(SETS)),SETS,fontsize=9);ma.tick_params(length=0,pad=3)
        for sp in ma.spines.values():sp.set_visible(False)
        left=fig.add_axes([.025,.08,.16,.46]);vals=[info['totals'][s] for s in SETS]
        left.barh(range(len(SETS)),vals,color=color,height=.65);left.set_ylim(len(SETS)-.4,-.6);left.set_xlim(max(vals)*1.35,0);left.set_xticks([]);left.set_yticks([])
        for y,value in enumerate(vals):left.text(value+.7,y,str(value),fontsize=8.5,ha='right',va='center')
        for sp in left.spines.values():sp.set_visible(False)
        bar=fig.add_axes([.32,.60,.65,.25]);values=[len(g) for _,g in pats];bar.bar(range(n),values,color=color,width=.67);bar.set_xlim(-.65,n-.35);bar.set_ylim(0,max(values)*1.50);bar.set_xticks([]);bar.set_yticks([])
        for j,value in enumerate(values):bar.text(j,value+.15,str(value),fontsize=7 if n<24 else 6.4,ha='center',va='bottom',rotation=90)
        for sp in bar.spines.values():sp.set_visible(False)
    stem=PANEL_DIR/f'{code}_{lin}_AgingSets_intersections';enlarged_text(fig);r.save(fig,stem,'Fig3'+code,'Stable-gene exact intersections with seven original source-defined sets; SASP excluded; all nonempty intersections shown')
    return stem

def heatmap(lin,code):
    alltests=pd.read_csv(r.F3/'source_data/Fig3E_all_TF_tests.csv')
    fig=plt.figure(figsize=(6.47,9.2));fig.text(.015,.987,code,fontsize=33,weight='bold',va='top')
    audits={}
    for col,lin in [(0,lin)]:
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
        order=leaves_list(linkage(values.fillna(0).to_numpy(),method='average',metric='euclidean',optimal_ordering=True))
        rows=[rows[k] for k in order];P=P.reindex(rows);H=H.reindex(rows);Q=Q.reindex(rows);values=values.reindex(rows)
        ax=fig.add_axes([.14,.29,.65,.59]);cm=plt.cm.YlGnBu.copy();cm.set_bad('#EEEEEE')
        im=ax.imshow(np.ma.masked_invalid(values.to_numpy()),aspect='auto',cmap=cm,vmin=0,vmax=6)
        for i,tf in enumerate(rows):
            for j,ct in enumerate(cts):
                if (tf,ct) in pairs:ax.plot(j-.18,i,'o',mfc='none',mec='black',ms=5,mew=.8)
                if pd.notna(Q.loc[tf,ct]) and Q.loc[tf,ct]<.05:ax.text(j+.18,i,'*',ha='center',va='center',fontsize=19.89)
        fs=12
        ax.set_yticks(range(len(rows)),rows,fontsize=fs);ax.set_xticks(range(5),cts,rotation=45,ha='right',fontsize=fs)
        ax.tick_params(length=0,pad=4)
        for t,ct in zip(ax.get_xticklabels(),cts):t.set_color(FINE[ct])
        fig.text(.14,.935,lin,fontsize=19.89,color=LC[lin],va='top')
        cax=fig.add_axes([.83,.43,.025,.32]);cb=fig.colorbar(im,cax=cax)
        cb.set_label('−log10(ORA P); descriptive rank',fontsize=12.5);cb.ax.tick_params(labelsize=11)
        audits[lin]={'TFs':rows,'Celltypes':cts,'top_pairs':sorted(list(pairs)),'matrix_values_unchanged':True,'clustering':'Average-linkage Euclidean similarity of saved TF target-overlap ORA activity profiles; display order only, no functional annotation inferred'}
    stem=r.F3/f'panels/{code}_{lin}_TF_candidates';r.save(fig,stem,'Fig3'+code,'Original TF values and significance; rows clustered by saved ORA activity profiles; Celltype palette matches Extend Fig1')
    r.dump(r.F3/f'source_data/{code}_{lin}_heatmap_audit.json',audits)
    return stem

def network(lin,code):
    nodes=pd.read_csv(r.F3/'source_data/Fig3F_displayed_nodes.csv');edges=pd.read_csv(r.F3/'source_data/Fig3F_displayed_edges.csv')
    fig=plt.figure(figsize=(13.06,10.5));fig.text(.015,.987,code,fontsize=33,weight='bold',va='top');audits={}
    for col,lin in [(0,lin)]:
        n=nodes[nodes.lineage.eq(lin)];e=edges[edges.lineage.eq(lin)]
        G=nx.DiGraph()
        for row in n.itertuples():G.add_node(row.Node)
        for row in e.itertuples():
            if not G.has_edge(row.source,row.target):G.add_edge(row.source,row.target,Edge_Type=row.Edge_Type)
        assert set(G.edges)==set(zip(e.source,e.target))
        pos={row.Node:np.array([row.x,row.y]) for row in n.itertuples()}
        ax=fig.add_axes([.01,.035,.79,.93]);ax.set_aspect('equal');ax.axis('off')
        for typ,color,ls,width,alpha in [('Cell_Gene','#B0B0B0','solid',.55,.35),('TF_Cell','#626262','dashed',.8,.6),('TF_Gene','#A56A8C','dotted',.65,.55)]:
            links=[(u,v) for u,v,data in G.edges(data=True) if data['Edge_Type']==typ]
            nx.draw_networkx_edges(G,pos,edgelist=links,ax=ax,edge_color=color,style=ls,width=width,alpha=alpha,arrows=typ=='TF_Gene',arrowsize=6,node_size=100)
        cells=n[n.Node_Type.eq('Celltype')];genes=n[n.Node_Type.eq('Gene')];tfs=n[n.Node_Type.eq('TF')]
        nx.draw_networkx_nodes(G,pos,nodelist=cells.Node.tolist(),node_color=[FINE[v] for v in cells.Label],node_shape='s',node_size=1000,edgecolors='white',linewidths=.7,ax=ax)
        nx.draw_networkx_nodes(G,pos,nodelist=tfs.Node.tolist(),node_color='#F0C541',node_shape='^',node_size=350,edgecolors='white',linewidths=.4,ax=ax)
        vmax=max(.01,float(genes.Gene_score.abs().max()));norm=TwoSlopeNorm(vmin=-vmax,vcenter=0,vmax=vmax)
        nx.draw_networkx_nodes(G,pos,nodelist=genes.Node.tolist(),node_color=genes.Gene_score.tolist(),cmap=plt.cm.RdBu_r,vmin=-vmax,vmax=vmax,node_size=125,edgecolors='white',linewidths=.3,ax=ax)
        # Radial labels sit inside the outer gene ring: larger text stays clear
        # of the legend column and does not collide across the upper/lower poles.
        labels=[]
        for row in genes.itertuples():
            angle=np.arctan2(row.y,row.x);right=np.cos(angle)>=0
            x,y=row.x*1.035,row.y*1.035
            ax.text(x,y,row.Label,fontsize=14,color='black',ha='right' if right else 'left',va='center',
                rotation=np.degrees(angle)+(0 if right else 180),rotation_mode='anchor',zorder=6,
                bbox=dict(fc='white',ec='none',alpha=.75,pad=.05))
            labels.append(dict(lineage=lin,Node=row.Node,x=x,y=y,fontsize=14))
        for row in cells.itertuples():
            ax.text(row.x,row.y-.14,row.Label,fontsize=10,color='black',ha='center',va='top',zorder=8,bbox=dict(fc='white',ec='none',alpha=.8,pad=.5))
        for row in tfs.itertuples():
            angle=np.arctan2(row.y,row.x);right=np.cos(angle)>=0
            ax.text(.77*np.cos(angle),.77*np.sin(angle),row.Label,fontsize=14,color='black',ha='left' if right else 'right',va='center',rotation=np.degrees(angle)+(0 if right else 180),rotation_mode='anchor',zorder=9,bbox=dict(fc='white',ec='none',alpha=.8,pad=.15))
        ax.set(xlim=(-2.91,2.91),ylim=(-2.91,2.91))
        # All four legend blocks use precisely the same figure-coordinate left edge.
        left=.82
        def legend(handles,title,y):
            leg=fig.legend(handles=handles,title=title,loc='upper left',bbox_to_anchor=(left,y),bbox_transform=fig.transFigure,frameon=False,fontsize=12,title_fontsize=12,borderaxespad=0,borderpad=0,handletextpad=.45,handlelength=1.25,labelspacing=.5)
            leg.set_alignment('left');return leg
        legend([Line2D([],[],marker=m,ls='',color=c,label=l,markersize=s) for m,c,l,s in [('s','#888888','Celltype',8),('o','#BF7777','Gene',6),('^','#F0C541','TF',7)]],'Node category',.94)
        labels_cells=[]
        for row in cells.itertuples():
            label=row.Label
            if len(label)>13:
                a,b=label.split('_',1);label=a+'_\n'+b
            labels_cells.append(Patch(fc=FINE[row.Label],label=label))
        legend(labels_cells,'Celltype identity',.78)
        legend([Line2D([],[],color=c,ls=ls,label=t) for t,c,ls in [('TF_Cell','#626262','--'),('TF_Gene','#A56A8C',':'),('Cell_Gene','#B0B0B0','-')]],'Edge category',.45)
        cax=fig.add_axes([left,.12,.018,.19]);cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap='RdBu_r'),cax=cax)
        cb.set_label('Σ(source coefficient\n× frequency)',fontsize=12,labelpad=5);cb.ax.tick_params(labelsize=12,length=2)
        audits[lin]=dict(nodes=len(n),edges=len(G.edges),node_positions_unchanged=True,legend_left_edges=[left]*4,gene_TF_fontsize=14,celltype_fontsize=10,legend_fontsize=12,network_xlim=[-2.91,2.91],network_diameter_inches=5.56/5.82*(.79*13.06),legend_stack_height_inches=(.94-.12)*10.5,network_equal_aspect=True,source_gene_score_scale=vmax)
    stem=r.F3/f'panels/{code}_{lin}_TF_target_GRN';r.save(fig,stem,'Fig3'+code,'Original circular graph nodes/edges/scores unchanged; enlarged network and text; four legend blocks aligned vertically per lineage')
    r.dump(r.F3/f'source_data/{code}_{lin}_network_audit.json',audits)
    return stem

def enrichment(lin,code):
    data=pd.read_csv(r.F3/'source_data/D_merged_enrichment_displayed.csv')
    data=data[data.lineage.eq(lin)].sort_values(['FDR','P_value']).reset_index(drop=True)
    fig=plt.figure(figsize=(6.47,9.2));fig.text(.015,.987,code,fontsize=33,weight='bold',va='top')
    fig.text(.08,.935,lin,fontsize=19.89,color=LC[lin],va='top')
    height=.044*len(data)
    ax=fig.add_axes([.68,.865-height,.27,height])
    for y,row in data.iterrows():
        color=plt.cm.viridis_r(plt.Normalize(0,.1)(row.FDR))
        ax.scatter(row.Gene_ratio,y,s=18+7*row.Overlap,fc=color if row.FDR<.05 else 'white',ec='#555555' if row.FDR<.05 else color,lw=.8)
    ax.set_yticks(range(len(data)),['\n'.join(textwrap.wrap(name,31)) for name in data.Display_term],fontsize=12)
    ax.set_ylim(len(data)-.4,-.6);ax.set_xlim(left=0);ax.set_xlabel('Gene ratio',fontsize=14)
    ax.xaxis.set_major_locator(plt.MaxNLocator(3));ax.tick_params(axis='x',labelsize=12);ax.tick_params(axis='y',length=0,pad=5);ax.spines['left'].set_visible(False)
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0,.1),cmap='viridis_r'),cax=fig.add_axes([.22,.12,.48,.018]),orientation='horizontal')
    cb.set_label('BH FDR',fontsize=12);cb.set_ticks([0,.025,.05,.075,.1]);cb.ax.tick_params(labelsize=11)
    fig.legend(handles=[Line2D([],[],ls='',marker='o',mfc=plt.cm.viridis(.6),mec='#555555',label='FDR < 0.05'),Line2D([],[],ls='',marker='o',mfc='white',mec=plt.cm.viridis(.6),label='0.05 ≤ FDR < 0.10')],loc='lower center',bbox_to_anchor=(.5,.015),frameon=False,fontsize=11)
    return r.save(fig,PANEL_DIR/f'{code}_{lin}_functional_enrichment','Fig3'+code,'Split lineage; unchanged merged pathways, gene ratios, P values and original FDR')

def build():
    """Fixed physical sizes keep all panel letters at the same 33 pt size."""
    r.setup();old.r=r
    a=counts('Fibroblast','A');b=counts('Endothelial','B')
    data=old.intersection_data()
    c=intersection('Fibroblast','C',data);d=intersection('Endothelial','D',data)
    e=enrichment('Fibroblast','E');f=enrichment('Endothelial','F')
    g=heatmap('Fibroblast','G');h=heatmap('Endothelial','H')
    i=network('Fibroblast','I');j=network('Endothelial','J')
    gap=.12;W=26.24;H=9+gap+9.2+gap+10.5
    placements=[(a,0,0,7,9),(b,7+gap,0,7,9),(c,14+2*gap,0,12,4.5),(d,14+2*gap,4.5,12,4.5)]
    placements += [(p,k*(6.47+gap),9+gap,6.47,9.2) for k,p in enumerate([e,f,g,h])]
    placements += [(p,k*(13.06+gap),18.2+2*gap,13.06,10.5) for k,p in enumerate([i,j])]
    out=r.fitz.open();page=out.new_page(width=W*72,height=H*72);layout=[]
    for stem,x,y,w,hh in placements:
        box=r.fitz.Rect(x*72,y*72,(x+w)*72,(y+hh)*72)
        with r.fitz.open(stem.with_suffix('.pdf')) as source:
            assert abs(source[0].rect.width-w*72)<.01 and abs(source[0].rect.height-hh*72)<.01
            page.show_pdf_page(box,source,0)
        layout.append(dict(panel_file=str(stem),box_pt=list(box)))
    r.export_pdf(out,r.F3/'Fig3')
    out[0].get_pixmap(matrix=r.fitz.Matrix(1600/(W*72),1600/(W*72)),alpha=False).save('/tmp/Fig3_balanced_preview.png');out.close()
    r.dump(r.F3/'Fig3_layout.json',dict(width_inches=W,height_inches=H,panels=layout,rows=['A B [C above D]','E F G H','I J']))
    return [a,b,c,d,e,f,g,h,i,j]

def main():
    protected={str(p):r.sha(p) for p in r.OUT.rglob('*') if p.is_file() and p.suffix in ['.pdf','.png'] and not p.is_relative_to(r.F3)}
    source_hashes={str(p):r.sha(p) for p in (r.F3/'source_data').glob('*.csv')}
    panels=build()
    assert all(r.sha(p)==digest for p,digest in protected.items())
    assert all(r.sha(p)==digest for p,digest in source_hashes.items()),'Scientific source table changed'
    keep={p.name for p in panels}
    for p in PANEL_DIR.iterdir():
        if p.suffix in ['.pdf','.png'] and not p.name.startswith('Supp_') and p.stem not in keep:p.unlink()
    idx=pd.read_csv(r.HOME/'panel_index.csv');idx=idx[~idx.panel.str.startswith('Fig3')]
    idx=pd.concat([idx,pd.DataFrame(r.INDEX)],ignore_index=True).drop_duplicates('panel',keep='last')
    idx.to_csv(r.HOME/'panel_index.csv',index=False);idx[idx.panel.str.startswith('Fig3')].to_csv(r.F3/'panel_index.csv',index=False)
    with r.fitz.open(r.F3/'Fig3.pdf') as doc:
        text=doc[0].get_text();assert 'SASP' not in text and all(s in text for s in SETS)
        assert all(code in text.split() for code in 'ABCDEFGHIJ')
        assert 'Open circle:' not in text and 'New overall ORA results' not in text
    for stem in panels:
        with r.fitz.open(stem.with_suffix('.pdf')) as doc:
            for block in doc[0].get_text('dict')['blocks']:
                for line in block.get('lines',[]):
                    for span in line['spans']:
                        box=r.fitz.Rect(span['bbox'])
                        assert box.x0>=-.1 and box.x1<=doc[0].rect.width+.1 and box.y1<=doc[0].rect.height+.1,(stem.name,span['text'])
    v=json.loads((r.HOME/'validation_report.json').read_text())
    v['Fig3_balanced_ten_panels']=dict(width_inches=26.24,height_inches=28.94,rows=['A B [C above D]','E F G H','I J'],other_figures_unchanged=len(protected),source_tables_unchanged=True,network_diameter_inches=5.56/5.82*(.79*13.06),previous_network_diameter_inches=5.56/5.82*(.395*14),network_diameter_scale=13.06/7,all_panel_letter_fontsize=33)
    r.dump(r.HOME/'validation_report.json',v)
    note='\n\nLatest Fig3 layout: A/B stable-feature counts; C/D Fibroblast/Endothelial seven-set intersections stacked at top right; E/F lineage-specific integrated enrichment; G/H lineage-specific TF matrices; I/J lineage-specific GRNs. Three rows: A B [C over D] / E F G H / I J. Original source tables, tests, graph positions/edges and gene scores are unchanged. TF rows are ordered by average-linkage Euclidean similarity of the saved ORA profiles; this is an activity proxy, not new functional annotation. Enrichment color displays raw BH FDR. Celltype colors follow Extend Fig1. Network diameter is 1.866× the preceding version; all panel letters are 33 pt. Canvas 26.24 × 28.94 inches.\n'
    for name in ['figure_caption.md','Fig3_legend_and_methods.md']:
        p=r.F3/name;p.write_text(p.read_text().split('\n\nLatest Fig3 layout:')[0]+note)
    r.dump(r.HOME/'source_code_sha256.json',{str(p):r.sha(p) for p in (r.HOME/'code').rglob('*.py')})
    files=[p for p in r.OUT.rglob('*') if p.is_file()]
    pd.DataFrame([dict(path=str(p),size_bytes=p.stat().st_size,sha256=r.sha(p)) for p in files]).to_csv(r.HOME/'output_manifest.csv',index=False)
    print('PASS: ten panels, 26.24 × 28.94 in; GRN diameter 1.866×; source tables and other figures unchanged.',flush=True)

if __name__=='__main__':main()
