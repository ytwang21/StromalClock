#!/usr/bin/env python3
"""Compact Fig3: counts, seven-set overlap, integrated ORA, unchanged TF/GRN."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/stromal-original-style-mpl')
from pathlib import Path
from collections import defaultdict
import importlib.util,json,re,textwrap
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import render_original_style as r
SETS=['SenMayo','CellAge','SigRS','SenUp','AgingAtlas','ASIG','GenAge']
LC={'Fibroblast':'#487D9D','Endothelial':'#CD873D'}
PANEL_DIR=r.F3/'panels'

def letter(fig,text):fig.text(.015,.987,text,fontsize=22,weight='bold',va='top')

def enlarged_text(fig):
    from matplotlib.text import Text
    fig.canvas.draw()
    for item in fig.findobj(match=Text):
        item.set_fontsize(item.get_fontsize()*1.5)

def counts(lin,code):
    df=pd.read_csv(r.OLD3/f'source_data/B_{lin}_stable_celltypes.csv')
    fig=plt.figure(figsize=(7,10.2));letter(fig,code)
    ax=fig.add_axes([.48,.18,.45,.75]);yy=np.arange(len(df))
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

def intersection_data():
    model=r.PROJECT.parent/'AgePrediction/GeneModel/TabulaStromal_Rebenchmark_2026'
    mapper=model/'resources/aging_sets_literature_20261208/update_aging_sets.py'
    spec=importlib.util.spec_from_file_location('fig3_hgnc_normalizer',mapper);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    normalize=mod.hgnc_mapper();result={}
    original=json.loads((r.OLD3/'summary.json').read_text())
    for lin in ['Fibroblast','Endothelial']:
        table=pd.read_csv(r.PROJECT/f'F3_ds_analysis/F3_analysis/{lin}/tables/stable_features_annotated.csv')
        qc=pd.DataFrame([normalize(g) for g in sorted(set(table.Gene))])
        qc['Gene']=qc.normalized_symbol.where(qc.normalized_symbol.ne(''),qc.input_symbol).str.upper()
        genes=set(qc.Gene);assert len(genes)==original['lineages'][lin]['n_unique_genes']
        base=model/('Fibro_Accelerated_20261102/results/Fibro' if lin=='Fibroblast' else 'Endo')
        source=base/'enrichment/provided_gene_sets_cleaned.json';allsets=json.loads(source.read_text());sets={s:set(str(g).upper() for g in allsets[s]) for s in SETS}
        patterns=defaultdict(list);membership=[]
        for gene in sorted(genes):
            key=tuple(s for s in SETS if gene in sets[s]);patterns[key].append(gene)
            membership.append(dict(Lineage=lin,Gene=gene,AgingSets=';'.join(key),n_sets=len(key),**{s:s in key for s in SETS}))
        pats=sorted([(key,values) for key,values in patterns.items() if key],key=lambda pair:(-len(pair[1]),-len(pair[0]),pair[0]))
        totals={s:len(genes&sets[s]) for s in SETS}
        assert all(totals[s]==original['lineages'][lin]['AgingSet_overlaps'][s] for s in SETS)
        pd.DataFrame(membership).to_csv(r.F3/f'source_data/C_{lin}_gene_AgingSets_membership.csv',index=False)
        pd.DataFrame([dict(Lineage=lin,Pattern=';'.join(key),n_genes=len(values),Genes=';'.join(values),**{s:s in key for s in SETS}) for key,values in pats]).to_csv(r.F3/f'source_data/C_{lin}_exact_intersections.csv',index=False)
        pd.DataFrame([dict(Lineage=lin,AgingSet=s,Provided_set_size=len(sets[s]),Stable_gene_overlap=totals[s],Genes=';'.join(sorted(genes&sets[s]))) for s in SETS]).to_csv(r.F3/f'source_data/C_{lin}_AgingSet_overlap.csv',index=False)
        result[lin]=dict(patterns=pats,totals=totals,total_genes=len(genes),annotated=sum(len(g) for _,g in pats),source=str(source),source_sha256=r.sha(source))
    return result

def intersections():
    data=intersection_data();fig=plt.figure(figsize=(14,5.3));letter(fig,'C')
    for lin,offset in [('Fibroblast',0),('Endothelial',.5)]:
        info=data[lin];pats=info['patterns'];n=len(pats);color=LC[lin]
        fig.text(offset+.035,.91,f'{lin} · {info["annotated"]}/{info["total_genes"]}',fontsize=11,weight='bold',va='top')
        ma=fig.add_axes([offset+.19,.08,.29,.43]);ma.set_xlim(-.65,n-.35);ma.set_ylim(len(SETS)-.4,-.6)
        for row in range(len(SETS)):
            if row%2==0:ma.axhspan(row-.47,row+.47,color='#F1F3F4',zorder=0)
            ma.scatter(range(n),[row]*n,s=10,color='#DBDFE2')
        for j,(key,genes) in enumerate(pats):
            yy=[SETS.index(s) for s in key];ma.plot([j,j],[min(yy),max(yy)],c=color,lw=1);ma.scatter([j]*len(yy),yy,s=14,c=color,zorder=3)
        ma.set_xticks([]);ma.set_yticks(range(len(SETS)),SETS,fontsize=9);ma.tick_params(length=0,pad=3)
        for sp in ma.spines.values():sp.set_visible(False)
        left=fig.add_axes([offset+.025,.08,.085,.43]);vals=[info['totals'][s] for s in SETS]
        left.barh(range(len(SETS)),vals,color=color,height=.65);left.set_ylim(len(SETS)-.4,-.6);left.set_xlim(max(vals)*1.35,0);left.set_xticks([]);left.set_yticks([])
        for y,value in enumerate(vals):left.text(value+.7,y,str(value),fontsize=8.5,ha='right',va='center')
        for sp in left.spines.values():sp.set_visible(False)
        bar=fig.add_axes([offset+.19,.57,.29,.25]);values=[len(g) for _,g in pats];bar.bar(range(n),values,color=color,width=.67);bar.set_xlim(-.65,n-.35);bar.set_ylim(0,max(values)*1.50);bar.set_xticks([]);bar.set_yticks([])
        for j,value in enumerate(values):bar.text(j,value+.15,str(value),fontsize=7 if n<24 else 6.4,ha='center',va='bottom',rotation=90)
        for sp in bar.spines.values():sp.set_visible(False)
    stem=PANEL_DIR/'C_AgingSets_intersections';enlarged_text(fig);r.save(fig,stem,'Fig3C','Stable-gene exact intersections with seven original source-defined sets; SASP excluded; all nonempty intersections shown')
    r.dump(r.F3/'source_data/C_seven_set_audit.json',{lin:{key:value for key,value in info.items() if key!='patterns'} for lin,info in data.items()})
    return stem

def merged_enrichment():
    alltests=pd.read_csv(r.DATA/'overall_enrichment_all_tests.csv.gz')
    eligible=alltests[alltests.FDR.lt(.1)&alltests.Overlap.ge(3)].copy()
    result=[];members=[]
    # Collapse identical tested pathway names, or the redundant metal-response pair
    # supported by exactly the same four genes. No union-statistic/p-value is invented.
    for lin,group in eligible.groupby('lineage',sort=False):
        clusters=defaultdict(list)
        for row in group.to_dict('records'):
            normalized=re.sub(r'[^a-z0-9]+',' ',re.sub(r'\s*\(GO:\d+\)','',row['Term']).lower()).strip()
            metal_pair=row['Term'] in ['Metallothioneins Bind Metals','Response to Metal Ions']
            key=('metal-ion-metallothionein',tuple(sorted(row['Genes'].split(';')))) if metal_pair else ('term',normalized)
            clusters[key].append(row)
        for key,rows in clusters.items():
            representative=min(rows,key=lambda z:(z['FDR'],z['P_value']));out=representative.copy()
            out['Display_term']='Metallothionein-mediated metal-ion response' if key[0]=='metal-ion-metallothionein' and len(rows)>1 else re.sub(r'\s*\(GO:\d+\)','',out['Term']).replace('_',' ')
            out['Merged_source_count']=len(rows);out['Source_databases']=';'.join(sorted(set(z['Database'] for z in rows)))
            out['Source_terms']=' | '.join(z['Database']+': '+z['Term'] for z in rows)
            out['Statistics_policy']='Original lowest-FDR representative; no pooled p/q/ratio; original per-library FDR retained'
            result.append(out)
            for row in rows:members.append(dict(lineage=lin,Display_term=out['Display_term'],Representative_term=out['Term'],Representative_database=out['Database'],Original_term=row['Term'],Original_database=row['Database'],Original_FDR=row['FDR'],Original_genes=row['Genes'],Merged_source_count=len(rows)))
    display=pd.DataFrame(result).sort_values(['lineage','FDR','P_value'])
    display.to_csv(r.F3/'source_data/D_merged_enrichment_displayed.csv',index=False)
    pd.DataFrame(members).to_csv(r.F3/'source_data/D_enrichment_merge_members.csv',index=False)
    nmax=int(display.groupby('lineage').size().max());height=2.0+.51*nmax
    fig=plt.figure(figsize=(14,height));letter(fig,'D')
    for col,lin in enumerate(['Fibroblast','Endothelial']):
        data=display[display.lineage.eq(lin)].sort_values(['FDR','P_value']).reset_index(drop=True)
        fig.text(.04+col*.5,1-.53/height,lin,fontsize=12,weight='bold',va='top')
        axheight=.51*len(data);ax=fig.add_axes([.33+col*.5,(height-.95-axheight)/height,.145,axheight/height])
        for y,row in data.iterrows():
            color=plt.cm.viridis(min(-np.log10(max(row.FDR,1e-12))/3,1))
            ax.scatter(row.Gene_ratio,y,s=18+7*row.Overlap,fc=color if row.FDR<.05 else 'white',ec='#555555' if row.FDR<.05 else color,lw=.8)
        labels=['\n'.join(textwrap.wrap(name,36)) for name in data.Display_term]
        ax.set_yticks(range(len(data)),labels,fontsize=9.2);ax.set_ylim(len(data)-.4,-.6);ax.set_xlim(left=0)
        ax.set_xlabel('Gene ratio',fontsize=10);ax.xaxis.set_major_locator(plt.MaxNLocator(3));ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0,3),cmap='viridis'),cax=fig.add_axes([.82,.28,.14,.022]),orientation='horizontal');cb.set_label('−log10(BH FDR)',fontsize=9);cb.set_ticks([0,1,2,3]);cb.ax.tick_params(labelsize=8)
    fig.legend(handles=[Line2D([],[],ls='',marker='o',mfc=plt.cm.viridis(.6),mec='#555555',label='FDR < 0.05'),Line2D([],[],ls='',marker='o',mfc='white',mec=plt.cm.viridis(.6),label='0.05 ≤ FDR < 0.10')],loc='lower right',bbox_to_anchor=(.98,.015),frameon=False,fontsize=9)
    stem=PANEL_DIR/'D_overall_functional_enrichment';enlarged_text(fig);r.save(fig,stem,'Fig3D','Integrated pathways, no database sections; redundant metal-ion Reactome pair collapsed; original representative statistics retained; no prose footer')
    return stem

def embed_without_title(sources,stem,code):
    width=1008;gap=8;header=24;cell=(width-gap*(len(sources)+1))/len(sources);heights=[]
    for source,clip in sources:
        with r.fitz.open(source) as d:rect=r.fitz.Rect(clip) if clip else d[0].rect;heights.append(cell*rect.height/rect.width)
    out=r.fitz.open();page=out.new_page(width=width,height=max(heights)+header+4)
    page.insert_font(fontname='PanelBold',fontfile=r.fm.findfont(r.fm.FontProperties(family='DejaVu Sans',weight='bold')));page.insert_text((12,20),code,fontname='PanelBold',fontsize=22)
    for i,((source,clip),hh) in enumerate(zip(sources,heights)):
        with r.fitz.open(source) as d:page.show_pdf_page(r.fitz.Rect(gap+i*(cell+gap),header,gap+i*(cell+gap)+cell,header+hh),d,0,clip=clip)
    r.export_pdf(out,stem);out.close();r.record(stem,'Fig3'+code,'Original artwork embedded unchanged; outer title/footer omitted; compact layout')
    return stem

def make_panels():
    a=counts('Fibroblast','A');b=counts('Endothelial','B');c=intersections();d=merged_enrichment();mm=72/25.4
    import fig3_large_networks as large_networks
    large_networks.r=r
    e=large_networks.tf_heatmaps();f=large_networks.networks()
    return a,b,c,d,e,f

def main():
    r.setup();before=json.loads((r.F3/'Fig3_layout.json').read_text())['height_inches']
    previous=json.loads((r.HOME/'validation_report.json').read_text())
    before=previous.get('Fig3_compact_six_panels',{}).get('height_inches_before',before)
    protected={str(p):r.sha(p) for p in r.OUT.rglob('*') if p.is_file() and p.suffix in ['.pdf','.png'] and not p.is_relative_to(r.F3)}
    a,b,c,d,e,f=make_panels()
    r.compose([[a,b],[c],[d],[e],[f]],r.F3/'Fig3',row_gaps=[6,4,4,4,0,6])
    assert all(r.sha(p)==digest for p,digest in protected.items())
    # Obsolete main-letter filenames and the now-restored intersection supplement are not kept as duplicate copies.
    for name in ['C_overall_functional_enrichment','D_TF_shared_lineage_candidates','E_TF_target_GRN','Supp_AgingSets_intersections']:
        for ext in ['.pdf','.png']:
            p=PANEL_DIR/(name+ext)
            if p.exists():p.unlink()
    forbidden=['Fibroblast stable features','Endothelial stable features','Overall functional enrichment of stable genes','Shared TF candidates in the top five celltypes','Original TF / GRN networks','New overall ORA results','Open circle: celltype Top5 candidate']
    with r.fitz.open(r.F3/'Fig3.pdf') as doc:
        text=doc[0].get_text()
        assert not any(term in text for term in forbidden)
        assert 'SASP' not in text and all(s in text for s in SETS)
        doc[0].get_pixmap(matrix=r.fitz.Matrix(1200/doc[0].rect.width,1200/doc[0].rect.width),alpha=False).save('/tmp/Fig3_compact_preview.png')
    for stem in [a,c,d,e]:
        with r.fitz.open(stem.with_suffix('.pdf')) as doc:doc[0].get_pixmap(matrix=r.fitz.Matrix(1200/doc[0].rect.width,1200/doc[0].rect.width),alpha=False).save('/tmp/Fig3_'+stem.name+'_preview.png')
    idx=pd.read_csv(r.HOME/'panel_index.csv');idx=idx[~idx.panel.str.startswith('Fig3')&~idx.panel.eq('Supp_Fig3_AgingSets')]
    idx=pd.concat([idx,pd.DataFrame(r.INDEX)],ignore_index=True).drop_duplicates('panel',keep='last');idx.to_csv(r.HOME/'panel_index.csv',index=False)
    idx[idx.panel.str.startswith('Fig3')].to_csv(r.F3/'panel_index.csv',index=False)
    after=json.loads((r.F3/'Fig3_layout.json').read_text())['height_inches']
    v=json.loads((r.HOME/'validation_report.json').read_text());v['Fig3_compact_six_panels']={'panels':['A counts Fibroblast','B counts Endothelial','C seven-set intersections, no SASP','D integrated deduplicated ORA','E original TF heatmaps without footer','F original circular GRNs'],'height_inches_before':before,'height_inches_after':after,'other_figures_unchanged':len(protected),'original_statistical_tests_unchanged':True,'text_scale':1.5,'F_four_legends_aligned':True,'merge_policy':'Identical pathway label or redundant metallothionein/metal-response pair with exactly identical hit genes; original representative statistics, not pooled tests'};r.dump(r.HOME/'validation_report.json',v)
    print('PASS: compact Fig3',round(before,2),'→',round(after,2),'in; text enlarged, aligned network legends; other figures unchanged.')

if __name__=='__main__':main()
