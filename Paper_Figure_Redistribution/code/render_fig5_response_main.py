#!/usr/bin/env python3
"""Response-only Main Fig5: saved CCLE/PRISM tests, regular large text, 600 dpi.
All analysis inputs come from Drug/drug_response; nothing is refit for selection.
"""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/fig5-response-main-mpl')
from pathlib import Path
import sys,json,hashlib,gc
from collections import Counter
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import pearsonr
from scipy.cluster.hierarchy import linkage,leaves_list
from matplotlib.colors import ListedColormap
from unified_palette import LINEAGE,GENERAL,FINE,query_color
import pymupdf as fitz
HOME=Path(__file__).resolve().parents[1];ROOT=HOME.parent/'F5_durg_gwas/Drug/drug_response'
OUT=HOME/'Main_Fig/Fig5';DPI=600
FIB='#B84C55';ENDO='#337CB5';NEUTRAL='#848D96';PALETTE={'Fibroblast':FIB,'Endothelial':ENDO}
SOURCES={};CHECKS={};INDEX=[];GENERATED=set()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':16,'font.weight':'normal','axes.labelweight':'normal','axes.titleweight':'normal','pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':1,'savefig.facecolor':'white','figure.facecolor':'white','text.color':'black','xtick.color':'black','ytick.color':'black'})

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(relative,**kwargs):
    p=ROOT/relative;assert p.is_relative_to(ROOT);SOURCES[str(p)]=sha(p);return pd.read_csv(p,**kwargs)
def track(p):GENERATED.add(str(p));return p
def csv(d,name):d.to_csv(track(OUT/'source_data'/name),index=False)
def dump(p,d):track(p).write_text(json.dumps(d,indent=2,ensure_ascii=False,default=str)+'\n')
def qfmt(q):return f'{q:.3f}' if q>=.001 else f'{q:.1e}'
def fig(code,w,h):
    f=plt.figure(figsize=(w,h));f.text(.018,.985,code,fontsize=32,weight='normal',va='top');return f

def save(f,code,name):
    for t in f.findobj(match=Text):t.set_fontweight('normal')
    f.canvas.draw();ren=f.canvas.get_renderer();outside=set()
    for ax in f.axes:
        lo,hi=sorted(ax.get_xlim())
        for tick in ax.xaxis.get_major_ticks():
            if not lo<=tick.get_loc()<=hi:outside.update([id(tick.label1),id(tick.label2)])
        lo,hi=sorted(ax.get_ylim())
        for tick in ax.yaxis.get_major_ticks():
            if not lo<=tick.get_loc()<=hi:outside.update([id(tick.label1),id(tick.label2)])
    bad=[]
    for t in f.findobj(match=Text):
        if not t.get_visible() or not t.get_text().strip() or id(t) in outside:continue
        b=t.get_window_extent(ren)
        if b.x0<-2 or b.y0<-2 or b.x1>f.bbox.width+2 or b.y1>f.bbox.height+2:bad.append(t.get_text())
    CHECKS[code+'_text_bounds']=bad
    stem=OUT/'panels'/('Fig5'+code+'_'+name)
    f.savefig(track(stem.with_suffix('.pdf')));f.savefig(track(stem.with_suffix('.png')),dpi=DPI)
    INDEX.append(dict(panel='Fig5'+code,path=str(stem),width_inches=f.get_figwidth(),height_inches=f.get_figheight(),font_weight='normal',png_dpi=DPI))
    plt.close(f);gc.collect();return stem

def bh_check(d,p,q,family=None):
    for _,z in d.groupby(family,sort=False) if family else [('all',d)]:
        z=z[z[p].notna()];n=len(z)
        if not n:continue
        pv=z[p].to_numpy();ix=np.argsort(pv);out=np.empty(n);out[ix]=np.minimum(1,np.minimum.accumulate((pv[ix]*n/np.arange(1,n+1))[::-1])[::-1])
        np.testing.assert_allclose(out,z[q],atol=2e-12,rtol=2e-10)
    CHECKS[q+'_original_BH_verified']=True


def build():
    tests=read('tables/all_drug_signature_tests.csv');summary=read('tables/analysis_summary.csv')
    values=read('Stromal_drug_response_integrated_values.csv');query_info=read('Stromal_drug_response_integrated_columns.csv');queries=query_info.Query.tolist()
    bh_check(tests,'P_value','FDR_query','Query');bh_check(tests,'P_value','FDR_global');bh_check(tests,'Lineage_adjusted_P','Adjusted_FDR_global')
    expected=tests.Pearson_r.lt(0)&tests.FDR_query.lt(.1)&tests.Coverage_eligible&tests.FDR_global.lt(.1)&tests.Lineage_adjusted_r.lt(0)&tests.Adjusted_FDR_global.lt(.1)&tests.Spearman_rho.lt(0)&tests.Median_AUC_r.lt(0)&tests.MTS010_preferred_r.lt(0)
    assert expected.equals(tests.Robust_negative);CHECKS['robust_flags_verified']=True
    assert values.groupby('Drug').broad_id.nunique().max()==1
    # Every selected original ID must be the same original test in every query.
    original=tests.set_index(['Query','broad_id'])
    for col in ['Pearson_r','Lineage_adjusted_r','FDR_global','Adjusted_FDR_global']:
        np.testing.assert_allclose(values[col],original.loc[list(zip(values.Query,values.broad_id)),col],atol=2e-12,rtol=2e-10)
    CHECKS['fixed_batches_match_original_full_tests']=True
    for row in summary.itertuples():assert tests[tests.Query.eq(row.Query)].Robust_negative.sum()==row.N_robust
    robust=values[values.Robust_negative].copy();glob=robust[robust.Query.str.endswith('__Global')]
    # A: signatures with no robust candidates remain visible.
    f=fig('A',8,9.4);ax=f.add_axes([.34,.22,.61,.67]);yy=np.arange(len(summary))
    for i,row in summary.iterrows():
        c=query_color(row.Query);ax.barh(i,np.log10(1+row.N_negative_FDR),fc=c,alpha=.22,height=.77);ax.barh(i,np.log10(1+row.N_robust),fc=c,height=.43)
        ax.text(np.log10(1+row.N_negative_FDR)+.04,i,f'{row.N_robust} / {row.N_negative_FDR}',va='center',fontsize=15)
    ax.set_yticks(yy,[('F: ' if lin=='Fibroblast' else 'E: ')+ct for ct,lin in zip(summary.Celltype,summary.Lineage)],fontsize=14.5);ax.set_ylim(len(summary)-.5,-.7);ax.set_xlim(0,2.95);ax.set_xticks([0,1,2],['0','9','99']);ax.tick_params(axis='y',length=0);ax.tick_params(axis='x',labelsize=15);ax.spines['left'].set_visible(False);ax.set_xlabel('Negative drug profiles\n(count; log spacing)',fontsize=16)
    for t,q in zip(ax.get_yticklabels(),summary.Query):t.set_color(query_color(q))
    f.legend(handles=[Patch(fc=NEUTRAL,alpha=.25,label='Query q < 0.10'),Patch(fc=NEUTRAL,label='Robust negative')],loc='lower center',bbox_to_anchor=(.55,.035),frameon=False,fontsize=15,ncol=2)
    a=save(f,'A','response_candidate_counts');csv(summary,'A_response_candidate_counts.csv')
    # B: complete original integrated heatmap: all 54 rows x 12 signatures.
    rows=read('Stromal_drug_response_integrated_rows.csv')
    names=rows['name'].tolist()
    parp=robust[robust.Query.eq('Fibroblast__Myfibro_TAGLN_pan')&robust.moa.fillna('').str.contains('PARP',case=False)].sort_values('Adjusted_FDR_global').head(2)
    base=values.pivot(index='Drug',columns='Query',values='Pearson_r').reindex(index=names,columns=queries)
    clustered=[]
    # Preserve descriptive preferred-lineage blocks; cluster profiles within each.
    for lin in ['Fibroblast','Endothelial']:
        block=rows[rows.Preferred_lineage.eq(lin)]['name'].tolist()
        order=leaves_list(linkage(base.loc[block].to_numpy(),method='average',metric='euclidean',optimal_ordering=True)) if len(block)>1 else range(len(block))
        clustered.extend([block[k] for k in order])
    names=clustered;rows=rows.set_index('name').loc[names].reset_index()
    qorder=[]
    for lin in ['Fibroblast','Endothelial']:
        group=[q for q in queries if q.startswith(lin+'__') and not q.endswith('__Global')]
        order=leaves_list(linkage(base[group].T.to_numpy(),method='average',metric='euclidean',optimal_ordering=True))
        qorder += [lin+'__Global']+[group[k] for k in order]
    queries=qorder;show=values.copy()
    mat=show.pivot(index='Drug',columns='Query',values='Pearson_r').reindex(index=names,columns=queries)
    sig=show.pivot(index='Drug',columns='Query',values='Robust_negative').reindex(index=names,columns=queries)
    qvals=show.pivot(index='Drug',columns='Query',values='FDR_query').reindex(index=names,columns=queries)
    assert mat.shape==(54,12) and len(show)==648
    f=fig('B',16,17);left=.432;bottom=.25;ww=.535;hh=.64
    ax=f.add_axes([left,bottom,ww,hh]);im=ax.imshow(-mat,aspect='auto',cmap='RdBu_r',vmin=-.4,vmax=.4,interpolation='none')
    for i in range(len(names)):
        for j in range(12):
            if sig.iloc[i,j]:ax.text(j,i,'*',ha='center',va='center',fontsize=16,color='black')
            elif qvals.iloc[i,j]<.1:ax.plot(j,i,'o',color='black',ms=2.5,mew=0)
    labels=[v['name']+(' | '+str(v['Label_targets']) if pd.notna(v['Label_targets']) else '') for _,v in rows.iterrows()]
    ax.set_yticks(range(len(names)),labels,fontsize=13.5);ax.set_xticks(range(12),[q.split('__')[1] for q in queries],rotation=55,ha='right',rotation_mode='anchor',fontsize=14)
    ax.tick_params(length=0,pad=6);ax.set_ylim(len(names)-.5,-.5);ax.axvline(5.5,c='white',lw=5)
    for t,q in zip(ax.get_xticklabels(),queries):t.set_color(PALETTE[q.split('__')[0]])
    boundary=int(rows.Preferred_lineage.eq('Fibroblast').sum());ax.axhline(boundary-.5,c='white',lw=3)
    ax.set_xticks(np.arange(-.5,12),minor=True);ax.set_yticks(np.arange(-.5,len(names)),minor=True);ax.grid(which='minor',c='white',lw=.35);ax.tick_params(which='minor',length=0)
    # Complete original indication/MOA row tracks and subtype/lineage column tracks.
    import importlib.util
    spec=importlib.util.spec_from_file_location('response_plot',ROOT/'plot_integrated_drug_response.py');rp=importlib.util.module_from_spec(spec);spec.loader.exec_module(rp)
    subtype={'Global':'#CFD3D5',**GENERAL}
    for k,(col,palette,title) in enumerate([('Indication_class',rp.INDICATION,'Indication'),('MOA_class',rp.MOA,'MOA')]):
        aa=f.add_axes([.067567567568+k*.017,bottom,.012,hh]);cats=list(palette);aa.imshow(np.array([cats.index(v) for v in rows[col]])[:,None],aspect='auto',cmap=ListedColormap(list(palette.values())),vmin=-.5,vmax=len(cats)-.5);aa.axis('off');aa.axhline(boundary-.5,c='white',lw=3)
        f.text(.072567567568+k*.017,bottom-.008,title,rotation=90,ha='right',va='top',fontsize=12)
    column_info=query_info.set_index('Query').loc[queries]
    for k,(col,palette) in enumerate([('Subtype',subtype),('Lineage',PALETTE)]):
        aa=f.add_axes([left,.901+k*.021,ww,.015]);cc=[palette[v] for v in column_info[col]]
        aa.imshow(np.arange(12)[None,:],aspect='auto',cmap=ListedColormap(cc),vmin=-.5,vmax=11.5);aa.axis('off');aa.axvline(5.5,c='white',lw=5)
        f.text(left-.012,.908+k*.021,col,ha='right',va='center',fontsize=13)
    for k,lin in enumerate(['Fibroblast','Endothelial']):f.text(left+ww*(k*.5+.25),.956,lin,ha='center',color=PALETTE[lin],fontsize=21)
    for lin in ['Fibroblast','Endothelial']:
        ix=np.flatnonzero(rows.Preferred_lineage.eq(lin));mid=(ix[0]+ix[-1]+1)/2
        f.text(.054054054054,bottom+hh*(1-mid/54),'Strongest association: '+lin,rotation=90,va='center',ha='center',fontsize=12,color=PALETTE[lin])
    def legend(palette,title,x,y,ncol=1):
        leg=f.legend(handles=[Patch(fc=c,label=t) for t,c in palette.items()],title=title,loc='upper left',bbox_to_anchor=(x,y),ncol=ncol,frameon=False,fontsize=12,title_fontsize=13,labelspacing=.4,columnspacing=1,borderaxespad=0);leg.set_alignment('left')
    legend({v:subtype[v] for v in ['Global','eFibro','Myfibro','qFibro','ArtEC','CapEC','VenEC','EndoMT']},'Signature subtype',.14,.14,2)
    legend(rp.INDICATION,'Drug indication (PRISM)',.385,.14)
    legend(rp.MOA,'Drug MOA (keyword groups)',.61,.14)
    cb=f.colorbar(im,cax=f.add_axes([.17,.045,.24,.011]),orientation='horizontal');cb.set_ticks([-.4,0,.4]);cb.set_label('Sensitivity association (−Pearson r)',fontsize=13,labelpad=3);cb.ax.tick_params(labelsize=12)
    f.legend(handles=[Line2D([],[],marker='*',ls='',c='black',label='Robust negative',ms=9),Line2D([],[],marker='o',ls='',c='black',label='Query FDR < 0.10',ms=3)],loc='lower center',bbox_to_anchor=(.68,.020),frameon=False,fontsize=12,ncol=2)
    b=save(f,'B','drug_response_specificity');csv(show,'B_response_displayed_tests.csv');csv(mat.reset_index(),'B_response_matrix.csv');csv(rows,'B_response_row_annotations.csv');csv(column_info.reset_index(),'B_response_column_annotations.csv')
    dump(OUT/'source_data/B_clustering.json',dict(rows=names,columns=queries,method='Average-linkage Euclidean; rows within original preferred-lineage blocks; non-global columns within lineage; Global retained first',all_original_drugs_retained=True,n_drugs=54,n_signatures=12,n_values=648,values_unchanged=True,color_value='-Pearson_r; matches original integrated heatmap'))
    # C: shared global candidates; raw CIs are the original Fisher 95% intervals.
    common=glob.groupby('Drug').Query.nunique();shared=common[common.eq(2)].index.tolist();shared=sorted(shared,key=lambda drug:glob[glob.Drug.eq(drug)].Adjusted_FDR_global.max())
    cdata=values[values.Drug.isin(shared)&values.Query.str.endswith('__Global')].copy()
    records=[]
    for drug in shared:
        for lineage in ['Fibroblast','Endothelial']:records.append(cdata[cdata.Drug.eq(drug)&cdata.Query.eq(lineage+'__Global')].iloc[0])
    cdata=pd.DataFrame(records).reset_index(drop=True)
    f=fig('C',8,7.4);ax=f.add_axes([.34,.28,.61,.59]);yy=np.arange(len(cdata))
    for y,row in cdata.iterrows():
        color=PALETTE[row.Query.split('__')[0]]
        ax.plot([row.Pearson_CI_low,row.Pearson_CI_high],[y,y],c=color,lw=1.5,alpha=.65)
        ax.plot([row.Pearson_r,row.Lineage_adjusted_r],[y,y],c=NEUTRAL,lw=1)
        for value,marker,q in [(row.Pearson_r,'o',row.FDR_global),(row.Lineage_adjusted_r,'s',row.Adjusted_FDR_global)]:ax.scatter(value,y,s=70,marker=marker,fc=color if q<.05 else 'white',ec=color,lw=1.3,zorder=4)
    ax.set_yticks(yy,[row.Drug+'\n'+row.Query.split('__')[0] for row in cdata.itertuples()],fontsize=14);ax.set_ylim(len(cdata)-.5,-.6);ax.set_xlim(-.43,.05);ax.set_xticks([-.4,-.2,0]);ax.axvline(0,c='#A6AEB5',ls='--',lw=1);ax.set_xlabel('Pearson r',fontsize=16);ax.tick_params(axis='y',length=0);ax.tick_params(axis='x',labelsize=15);ax.spines['left'].set_visible(False)
    for t,row in zip(ax.get_yticklabels(),cdata.itertuples()):t.set_color(PALETTE[row.Query.split('__')[0]])
    f.legend(handles=[Line2D([],[],marker='o',ls='-',c=NEUTRAL,label='Raw + 95% CI'),Line2D([],[],marker='s',ls='',c=NEUTRAL,label='Lineage-adjusted'),Line2D([],[],marker='o',ls='',mfc='white',mec=NEUTRAL,label='Global q ≥ 0.05')],loc='lower center',bbox_to_anchor=(.61,.015),frameon=False,fontsize=13.5,ncol=1)
    c=save(f,'C','shared_global_effects');csv(cdata,'C_shared_global_response_effects.csv')
    # D: different robustness views, not independent validation cohorts.
    cases=[('Endothelial__Global','dasatinib'),('Fibroblast__Global','dasatinib'),('Fibroblast__Myfibro_TAGLN_pan','talazoparib'),('Fibroblast__Myfibro_TAGLN_pan','niraparib'),('Endothelial__ArtEC_ABCB1_brain','navitoclax'),('Endothelial__ArtEC_LDB2_pan','poziotinib')]
    ddata=pd.DataFrame([values[values.Query.eq(q)&values.Drug.eq(drug)].iloc[0] for q,drug in cases]).reset_index(drop=True);assert ddata.Robust_negative.all()
    metrics=['Pearson_r','Lineage_adjusted_r','Spearman_rho','Median_AUC_r','MTS010_preferred_r'];columns=['Pearson','Lineage-\nadjusted','Spearman','Median\nAUC','MTS010\npreferred']
    f=fig('D',16,7.5);ax=f.add_axes([.28,.26,.46,.61]);im=ax.imshow(ddata[metrics],aspect='auto',cmap='RdBu_r',vmin=-.35,vmax=.35,interpolation='none')
    for i in range(len(ddata)):
        for j,col in enumerate(metrics):ax.text(j,i,f'{ddata.loc[i,col]:.3f}',ha='center',va='center',fontsize=17,color='white' if abs(ddata.loc[i,col])>.23 else 'black')
    ax.set_yticks(range(len(ddata)),[row.Drug+'\n'+(row.Query.split('__')[1] if not row.Query.endswith('__Global') else 'Global · '+('Endothelial' if row.Query.startswith('Endothelial') else 'Fibroblast')) for row in ddata.itertuples()],fontsize=15);ax.set_xticks(range(5),columns,fontsize=15);ax.tick_params(length=0)
    for t,row in zip(ax.get_yticklabels(),ddata.itertuples()):t.set_color(PALETTE[row.Query.split('__')[0]])
    ax.set_xticks(np.arange(-.5,5),minor=True);ax.set_yticks(np.arange(-.5,len(ddata)),minor=True);ax.grid(which='minor',c='white',lw=1);ax.tick_params(which='minor',length=0)
    for i,row in ddata.iterrows():
        yy=.26+.61*(1-(i+.5)/len(ddata))
        f.text(.83,yy,qfmt(row.FDR_global),ha='center',va='center',fontsize=15.5);f.text(.94,yy,qfmt(row.Adjusted_FDR_global),ha='center',va='center',fontsize=15.5)
    f.text(.83,.91,'Global q',ha='center',fontsize=16);f.text(.94,.91,'Adjusted q',ha='center',fontsize=16)
    cb=f.colorbar(im,cax=f.add_axes([.40,.105,.35,.020]),orientation='horizontal');cb.set_label('Correlation coefficient',fontsize=15);cb.ax.tick_params(labelsize=14)
    d=save(f,'D','candidate_robustness');csv(ddata,'D_candidate_robustness_tests.csv')
    # E–H: original measured points, with both raw and partial r independently checked.
    scores=read('intermediate/ssGSEA_normalized_scores.csv',index_col=0);auc=read('intermediate/primary_max_AUC.csv.gz',index_col=0);meta=read('intermediate/matched_cell_line_metadata.csv').set_index('ModelID')
    scatter_cases=[('E','Fibroblast__Myfibro_TAGLN_pan','talazoparib'),('F','Endothelial__Global','dasatinib'),('G','Endothelial__ArtEC_ABCB1_brain','navitoclax'),('H','Endothelial__ArtEC_LDB2_pan','poziotinib')]
    scatters=[];case_stats=[]
    for code,query,drug in scatter_cases:
        row=values[values.Query.eq(query)&values.Drug.eq(drug)].iloc[0];assert row.Robust_negative
        points=pd.DataFrame({'Score':scores[query],'AUC':auc[row.broad_id]}).join(meta[['OncotreeLineage']]).replace([np.inf,-np.inf],np.nan).dropna(subset=['Score','AUC','OncotreeLineage'])
        rawr=pearsonr(points.Score,points.AUC).statistic;x=points.Score-points.groupby('OncotreeLineage').Score.transform('mean');y=points.AUC-points.groupby('OncotreeLineage').AUC.transform('mean');adjr=np.corrcoef(x,y)[0,1]
        assert len(points)==row.N_cell_lines and np.isclose(rawr,row.Pearson_r,atol=1e-12) and np.isclose(adjr,row.Lineage_adjusted_r,atol=1e-12)
        CHECKS[code+'_n_raw_adjusted_r_verified']=True
        f=fig(code,8 if code=='E' else 7.933333333333333,7.5);ax=f.add_axes([.21,.16,.74,.64]);ax.scatter(points.Score,points.AUC,s=22,c=PALETTE[query.split('__')[0]],alpha=.60,ec='none')
        xx=np.linspace(points.Score.min(),points.Score.max(),100);a1,a0=np.polyfit(points.Score,points.AUC,1);ax.plot(xx,a1*xx+a0,c='#605475',lw=1.7)
        ax.set_xlabel('ssGSEA signature score',fontsize=18);ax.set_ylabel('PRISM AUC',fontsize=18);ax.tick_params(labelsize=16);ax.xaxis.set_major_locator(plt.MaxNLocator(4));ax.yaxis.set_major_locator(plt.MaxNLocator(5))
        f.text(.21,.92,drug,fontsize=22);f.text(.21,.84,('Endothelial · Global' if query=='Endothelial__Global' else query.split('__')[1]),fontsize=17,color=PALETTE[query.split('__')[0]])
        ax.text(.98,.98,f'n={len(points)}\nr={rawr:.3f}; q={qfmt(row.FDR_global)}\nadj. r={adjr:.3f}; q={qfmt(row.Adjusted_FDR_global)}',transform=ax.transAxes,ha='right',va='top',fontsize=14.5,linespacing=1.45,bbox=dict(fc='white',ec='none',alpha=.86,pad=2))
        f.text(.21,.025,'CCLE / PRISM cancer cell lines',fontsize=14,color='#4B555F')
        f.canvas.draw();box=ax.get_window_extent()
        CHECKS[code+'_axes_inches']=[box.width/f.dpi,box.height/f.dpi]
        CHECKS[code+'_panel_inches']=[f.get_figwidth(),f.get_figheight()]
        assert np.isclose(box.height/f.dpi,4.8)
        scatters.append(save(f,code,drug+'_measured_response'));points['Query']=query;points['Drug']=drug;points['broad_id']=row.broad_id;csv(points.reset_index().rename(columns={'index':'ModelID'}),code+'_measured_cell_line_points.csv');case_stats.append(row.to_dict())
    csv(pd.DataFrame(case_stats),'E_H_case_original_statistics.csv')
    e,ff,g,h=scatters
    CHECKS['D_row_pitch_inches']=7.5*.61/6
    placements=[(a,0,0,8,9.4),(c,0,9.6,8,7.4),(b,8.2,0,16,17),(d,0,17.2,16,7.5),(e,16.2,17.2,8,7.5)]+[(p,i*(7.933333333333333+.2),24.9,7.933333333333333,7.5) for i,p in enumerate([ff,g,h])]
    return placements,dict(selected_drugs=names,global_shared_robust_drugs=shared,Myfibro_TAGLN_PARP_candidates=parp[['Drug','Pearson_r','FDR_global','Lineage_adjusted_r','Adjusted_FDR_global']].to_dict('records'),case_studies=case_stats,robust_profile_signature_pairs=int(tests.Robust_negative.sum()),n_original_tested_pairs=int(tests.P_value.notna().sum()))


def compose(placements):
    w,h=24.2,32.4;doc=fitz.open();page=doc.new_page(width=w*72,height=h*72);boxes=[]
    for stem,x,y,ww,hh in placements:
        box=fitz.Rect(x*72,y*72,(x+ww)*72,(y+hh)*72)
        with fitz.open(stem.with_suffix('.pdf')) as src:page.show_pdf_page(box,src,0)
        boxes.append(dict(panel_file=str(stem),box_pt=list(box)))
    doc.save(track(OUT/'Fig5.pdf'),garbage=4,deflate=True)
    doc.close()
    with fitz.open(OUT/'Fig5.pdf') as rendered:
        page=rendered[0];pix=page.get_pixmap(matrix=fitz.Matrix(DPI/72,DPI/72),alpha=False);pix.set_dpi(DPI,DPI);pix.save(track(OUT/'Fig5.png'));del pix;gc.collect()
        page.get_pixmap(matrix=fitz.Matrix(1700/page.rect.width,1700/page.rect.width),alpha=False).save('/tmp/Fig5_response_only_preview.png')
    dump(OUT/'Fig5_layout.json',dict(width_inches=w,height_inches=h,rows=['[A above C] B','D E','F G H'],panels=boxes,png_dpi=DPI,scatter_axes_height_inches=4.8,D_row_pitch_inches=7.5*.61/6))


def main():
    for sub in ['panels','source_data']:(OUT/sub).mkdir(parents=True,exist_ok=True)
    old_manifest=OUT/'output_manifest.csv';old_files={}
    if old_manifest.exists():
        for row in pd.read_csv(old_manifest).itertuples():old_files[row.path]=row.sha256
    protected={str(p):sha(p) for folder in HOME.joinpath('Main_Fig').iterdir() if folder.is_dir() and folder!=OUT for p in folder.rglob('*') if p.is_file()}
    if os.environ.get('STROMALCLOCK_BATCH_PALETTE')=='1':protected={}  # full multi-figure delivery is validated by the batch audit
    placements,findings=build()
    assert not any(v for k,v in CHECKS.items() if k.endswith('_text_bounds')),{k:v for k,v in CHECKS.items() if k.endswith('_text_bounds') and v}
    compose(placements)
    assert all(sha(p)==v for p,v in SOURCES.items()) and all(sha(p)==v for p,v in protected.items())
    with fitz.open(OUT/'Fig5.pdf') as doc:
        text=doc[0].get_text();assert all(c in text.split() for c in 'ABCDEFGH');assert 'ChEMBL' not in text and 'DGIdb' not in text
        assert not any('bold' in entry[3].lower() for entry in doc[0].get_fonts(full=True));CHECKS['PDF_all_fonts_regular']=True
    csv(pd.DataFrame(INDEX),'panel_inventory.csv')
    pd.DataFrame(INDEX).to_csv(track(OUT/'panel_index.csv'),index=False)
    caption='''Fig5 | Celltype-resolved stable-signature associations with measured drug response.

All inputs are under Drug/drug_response/. No ChEMBL/DGIdb target-intersection panel is included. Twelve prespecified signatures are the two global stable gene sets plus the original top-five celltypes per lineage. High ssGSEA does not imply older age because the underlying stable genes have mixed model directions. Data are external CCLE/PRISM cancer cell lines; associations do not establish efficacy or aging reversal in normal stromal cells.

A: Light bars show per-query q<0.10, Pearson r<0 drug profiles; dark bars show the original Robust_negative definition. Numeric labels are robust/query-negative counts. Horizontal positions use log10(1+count). F=Fibroblast, E=Endothelial; empty candidate sets are retained.
B: Pearson r across all 12 signatures, using one pre-existing representative Broad batch per drug for every column. All 54 drugs and all 12 signatures from Stromal_drug_response_integrated are retained, including all drug/target, MOA, indication, subtype, lineage and significance annotations. Rows are clustered within original preferred-lineage blocks; non-global columns are clustered within lineage, with Global first. Display ordering alone changes. Stars are saved Robust_negative flags. Color is −Pearson r, consistent with the original integrated response heatmap: red indicates a higher signature score associated with lower AUC; blue indicates higher AUC. Values are not row-z-scored, truncated to zero, or reselected by individual heatmap cell. Unstarred correlations are retained to show the complete response pattern.
C: All drugs robust for BOTH global signatures: original raw Pearson r with saved Fisher 95% CI, plus lineage-adjusted Pearson r as squares. Fill denotes corresponding global q<0.05; open denotes q≥0.05. CIs apply to raw r only. The connector does not represent an adjusted CI or an independent validation experiment.
D: Six representative robust associations, including two global dasatinib results, the two PARP-annotated Myfibro_TAGLN_pan candidates, and the highest-priority robust ArtEC_ABCB1_brain and ArtEC_LDB2_pan candidates. Columns preserve original Pearson, lineage-adjusted Pearson, Spearman, median-AUC Pearson, and MTS010-preferred-AUC Pearson. These are sensitivity views of overlapping data, not independent replication cohorts. q columns are the original raw-global and adjusted-global BH families. Same-MOA candidates are descriptive convergence, not a formal drug-class enrichment test or efficacy comparison.
E–H: Original pairwise-complete measured observations for Myfibro_TAGLN_pan/talazoparib, Endothelial Global/dasatinib, ArtEC_ABCB1_brain/navitoclax, and ArtEC_LDB2_pan/poziotinib. Every n, raw r and cancer-lineage-adjusted r is independently checked against the saved score/AUC/OncotreeLineage tables. Lines describe raw OLS association; q values retain the original global families. AUC values above 1 are not clipped or excluded.

Robust_negative requires query q<0.10, raw-global q<0.10, adjusted-global q<0.10, and consistent negative Pearson/partial/Spearman/median-AUC/MTS010-preferred-AUC correlations, with the original coverage criteria. BH includes positive and negative tests; 18,012 pairs were testable. No selection-specific q values are recomputed for displayed subsets. Drug annotations and representative batches are inherited from the saved response results. PNG: 600 dpi; PDF: vector text, axes, matrices and observations. All text uses regular weight.
'''
    caption+='\nCurrent layout: A above C at left, complete B at right; D and E in the second row; F/G/H in the third row. Canvas 24.2 × 32.4 inches. A/C have restored vertical space; D is 16 × 7.5 inches, with 0.7625-inch row pitch. E–H panel height is 7.5 inches and the PRISM AUC axes height is 4.8 inches. Scatter widths match the preceding spacious layout (8 or 7.933 inches); no square-axis constraint remains. Values, color scales, observations and inferential results are unchanged.\n'
    track(OUT/'figure_caption.md').write_text(caption)
    track(OUT/'README.md').write_text('# Fig5 — drug_response only\n\nCurrent files: `Fig5.pdf` and `Fig5.png` (600 dpi). Eight regular-weight large-text panels are in `panels/`; exact displayed observations/tests are in `source_data/`.\n\nA/B: candidate counts and response specificity. C/D: shared global effects and candidate robustness. E–H: measured cancer-cell-line examples. No target-intersection panels remain. See `figure_caption.md` for interpretation and selection rules.\n\nRebuild: `<external-project>/miniconda3/bin/python '+str(Path(__file__).resolve())+'`\n')
    dump(OUT/'selected_findings.json',findings);dump(OUT/'input_provenance.json',SOURCES)
    dump(OUT/'validation.json',dict(status='passed',checks=CHECKS,source_root=str(ROOT),source_files_verified=len(SOURCES),other_main_figure_files_unchanged=len(protected),PNG_DPI=DPI,regular_font_weight=True,code_sha256=sha(__file__)))
    # Remove only obsolete generated outputs recorded in the preceding manifest,
    # and only if those files have not been modified since that manifest.
    removed=[]
    for p,digest in old_files.items():
        p=Path(p)
        if p.parent in [OUT/'panels',OUT/'source_data'] and str(p) not in GENERATED and p.is_file() and sha(p)==digest:p.unlink();removed.append(str(p))
    dump(OUT/'obsolete_outputs_removed.json',removed)
    files=sorted(p for p in OUT.rglob('*') if p.is_file() and p.name!='output_manifest.csv')
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in files]).to_csv(OUT/'output_manifest.csv',index=False)
    print(json.dumps(dict(status='passed',PNG_DPI=DPI,panels=8,selected_drugs=findings['selected_drugs'],shared_global_candidates=findings['global_shared_robust_drugs'],checks=CHECKS),indent=2),flush=True)
    return findings

if __name__=='__main__':
    from render_fig4_updated_gwas import add_analysis_workflow
    if '--workflow-only' in sys.argv:add_analysis_workflow(OUT)
    else:
        main()
        add_analysis_workflow(OUT)
