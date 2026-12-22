#!/usr/bin/env python3
"""Fig5: source-based workflow, light count bars, flat raw-r heatmap, larger E text."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/fig5-style-revision-mpl')
from pathlib import Path
import sys,json,shutil,hashlib,importlib.util,re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.colors import ListedColormap,to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch,FancyBboxPatch,FancyArrowPatch
import render_fig5_response_main as old
from render_fig4_updated_gwas import _write_high_resolution_png
from unified_palette import LINEAGE,GENERAL,query_color

HOME=old.HOME;ROOT=old.ROOT;OUT=old.OUT;fitz=old.fitz
STAGE=Path('/tmp/fig5-style-revision');(STAGE/'panels').mkdir(parents=True,exist_ok=True);(STAGE/'source_data').mkdir(exist_ok=True)
W=27.4;DPI=600;INDEX=[];FONT=[];AUDIT={};SOURCES={}
STEMS={'A':'workflow','B':'response_candidate_counts','C':'drug_response_specificity','D':'shared_global_effects',
       'E':'candidate_robustness','F':'talazoparib_measured_response','G':'dasatinib_measured_response','H':'navitoclax_measured_response','I':'poziotinib_measured_response'}
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def track(p):p=Path(p);SOURCES[str(p)]=sha(p);return p
def read(p,**kw):return pd.read_csv(track(p),**kw)
def js(p):return json.loads(track(p).read_text())
def dump(p,v):Path(p).write_text(json.dumps(v,indent=2,ensure_ascii=False,default=str)+'\n')
def axes(f,x,y,w,h):fw,fh=f.get_size_inches();return f.add_axes([x/fw,y/fh,w/fw,h/fh])

def save(f,code):
    f.canvas.draw();renderer=f.canvas.get_renderer();ignored=set();bad=[]
    for ax in f.axes:
        for axis,limits in [(ax.xaxis,ax.get_xlim()),(ax.yaxis,ax.get_ylim())]:
            lo,hi=sorted(limits)
            for t in axis.get_major_ticks():
                if not lo<=t.get_loc()<=hi:ignored.update([id(t.label1),id(t.label2)])
    for t in f.findobj(match=Text):
        if not t.get_visible() or not t.get_text().strip() or id(t) in ignored:continue
        t.set_fontweight('normal');b=t.get_window_extent(renderer)
        FONT.append(dict(panel=code,text=t.get_text(),font_pt=t.get_fontsize()))
        if b.x0<-2 or b.y0<-2 or b.x1>f.bbox.width+2 or b.y1>f.bbox.height+2:bad.append(t.get_text())
    assert not bad,(code,bad)
    AUDIT.setdefault('text_bounds',{})[code]='passed'
    stem=STAGE/'panels'/('Fig5'+code+'_'+STEMS[code]);f.savefig(stem.with_suffix('.pdf'));width,height=f.get_size_inches();plt.close(f)
    with fitz.open(stem.with_suffix('.pdf')) as d:
        _write_high_resolution_png(d[0],stem.with_suffix('.png'),DPI)
        d[0].get_pixmap(matrix=fitz.Matrix(.65,.65),alpha=False).save('/tmp/Fig5'+code+'_style_revision.png')
    INDEX.append(dict(panel='Fig5'+code,path=str(OUT/'panels'/stem.name),width_inches=width,height_inches=height,png_dpi=DPI))
    print('Rendered',code,flush=True)

def load():
    track(ROOT/'run_drug_response.py');track(ROOT/'Drug_response_results.md')
    tests=read(ROOT/'tables/all_drug_signature_tests.csv');summary=read(ROOT/'tables/analysis_summary.csv')
    status=js(ROOT/'run_status.json');parameters=js(ROOT/'audit/ssGSEA_parameters.json')
    coverage=read(ROOT/'audit/gene_set_coverage.csv')
    assert status['N_matched_cell_lines']==476 and status['N_drug_IDs']==1502 and status['N_tests']==18012
    assert parameters['Tau']==.25 and tests.Robust_negative.sum()==56 and summary.N_robust.sum()==56
    old.bh_check(tests,'P_value','FDR_query','Query');old.bh_check(tests,'P_value','FDR_global');old.bh_check(tests,'Lineage_adjusted_P','Adjusted_FDR_global')
    assert coverage.set_index('Query').loc['Fibroblast__Global','Requested_genes']==662
    assert coverage.set_index('Query').loc['Endothelial__Global','Requested_genes']==360
    AUDIT.update(original_BH_families_verified=True,original_robust_flags_and_counts_preserved=True,
                 source_statistics=dict(matched_cell_lines=476,drug_batch_profiles=1502,testable_associations=18012,robust_negative_pairs=56))
    return tests,summary

def workflow():
    f=old.fig('A',W,4.8);ax=f.add_axes([0,0,1,1]);ax.set(xlim=(0,W),ylim=(0,4.8));ax.axis('off')
    gap=.62;margin=.65;ww=(W-2*margin-3*gap)/4
    titles=['Stable signatures','CCLE × PRISM','Scoring & association','Candidate robustness']
    for i,title in enumerate(titles):
        left=margin+i*(ww+gap);cx=left+ww/2
        ax.add_patch(FancyBboxPatch((left,.40),ww,3.60,boxstyle='round,pad=0,rounding_size=.12',fc='white',ec='#91A1AE',lw=1.5))
        ax.text(cx,3.53,title,fontsize=24,ha='center',color='#243C52')
        if i==0:
            lines=[('Fibroblast · 662 genes',LINEAGE['Fibroblast']),('Endothelial · 360 genes',LINEAGE['Endothelial']),('2 Global + 10 celltype sets','#243C52')]
        elif i==1:lines=[('DepMap 23Q4 · PRISM 19Q4','#243C52'),('476 matched cancer cell lines','#243C52'),('1,502 drug-batch profiles','#243C52')]
        elif i==2:lines=[('ssGSEA (τ = 0.25)','#243C52'),('Pearson r · BH q < 0.10','#243C52'),('18,012 tested associations','#243C52')]
        else:lines=[('Cancer-lineage adjustment','#243C52'),('Spearman · alternate AUCs','#243C52'),('56 robust negative pairs','#243C52')]
        for yy,(s,c) in zip([2.63,1.91,1.19],lines):ax.text(cx,yy,s,fontsize=21,ha='center',va='center',color=c)
        if i<3:ax.add_patch(FancyArrowPatch((left+ww+.08,2.18),(left+ww+gap-.08,2.18),arrowstyle='-|>',mutation_scale=25,lw=2,color='#627D92'))
    AUDIT['A']=dict(schematic_icons_removed=True,ssGSEA_tau=.25,actual_methods=['ssGSEA','Pearson correlation','BH correction','Cancer-lineage-adjusted partial Pearson','Spearman and alternative AUC checks'])
    save(f,'A')

def counts(summary):
    saved=read(OUT/'source_data/B_response_candidate_counts.csv')
    pd.testing.assert_frame_equal(saved,summary,check_dtype=False,rtol=1e-12,atol=1e-12)
    f=old.fig('B',8,9.4);ax=f.add_axes([.34,.22,.61,.67]);ys=np.arange(len(summary))
    for i,row in summary.iterrows():
        c=query_color(row.Query);light=1-.22*(1-np.array(to_rgb(c)))
        ax.barh(i,np.log10(1+row.N_negative_FDR),color=light,ec='none',height=.77)
        ax.text(np.log10(1+row.N_negative_FDR)+.04,i,f'{row.N_robust} / {row.N_negative_FDR}',va='center',fontsize=15)
    ax.set_yticks(ys,[('F: ' if lin=='Fibroblast' else 'E: ')+ct for ct,lin in zip(summary.Celltype,summary.Lineage)],fontsize=14.5)
    ax.set_ylim(len(summary)-.5,-.7);ax.set_xlim(0,2.95);ax.set_xticks([0,1,2],['0','9','99']);ax.tick_params(axis='y',length=0);ax.tick_params(axis='x',labelsize=15)
    ax.spines['left'].set_visible(False);ax.set_xlabel('Negative drug profiles\n(count; log spacing)',fontsize=16)
    for t,q in zip(ax.get_yticklabels(),summary.Query):t.set_color(query_color(q))
    f.legend(handles=[Patch(fc='#E0E3E6',label='Query q < 0.10')],loc='lower center',bbox_to_anchor=(.55,.062),frameon=False,fontsize=15)
    f.text(.55,.028,'Numbers: robust / query-negative',fontsize=13,ha='center')
    AUDIT['B']=dict(single_light_bar_per_signature=True,dark_overlay_removed=True,original_counts_unchanged=True,bar_quantity='Query-FDR negative profile count; log10(1+count)',numeric_labels='Original robust / query-negative counts')
    save(f,'B')

def specificity(tests):
    mat=read(OUT/'source_data/C_response_matrix.csv',index_col=0)
    values=read(OUT/'source_data/C_response_displayed_tests.csv')
    rows=read(OUT/'source_data/C_response_row_annotations.csv').set_index('name').loc[mat.index].rename_axis('name').reset_index()
    info=read(OUT/'source_data/C_response_column_annotations.csv').set_index('Query').loc[mat.columns]
    names=mat.index.tolist();queries=mat.columns.tolist();assert mat.shape==(54,12) and len(values)==648
    original=tests.set_index(['Query','broad_id']);cells=values.set_index(['Drug','Query'])
    for metric in ['Pearson_r','FDR_query','FDR_global','Adjusted_FDR_global']:
        np.testing.assert_allclose(values[metric],original.loc[list(zip(values.Query,values.broad_id)),metric],atol=2e-12,rtol=1e-10)
    np.testing.assert_allclose(mat.to_numpy(),cells.Pearson_r.unstack().reindex(index=names,columns=queries).to_numpy(),atol=2e-12)
    flags=cells.Robust_negative.unstack().reindex(index=names,columns=queries);q=cells.FDR_query.unstack().reindex(index=names,columns=queries)
    spec=importlib.util.spec_from_file_location('drug_response_annotation_colors',track(ROOT/'plot_integrated_drug_response.py'));rp=importlib.util.module_from_spec(spec);spec.loader.exec_module(rp)
    f=old.fig('C',19.2,17);left=6.912/19.2;bottom=.25;ww=(19.2-.528-6.912)/19.2;hh=.64
    ax=f.add_axes([left,bottom,ww,hh])
    im=ax.pcolormesh(np.arange(13)-.5,np.arange(55)-.5,mat.to_numpy(),cmap='RdBu',vmin=-.4,vmax=.4,shading='flat',
                     edgecolors='white',linewidth=.35,antialiased=False,alpha=1.,rasterized=False)
    for i in range(54):
        for j in range(12):
            value=mat.iloc[i,j];c='white' if abs(value)>.25 else 'black'
            ax.text(j,i,f'{value:.3f}',ha='center',va='center',fontsize=10,color=c)
            if flags.iloc[i,j]:ax.text(j+.38,i,'*',ha='center',va='center',fontsize=8,color=c)
            elif q.iloc[i,j]<.1:ax.plot(j+.38,i,'o',color=c,ms=1.8,mew=0)
    labels=[row['name']+(' | '+str(row.Label_targets) if pd.notna(row.Label_targets) else '') for _,row in rows.iterrows()]
    ax.set_yticks(range(54),labels,fontsize=13.5);ax.set_xticks(range(12),[query.split('__')[1] for query in queries],rotation=55,ha='right',rotation_mode='anchor',fontsize=14)
    ax.tick_params(length=0,pad=6);ax.set(xlim=(-.5,11.5),ylim=(53.5,-.5));ax.axvline(5.5,c='white',lw=5)
    for t,query in zip(ax.get_xticklabels(),queries):t.set_color(LINEAGE[query.split('__')[0]])
    boundary=int(rows.Preferred_lineage.eq('Fibroblast').sum());ax.axhline(boundary-.5,c='white',lw=3)
    for spine in ax.spines.values():spine.set_visible(False)
    for k,(column,palette,title) in enumerate([('Indication_class',rp.INDICATION,'Indication'),('MOA_class',rp.MOA,'MOA')]):
        aa=f.add_axes([(.067567567568+k*.017)*16/19.2,bottom,.012*16/19.2,hh]);categories=list(palette)
        aa.imshow(np.array([categories.index(s) for s in rows[column]])[:,None],aspect='auto',cmap=ListedColormap(list(palette.values())),vmin=-.5,vmax=len(categories)-.5,interpolation='nearest',alpha=1.)
        aa.axis('off');aa.axhline(boundary-.5,c='white',lw=3)
        f.text((.072567567568+k*.017)*16/19.2,bottom-.008,title,rotation=90,ha='right',va='top',fontsize=12)
    subtype={'Global':'#CFD3D5',**GENERAL}
    for k,(column,palette) in enumerate([('Subtype',subtype),('Lineage',LINEAGE)]):
        aa=f.add_axes([left,.901+k*.021,ww,.015]);colors=[palette[s] for s in info[column]]
        aa.imshow(np.arange(12)[None,:],aspect='auto',cmap=ListedColormap(colors),vmin=-.5,vmax=11.5,interpolation='nearest',alpha=1.);aa.axis('off');aa.axvline(5.5,c='white',lw=5)
        f.text(left-.012,.908+k*.021,column,ha='right',va='center',fontsize=13)
    for k,lin in enumerate(LINEAGE):f.text(left+ww*(k*.5+.25),.956,lin,ha='center',color=LINEAGE[lin],fontsize=21)
    for lin in LINEAGE:
        ix=np.flatnonzero(rows.Preferred_lineage.eq(lin));mid=(ix[0]+ix[-1]+1)/2
        f.text(.054054054054*16/19.2,bottom+hh*(1-mid/54),'Strongest association: '+lin,rotation=90,va='center',ha='center',fontsize=12,color=LINEAGE[lin])
    def legend(palette,title,x,y,ncol=1):
        lg=f.legend(handles=[Patch(fc=c,label=s) for s,c in palette.items()],title=title,loc='upper left',bbox_to_anchor=(x,y),ncol=ncol,frameon=False,fontsize=12,title_fontsize=13,labelspacing=.4,columnspacing=1,borderaxespad=0);lg.set_alignment('left')
    legend({s:subtype[s] for s in ['Global','eFibro','Myfibro','qFibro','ArtEC','CapEC','VenEC','EndoMT']},'Signature subtype',.13,.14,2)
    legend(rp.INDICATION,'Drug indication (PRISM)',.39,.14);legend(rp.MOA,'Drug MOA (keyword groups)',.64,.14)
    cb=f.colorbar(im,cax=f.add_axes([.16,.045,.30,.011]),orientation='horizontal');cb.set_ticks([-.4,0,.4]);cb.set_label('Pearson r (signature score vs AUC)',fontsize=13,labelpad=3);cb.ax.tick_params(labelsize=12)
    f.legend(handles=[Line2D([],[],marker='*',ls='',c='black',label='Robust negative',ms=9),Line2D([],[],marker='o',ls='',c='black',label='Query FDR < 0.10',ms=3)],loc='lower center',bbox_to_anchor=(.72,.020),frameon=False,fontsize=12,ncol=2)
    AUDIT['C']=dict(all_original_rows_columns_and_order_retained=True,shape=[54,12],n_values=648,raw_values_verified=True,
        rendering='Opaque flat pcolormesh; no shadow, interpolation or transparency overlay',color_value='Original signed Pearson r',
        colors='Red negative; blue positive',numeric_values='All original Pearson r, formatted to three decimals',width_inches=19.2,height_inches=17)
    save(f,'C')

def robustness(tests):
    data=read(OUT/'source_data/E_candidate_robustness_tests.csv');metrics=['Pearson_r','Lineage_adjusted_r','Spearman_rho','Median_AUC_r','MTS010_preferred_r']
    original=tests.set_index(['Query','broad_id'])
    for col in metrics+['FDR_global','Adjusted_FDR_global']:
        np.testing.assert_allclose(data[col],original.loc[list(zip(data.Query,data.broad_id)),col],atol=2e-12,rtol=1e-10)
    assert len(data)==6 and data.Robust_negative.all()
    f=old.fig('E',19.2,7.5);ax=axes(f,4.6,1.10,9.75,5.10)
    edges=np.r_[0,np.cumsum([1.80,1.95,2.25,1.70,2.05])];centers=(edges[:-1]+edges[1:])/2
    im=ax.pcolormesh(edges,np.arange(7)-.5,data[metrics].to_numpy(),cmap='RdBu_r',vmin=-.35,vmax=.35,
                     shading='flat',edgecolors='white',linewidth=1.,antialiased=False,alpha=1.)
    ax.set(xlim=(0,edges[-1]),ylim=(5.5,-.5))
    for i in range(6):
        for j,col in enumerate(metrics):ax.text(centers[j],i,f'{data.loc[i,col]:.3f}',ha='center',va='center',fontsize=34,color='white' if abs(data.loc[i,col])>.23 else 'black')
    labels=[row.Drug+'\n'+(row.Query.split('__')[1] if not row.Query.endswith('__Global') else 'Global · '+row.Query.split('__')[0]) for row in data.itertuples()]
    ax.set_yticks(range(6),labels,fontsize=30);ax.set_xticks(centers,['Pearson','Lineage-\nadjusted','Spearman','Median\nAUC','MTS010\npreferred'],fontsize=30)
    ax.tick_params(length=0,pad=5,top=True,bottom=False,labeltop=True,labelbottom=False)
    for t,row in zip(ax.get_yticklabels(),data.itertuples()):t.set_color(LINEAGE[row.Query.split('__')[0]]);t.set_linespacing(1.0)
    for t in ax.get_xticklabels():t.set_linespacing(1.0)
    for i,row in data.iterrows():
        y=(1.1+5.1*(1-(i+.5)/6))/7.5
        f.text(15.35/19.2,y,old.qfmt(row.FDR_global),ha='center',va='center',fontsize=31)
        f.text(17.80/19.2,y,old.qfmt(row.Adjusted_FDR_global),ha='center',va='center',fontsize=31)
    f.text(15.35/19.2,6.70/7.5,'Global q',ha='center',va='center',fontsize=32)
    f.text(17.80/19.2,6.70/7.5,'Adjusted q',ha='center',va='center',fontsize=32)
    cb=f.colorbar(im,cax=axes(f,4.6,.46,9.75,.10),orientation='horizontal');cb.set_ticks([-.3,-.2,-.1,0,.1,.2,.3]);cb.ax.tick_params(labelsize=28,pad=3)
    cb.set_label('Correlation coefficient',fontsize=30,labelpad=3);cb.ax.xaxis.set_label_position('top')
    AUDIT['E']=dict(width_previous_inches=16,width_inches=19.2,width_scale=1.2,height_previous_inches=7.5,height_inches=7.5,
        text_scale=2.,axis_labels_font_pt=30,heatmap_values_font_pt=34,q_values_font_pt=31,q_headers_font_pt=32,
        colorbar_label_font_pt=30,colorbar_ticks_font_pt=28,panel_letter_font_pt=32,
        original_values_order_and_q_families_unchanged=True,column_labels='Moved above the matrix to keep the panel height unchanged')
    save(f,'E')

def compose():
    global LAYOUT
    top=5.;e_top=22.2;case_top=29.9;h=37.4
    placements=[('A',0,0),('B',0,top),('D',0,top+9.6),('C',8.2,top),('E',0,e_top),('F',19.4,e_top),
                ('G',0,case_top),('H',(W-7.933333333333333)/2,case_top),('I',W-7.933333333333333,case_top)]
    doc=fitz.open();page=doc.new_page(width=W*72,height=h*72);boxes=[]
    for code,x,y in placements:
        row=next(row for row in INDEX if row['panel']=='Fig5'+code);w=row['width_inches'];hh=row['height_inches'];stem=Path(row['path']).name
        rect=fitz.Rect(x*72,y*72,(x+w)*72,(y+hh)*72)
        with fitz.open(STAGE/'panels'/f'{stem}.pdf') as source:
            assert np.allclose([rect.width,rect.height],[source[0].rect.width,source[0].rect.height],atol=.001)
            page.show_pdf_page(rect,source,0)
        boxes.append(dict(panel_file=row['path'],box_pt=list(rect)))
    doc.save(STAGE/'Fig5.pdf',garbage=4,deflate=True);doc.close()
    with fitz.open(STAGE/'Fig5.pdf') as doc:
        _write_high_resolution_png(doc[0],STAGE/'Fig5.png',DPI)
        doc[0].get_pixmap(matrix=fitz.Matrix(1700/doc[0].rect.width,1700/doc[0].rect.width),alpha=False).save('/tmp/Fig5_style_revision_overview.png')
    LAYOUT=dict(width_inches=W,height_inches=h,panels=boxes,png_dpi=DPI,analysis_workflow_added=True,workflow_height_inches=4.8,
        workflow_gap_inches=.2,rows=['A workflow','[B above D] C','E F','G H I'],composition_scale='Native 1:1; no panel compression',E_height_unchanged=True,E_width_scale=1.2)

def commit():
    for p in STAGE.rglob('*'):
        if p.suffix in ['.pdf','.png']:shutil.copy2(p,OUT/p.relative_to(STAGE))
    idx=pd.DataFrame(sorted(INDEX,key=lambda x:x['panel']));idx.to_csv(OUT/'panel_index.csv',index=False)
    idx.to_csv(OUT/'source_data/panel_inventory.csv',index=False)
    prev=pd.read_csv(HOME/'panel_index.csv');pd.concat([prev[~prev.panel.str.startswith('Fig5')],idx],ignore_index=True).to_csv(HOME/'panel_index.csv',index=False)
    dump(OUT/'Fig5_layout.json',LAYOUT);pd.DataFrame(FONT).to_csv(OUT/'font_audit.csv',index=False)
    dump(OUT/'content_revision_validation.json',dict(status='passed',checks=AUDIT,source_sha256=SOURCES))
    legacy=OUT/'validation.json'
    if legacy.exists():
        validation=json.loads(legacy.read_text());validation.update(current_style_revision_report=str(OUT/'content_revision_validation.json'),
            current_layout=str(OUT/'Fig5_layout.json'),current_panel_count=9,current_png_dpi=DPI)
        dump(legacy,validation)
    config_path=OUT/'source_data/C_clustering.json';config=json.loads(config_path.read_text());config.update(color_value='Original signed Pearson_r; red negative and blue positive; no per-row normalization',rendering='Opaque flat pcolormesh with all 648 r values shown')
    dump(config_path,config)
    caption=(OUT/'figure_caption.md').read_text()
    replacements={
        'A':'The source-based workflow summarizes 2 Global and 10 celltype signatures (662/360 genes in the Fibroblast/Endothelial Global sets), DepMap 23Q4 expression matched to PRISM 19Q4 AUC for 476 cancer cell lines and 1,502 drug-batch profiles. ssGSEA uses τ=.25; Pearson score–AUC associations retain the original BH correction, cancer-lineage-adjusted partial Pearson, Spearman and alternative-AUC checks. The existing full analysis has 18,012 testable associations and 56 Robust_negative pairs. These are observed signature–drug associations in cancer cell lines.',
        'B':'Only light bars show original query-q<.10, Pearson-r<0 profile counts. The dark robust-count overlay is removed. Original robust/query-negative numeric labels are retained and explicitly labeled. Horizontal positions remain log10(1+count), and zero-robust-candidate signatures remain visible.',
        'C':'All original 54 drugs × 12 signatures are retained, in exactly the preceding clustered order, with the same fixed representative batch per drug, drug/target labels, MOA/indication tracks, lineage/subtype colors and significance annotations. The matrix uses opaque flat cells without shadows, interpolation or transparency overlays. Every cell displays the original signed Pearson r to three decimals; red indicates negative correlations and blue positive correlations. This uses the same association direction as the preceding −r color display, with the colorbar now labeled in original r units. Stars remain Robust_negative and dots retain query FDR<.10. No row normalization, model refit, batch reselection or subset-specific q recalculation is performed.',
        'E':'The same six robust associations, five sensitivity metrics and raw-global/adjusted-global BH q values are retained in their original order. Axis labels are 30pt, matrix values 34pt, q values 31pt and q headers 32pt, exactly twice their preceding sizes; colorbar label/ticks are doubled to 30/28pt. Panel E is widened from 16 to 19.2 inches (120%) while remaining 7.5 inches high. Column labels are above the matrix to accommodate larger text without increasing row spacing. Panel letter size remains 32pt. These overlapping-data sensitivity views do not represent independent validation.'}
    for code,body in replacements.items():caption=re.sub(r'(?ms)^'+code+r':.*?(?=^[A-I](?:–I)?:|^Robust_negative|\Z)',code+': '+body+'\n',caption,count=1)
    caption=re.sub(r'(?s)\nCurrent layout:.*','',caption)
    caption+='\nCurrent layout: A workflow; B above D beside the complete C matrix; E beside F; G/H/I in the last row. C/E are 19.2 inches wide; E remains 7.5 inches high. D and F–I files remain unchanged. Main canvas 27.4 × 37.4 inches, with 600 dpi PNG output and native vector PDF composition.\n'
    (OUT/'figure_caption.md').write_text(caption);(OUT/'README.md').write_text('Rebuild: code/render_fig5_style_revision.py. A uses actual methods and source counts; B has light bars only; C displays all 648 original signed Pearson r values as flat opaque cells; E text sizes are doubled, width is 120%, height unchanged. D and F–I files are retained byte for byte. See figure_caption.md and content_revision_validation.json. Main/panel PNGs are 600 dpi.\n')
    if (OUT/'Fig5_legend_and_methods.md').exists():(OUT/'Fig5_legend_and_methods.md').write_text(caption)
    findings_path=OUT/'selected_findings.json'
    if findings_path.exists():
        findings=json.loads(findings_path.read_text());findings.update(current_renderer=str(Path(__file__).resolve()),current_style_revision=AUDIT);dump(findings_path,findings)
    dump(OUT/'source_code_sha256.json',{str(Path(__file__).relative_to(HOME)):sha(__file__),str(Path(old.__file__).relative_to(HOME)):sha(old.__file__)})
    own=sorted(p for p in OUT.rglob('*') if p.is_file() and p.name!='output_manifest.csv')
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in own]).to_csv(OUT/'output_manifest.csv',index=False)
    files=sorted(p for root in [HOME/'Main_Fig',HOME/'ExtendedFig'] for p in root.rglob('*') if p.is_file())
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in files]).to_csv(HOME/'output_manifest.csv',index=False)
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size) for p in files]).to_csv(HOME/'current_directory_inventory.csv',index=False)

def main():
    protected={str(p):sha(p) for code in ['Fig1','Fig2','Fig3','Fig4'] for p in (HOME/'Main_Fig'/code).rglob('*') if p.is_file()}
    retained={};prior=pd.read_csv(OUT/'panel_index.csv')
    for code in 'DFGHI':
        row=prior[prior.panel.eq('Fig5'+code)].iloc[0];INDEX.append(row.to_dict())
        for suffix in ['.pdf','.png']:
            source=Path(row.path+suffix);retained[str(source)]=sha(source);shutil.copy2(source,STAGE/'panels'/source.name)
    tests,summary=load();workflow();counts(summary);specificity(tests);robustness(tests);compose()
    assert all(sha(p)==h for p,h in SOURCES.items()) and all(sha(p)==h for p,h in protected.items())
    assert all(sha(p)==h for p,h in retained.items())
    AUDIT.update(other_figure_files_unchanged=len(protected),D_F_G_H_I_files_byte_identical=len(retained),all_original_data_files_unchanged=True,png_dpi=DPI)
    commit();print('PASS: Fig5 A/B/C/E and main updated; unchanged D/F/G/H/I retained; all scientific data unchanged.',flush=True)

if __name__=='__main__':main()
