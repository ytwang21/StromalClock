"""Plot attributable graph metrics, coverage of the requested comparisons, and UMAPs."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/suppfig3_mpl')
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
from pypdf import PdfReader

BASE=Path(__file__).resolve().parents[1];DATA=BASE/'source_data'
OUT=BASE/'matched_subset_archive' if (BASE/'full_atlas/full_atlas_validation.json').exists() else BASE
OUT.mkdir(exist_ok=True)
STEM='supp_fig3_batch correction'
METHODS=['PCA','BBKNN','Scanorama']
DISPLAY={'PCA':'PCA baseline','BBKNN':'BBKNN · tissue','Scanorama':'Scanorama · tissue (new)'}
METHOD_COLORS={'PCA':'#737B87','BBKNN':'#B84C55','Scanorama':'#337CB5'}
WIDTH=26.;HEIGHT=36.;DPI=300
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':18,'axes.labelsize':18,'axes.titlesize':21,'xtick.labelsize':17,'ytick.labelsize':18,'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.8})

def axes(fig,x,y,w,h):return fig.add_axes([x/WIDTH,y/HEIGHT,w/WIDTH,h/HEIGHT])
def text(fig,x,y,s,**kw):return fig.text(x/WIDTH,y/HEIGHT,s,**kw)
def panel(fig,label,x,y,title):
    text(fig,x,y,label,fontsize=30,fontweight='bold',va='top')
    text(fig,x+.62,y-.04,title,fontsize=23,va='top')

def heatmap(fig,lin,x,y):
    g=pd.read_csv(DATA/'graph_benchmark.csv');g=g[g.lineage==lin]
    metric_keys=['iLISI_GSE','iLISI_tissue','cLISI_Celltype_general','cLISI_Celltype','graph_connectivity_Celltype_general','graph_connectivity_Celltype']
    names=['Study mixing\n(iLISI)','Tissue mixing\n(iLISI)','Broad label\ncLISI','Fine label\ncLISI','Broad label\nconnectivity','Fine label\nconnectivity']
    a=g.pivot(index='method',columns='metric',values='value').reindex(index=METHODS,columns=metric_keys)
    assert a.notna().all().all() and np.isfinite(a).all().all()
    assert a.ge(-1e-8).all().all() and a.le(1+1e-8).all().all()
    ax=axes(fig,x+2.65,y,9.5,2.45)
    ax.pcolormesh(np.arange(7)-.5,np.arange(4)-.5,a.to_numpy(),vmin=0,vmax=1,cmap='YlGnBu',shading='flat',rasterized=False)
    ax.set_xlim(-.5,5.5);ax.set_ylim(2.5,-.5)
    for i in range(3):
        for j in range(6):
            v=a.iloc[i,j];ax.text(j,i,f'{v:.4f}',ha='center',va='center',fontsize=17,color='white' if v>.65 else '#182535')
    ax.set_xticks(range(6),names,fontsize=15);ax.set_yticks(range(3),['PCA baseline','BBKNN','Scanorama*'],fontsize=19)
    ax.tick_params(axis='both',length=0,pad=10)
    for spine in ax.spines.values():spine.set_visible(False)
    return a

def conditional(fig):
    ax=axes(fig,15.4,26.35,9.25,2.15)
    values=[]
    for i,lin in enumerate(['fibro','endo']):
        data=pd.read_csv(DATA/f'{lin}_calibration_summary.csv')
        g=data[(data.conditioning=='tissue_x_Celltype_general')&(data.min_compatible_neighbors==5)&(data.metric=='same_study_enrichment')]
        for offset,method,color in [(-.14,'PCA_uncorrected','#737B87'),(.14,'BBKNN_stored','#B84C55')]:
            r=g[g.method==method].iloc[0];y=i+offset
            ax.errorbar(r.estimate,y,xerr=[[r.estimate-r.ci_low],[r.ci_high-r.estimate]],fmt='o',ms=8,color=color,lw=2,capsize=4)
            values.append(dict(lineage=lin,method=method,estimate=r.estimate,ci_low=r.ci_low,ci_high=r.ci_high))
    ax.axvline(1,color='#646B72',ls='--',lw=1.3)
    ax.set_xlim(0,35);ax.set_ylim(1.6,-.6);ax.set_yticks([0,1],['Fibroblast','Endothelial']);ax.set_xticks([0,10,20,30])
    ax.set_xlabel('Same-study enrichment (×; lower is better)',labelpad=10)
    ax.spines[['top','right']].set_visible(False);ax.grid(axis='x',color='#E3E6E9',lw=.7)
    handles=[Line2D([],[],ls='-',marker='o',color=c,label=s) for c,s in [('#737B87','PCA'),('#B84C55','Stored tissue BBKNN')]]
    fig.legend(handles=handles,ncol=2,loc='upper left',bbox_to_anchor=(14.0/WIDTH,25.45/HEIGHT),frameon=False,fontsize=16)
    text(fig,14.0,24.64,'Within tissue × broad subtype; matched queries; 95% study-bootstrap CI.',fontsize=15,va='top')
    pd.DataFrame(values).to_csv(DATA/'displayed_conditional_mixing.csv',index=False)

def local_preservation(fig):
    ax=axes(fig,2.55,26.35,8.2,2.15)
    for lin,color in [('fibro','#B84C55'),('endo','#337CB5')]:
        data=pd.read_csv(DATA/f'{lin}_full_graph_summary.csv')
        for method,style,marker in [('PCA_uncorrected','--','o'),('BBKNN_stored','-','s')]:
            g=data[(data.metric=='label_purity')&(data.method==method)].sort_values('k')
            name=('Fibroblast' if lin=='fibro' else 'Endothelial')+' · '+('PCA' if method=='PCA_uncorrected' else 'BBKNN')
            ax.errorbar(g.k,g.estimate,yerr=[g.estimate-g.ci_low,g.ci_high-g.estimate],color=color,ls=style,marker=marker,lw=2,ms=7,capsize=3,label=name)
    ax.set(xlim=(15,405),ylim=(.62,1.02),xticks=[30,90,390],yticks=[.7,.8,.9,1.])
    ax.set_xlabel('Strongest graph neighbors (k)',labelpad=10)
    ax.set_ylabel('Same-subtype\nfraction',labelpad=10)
    ax.spines[['top','right']].set_visible(False);ax.grid(color='#E3E6E9',lw=.7)
    fig.legend(*ax.get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.65/WIDTH,25.45/HEIGHT),frameon=False,fontsize=16,ncol=2)

def main():
    benchmark=pd.read_csv(DATA/'graph_benchmark.csv')
    assert len(benchmark)==36 and not benchmark.duplicated(['lineage','method','metric']).any()
    fig=plt.figure(figsize=(WIDTH,HEIGHT),dpi=60)
    text(fig,.55,35.55,'Batch correction of the stromal atlases',fontsize=31,va='top')
    text(fig,.85,35.02,'Selected atlas setting: BBKNN; batch = tissue.',fontsize=18,va='top',color='#B84C55')
    text(fig,.85,34.00,'Graph metrics use all edges; UMAP displays the strongest 30 graph links per cell.',fontsize=16)
    panel(fig,'A',.55,34.65,'Fibroblast: matched-cell graph benchmark')
    panel(fig,'B',13.35,34.65,'Endothelial: matched-cell graph benchmark')
    heatmap(fig,'fibro',.0,31.15);heatmap(fig,'endo',12.80,31.15)
    text(fig,.85,30.05,'All six graph scores: higher is better (0–1). Tissue mixing also reflects biological differences.',fontsize=17)
    text(fig,.85,29.65,'32,863 Fibroblast / 33,984 Endothelial cells; identical cells across methods. *Scanorama was rerun here.',fontsize=17)
    panel(fig,'C',.55,29.03,'Local subtype preservation in the stored atlas graph')
    panel(fig,'D',13.35,29.03,'Residual study association in the full-atlas graph')
    local_preservation(fig);conditional(fig)
    tables={(lin,m):pd.read_parquet(DATA/f'{lin}_{m}_plot.parquet') for lin in ['fibro','endo'] for m in METHODS}
    for lin,expected in [('fibro',32863),('endo',33984)]:
        reference=tables[lin,'PCA']
        for method in METHODS:
            frame=tables[lin,method]
            assert len(frame)==expected and frame.source_row.is_unique
            assert np.array_equal(frame.source_row,reference.source_row)
            for column in ['tissue','GSE','sample','Celltype_general','Celltype','leiden']:
                assert np.array_equal(frame[column].astype(str).to_numpy(),reference[column].astype(str).to_numpy())
    tissues=sorted(set(tables['fibro','PCA'].tissue.astype(str))|set(tables['endo','PCA'].tissue.astype(str)))
    colors=[matplotlib.colors.to_hex(plt.get_cmap(cm)(i)) for cm in ['tab20','tab20b','tab20c'] for i in range(20)]
    palette_reference=json.loads((DATA/'figure_palette_reference.json').read_text())
    tissue_palette=dict(zip(tissues,colors))
    tissue_palette.update({k:v for k,v in palette_reference['tissue_colors'].items() if k in tissues})
    (DATA/'tissue_palette.json').write_text(json.dumps(tissue_palette,indent=2))
    broad_palettes={lin:{name:palette_reference['general_colors'][name] for name in palette_reference['general_order'][lin]} for lin in ['fibro','endo']}
    dataset_order={}
    for label,lin,field,top in [('E','fibro','tissue',23.55),('F','fibro','Celltype_general',18.35),('G','endo','tissue',12.85),('H','endo','Celltype_general',7.65)]:
        name='Fibroblast' if lin=='fibro' else 'Endothelial'
        color_by='tissue' if field=='tissue' else 'broad subtype'
        panel(fig,label,.55,top,f'{name} | colored by {color_by}')
        palette=tissue_palette if field=='tissue' else broad_palettes[lin]
        reference=tables[lin,'PCA']
        for col,method in enumerate(METHODS):
            df=tables[lin,method]
            assert np.array_equal(df.source_row,reference.source_row)
            assert np.array_equal(df[field].astype(str).to_numpy(),reference[field].astype(str).to_numpy())
            ax=axes(fig,1.0+col*8.25,top-4.45,7.35,3.55)
            order=np.random.default_rng(42).permutation(len(df));xy=df[['UMAP1','UMAP2']].to_numpy()
            assert np.isfinite(xy).all()
            colors=np.array([palette[s] for s in df[field].astype(str)])[order]
            ax.scatter(xy[order,0],xy[order,1],c=colors,s=1.1,alpha=.8,lw=0,rasterized=False)
            ax.set_title(DISPLAY[method],fontsize=21,pad=10)
            ax.set_aspect('equal',adjustable='datalim');ax.set_xticks([]);ax.set_yticks([])
            ax.set_xlabel('UMAP-1',fontsize=18);ax.set_ylabel('UMAP-2',fontsize=18)
            for s in ax.spines.values():s.set_color('#ADB5BC')
            dataset_order[lin]=len(df)
        if field=='Celltype_general':
            handles=[Line2D([],[],marker='o',ls='',mfc=c,mec='none',ms=9,label=s) for s,c in palette.items()]
            fig.legend(handles=handles,ncol=len(handles),frameon=False,fontsize=18,loc='upper center',bbox_to_anchor=(.5,(top-4.92)/HEIGHT),columnspacing=2.4)
    handles=[Line2D([],[],marker='o',ls='',mfc=c,mec='none',ms=8,label=s) for s,c in tissue_palette.items()]
    fig.legend(handles=handles,ncol=10,frameon=False,fontsize=15.5,loc='lower center',bbox_to_anchor=(.5,.36/HEIGHT),columnspacing=1.2,handletextpad=.4)
    text(fig,.85,2.00,'Tissue',fontsize=18,fontweight='bold')
    # Check text against the physical page before writing publication artifacts.
    fig.canvas.draw();renderer=fig.canvas.get_renderer();clipped=[]
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_visible() and t.get_text():
            bb=t.get_window_extent(renderer)
            if bb.x0<-.5 or bb.y0<-.5 or bb.x1>fig.bbox.width+.5 or bb.y1>fig.bbox.height+.5:clipped.append(t.get_text())
    assert not clipped,f'Text outside canvas: {clipped}'
    fig.savefig(OUT/(STEM+'.pdf'),dpi=DPI,facecolor='white')
    fig.savefig(OUT/(STEM+'.png'),dpi=DPI,facecolor='white')
    fig.savefig('/tmp/suppfig3_preview.png',dpi=65,facecolor='white');plt.close(fig)
    reader=PdfReader(OUT/(STEM+'.pdf'));assert len(reader.pages)==1
    page=reader.pages[0];pdftext=page.extract_text()
    for method in METHODS:assert method in pdftext
    fonts=[]
    for ref in page['/Resources']['/Font'].values():
        font=ref.get_object();assert font.get('/Subtype')!='/Type3'
        for child in font.get('/DescendantFonts',[font]):
            desc=child.get_object().get('/FontDescriptor');assert desc and any(k in desc.get_object() for k in ['/FontFile','/FontFile2','/FontFile3'])
        fonts.append(str(font.get('/BaseFont')))
    images=[v for v in page['/Resources'].get('/XObject',{}).get_object().values() if v.get_object().get('/Subtype')=='/Image'] if '/XObject' in page['/Resources'] else []
    assert not images
    with Image.open(OUT/(STEM+'.png')) as im:
        size=im.size;resolution=im.info['dpi'];im.verify()
    assert size==(round(WIDTH*DPI),round(HEIGHT*DPI))
    sources=json.loads((DATA/'provenance.json').read_text())['sources']
    for spec in sources.values():
        stat=Path(spec['path']).stat();assert stat.st_size==spec['bytes'] and stat.st_mtime_ns==spec['mtime_ns']
    report={'status':'passed','pdf_pages':1,'png_pixels':size,'dpi':resolution,'embedded_fonts':fonts,'pdf_raster_images':0,'text_outside_canvas':clipped,'matched_cell_counts':dataset_order,'all_methods_have_identical_cell_ids_and_labels':True,'source_atlases_unchanged':True,'formal_comparison':['BBKNN tissue','Scanorama tissue'],'uncorrected_reference':'PCA','historical_scanorama_object_recovered':False,'scanorama_tissue_is_new_run':True,'files':{}}
    for suffix in ['pdf','png']:
        p=OUT/(STEM+'.'+suffix)
        with p.open('rb') as file:sha=hashlib.file_digest(file,'sha256').hexdigest()
        report['files'][p.name]={'bytes':p.stat().st_size,'sha256':sha}
    (OUT/'validation_report.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))

if __name__=='__main__':main()
