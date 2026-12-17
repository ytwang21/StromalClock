"""Recolor the remaining active Top5 categorical panels using saved statistics only."""
import sys,json,importlib.util
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from style import *
from prepare import F3

def main():
    setup();base=F3/'Top5_SourceNonzero_Fig4_cg';p=base/'run_top5_source_fig4.py'
    spec=importlib.util.spec_from_file_location('top5_existing',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    args=SimpleNamespace(seed=2556,dpi=300);palette=load_palette('celltype')
    for lin in ['Fibroblast','Endothelial']:
        out=base/lin;cts=pd.read_csv(out/'tables/Celltype_ranking.csv').head(5).Celltype.tolist()
        # Source tables and inferential selection are unchanged by this rendering pass.
        A=pd.read_csv(out/'tables/c_feature_age_associations.csv');g=A[A.Scope.eq('Primary')&A.Status.eq('estimated')]
        fig,ax=plt.subplots(figsize=(7.5,4.8))
        for ct,z in g.groupby('Celltype',sort=False):ax.scatter(z.beta_per_10years,z.Coefficient,c=palette[ct],s=np.where(z.FDR.lt(.05),35,12),alpha=.7,lw=0)
        labels=pd.read_csv(out/'tables/c_displayed_gene_labels.csv')
        for r in labels.itertuples():ax.annotate(r.Gene,(r.beta_per_10years,r.Coefficient),xytext=(3,3),textcoords='offset points',fontsize=6)
        ax.axhline(0,color='.65',lw=.6);ax.axvline(0,color='.65',lw=.6)
        ax.set(xlabel='Adjusted RNA expression effect (SD per 10 years)',ylabel='Frozen source EN coefficient',title='c  Clock weights versus stromal RNA aging (age ≥ 40)')
        eligibility=pd.read_csv(out/'tables/c_plot_eligibility.csv').set_index('Celltype')
        handles=[Line2D([],[],marker='o',ls='',color=palette[ct],label=ct+f' (n={int(eligibility.loc[ct,"n_estimable"])})',ms=5) for ct in cts]
        ax.legend(handles=handles,loc='upper left',bbox_to_anchor=(1,1),frameon=False,title='Celltype (estimable features)')
        m.clean(ax);m.save(fig,out/'figures/c_clock_weight_vs_stromal_RNA_age',args)
        D=pd.read_csv(out/'tables/d_cross_GSE_support_summary.csv');fig,ax=plt.subplots(figsize=(7.5,4.8));rng=np.random.default_rng(2556)
        for ct,z in D[D.n_GSE_tested.ge(2)].groupby('Celltype',sort=False):ax.scatter(z.n_GSE_tested+rng.uniform(-.12,.12,len(z)),z.fraction_same_direction,s=12+12*z.n_GSE_FDR_supported,c=palette[ct],alpha=.65)
        ax.axhline(.5,color='.6',ls='--',lw=.7);ax.set(xlabel='GSE with sufficient within-study age coverage',ylabel='Fraction agreeing with source clock coefficient sign',ylim=(-.05,1.05),title='d  Cross-study consistency of stromal RNA aging')
        ax.legend(handles=[Line2D([],[],marker='o',ls='',color=palette[ct],label=ct+f' (n={int((D.Celltype.eq(ct)&D.n_GSE_tested.ge(2)).sum())})',ms=5) for ct in cts],loc='upper left',bbox_to_anchor=(1,1),frameon=False,title='Celltype (eligible features)')
        m.clean(ax);m.save(fig,out/'figures/d_cross_GSE_RNA_consistency',args)
        f=pd.read_csv(out/'tables/selected_source_nonzero_features.csv');m.aging_panel(lin,f,out,args)
        for mode in ['separate','merged']:
            path=out/'tables'/f'g_TF_target_score_age_{mode}_displayed.csv';d=pd.read_csv(path)
            d['Plot_color']=d.Celltype.map(palette);d.to_csv(path,index=False)
            fig,ax=plt.subplots(figsize=(8,max(3,.23*len(d))))
            if d.empty:ax.axis('off');ax.text(.05,.5,'No TF target-score age association estimable with current coverage.')
            else:
                for y,r in enumerate(d.itertuples()):
                    color=palette[r.Celltype];significant=r.FDR<.05
                    ax.hlines(y,r.CI_low,r.CI_high,color=color,lw=1.3 if significant else .9,alpha=.95)
                    ax.scatter([r.beta_per_10years],[y],facecolors=[color] if significant else 'white',edgecolors=[color],linewidths=1.1,s=34 if significant else 25,zorder=3)
                ax.set_yticks(np.arange(len(d)),d.TF+' | '+d.Celltype,fontsize=7);ax.axvline(0,color='.5',lw=.7);ax.set_xlabel('Adjusted signed target-score change per 10 years (95% CI)');m.clean(ax)
            ax.set_title('g  TF target-score aging: '+mode+' candidate inference')
            first=ax.legend(handles=[Line2D([],[],marker='o',ls='-',color=palette[ct],label=ct,ms=5,lw=1) for ct in cts],title='Celltype',frameon=False,loc='upper left',bbox_to_anchor=(1.02,1));ax.add_artist(first)
            ax.legend(handles=[Line2D([],[],marker='o',ls='',color='#333333',mfc='#333333',label='BH q < 0.05',ms=5),Line2D([],[],marker='o',ls='',color='#333333',mfc='white',label='BH q ≥ 0.05',ms=5)],title='Statistical support',frameon=False,loc='upper left',bbox_to_anchor=(1.02,.45))
            m.save(fig,out/'figures'/f'g_TF_target_score_age_{mode}',args)
    # Retained AgingSets supplement: exact existing counts/patterns, softer lineage colors.
    from synchronize import module
    source=HOME/'archive_20261214/F3_ds_analysis/F3_figure/build_fig3.py'
    old=module('retained_agingsets_render',source);old.LC=LINEAGE.copy();data={};dest=ROOT/'F3_ds_analysis/F3_figure'
    for lin in ['Fibroblast','Endothelial']:
        patterns=pd.read_csv(dest/f'source_data/C_{lin}_exact_intersections.csv');genes=pd.read_csv(dest/f'source_data/C_{lin}_gene_AgingSets_membership.csv');totals=pd.read_csv(dest/f'source_data/C_{lin}_AgingSet_overlap.csv')
        data[lin]=dict(genes=set(genes.Gene),n_annotated=int(genes.n_aging_sets.gt(0).sum()),patterns=[(tuple(r.Pattern.split(';')),r.Genes.split(';')) for r in patterns.itertuples()],totals=dict(zip(totals.AgingSet,totals.Stable_gene_overlap)))
    old.draw_c(dest,data)
    for ext in ['pdf','png']:(dest/f'panels/C_AgingSets_intersections.{ext}').replace(dest/f'panels/Supp_AgingSets_intersections.{ext}')
    print('Top5 categorical supplementary panels and retained AgingSets refreshed from saved tables',flush=True)

if __name__=='__main__':main()
