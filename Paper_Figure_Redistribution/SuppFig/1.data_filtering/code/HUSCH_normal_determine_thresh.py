############################################################# 一、Determine the threshhold
import h5py
import numpy as np
import scanpy as sc
import scipy.sparse as sp_sparse
import os
import pandas as pd
import gzip
import time
import re
from pyensembl import EnsemblRelease
import pwd
import itertools
import glob
import json
#### scanpy parameters
sc.settings.verbosity = 3  # verbosity: errors (0), warnings (1), info (2), hints (3)
sc.logging.print_header()
sc.settings.set_figure_params(dpi=80, facecolor="white")

####### list the TISCH2 dataset with the expression.h5 & meta file
os.chdir('<external-project>/Project/HUSCH_table/HUSCH_data/')
husch_dataset = os.listdir('<external-project>/Project/HUSCH_table/HUSCH_data')
husch_dataset = sorted([item for item in husch_dataset if item.startswith('HU_')])
directory ='<external-project>/Project/HUSCH_table/HUSCH_data/'
Fib_marker_general = sorted(list(set(["COL1A1","COL1A2","COL3A1","COL6A1","IL6","MCAM","MMP2","MYL9", "MYLK","PDGFA"])))
Fib_marker_spec =sorted(list(set(['COL1A1','CFD','CTHRC1','POSTN','FAP','LRRC15','HAND2','SFRP1','IL6','CXCL3','APOD','PI16',
  'GPX1','IGF2','CCL19','SAA1','VWA1','CCL5','CCL4','CILP','THBS4','MYH11','MYLK','GJA4','ACTA2','RGS5'])))  # 'PTPRC'
Fib_marker_yilv = ['IGF2','ENG','FAP','PDGFRA','PECAM1','ITGB1','SPON1','MMP2','MYO1B','ARHGDIB','NDUFA4L2','HIGD1B','COX4I2','RGS5',
    'CNN1','DES','FGFR4','VEGFD','MME','LEFR','PI16','C3','CFD','C7','ADH1B','GREM1','CTHRC1','LRRC15','POSTN','MYH11','ACTA2','PDPN',
    'CXCL14','CXCL12','CCL2','COL12A1','COL11A1','COL10A1','COL8A1','COL5A1','COL4A2','COL4A1','COL3A1','COL1A2','COL1A1'] # ,'CD34'
Fib_marker_union = list(set(Fib_marker_general) | set(Fib_marker_spec) | set(Fib_marker_yilv))
Endo_marker_general =["PECAM1","VWF" ,"CHGB",'CD144','CDH5','KDR','FLK1','CD54','CD105','CD62E','SELE']      # ["PECAM1","VWF" ,"CHGB"]
Endo_marker_spec = ['NR2F2','TCIM','VCAM1','RGCC','APLN','ESM1','BMX','CXCR4','IGKC','SFN','SPARC','PROX1','PDPN','CHGB']  # 'PTPRC','ACTA2','CCL4','GJA4'
Endo_marker_union = list(set(Endo_marker_general).union(set(Endo_marker_spec)))
MoMac_marker_general = ["CD14","CD68" ,"CSF1R","CST3","FABP4","MMP9","S100A9"] #
MoMac_marker_spec = ["FCN1","VCAN","S100A8","S100A9","CD14","FCGR3A","CX3CR1","CD68","MERTK","PPARG","MME","FABP4","MCEMP1","MARCO",
            "MRC1","CD163","CSF1R","GPNMB","APOE","SPP1","SELENOP","TREM2","MSR1","VEGFA","HIF1A","SERPINB9","TNF","CD86","CD40","HLA-DRA","HLA-DQA1","HLA-DPA1",
             "IL1B","CXCL3","CXCL8","CXCL9","CXCL10","CXCL11","CCL18","IDO1","CD274","SIRPA","ENTPD1","VSIR",
            "C1QC","C1QA","C3","CD55","CFP","SLC40A1","IL2RA","CCR2","FOLR2",'CSF3']
MoMac_marker_union = list(set(MoMac_marker_general).union(set(MoMac_marker_spec)))

def find_indices_of_substring(lst, substring):
    indices = []
    for index, element in enumerate(lst):
        if substring in element:
            indices.append(index)
    return indices

mouse_index = find_indices_of_substring(husch_dataset, 'mouse')
def list_files(directory):
    return [os.path.join(dp, f) for dp, dn, fn in os.walk(os.path.expanduser(directory)) for f in fn]

# 筛选出所有.h5文件
def list_h5_files(directory):
    return [f for f in list_files(directory) if f.endswith('_gene_count.h5')]

husch_h5_files = list_h5_files(directory)  ## 只保留 HU_开头的
husch_h5_files = sorted([item for item in husch_h5_files if 'HU_' in item])

################################ 在此之前，先把有Fibroblast, Endothelial, Mono/Macro的dataset给挑出来
celltype_check = set(['Fibroblast','Endothelial','Mono/Macro'])
husch_dataset_use = []
for dataset in husch_dataset:
    print(dataset)
    os.chdir(directory + dataset)
    files = os.listdir(directory+ dataset)
    json_file = [f for f in files if f.endswith(dataset+'_umap.json')]
    with open(json_file[0], 'r') as file:
        meta_tmp = json.load(file)
    meta_df = pd.DataFrame(meta_tmp)
    ct_unique = set(meta_df['Celltype_level3'].unique())
    if celltype_check.issubset(ct_unique):
        husch_dataset_use.append(dataset)

df = pd.DataFrame(husch_dataset_use, columns=['gse'])        
df.to_csv('<external-project>/project/LLM/small_file/husch_dataset_use.tsv',sep='\t',index=False)


######################################## Calculate the accuracy with the increasing thresh 
husch_acc_df_thresh = pd.DataFrame()
husch_dataset_use = pd.read_csv('<external-project>/Project/LLM/small_file/husch_dataset_use.tsv',sep='\t')
husch_dataset_use = sorted(husch_dataset_use['gse'].to_list())  ## 共 55个
x = thresh_value = [i / 10 for i in range(1, 10)]   ### 设定9个thresh hold
for dataset in husch_dataset_use[51:len(husch_dataset_use)]:  ##  [mouse_index]
    print(dataset)
    os.chdir(directory + dataset)
    files = os.listdir(directory+ dataset)
    h5_file = [f for f in files if f.endswith(dataset+'_gene_count.h5')]
    json_file = [f for f in files if f.endswith(dataset+'_umap.json')]
    if(len(h5_file)==1  and len(json_file)==1):
        adata = sc.read_10x_h5(h5_file[0],gex_only=False) 
        with open(json_file[0], 'r') as file:  ## 有风险，可能有2个 _umap.json 结尾的文件,但只有一个是需要的
            meta_tmp = json.load(file)
        meta_df = pd.DataFrame(meta_tmp)
        meta_df.index = meta_df['Cell'].to_list()
        adata.obs = meta_df
        #### 再做scanpy的一般流程
        cells = adata.shape[0]
        if cells <= 5000:
            n_pcs = 15
            resolution = 0.6
        elif cells <= 10000:
            n_pcs = 20
            resolution = 0.8
        elif cells <= 40000:
            n_pcs = 30
            resolution = 1
        elif cells <= 80000:
            n_pcs = 40
            resolution =1
        elif cells <= 150000:
            n_pcs = 50
            resolution = 1
        else:
            n_pcs = 75
            resolution = 1
        adata.var_names_make_unique()   #### gene name unique
        adata.obs_names_make_unique()
        ###### Next do the scanpy pipeline
        sc.pl.highest_expr_genes(adata, n_top=20)
        #### basic filtering, quality control
        sc.pp.filter_cells(adata, min_genes=200)
        sc.pp.filter_genes(adata, min_cells=3)  #### LLM 中是 min_cells是 500, 这步会filter掉  gene
        adata.var["mt"] = adata.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)  ### mito genes
        sc.pp.normalize_total(adata, target_sum=1e4)   ### do normalization
        sc.pp.log1p(adata)
        # sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)  ## 跑完这步会丢失很多gene
        adata.raw = adata
        # adata = adata[:, adata.var.highly_variable]  ## 只挑选 highly_variable也不对,其实跑完sc.pp.highly_variable_genes, adata的维度就变了
        sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
        sc.pp.scale(adata, max_value=10)
        sc.tl.pca(adata, svd_solver="arpack")   ### PCA
        sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs) #### Find neighborhoods
        sc.tl.umap(adata)
        sc.tl.leiden( adata, resolution=resolution,random_state=0,# flavor="igraph",  # 加上这个参数会报错,
            n_iterations=2, directed=False)
        Fib_cellID_GT = (adata.obs['Celltype_level3']=='Fibroblast').to_list() # adata.obs.index[adata.obs['Celltype_level3']=='Fibroblast'].tolist()  ## 改成T & F label
        MoMac_cellID_GT = (adata.obs['Celltype_level3']=='Mono/Macro').to_list() # adata.obs.index[adata.obs['Celltype_level3']=='Mono/Macro'].tolist()
        Endo_cellID_GT =(adata.obs['Celltype_level3']=='Endothelial').to_list()  # adata.obs.index[adata.obs['Celltype_level3']=='Endothelial'].tolist()
        adata_var_index_upper = [x.upper() for x in adata.var.index]
        Fib_general_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_general)
        index_in_df = [adata_var_index_upper.index(x) for x in Fib_general_gene_inter]
        Fib_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Fib_spec_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_spec)
        index_in_df = [adata_var_index_upper.index(x) for x in Fib_spec_gene_inter]
        Fib_spec_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Fib_yilv_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_yilv)
        index_in_df = [adata_var_index_upper.index(x) for x in Fib_yilv_gene_inter]
        Fib_yilv_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Fib_union_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_union)
        index_in_df = [adata_var_index_upper.index(x) for x in Fib_union_gene_inter]
        Fib_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Endo_general_gene_inter = set(adata_var_index_upper).intersection(Endo_marker_general)
        index_in_df = [adata_var_index_upper.index(x) for x in Endo_general_gene_inter]
        Endo_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Endo_spec_gene_inter = set(adata_var_index_upper).intersection(Endo_marker_spec)
        index_in_df = [adata_var_index_upper.index(x) for x in Endo_spec_gene_inter]
        Endo_spec_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Endo_union_gene_inter = set(adata_var_index_upper).intersection(Endo_marker_union)
        index_in_df = [adata_var_index_upper.index(x) for x in Endo_union_gene_inter]
        Endo_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
        MoMac_general_gene_inter = set(adata_var_index_upper).intersection(MoMac_marker_general)
        index_in_df = [adata_var_index_upper.index(x) for x in MoMac_general_gene_inter]
        MoMac_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
        MoMac_spec_gene_inter = set(adata_var_index_upper).intersection(MoMac_marker_spec)
        index_in_df = [adata_var_index_upper.index(x) for x in MoMac_spec_gene_inter]
        MoMac_spec_geneset = adata.var.iloc[index_in_df,].index.to_list()
        MoMac_union_gene_inter = set(adata_var_index_upper).intersection(MoMac_marker_union)
        index_in_df = [adata_var_index_upper.index(x) for x in MoMac_union_gene_inter]
        MoMac_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
        if len(Fib_general_geneset) > 0:
            sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fib_general', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fibro_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(Fib_spec_geneset) > 0:
            sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Fib_spec', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Endo_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(Fib_yilv_geneset) > 0:
            sc.tl.score_genes(adata, Fib_yilv_geneset, score_name='MS_Fib_yilv', use_raw=False)  #
        if len(Fib_union_geneset) > 0:
            sc.tl.score_genes(adata, Fib_union_geneset, score_name='MS_Fib_union', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
        if len(Endo_general_geneset) > 0:
            sc.tl.score_genes(adata, Endo_general_geneset, score_name='MS_Endo_general', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fibro_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(Endo_spec_geneset) > 0:
            sc.tl.score_genes(adata, Endo_spec_geneset, score_name='MS_Endo_spec', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Endo_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(Endo_union_geneset) > 0:
            sc.tl.score_genes(adata, Endo_union_geneset, score_name='MS_Endo_union', use_raw=False)  
        if len(MoMac_general_geneset) > 0:
            sc.tl.score_genes(adata, MoMac_general_geneset, score_name='MS_MoMac_general', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fibro_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(MoMac_spec_geneset) > 0:
            sc.tl.score_genes(adata, MoMac_spec_geneset, score_name='MS_MoMac_spec', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Endo_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(MoMac_union_geneset) > 0:
            sc.tl.score_genes(adata, MoMac_union_geneset, score_name='MS_MoMac_union', use_raw=False)  
        grouped_leiden_all = adata.obs.groupby('leiden')[['MS_Fib_general','MS_Fib_spec','MS_Fib_yilv','MS_Fib_union','MS_Endo_general','MS_Endo_spec','MS_Endo_union','MS_MoMac_general','MS_MoMac_spec','MS_MoMac_union']].describe()  ### adata.obs.groupby(['GSE
        for thresh_tmp in thresh_value:
            index_Fib_general = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_general',  'mean')]>thresh_tmp].to_list()
            index_Fib_spec = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_spec',  'mean')]>thresh_tmp].to_list() #有个问题，这些cluster会被重复利用
            index_Fib_yilv = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_yilv',  'mean')]>thresh_tmp].to_list()
            index_Fib_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_union',  'mean')]>thresh_tmp].to_list()
            index_Endo_general = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Endo_general',  'mean')]>thresh_tmp].to_list()
            index_Endo_spec = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Endo_spec',  'mean')]>thresh_tmp].to_list()
            index_Endo_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Endo_union',  'mean')]>thresh_tmp].to_list()
            index_MoMac_general = grouped_leiden_all.index[grouped_leiden_all[(    'MS_MoMac_general',  'mean')]>thresh_tmp].to_list()
            index_MoMac_spec = grouped_leiden_all.index[grouped_leiden_all[(    'MS_MoMac_spec',  'mean')]>thresh_tmp].to_list()
            index_MoMac_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_MoMac_union',  'mean')]>thresh_tmp].to_list()
            cellid_Fib_general =adata.obs['leiden'].isin(index_Fib_general).to_list() # adata.obs.index[adata.obs['leiden'].isin(index_Fib_general)].tolist()  #直接变成F & T label
            cellid_Fib_spec =adata.obs['leiden'].isin(index_Fib_spec).to_list()  # adata.obs.index[adata.obs['leiden'].isin(index_Fib_spec)].tolist()
            cellid_Fib_yilv =adata.obs['leiden'].isin(index_Fib_yilv).to_list() 
            cellid_Fib_union =adata.obs['leiden'].isin(index_Fib_union).to_list()  # adata.obs.index[adata.obs['leiden'].isin(index_Fib_union)].tolist()
            cellid_Endo_general =adata.obs['leiden'].isin(index_Endo_general).to_list()   # adata.obs.index[adata.obs['leiden'].isin(index_Endo_general)].tolist()
            cellid_Endo_spec =adata.obs['leiden'].isin(index_Endo_spec).to_list()  # adata.obs.index[adata.obs['leiden'].isin(index_Endo_spec)].tolist()
            cellid_Endo_union = adata.obs['leiden'].isin(index_Endo_union).to_list() # adata.obs.index[adata.obs['leiden'].isin(index_Endo_union)].tolist()
            cellid_MoMac_general =adata.obs['leiden'].isin(index_MoMac_general).to_list()  # adata.obs.index[adata.obs['leiden'].isin(index_MoMac_general)].tolist()
            cellid_MoMac_spec =adata.obs['leiden'].isin(index_MoMac_spec).to_list()   #adata.obs.index[adata.obs['leiden'].isin(index_MoMac_spec)].tolist()
            cellid_MoMac_union = adata.obs['leiden'].isin(index_MoMac_union).to_list() 
            from sklearn.metrics import confusion_matrix, accuracy_score, precision_score, recall_score, f1_score
            Ground_truth_labels = [Fib_cellID_GT,Endo_cellID_GT, MoMac_cellID_GT]
            for tru_index in range(len(Ground_truth_labels)):
                print(tru_index)
                true_labels = Ground_truth_labels[tru_index]
                if tru_index ==0:
                    pred_ct = 'Fibroblast'
                    fib_pred_dict = {'Celltype':pred_ct}
                    pred_fib_labels = [cellid_Fib_general,cellid_Fib_spec,cellid_Fib_yilv,cellid_Fib_union]
                    for pred_index in range(len(pred_fib_labels)):
                        predicted_labels = pred_fib_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            fib_pred_dict.setdefault('Marker',[]).append('General')
                        if pred_index ==1:
                            fib_pred_dict.setdefault('Marker',[]).append('Specific')
                        if pred_index ==2:
                            fib_pred_dict.setdefault('Marker',[]).append('Yilv')
                        if pred_index ==3:
                            fib_pred_dict.setdefault('Marker',[]).append('Union')
                        fib_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        fib_pred_dict.setdefault('Precision',[]).append(precision)
                        fib_pred_dict.setdefault('Recall',[]).append(recall)
                        fib_pred_dict.setdefault('F1',[]).append(f1)
                if tru_index ==1:
                    pred_ct = 'Endothelial'
                    endo_pred_dict = {'Celltype':pred_ct}
                    pred_endo_labels = [cellid_Endo_general,cellid_Endo_spec,cellid_Endo_union]
                    for pred_index in range(len(pred_endo_labels)):
                        predicted_labels = pred_endo_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            endo_pred_dict.setdefault('Marker',[]).append('General')
                        if pred_index ==1:
                            endo_pred_dict.setdefault('Marker',[]).append('Specific')
                        if pred_index ==2:
                            endo_pred_dict.setdefault('Marker',[]).append('Union')
                        endo_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        endo_pred_dict.setdefault('Precision',[]).append(precision)
                        endo_pred_dict.setdefault('Recall',[]).append(recall)
                        endo_pred_dict.setdefault('F1',[]).append(f1)
                if tru_index ==2:
                    pred_ct = 'Mono/Macro'
                    momac_pred_dict = {'Celltype':pred_ct}
                    pred_momac_labels = [cellid_MoMac_general,cellid_MoMac_spec,cellid_MoMac_union]
                    for pred_index in range(len(pred_momac_labels)):
                        predicted_labels = pred_momac_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            momac_pred_dict.setdefault('Marker',[]).append('General')
                        if pred_index ==1:
                            momac_pred_dict.setdefault('Marker',[]).append('Specific')
                        if pred_index ==2:
                            momac_pred_dict.setdefault('Marker',[]).append('Union')
                        momac_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        momac_pred_dict.setdefault('Precision',[]).append(precision)
                        momac_pred_dict.setdefault('Recall',[]).append(recall)
                        momac_pred_dict.setdefault('F1',[]).append(f1)
            result = pd.concat([pd.DataFrame(fib_pred_dict),pd.DataFrame(endo_pred_dict),pd.DataFrame(momac_pred_dict)],ignore_index=True)
            result['dataset'] = dataset
            result['thresh'] = thresh_tmp
            husch_acc_df_thresh = pd.concat([husch_acc_df_thresh, result], ignore_index=True)

husch_acc_df_thresh.to_csv('<external-project>/project/LLM/small_file/husch_dataset_thresh_FEM_1.tsv',sep='\t',index=False)
husch_acc_df_thresh.to_csv('<external-project>/project/LLM/small_file/husch_dataset_thresh_FEM_2.tsv',sep='\t',index=False)
husch_acc_df_thresh.to_csv('<external-project>/project/LLM/small_file/husch_dataset_thresh_FEM_3.tsv',sep='\t',index=False)


############### The visulization of different thresh hold
### 1. 分marker, 分dataset(如果是4套数据集就是 2*2的画板), 分别画Accuracy, Precision, Recall, F1
husch_acc_df_thresh_fib = husch_acc_df_thresh[husch_acc_df_thresh['Celltype']=='Fibroblast']   ## 要挑出来,不然就会一个thresh一个颜色多个点
def plot_metrics(df, metric):
    datasets = df['dataset'].unique()
    markers = df['Marker'].unique()
    # 设置子图布局
    n_datasets = len(datasets)
    ncols = 2  ## 一个画板一行展示图的列数
    nrows = (n_datasets + 1) // ncols
    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(15, 5 * nrows))
    axes = axes.flatten()  # 平铺子图数组以便于迭代

    for i, dataset in enumerate(datasets):
        ax = axes[i]
        subset = df[df['dataset'] == dataset] 
        for marker in markers:
            marker_data = subset[subset['Marker'] == marker]
            ax.plot(marker_data['thresh'], marker_data[metric], marker='o', label=marker)
        ax.set_xlabel('Threshold')
        ax.set_ylabel(metric)
        ax.set_title(f'{metric} for {dataset}')
        ax.legend()
        ax.grid(True)
    # 隐藏未使用的子图
    for j in range(i + 1, len(axes)):
        axes[j].axis('off')
    
    plt.tight_layout()
    plt.show()

plot_metrics(husch_acc_df_thresh_fib, 'Accuracy')
plot_metrics(husch_acc_df_thresh_fib, 'Precision')
plot_metrics(husch_acc_df_thresh_fib, 'Recall')
plot_metrics(husch_acc_df_thresh_fib, 'F1')

### 2. 分marker,分celltype, 分dataset(如果是4套数据集就是 2*2的画板), 分别画Accuracy, Precision, Recall, F1
###### 这样的缺点就是legend太多了，如果celltype多起来，就会很繁杂
df = husch_acc_df_thresh
def plot_metrics(df, metric):
    datasets = df['dataset'].unique()
    n_datasets = len(datasets)
    ncols = 2
    nrows = (n_datasets + 1) // ncols
    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(15, 5 * nrows))
    axes = axes.flatten()
    for i, dataset in enumerate(datasets):
        ax = axes[i]
        subset = df[df['dataset'] == dataset]
        for celltype in subset['Celltype'].unique():
            for marker in subset['Marker'].unique():
                marker_data = subset[(subset['Marker'] == marker) & (subset['Celltype'] == celltype)]
                ax.plot(marker_data['thresh'], marker_data[metric], marker='o', label=f'{celltype} - {marker}')        
        ax.set_xlabel('Threshold')
        ax.set_ylabel(metric)
        ax.set_title(f'{metric} for {dataset}')
        ax.legend()
        ax.grid(True)
    for j in range(i + 1, len(axes)):
        axes[j].axis('off')
    plt.tight_layout()
    plt.show()

plot_metrics(df, 'Accuracy')
plot_metrics(df, 'Precision')
plot_metrics(df, 'Recall')
plot_metrics(df, 'F1')

### 3. 分marker, 分celltype, 分dataset(如果是4套数据集就是 2*2的画板), 但legend在一个画板中只展示一次，目前这个方案是最优的
husch_acc_df_thresh_human = husch_acc_df_thresh[~husch_acc_df_thresh['dataset'].str.contains('mouse', na=False)]
husch_acc_df_thresh_human = husch_acc_df_thresh_human.drop_duplicates(keep='first')
husch_acc_df_thresh_human
df= husch_acc_df_thresh_human  ## 因为这里只想展示human的数据
def plot_metrics(df, metric):
    datasets = df['dataset'].unique()
    markers = df['Marker'].unique()
    celltypes = df['Celltype'].unique()
    
    # 设置子图布局
    n_datasets = len(datasets)
    ncols = 4   ### human设置的一行4张图，mouse一行2张图就行
    nrows = (n_datasets + 1) // ncols
    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(15, 5 * nrows))
    axes = axes.flatten()  # 平铺子图数组以便于迭代
    for i, dataset in enumerate(datasets):
        ax = axes[i]
        subset = df[df['dataset'] == dataset]  
        for celltype in celltypes:
            for marker in markers:
                marker_data = subset[(subset['Marker'] == marker) & (subset['Celltype'] == celltype)]
                if not marker_data.empty:
                    ax.plot(marker_data['thresh'], marker_data[metric], marker='o', label=f'{celltype}-{marker}')
        ax.set_xlabel('Threshold')
        ax.set_ylabel(metric)
        ax.set_title(f'{metric} for {dataset}')
        ax.grid(True)
    # 添加图例
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper right', bbox_to_anchor=(1.1, 1)) 
    # 隐藏未使用的子图
    for j in range(i + 1, len(axes)):
        axes[j].axis('off')
    plt.tight_layout()
    plt.show()

# 绘制 Accuracy 图
plot_metrics(df, 'Accuracy')
plot_metrics(df, 'Precision')
plot_metrics(df, 'Recall')
plot_metrics(df, 'F1')


############################################################# 二、Using the 0.3 to process LLM data 
import h5py
import numpy as np
import scanpy as sc
import scipy.sparse as sp_sparse
import os
import pandas as pd
import gzip
import time
import re
import matplotlib.pyplot as plt
from pyensembl import EnsemblRelease
import pwd
import itertools
import glob
import json
import logging
#### scanpy parameters
sc.settings.verbosity = 3  # verbosity: errors (0), warnings (1), info (2), hints (3)
sc.logging.print_header()
sc.settings.set_figure_params(dpi=80, facecolor="white")
plt.rcParams.update({'figure.max_open_warning': 0})
logging.getLogger("matplotlib").setLevel(logging.WARNING)

##### read in the data
llm_gse_gsm_meta = pd.read_csv('<external-project>/Project/Aging/LLM_Aging/small_file/llm_gse_gsm_metaWithAge.tsv',sep='\t')
llm_gse_gsm_meta['h5_path'] = llm_gse_gsm_meta['h5_path'].str.replace('/fs','/mnt/Saturn')
file_paths = llm_gse_gsm_meta['h5_path'].to_list()  # 假设这里有三个文件  
##### list the markers for different 
Fib_marker_general = sorted(list(set(["COL1A1","COL1A2","COL3A1","COL6A1","IL6","MCAM","MMP2","MYL9", "MYLK","PDGFA"])))
Fib_marker_spec =sorted(list(set(['COL1A1','CFD','CTHRC1','POSTN','FAP','LRRC15','HAND2','SFRP1','IL6','CXCL3','APOD','PI16',
  'GPX1','IGF2','CCL19','SAA1','VWA1','CCL5','PTPRC','CCL4','CILP','THBS4','MYH11','MYLK','GJA4','ACTA2','RGS5'])))
Fib_marker_yilv = ['IGF2','ENG','FAP','PDGFRA','PECAM1','ITGB1','SPON1','MMP2','MYO1B','ARHGDIB','NDUFA4L2','HIGD1B','COX4I2','RGS5',
    'CNN1','DES','FGFR4','VEGFD','MME','LEFR','PI16','CD34','C3','CFD','C7','ADH1B','GREM1','CTHRC1','LRRC15','POSTN','MYH11','ACTA2','PDPN',
    'CXCL14','CXCL12','CCL2','COL12A1','COL11A1','COL10A1','COL8A1','COL5A1','COL4A2','COL4A1','COL3A1','COL1A2','COL1A1']
Fib_marker_union = list(set(Fib_marker_general) | set(Fib_marker_spec) | set(Fib_marker_yilv))
Endo_marker_general =["PECAM1","VWF" ,"CHGB",'CD144','CDH5','KDR','FLK1','CD54','CD105','CD62E','SELE']      # ["PECAM1","VWF" ,"CHGB"]
Endo_marker_spec = ['CSF3','NR2F2','TCIM','VCAM1','RGCC','APLN','ESM1','GJA4','BMX','CXCR4','PTPRC','CD3D','IGKC','CCL4','ACTA2','SFN','SPARC','PROX1','PDPN','CHGB']
Endo_heart_soleus_EDL  = ['FABP4','AQP7']
Endo_intestine = ['SCGB3A1','NKX2-3']
Endo_liver = ['OIT3','FABP4']
Endo_spleen = ['STAR']
Endo_brain =['PGLYRP1']
Endo_testis =['LCN2']
Endo_kidney =['IGFBP5']
Endo_lung =['TMEM100']
Endo_marker_union = list(set(Endo_marker_general) | set(Endo_marker_spec) | set(Endo_heart_soleus_EDL) | set(Endo_intestine) | set(Endo_liver) | set(Endo_spleen) | set(Endo_brain) | set(Endo_testis) | set(Endo_kidney) | set(Endo_lung)) #  list(set(Endo_marker_general).union(set(Endo_marker_spec)))
MoMac_marker_general = ["CD14","CD68" ,"CSF1R","CST3","FABP4","MMP9","S100A9"] #
MoMac_marker_spec = ["FCN1","VCAN","S100A8","S100A9","CD14","FCGR3A","CX3CR1","CD68","MERTK","PPARG","MME","FABP4","MCEMP1","MARCO",
            "MRC1","CD163","CSF1R","GPNMB","APOE","SPP1","SELENOP","TREM2","MSR1","VEGFA","HIF1A","SERPINB9","TNF","CD86","CD40","HLA-DRA","HLA-DQA1","HLA-DPA1",
             "IL1B","CXCL3","CXCL8","CXCL9","CXCL10","CXCL11","CCL18","IDO1","CD274","SIRPA","ENTPD1","VSIR",
            "C1QC","C1QA","C3","CD55","CFP","SLC40A1","IL2RA","CCR2","FOLR2"]
MoMac_marker_union = list(set(MoMac_marker_general).union(set(MoMac_marker_spec)))

######### do the scanpy pipeline
for file_path_index in range(167,1000):  #  len(file_paths)
    adata = sc.read_10x_h5(file_paths[file_path_index] ,gex_only=False) 
    adata.obs['GSE'] = llm_gse_gsm_meta.iloc[file_path_index, 6]
    adata.obs['GSM'] = llm_gse_gsm_meta.iloc[file_path_index, 7]
    adata.obs['TissueType'] = llm_gse_gsm_meta.iloc[file_path_index, 8]
    adata.obs['Tissue'] = llm_gse_gsm_meta.iloc[file_path_index, 9]
    adata.obs['Age'] = llm_gse_gsm_meta.iloc[file_path_index, 10]
    adata.obs['AgeGroup'] = llm_gse_gsm_meta.iloc[file_path_index, 11]   
    cells = adata.shape[0]
    if cells <= 5000:
        n_pcs = 15
        resolution = 0.6
    elif cells <= 10000:
        n_pcs = 20
        resolution = 0.8
    elif cells <= 40000:
        n_pcs = 30
        resolution = 1
    elif cells <= 80000:
        n_pcs = 40
        resolution =1
    elif cells <= 150000:
        n_pcs = 50
        resolution = 1
    else:
        n_pcs = 75
        resolution = 1
    adata.var_names_make_unique()   #### gene name unique
    adata.obs_names_make_unique()
    ###### Next do the scanpy pipeline
    sc.pl.highest_expr_genes(adata, n_top=20)
    #### basic filtering, quality control
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)  #### LLM 中是 min_cells是 500, 这步会filter掉  gene
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)  ### mito genes
    sc.pp.normalize_total(adata, target_sum=1e4)   ### do normalization
    sc.pp.log1p(adata)
    # sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)  ## 跑完这步会丢失很多gene
    adata.raw = adata
    # adata = adata[:, adata.var.highly_variable]  ## 只挑选 highly_variable也不对,其实跑完sc.pp.highly_variable_genes, adata的维度就变了
    sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack")   ### PCA
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs) #### Find neighborhoods
    sc.tl.umap(adata)
    sc.tl.leiden( adata, resolution=resolution,random_state=0,# flavor="igraph",  # 加上这个参数会报错,
        n_iterations=2, directed=False)
    adata_var_index_upper = [x.upper() for x in adata.var.index]
    Fib_general_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_general)
    index_in_df = [adata_var_index_upper.index(x) for x in Fib_general_gene_inter]
    Fib_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
    Fib_spec_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_spec)
    index_in_df = [adata_var_index_upper.index(x) for x in Fib_spec_gene_inter]
    Fib_spec_geneset = adata.var.iloc[index_in_df,].index.to_list()
    Fib_yilv_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_yilv)
    index_in_df = [adata_var_index_upper.index(x) for x in Fib_yilv_gene_inter]
    Fib_yilv_geneset = adata.var.iloc[index_in_df,].index.to_list()
    Fib_union_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_union)
    index_in_df = [adata_var_index_upper.index(x) for x in Fib_union_gene_inter]
    Fib_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
    Endo_general_gene_inter = set(adata_var_index_upper).intersection(Endo_marker_general)
    index_in_df = [adata_var_index_upper.index(x) for x in Endo_general_gene_inter]
    Endo_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
    Endo_spec_gene_inter = set(adata_var_index_upper).intersection(Endo_marker_spec)
    index_in_df = [adata_var_index_upper.index(x) for x in Endo_spec_gene_inter]
    Endo_spec_geneset = adata.var.iloc[index_in_df,].index.to_list()
    Endo_union_gene_inter = set(adata_var_index_upper).intersection(Endo_marker_union)
    index_in_df = [adata_var_index_upper.index(x) for x in Endo_union_gene_inter]
    Endo_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
    MoMac_general_gene_inter = set(adata_var_index_upper).intersection(MoMac_marker_general)
    index_in_df = [adata_var_index_upper.index(x) for x in MoMac_general_gene_inter]
    MoMac_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
    MoMac_spec_gene_inter = set(adata_var_index_upper).intersection(MoMac_marker_spec)
    index_in_df = [adata_var_index_upper.index(x) for x in MoMac_spec_gene_inter]
    MoMac_spec_geneset = adata.var.iloc[index_in_df,].index.to_list()
    MoMac_union_gene_inter = set(adata_var_index_upper).intersection(MoMac_marker_union)
    index_in_df = [adata_var_index_upper.index(x) for x in MoMac_union_gene_inter]
    MoMac_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
    if len(Fib_general_geneset) > 0:
        sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fib_general', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
        # sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fibro_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
    if len(Fib_spec_geneset) > 0:
        sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Fib_spec', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
        # sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Endo_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
    if len(Fib_yilv_geneset) > 0:
        sc.tl.score_genes(adata, Fib_yilv_geneset, score_name='MS_Fib_yilv', use_raw=False)  #
    if len(Fib_union_geneset) > 0:
        sc.tl.score_genes(adata, Fib_union_geneset, score_name='MS_Fib_union', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
    if len(Endo_general_geneset) > 0:
        sc.tl.score_genes(adata, Endo_general_geneset, score_name='MS_Endo_general', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
        # sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fibro_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
    if len(Endo_spec_geneset) > 0:
        sc.tl.score_genes(adata, Endo_spec_geneset, score_name='MS_Endo_spec', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
        # sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Endo_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
    if len(Endo_union_geneset) > 0:
        sc.tl.score_genes(adata, Endo_union_geneset, score_name='MS_Endo_union', use_raw=False)  
    if len(MoMac_general_geneset) > 0:
        sc.tl.score_genes(adata, MoMac_general_geneset, score_name='MS_MoMac_general', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
        # sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fibro_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
    if len(MoMac_spec_geneset) > 0:
        sc.tl.score_genes(adata, MoMac_spec_geneset, score_name='MS_MoMac_spec', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
        # sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Endo_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
    if len(MoMac_union_geneset) > 0:
        sc.tl.score_genes(adata, MoMac_union_geneset, score_name='MS_MoMac_union', use_raw=False)  
    ms_columns = [col for col in adata.obs.columns if 'MS_' in col]
    grouped_leiden_all = adata.obs.groupby('leiden')[ms_columns].describe()  ### adata.obs.groupby
    species = file_paths[file_path_index].split('/')[4]
    if species =='mouse':
        thresh_tmp = 0.2
        index_Fib_spec = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_spec',  'mean')]>thresh_tmp].to_list() 
        index_Endo_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Endo_union',  'mean')]>thresh_tmp].to_list()
        index_MoMac_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_MoMac_union',  'mean')]>thresh_tmp].to_list()
        # cellid_Fib_spec =adata.obs['leiden'].isin(index_Fib_spec).to_list()  # adata.obs.i
        # cellid_Endo_union = adata.obs['leiden'].isin(index_Endo_union).to_list() # adata.obs.index[ad
        # cellid_MoMac_union = adata.obs['leiden'].isin(index_MoMac_union).to_list() 
        if len(index_Fib_spec) >0:
            os.chdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/Fibro')
            adata_fib_sub  = adata[adata.obs['leiden'].isin(index_Fib_spec)]
            result_file = os.path.basename(file_paths[file_path_index])
            result_file = result_file.replace('gene_count.h5', 'sc_fibro.h5ad')
            adata_fib_sub.write(result_file)
        if len(index_Endo_union) >0:
            os.chdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/Endo')
            adata_endo_sub  = adata[adata.obs['leiden'].isin(index_Endo_union)]
            result_file = os.path.basename(file_paths[file_path_index])
            result_file = result_file.replace('gene_count.h5', 'sc_endo.h5ad')
            adata_endo_sub.write(result_file)
        if len(index_MoMac_union) >0:
            os.chdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/MoMac')
            adata_momac_sub  = adata[adata.obs['leiden'].isin(index_MoMac_union)]
            result_file = os.path.basename(file_paths[file_path_index])
            result_file = result_file.replace('gene_count.h5', 'sc_momac.h5ad')
            adata_momac_sub.write(result_file)
    if species =='human':
        thresh_tmp = 0.2
        index_Fib_general = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_general',  'mean')]>thresh_tmp].to_list()
        index_Endo_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Endo_union',  'mean')]>thresh_tmp].to_list()
        index_MoMac_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_MoMac_union',  'mean')]>thresh_tmp].to_list()
        # cellid_Fib_general =adata.obs['leiden'].isin(index_Fib_general).to_list() # ad
        # cellid_Endo_union = adata.obs['leiden'].isin(index_Endo_union).to_list() #
        # cellid_MoMac_union = adata.obs['leiden'].isin(index_MoMac_union).to_list()
        if len(index_Fib_general) >0:
            os.chdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/Fibro')
            adata_fib_sub  = adata[adata.obs['leiden'].isin(index_Fib_general)]
            result_file = os.path.basename(file_paths[file_path_index])
            result_file = result_file.replace('gene_count.h5', 'sc_fibro.h5ad')
            adata_fib_sub.write(result_file)
        if len(index_Endo_union) >0:
            os.chdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/Endo')
            adata_endo_sub  = adata[adata.obs['leiden'].isin(index_Endo_union)]
            result_file = os.path.basename(file_paths[file_path_index])
            result_file = result_file.replace('gene_count.h5', 'sc_endo.h5ad')
            adata_endo_sub.write(result_file)
        if len(index_MoMac_union) >0:
            os.chdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/MoMac')
            adata_momac_sub  = adata[adata.obs['leiden'].isin(index_MoMac_union)]
            result_file = os.path.basename(file_paths[file_path_index])
            result_file = result_file.replace('gene_count.h5', 'sc_momac.h5ad')
            adata_momac_sub.write(result_file)
    os.chdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/h5_meta/')   ### This is the Fibro filtering
    result_file = os.path.basename(file_paths[file_path_index])
    result_file = result_file.replace('gene_count.h5', 'meta.tsv')
    adata.obs.to_csv(result_file, sep='\t', index=False) 


############################################################# 三、统计跑好的数据中能用的细胞数这些，是在一个R脚本里的
# R脚本在  http://10.11.41.74:8787 中的 2024.04.17_integration_blood_tisch_husch.R 脚本中

############################################################# 四、统计好后开始挑选跑好的数据做integration，记得要先做一下integration之前的
import pandas as pd
import scanpy as sc
import scipy
import os
from scalex import SCALEX
# cell_number_Endo_df中每一行是一个individual, 所以有unique的 .h5ad或者说 .h5文件路径
cell_number_Endo_df = pd.read_csv('<external-project>/Project/Aging/LLM_Aging/small_file/Endo_spe_cells.tsv',sep='\t')
cell_number_Fibro_df = pd.read_csv('<external-project>/Project/Aging/LLM_Aging/small_file/Fibro_spe_cells.tsv',sep='\t')
cell_number_MoMac_df  = pd.read_csv('<external-project>/Project/Aging/LLM_Aging/small_file/MoMac_spe_cells.tsv',sep='\t')

############################################################# 4.1 Fibroblast & Human
human_fibro = cell_number_Fibro_df[cell_number_Fibro_df['species']=='human'] ## 后面可能需要把cell number < 30的h5去掉
human_fibro  = human_fibro[human_fibro['cell_num']>10000]
human_fibro_files = human_fibro['sample_name'].to_list()
human_fibro_files = list(set(human_fibro_files))
human_fibro_names =  [file.replace('_sc_fibro.h5ad', '') for file in human_fibro_files] 
file_paths_h5_name = [os.path.basename(file).replace('_gene_count.h5','')  for file in file_paths]

os.chdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/Fibro')
adatas_list=[]
index_fibro_files =[]
for i in range(len(human_fibro_files)):   # human_fibro_names也是一样的
    print(i)
    name = human_fibro_names[i]
    # found, index, item_index = find_substring_in_list(name, file_paths)
    index = file_paths_h5_name.index(name)
    index_fibro_files.append(index)
    adata_scale = sc.read_h5ad(human_fibro_files[i])
    barcodes = adata_scale.obs_names.to_list()
    adata_raw = sc.read_10x_h5(file_paths[index],gex_only=False)
    adata_raw_sub = adata_raw[adata_raw.obs_names.isin(barcodes)]
    adata_raw_sub.obs = adata_scale.obs
    adatas_list.append(adata_raw_sub)
adata = sc.concat(adatas_list,join='outer')  ### 变成 inner 会少很多gene   
adata.write('<external-project>/Project/Aging/LLM_Aging/data/dataset_test/Fibro/Fib_3206D_justConcat_outer.h5ad')
adata = sc.concat(adatas_list,join='inner')  
adata.write('<external-project>/Project/Aging/LLM_Aging/data/dataset_test/Fibro/Fib_3206D_justConcat_inner.h5ad')
######## First do the scanpy pipeline
cells = adata.shape[0]
if cells <= 5000:
    n_pcs = 15
    resolution = 0.6
elif cells <= 10000:
    n_pcs = 20
    resolution = 0.8
elif cells <= 40000:
    n_pcs = 30
    resolution = 1
elif cells <= 80000:
    n_pcs = 40
    resolution =1
elif cells <= 150000:
    n_pcs = 50
    resolution = 1
else:
    n_pcs = 75
    resolution = 1
adata.var_names_make_unique()   #### gene name unique
adata.obs_names_make_unique()
###### Next do the scanpy pipeline
sc.pl.highest_expr_genes(adata, n_top=20)
#### basic filtering, quality control
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)  #### LLM 中是 min_cells是 500, 这步会filter掉  gene
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)  ### mito genes
sc.pp.normalize_total(adata, target_sum=1e4)   ### do normalization
sc.pp.log1p(adata)
# sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)  ## 跑完这步会丢失很多gene
adata.raw = adata
# adata = adata[:, adata.var.highly_variable]  ## 只挑选 highly_variable也不对,其实跑完sc.pp.highly_variable_genes, adata的维度就变了
sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, svd_solver="arpack")   ### PCA
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs) #### Find neighborhoods
sc.tl.umap(adata)
sc.tl.leiden( adata, resolution=resolution,random_state=0,# flavor="igraph",  # 加上这个参数会报错,
    n_iterations=2, directed=False)
adata.write('<external-project>/Project/Aging/LLM_Aging/data/dataset_test/Fibro/Fib_human_30cells_origin.h5ad')
######## Second use the SCALEX do the integration
adata_gsm = SCALEX(adata, batch_name ='GSM')  # 不同的 GSM level, 24 个dataset
adata_gsm.write('<external-project>/Project/Aging/LLM_Aging/data/dataset_test/Fibro/integraion/GSM/Fib_human_30cells_GSM_scalex.h5ad')
adata_gse = SCALEX(adata, batch_name ='GSE')  
# adata_gse.write('<PROJECT_PARENT>/data/scalex/fibro/human/GSE/Fib_human_372D_inner_30cells_scalex.h5ad')    ### 存到 Saturn中的
adata_gse.write('<external-project>/Project/Aging/LLM_Aging/data/dataset_test/Fibro/integraion/GSE/Fib_human_30cells_GSE_scalex.h5ad')  ## 存到 Venus中的
adata_tissue = SCALEX(adata, batch_name ='Tissue')   #Tissue level, Fibro的存到Saturn中<PROJECT_PARENT>/data/scalex/fibro/human/Tissue路径下了
adata_tissue.write('<external-project>/Project/Aging/LLM_Aging/data/dataset_test/Fibro/integration/Tissue/Fib_human_30cells_Tissue_scalex.h5ad')

######## Thirs try to use BBKNN do integration
import harmonypy as hm
adata = sc.concat(adatas_list,join='outer')  ### 变成 inner 会少很多gene
######## First do the scanpy pipeline
cells = adata.shape[0]
if cells <= 5000:
    n_pcs = 15
    resolution = 0.6
elif cells <= 10000:
    n_pcs = 20
    resolution = 0.8
elif cells <= 40000:
    n_pcs = 30
    resolution = 1
elif cells <= 80000:
    n_pcs = 40
    resolution =1
elif cells <= 150000:
    n_pcs = 50
    resolution = 1
else:
    n_pcs = 75
    resolution = 1
adata.var_names_make_unique()   #### gene name unique
adata.obs_names_make_unique()
###### Next do the scanpy pipeline
sc.pl.highest_expr_genes(adata, n_top=20)
#### basic filtering, quality control
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)  #### LLM 中是 min_cells是 500, 这步会filter掉  gene
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)  ### mito genes
sc.pp.normalize_total(adata, target_sum=1e4)   ### do normalization
sc.pp.log1p(adata)
# sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)  ## 跑完这步会丢失很多gene
adata.raw = adata
# adata = adata[:, adata.var.highly_variable]  ## 只挑选 highly_variable也不对,其实跑完sc.pp.highly_variable_genes, adata的维度就变了
sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, svd_solver="arpack")   ### PCA
sc.external.pp.bbknn(adata, batch_key="GSM")    ###  GSM 是batch
# sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs) #### Find neighborhoods, 用BBKNN做integration，不需要Find Neighbors
sc.tl.umap(adata)
sc.tl.leiden( adata, resolution=resolution,random_state=0,# flavor="igraph",  # 加上这个参数会报错,
    n_iterations=2, directed=False)
adata.write('<external-project>/Project/Aging/LLM_Aging/data/dataset_test/Fibro/Fib_human_30cells_BBKNN_GSM.h5ad')
# adata.write('<PROJECT_PARENT>/data/scalex/fibro/human/Fib_human_30cells_BBKNN_GSM.h5ad')  ## 这是在Saturn中存的


######## This try to use the scVI to do integration
from scvi.model import SCVI
import scvi
adata = sc.concat(adatas_list,join='outer')  
scvi.data.setup_anndata(adata, batch_key="GSM") 
model = SCVI(adata)
model.train()
adata.obsm['X_scVI'] = model.get_latent_representation()
sc.pp.neighbors(adata, use_rep='X_scVI')
sc.tl.umap(adata)
sc.tl.leiden(adata)




############################################################# 4.2 Endothelial & Human
human_endo = cell_number_Endo_df[cell_number_Endo_df['species']=='human'] ## 后面可能需要把cell number < 30的h5去掉
human_endo = human_endo[human_endo['cell_num']>1000]
human_endo_files = human_endo['sample_name'].to_list()
human_endo_names =  [file.replace('_sc_endo.h5ad', '') for file in human_endo_files] ## 
file_paths_h5_name = [os.path.basename(file).replace('_gene_count.h5','')  for file in file_paths]
os.chdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/Endo')
adatas_list=[]
index_endo_files =[]
for i in range(len(human_endo_files)):   # human_fibro_names也是一样的
    print(i)
    name = human_endo_names[i]
    # found, index, item_index = find_substring_in_list(name, file_paths)
    index = file_paths_h5_name.index(name)
    index_endo_files.append(index)
    adata_scale = sc.read_h5ad(human_endo_files[i])
    barcodes = adata_scale.obs_names.to_list()
    adata_raw = sc.read_10x_h5(file_paths[index],gex_only=False)
    adata_raw_sub = adata_raw[adata_raw.obs_names.isin(barcodes)]
    adata_raw_sub.obs = adata_scale.obs
    adatas_list.append(adata_raw_sub)

adata = sc.concat(adatas_list,join='outer')  ### 变成 inner 会少很多gene
######## First do the scanpy pipeline
cells = adata.shape[0]
if cells <= 5000:
    n_pcs = 15
    resolution = 0.6
elif cells <= 10000:
    n_pcs = 20
    resolution = 0.8
elif cells <= 40000:
    n_pcs = 30
    resolution = 1
elif cells <= 80000:
    n_pcs = 40
    resolution =1
elif cells <= 150000:
    n_pcs = 50
    resolution = 1
else:
    n_pcs = 75
    resolution = 1
adata.var_names_make_unique()   #### gene name unique
adata.obs_names_make_unique()
###### Next do the scanpy pipeline
sc.pl.highest_expr_genes(adata, n_top=20)
#### basic filtering, quality control
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)  #### LLM 中是 min_cells是 500, 这步会filter掉  gene
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)  ### mito genes
sc.pp.normalize_total(adata, target_sum=1e4)   ### do normalization
sc.pp.log1p(adata)
# sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)  ## 跑完这步会丢失很多gene
adata.raw = adata
# adata = adata[:, adata.var.highly_variable]  ## 只挑选 highly_variable也不对,其实跑完sc.pp.highly_variable_genes, adata的维度就变了
sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, svd_solver="arpack")   ### PCA
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs) #### Find neighborhoods  ### 用 scatlasvae中的 X_gex, 跑完model就跑这里，不用跑pca
sc.tl.umap(adata)
sc.tl.leiden( adata, resolution=resolution,random_state=0,# flavor="igraph",  # 加上这个参数会报错,
    n_iterations=2, directed=False)
adata.write('<external-project>/Project/Aging/LLM_Aging/data/dataset_test/Endo/Endo_human_30cells_origin.h5ad')
######## Next do the scalex integration
adata_gsm = SCALEX(adata, batch_name ='GSM')     ### use GSM do integration
adata_gse = SCALEX(adata, batch_name ='GSE')   
adata_tissue = SCALEX(adata, batch_name ='Tissue')   # tissue do integration,直接这样会报错
df = adata.to_df()
# 查看哪个位置是 NaN
nan_positions = df.isna()
# 去掉值全为 NaN 的列
df = df.dropna(axis=1, how='all')
# 将 NaN 替换为 0
df = df.fillna(0.000001)
# 创建新的 AnnData 对象
new_adata = adata.copy()
new_adata.X = df.values




############################################################# 4.3 Mono/Macro & Human
human_momac = cell_number_MoMac_df[cell_number_MoMac_df['species']=='human'] ## 后面可能需要把cell number < 30的h5去掉
human_momac = human_momac[human_momac['cell_num']>1000]    ### 先挑cell_num > 1k的来测试
human_momac_files = human_momac['sample_name'].to_list()
human_momac_names =  [file.replace('_sc_momac.h5ad', '') for file in human_momac_files] ## 
file_paths_h5_name = [os.path.basename(file).replace('_gene_count.h5','')  for file in file_paths]
os.chdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/MoMac')
adatas_list=[]
index_momac_files =[]
for i in range(len(human_momac_files)):   # human_fibro_names也是一样的
    print(i)
    name = human_momac_names[i]
    # found, index, item_index = find_substring_in_list(name, file_paths)
    index = file_paths_h5_name.index(name)
    index_momac_files.append(index)
    adata_scale = sc.read_h5ad(human_momac_files[i])
    barcodes = adata_scale.obs_names.to_list()
    adata_raw = sc.read_10x_h5(file_paths[index],gex_only=False)
    adata_raw.var_names_make_unique()
    adata_raw.obs_names_make_unique()
    adata_raw_sub = adata_raw[adata_raw.obs_names.isin(barcodes)]
    adata_raw_sub.obs = adata_scale.obs
    adatas_list.append(adata_raw_sub)

adata = sc.concat(adatas_list,join='outer')  ### 变成 inner 会少很多gene
######### Momac是存在 Saturn server的
adata.write('<PROJECT_PARENT>/data/scalex/momac/human/Momac_3236D_justConcat_outer.h5ad')
adata_gsm = SCALEX(adata,batch_name="GSM"
,min_features=300,min_cells=3,n_top_features=3000,batch_size=4096,seed=124,
  outdir='<PROJECT_PARENT>/data/scalex/momac/human/integration/GSM/',verbose=False,assess=True,gpu=0) # profile="RNA"

adata = sc.concat(adatas_list,join='inner')  
adata.write('<PROJECT_PARENT>/data/scalex/momac/human/Momac_3236D_justConcat_inner.h5ad')
######## First do the scanpy pipeline
cells = adata.shape[0]
if cells <= 5000:
    n_pcs = 15
    resolution = 0.6
elif cells <= 10000:
    n_pcs = 20
    resolution = 0.8
elif cells <= 40000:
    n_pcs = 30
    resolution = 1
elif cells <= 80000:
    n_pcs = 40
    resolution =1
elif cells <= 150000:
    n_pcs = 50
    resolution = 1
else:
    n_pcs = 75
    resolution = 1
adata.var_names_make_unique()   #### gene name unique
adata.obs_names_make_unique()
###### Next do the scanpy pipeline
sc.pl.highest_expr_genes(adata, n_top=20)
#### basic filtering, quality control
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)  #### LLM 中是 min_cells是 500, 这步会filter掉  gene
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)  ### mito genes
sc.pp.normalize_total(adata, target_sum=1e4)   ### do normalization
sc.pp.log1p(adata)
# sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)  ## 跑完这步会丢失很多gene
adata.raw = adata
# adata = adata[:, adata.var.highly_variable]  ## 只挑选 highly_variable也不对,其实跑完sc.pp.highly_variable_genes, adata的维度就变了
sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, svd_solver="arpack")   ### PCA
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs) #### Find neighborhoods
sc.tl.umap(adata)
sc.tl.leiden( adata, resolution=resolution,random_state=0,# flavor="igraph",  # 加上这个参数会报错,
    n_iterations=2, directed=False)
adata.write('<external-project>/Project/Aging/LLM_Aging/data/dataset_test/MoMac/MoMac_human_30cells_origin.h5ad')  #


############################################################# 五、计算一些指标来评估从不同层面整合如此多adata的效果
############################################################# 5.1 Calculate the Lisi score
# data integration : average silhouette width(ASW), batch ASW, kBET,graph iLISI, iLISI, cLISI
####### 比较下几种不同的integration methods
adata_gsm = sc.read_h5ad('../*.h5ad')   ## 这个是merge好的
meta_gsm = adata_gsm.obs
umap_gse = pd.DataFrame(adata_gsm.obsm['X_scalex_umap'],columns=['umap1_gse','umap2_gse'])
umap_gse.index = meta_gsm.index
df  = pd.concat([meta_gsm, umap_gse], axis =1)
df.to_csv('<external-project>/Project/Aging/LLM_Aging/data/dataset_test/MoMac/integration/GSE/Momac_meta_umap.tsv',sep='\t',index =True)
df.to_csv('<external-project>/Project/Aging/LLM_Aging/data/dataset_test/MoMac/integration/GSE/Momac_meta_umap_noIndex.tsv',sep='\t',index =False)


############################################################# 六、统计每个cell lineage中每套数据中各个lineage细胞数占比
### check which h5 files haven't been generated of the fib/endo/momac
import os
import pandas as pd
fibro_files = os.listdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/Fibro')
endo_files = os.listdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/Endo')
momac_files = os.listdir('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/MoMac')
fibro_file_name = [item.replace('_sc_fibro.h5ad','') for item in fibro_files ]
endo_file_name =[item.replace('_sc_endo.h5ad','') for item in endo_files]
momac_file_name = [item.replace('_sc_momac.h5ad','') for item in momac_files]
generate_file_name = list(set(fibro_file_name) | set(endo_file_name) | set(momac_file_name))
llm_gse_gsm_meta = pd.read_csv('<external-project>/Project/Aging/LLM_Aging/small_file/llm_gse_gsm_metaWithAge.tsv',sep='\t')
llm_gse_gsm_meta['h5_path'] = llm_gse_gsm_meta['h5_path'].str.replace('/fs','/mnt/Saturn')
file_paths= llm_gse_gsm_meta['h5_path'].to_list()
file_path_basename = [os.path.basename(item) for item in file_paths]
file_path_basename = [item.replace('_gene_count.h5','') for item in file_path_basename]
diff_name = list(set(file_path_basename) - set(generate_file_name))
need_process_index = [file_path_basename.index(item) for item in diff_name if item in file_path_basename]
file_path_need_process = [file_paths[i] for i in need_process_index]
file_path_need_process = pd.DataFrame(file_path_need_process, columns=['path'])
file_path_need_process.to_csv('<external-project>/Project/Aging/LLM_Aging/small_file/llm_gse_gsm_residue_h5_filepaths.tsv',sep='\t',index=False)
file_paths = file_path_need_process['path'].to_list()
# 跑不通的file paths: '/mnt/Saturn/DC/human/qc_final/GSE212/GSE212109/GSM6509498_2_gene_count.h5', '/mnt/Saturn/DC/human/qc_final/GSE214/GSE214085/GSM6598837_2_gene_count.h5',

Cell_statistics = pd.DataFrame(columns=['h5_origin','Fib','Endo','MoMac'])  # 
for file_path_index in range(len(file_paths)):
    print(file_path_index)
    h5 = sc.read_10x_h5(file_paths[file_path_index] ,gex_only=False) 
    h5_cells = h5.shape[0]
    h5_file_basename = os.path.basename(file_paths[file_path_index])
    h5_file_basename = h5_file_basename.replace('_gene_count.h5','')
    index_fib = [i for i, x in enumerate(fibro_files) if h5_file_basename in x]
    index_endo = [i for i, x in enumerate(endo_files) if h5_file_basename in x]
    index_momac = [i for i, x in enumerate(momac_files) if h5_file_basename in x]
    if len(index_fib) !=0 :
        adata_fib = sc.read_h5ad('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/Fibro/'+ fibro_files[index_fib[0]])
        fib_cells = adata_fib.shape[0]
    else:
        fib_cells =0
    if len(index_endo) !=0 :
        adata_endo = sc.read_h5ad('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/Endo/'+ endo_files[index_endo[0]])
        endo_cells = adata_endo.shape[0]
    else:
        endo_cells =0
    if len(index_momac) !=0 :
        adata_momac = sc.read_h5ad('<external-project>/Project/Aging/LLM_Aging/data/LLM_age_cluster/adata_h5/MoMac/'+ momac_files[index_momac[0]])
        momac_cells = adata_momac.shape[0]
    else:
        momac_cells = 0
    list_tmp = {'h5_origin':[h5_cells], 'Fib':[fib_cells], 'Endo':[endo_cells], 'MoMac':[momac_cells]}
    df_tmp = pd.DataFrame(list_tmp)
    Cell_statistics = pd.concat([Cell_statistics, df_tmp],ignore_index=True)  # df没有append函数，但有 ._append 函数, Cell_statistics._append(list_tmp,ignore_index=True) 报错

Cell_statistics.to_csv('<external-project>/Project/Aging/LLM_Aging/small_file/Fib_Endo_Momac_statistic_cells_proportion.tsv',sep='\t',index=False)
###### 可视化LLM中这3种 cell type占比的proportion情况
########## 另一种可视化的方法，这个可以，这是大语言模型的数据，再统计下TISCH中这些 celltype的细胞数目分布和proportions
import pandas as pd
import matplotlib.pyplot as plt
df = Cell_statistics
df = pd.read_csv('<external-project>/Project/Aging/LLM_Aging/small_file/Fib_Endo_Momac_statistic_cells_proportion.tsv',sep='\t')
df.loc[len(df)] = df.sum()    ## 同时计算一下每一列的总和
# Calculate proportions
df['Fib_prop'] = df['Fib'] / df['h5_origin']
df['Endo_prop'] = df['Endo'] / df['h5_origin']
df['MoMac_prop'] = df['MoMac'] / df['h5_origin']
# Plot proportions for 10 datasets at a time
for i in range(0, len(df), 40):
    subset = df.iloc[i:i+30]
    fig, ax = plt.subplots(figsize=(18, 6)) 
    bar_width = 0.15
    index = range(len(subset))
    bar1 = plt.bar(index, subset['Fib_prop'], bar_width, label='Fib')
    bar2 = plt.bar([p + bar_width for p in index], subset['Endo_prop'], bar_width, label='Endo')
    bar3 = plt.bar([p + bar_width*2 for p in index], subset['MoMac_prop'], bar_width, label='MoMac')
    plt.xlabel('Dataset')
    plt.ylabel('Proportion')
    plt.title('Proportion of celltype in dataset')
    plt.xticks([p + bar_width for p in index], [str(i) for i in index])
    plt.legend()
    plt.tight_layout()
    plt.show()




################################## 七、Next to visualize the cell proportions(tisch中的)
####### list the TISCH2 dataset with the expression.h5 & meta file
os.chdir('<external-project>/biosoft/django/wyt_test/TISCH1/static/data')
tisch_dataset = os.listdir('<external-project>/biosoft/django/wyt_test/TISCH1/static/data')
tisch_dataset = sorted(tisch_dataset)
directory ='<external-project>/biosoft/django/wyt_test/TISCH1/static/data/'
Fib_marker_general = sorted(list(set(["COL1A1","COL1A2","COL3A1","COL6A1","IL6","MCAM","MMP2","MYL9", "MYLK","PDGFA"])))
Fib_marker_spec =sorted(list(set(['COL1A1','CFD','CTHRC1','POSTN','FAP','LRRC15','HAND2','SFRP1','IL6','CXCL3','APOD','PI16',
  'GPX1','IGF2','CCL19','SAA1','VWA1','CCL5','CCL4','CILP','THBS4','MYH11','MYLK','GJA4','ACTA2','RGS5'])))  # 'PTPRC'
Fib_marker_yilv = ['IGF2','ENG','FAP','PDGFRA','PECAM1','ITGB1','SPON1','MMP2','MYO1B','ARHGDIB','NDUFA4L2','HIGD1B','COX4I2','RGS5',
    'CNN1','DES','FGFR4','VEGFD','MME','LEFR','PI16','C3','CFD','C7','ADH1B','GREM1','CTHRC1','LRRC15','POSTN','MYH11','ACTA2','PDPN',
    'CXCL14','CXCL12','CCL2','COL12A1','COL11A1','COL10A1','COL8A1','COL5A1','COL4A2','COL4A1','COL3A1','COL1A2','COL1A1'] # ,'CD34'
Fib_marker_union = list(set(Fib_marker_general) | set(Fib_marker_spec) | set(Fib_marker_yilv))
Endo_marker_general =["PECAM1","VWF" ,"CHGB",'CD144','CDH5','KDR','FLK1','CD54','CD105','CD62E','SELE']      # ["PECAM1","VWF" ,"CHGB"]
Endo_marker_spec = ['NR2F2','TCIM','VCAM1','RGCC','APLN','ESM1','BMX','CXCR4','IGKC','SFN','SPARC','PROX1','PDPN','CHGB']  # 'PTPRC','ACTA2','CCL4','GJA4'
Endo_marker_union = list(set(Endo_marker_general).union(set(Endo_marker_spec)))
MoMac_marker_general = ["CD14","CD68" ,"CSF1R","CST3","FABP4","MMP9","S100A9"] #
MoMac_marker_spec = ["FCN1","VCAN","S100A8","S100A9","CD14","FCGR3A","CX3CR1","CD68","MERTK","PPARG","MME","FABP4","MCEMP1","MARCO",
            "MRC1","CD163","CSF1R","GPNMB","APOE","SPP1","SELENOP","TREM2","MSR1","VEGFA","HIF1A","SERPINB9","TNF","CD86","CD40","HLA-DRA","HLA-DQA1","HLA-DPA1",
             "IL1B","CXCL3","CXCL8","CXCL9","CXCL10","CXCL11","CCL18","IDO1","CD274","SIRPA","ENTPD1","VSIR",
            "C1QC","C1QA","C3","CD55","CFP","SLC40A1","IL2RA","CCR2","FOLR2",'CSF3']
MoMac_marker_union = list(set(MoMac_marker_general).union(set(MoMac_marker_spec)))


def find_indices_of_substring(lst, substring):
    indices = []
    for index, element in enumerate(lst):
        if substring in element:
            indices.append(index)
    return indices

mouse_index = find_indices_of_substring(tisch_dataset, 'mouse')
tisch_fib_endo_momac_df = pd.DataFrame()
for dataset in tisch_dataset:
    print(dataset)
    os.chdir(directory + dataset)
    files = os.listdir(directory+ dataset)
    json_file = [f for f in files if f.endswith(dataset+'_umap.json')]
    if(len(json_file)==1):
        with open(json_file[0], 'r') as file:  ## 有风险，可能有2个 _umap.json 结尾的文件,但只有一个是需要的
            meta_tmp = json.load(file)
        meta_df = pd.DataFrame(meta_tmp)
        meta_df.index = meta_df['Cell'].to_list()
        cells= meta_df.shape[0]
        Fib_cellID_GT = len(meta_df.index[meta_df['Celltype_level3']=='Fibroblast'].to_list()) # adata.
        Endo_cellID_GT =len(meta_df.index[meta_df['Celltype_level3']=='Endothelial'].to_list()) # adata.
        MoMac_cellID_GT = len(meta_df.index[meta_df['Celltype_level3']=='Mono/Macro'].to_list()) # adata.
        dataset_tmp = pd.DataFrame({'dataset':[dataset],'cells':[cells],'Fib':[Fib_cellID_GT], 'Endo':[Endo_cellID_GT], 'MoMac':[MoMac_cellID_GT]})
        tisch_fib_endo_momac_df = pd.concat([tisch_fib_endo_momac_df, dataset_tmp],ignore_index=True)
tisch_fib_endo_momac_df.to_csv('<external-project>/Project/Aging/LLM_Aging/small_file/tisch_fib_endo_momac_propor.tsv',sep='\t',index= False)    
### Then show the visualzation of tisch datasets
df = tisch_fib_endo_momac_df
for i in range(0, len(df), 40):
    subset = df.iloc[i:i+40]
    fig, ax = plt.subplots(figsize=(18, 6)) 
    bar_width = 0.15
    index = range(len(subset))
    bar1 = plt.bar(index, subset['Fib_prop'], bar_width, label='Fib')
    bar2 = plt.bar([p + bar_width for p in index], subset['Endo_prop'], bar_width, label='Endo')
    bar3 = plt.bar([p + bar_width*2 for p in index], subset['MoMac_prop'], bar_width, label='MoMac')
    plt.xlabel('Dataset')
    plt.ylabel('Proportion')
    plt.title('Proportion of celltype in dataset')
    plt.xticks([p + bar_width for p in index], subset['dataset'], rotation='vertical')
    plt.legend()
    plt.tight_layout()
    plt.show()
  

########################  八、Next visualize the predicted and groundth, TISCH和husch中挑几套数据
######################### 8.1因为TISCH中的都是tumor，所以husch中也选几套数据
import anndata
from rpy2.robjects import r
from rpy2.robjects import pandas2ri
import rpy2.robjects as ro
from rpy2.robjects import pandas2ri
import anndata as ad
import scanpy as sc
husch_dataset = os.listdir('<external-project>/Project/HUSCH_table/download_all')
husch_dataset = ['<external-project>/Project/HUSCH_table/download_all/'+item  for item in husch_dataset]   ## 要fullname
tisch_dataset = os.listdir('<external-project>/biosoft/django/wyt_test/TISCH1/static/data/')
def list_length(lst):
    return len(lst)

# Activate the pandas2ri conversion between R and pandas
pandas2ri.activate()
# Define the R script to read .rds file and convert to pandas DataFrame
r_script = """
library(Seurat)
read_rds_file <- function(file_path) {
  seurat_object <- readRDS(file_path)
  as.data.frame(seurat_object@assays$RNA@data)    ## husch中不加 $RNA, tisch中要加 $RNA
}
"""
ro.r(r_script)

######################### 8.2 上面那个不太合适，因为涉及到R里读rds,展示UMAP,但预测的又要到python里面去，而且这样两个软件跑的UMAP图形不一样，所以在R中弄
########### 脚本位置在  ~/project/LLM/LLM_Aging/code/tisch_husch_cellproportion_determine.R 上  Mercury server上

########################  九、接下来产王老师想要的那个图, 上面是 Recall, 下面是一个UMAP的gold standard的图，再接着一个geneset的score的图  ############
######### 在Venus服务器跑的
husch_acc_df_thresh1 = pd.read_csv('<external-project>/Project/Aging/LLM_Aging/small_file/husch_dataset_thresh_FEM_1.tsv',sep='\t')
husch_acc_df_thresh2 = pd.read_csv('<external-project>/Project/Aging/LLM_Aging/small_file/husch_dataset_thresh_FEM_2.tsv',sep='\t')
husch_acc_df_thresh3 = pd.read_csv('<external-project>/Project/Aging/LLM_Aging/small_file/husch_dataset_thresh_FEM_3.tsv',sep='\t')
husch_acc_df_thresh = pd.concat([husch_acc_df_thresh1, husch_acc_df_thresh2, husch_acc_df_thresh3], ignore_index = True)
summary_recall = (
    husch_acc_df_thresh.groupby(["dataset", "Celltype", "Marker"])["Recall"]
    .describe()  # 对 Recall 进行统计，包括 count, mean, std 等，
    .reset_index()
)

summary_mean = summary_recall[["dataset", "Celltype", "Marker", "75%"]]
summary_mean = summary_mean.rename(columns={"75%": "Recall_75"})
df_new = summary_mean.sort_values(by=["dataset", "Celltype", "Recall_75"], ascending=[False, False, True])
husch_dataset_display = ['HU_0377_Prostate_GSE172316', 'HU_0335_Airway_GSE159929',
       'HU_0332_Skin_GSE159929', 'HU_0331_Large-Intestine_GSE159929', 
       'HU_0330_Muscle_GSE159929', 'HU_0326_Heart_GSE159929',
       'HU_0324_Common-Bile-Duct_GSE159929', 'HU_0321_Bladder_GSE159929',
       'HU_0303_Adipose_GSE153643', 'HU_0280_Skin_GSE138669',
       'HU_0272_Adipose_GSE134355', 'HU_0268_Uterus_GSE111976',
       'HU_0260_Thyroid_GSE134355', 'HU_0247_Stomach_GSE134355',
       'HU_0243_Prostate_GSE134355', 'HU_0240_Placenta_EBI',
       'HU_0239_Placenta_GSE134355', 'HU_0236_Placenta_EBI',
       'HU_0235_Peritoneum_GSE130888', 'HU_0231_Pancreas_GSE134355',
       'HU_0227_Ovary_GSE118127', 'HU_0223_Muscle_GSE134355',
       'HU_0222_Muscle_GSE143704']  # 
husch_acc_df_thresh = husch_acc_df_thresh[husch_acc_df_thresh['dataset'].isin(husch_dataset_display)]



################################ 产王老师想要的那种图，一次性几套dataset，一套数据集同时看Recall, UMAP, Fib/Endo/Momac score的代码   ##########
data_list = []
x = thresh_value = [i / 10 for i in range(1, 10)]   ### 设定9个thresh hold
# husch_acc_df_tmp = pd.DataFrame()
for dataset in husch_dataset_display:  ##  tisch_dataset_use[0:4]
    husch_acc_df_tmp = pd.DataFrame()  
    print(dataset)
    os.chdir(directory + dataset)
    files = os.listdir(directory+ dataset)
    h5_file = [f for f in files if f.endswith(dataset+'_gene_count.h5')]
    json_file = [f for f in files if f.endswith(dataset+'_umap.json')]
    if(len(h5_file)==1  and len(json_file)==1):
        adata = sc.read_10x_h5(h5_file[0],gex_only=False) 
        with open(json_file[0], 'r') as file:  ## 有风险，可能有2个 _umap.json 结尾的文件,但只有一个是需要的
            meta_tmp = json.load(file)
        meta_df = pd.DataFrame(meta_tmp)
        meta_df.index = meta_df['Cell'].to_list()
        adata.obs = meta_df
        #### 再做scanpy的一般流程
        cells = adata.shape[0]
        if cells <= 5000:
            n_pcs = 15
            resolution = 0.6
        elif cells <= 10000:
            n_pcs = 20
            resolution = 0.8
        elif cells <= 40000:
            n_pcs = 30
            resolution = 1
        elif cells <= 80000:
            n_pcs = 40
            resolution =1
        elif cells <= 150000:
            n_pcs = 50
            resolution = 1
        else:
            n_pcs = 75
            resolution = 1
        adata.var_names_make_unique()   #### gene name unique
        adata.obs_names_make_unique()
        ###### Next do the scanpy pipeline
        sc.pl.highest_expr_genes(adata, n_top=20)
        #### basic filtering, quality control
        sc.pp.filter_cells(adata, min_genes=200)
        sc.pp.filter_genes(adata, min_cells=3)  #### LLM 中是 min_cells是 500, 这步会filter掉  gene
        adata.var["mt"] = adata.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)  ### mito genes
        sc.pp.normalize_total(adata, target_sum=1e4)   ### do normalization
        sc.pp.log1p(adata)
        # sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)  ## 跑完这步会丢失很多gene
        adata.raw = adata
        # adata = adata[:, adata.var.highly_variable]  ## 只挑选 highly_variable也不对,其实跑完sc.pp.highly_variable_genes, adata的维度就变了
        sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
        sc.pp.scale(adata, max_value=10)
        sc.tl.pca(adata, svd_solver="arpack")   ### PCA
        sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs) #### Find neighborhoods
        sc.tl.umap(adata)
        sc.tl.leiden( adata, resolution=resolution,random_state=0,# flavor="igraph",  # 加上这个参数会报错,
            n_iterations=2, directed=False)
        Fib_cellID_GT = (adata.obs['Celltype_level3']=='Fibroblast').to_list() # adata.obs.index[adata.obs['Celltype_level3']=='Fibroblast'].tolist()  ## 改成T & F label
        MoMac_cellID_GT = (adata.obs['Celltype_level3']=='Mono/Macro').to_list() # adata.obs.index[adata.obs['Celltype_level3']=='Mono/Macro'].tolist()
        Endo_cellID_GT =(adata.obs['Celltype_level3']=='Endothelial').to_list()  # adata.obs.index[adata.obs['Celltype_level3']=='Endothelial'].tolist()
        adata_var_index_upper = [x.upper() for x in adata.var.index]
        Fib_general_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_general)
        index_in_df = [adata_var_index_upper.index(x) for x in Fib_general_gene_inter]
        Fib_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Fib_spec_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_spec)
        index_in_df = [adata_var_index_upper.index(x) for x in Fib_spec_gene_inter]
        Fib_spec_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Fib_yilv_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_yilv)
        index_in_df = [adata_var_index_upper.index(x) for x in Fib_yilv_gene_inter]
        Fib_yilv_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Fib_union_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_union)
        index_in_df = [adata_var_index_upper.index(x) for x in Fib_union_gene_inter]
        Fib_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Endo_general_gene_inter = set(adata_var_index_upper).intersection(Endo_marker_general)
        index_in_df = [adata_var_index_upper.index(x) for x in Endo_general_gene_inter]
        Endo_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Endo_spec_gene_inter = set(adata_var_index_upper).intersection(Endo_marker_spec)
        index_in_df = [adata_var_index_upper.index(x) for x in Endo_spec_gene_inter]
        Endo_spec_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Endo_union_gene_inter = set(adata_var_index_upper).intersection(Endo_marker_union)
        index_in_df = [adata_var_index_upper.index(x) for x in Endo_union_gene_inter]
        Endo_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
        MoMac_general_gene_inter = set(adata_var_index_upper).intersection(MoMac_marker_general)
        index_in_df = [adata_var_index_upper.index(x) for x in MoMac_general_gene_inter]
        MoMac_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
        MoMac_spec_gene_inter = set(adata_var_index_upper).intersection(MoMac_marker_spec)
        index_in_df = [adata_var_index_upper.index(x) for x in MoMac_spec_gene_inter]
        MoMac_spec_geneset = adata.var.iloc[index_in_df,].index.to_list()
        MoMac_union_gene_inter = set(adata_var_index_upper).intersection(MoMac_marker_union)
        index_in_df = [adata_var_index_upper.index(x) for x in MoMac_union_gene_inter]
        MoMac_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
        if len(Fib_general_geneset) > 0:
            sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fib_general', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fibro_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(Fib_spec_geneset) > 0:
            sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Fib_spec', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Endo_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(Fib_yilv_geneset) > 0:
            sc.tl.score_genes(adata, Fib_yilv_geneset, score_name='MS_Fib_yilv', use_raw=False)  #
        if len(Fib_union_geneset) > 0:
            sc.tl.score_genes(adata, Fib_union_geneset, score_name='MS_Fib_union', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
        if len(Endo_general_geneset) > 0:
            sc.tl.score_genes(adata, Endo_general_geneset, score_name='MS_Endo_general', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fibro_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(Endo_spec_geneset) > 0:
            sc.tl.score_genes(adata, Endo_spec_geneset, score_name='MS_Endo_spec', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Endo_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(Endo_union_geneset) > 0:
            sc.tl.score_genes(adata, Endo_union_geneset, score_name='MS_Endo_union', use_raw=False)  
        if len(MoMac_general_geneset) > 0:
            sc.tl.score_genes(adata, MoMac_general_geneset, score_name='MS_MoMac_general', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fibro_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(MoMac_spec_geneset) > 0:
            sc.tl.score_genes(adata, MoMac_spec_geneset, score_name='MS_MoMac_spec', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_spec_geneset, score_name='MS_Endo_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(MoMac_union_geneset) > 0:
            sc.tl.score_genes(adata, MoMac_union_geneset, score_name='MS_MoMac_union', use_raw=False)  
        grouped_leiden_all = adata.obs.groupby('leiden')[['MS_Fib_general','MS_Fib_spec','MS_Fib_yilv','MS_Fib_union','MS_Endo_general','MS_Endo_spec','MS_Endo_union','MS_MoMac_general','MS_MoMac_spec','MS_MoMac_union']].describe()  ### adata.obs.groupby(['GSE
        for thresh_tmp in thresh_value:
            index_Fib_general = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_general',  'mean')]>thresh_tmp].to_list()
            index_Fib_spec = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_spec',  'mean')]>thresh_tmp].to_list() #有个问题，这些cluster会被重复利用
            index_Fib_yilv = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_yilv',  'mean')]>thresh_tmp].to_list()
            index_Fib_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_union',  'mean')]>thresh_tmp].to_list()
            index_Endo_general = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Endo_general',  'mean')]>thresh_tmp].to_list()
            index_Endo_spec = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Endo_spec',  'mean')]>thresh_tmp].to_list()
            index_Endo_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Endo_union',  'mean')]>thresh_tmp].to_list()
            index_MoMac_general = grouped_leiden_all.index[grouped_leiden_all[(    'MS_MoMac_general',  'mean')]>thresh_tmp].to_list()
            index_MoMac_spec = grouped_leiden_all.index[grouped_leiden_all[(    'MS_MoMac_spec',  'mean')]>thresh_tmp].to_list()
            index_MoMac_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_MoMac_union',  'mean')]>thresh_tmp].to_list()
            cellid_Fib_general =adata.obs['leiden'].isin(index_Fib_general).to_list() # adata.obs.index[adata.obs['leiden'].isin(index_Fib_general)].tolist()  #直接变成F & T label
            cellid_Fib_spec =adata.obs['leiden'].isin(index_Fib_spec).to_list()  # adata.obs.index[adata.obs['leiden'].isin(index_Fib_spec)].tolist()
            cellid_Fib_yilv =adata.obs['leiden'].isin(index_Fib_yilv).to_list() 
            cellid_Fib_union =adata.obs['leiden'].isin(index_Fib_union).to_list()  # adata.obs.index[adata.obs['leiden'].isin(index_Fib_union)].tolist()
            cellid_Endo_general =adata.obs['leiden'].isin(index_Endo_general).to_list()   # adata.obs.index[adata.obs['leiden'].isin(index_Endo_general)].tolist()
            cellid_Endo_spec =adata.obs['leiden'].isin(index_Endo_spec).to_list()  # adata.obs.index[adata.obs['leiden'].isin(index_Endo_spec)].tolist()
            cellid_Endo_union = adata.obs['leiden'].isin(index_Endo_union).to_list() # adata.obs.index[adata.obs['leiden'].isin(index_Endo_union)].tolist()
            cellid_MoMac_general =adata.obs['leiden'].isin(index_MoMac_general).to_list()  # adata.obs.index[adata.obs['leiden'].isin(index_MoMac_general)].tolist()
            cellid_MoMac_spec =adata.obs['leiden'].isin(index_MoMac_spec).to_list()   #adata.obs.index[adata.obs['leiden'].isin(index_MoMac_spec)].tolist()
            cellid_MoMac_union = adata.obs['leiden'].isin(index_MoMac_union).to_list() 
            from sklearn.metrics import confusion_matrix, accuracy_score, precision_score, recall_score, f1_score
            Ground_truth_labels = [Fib_cellID_GT,Endo_cellID_GT, MoMac_cellID_GT]
            for tru_index in range(len(Ground_truth_labels)):
                print(tru_index)
                true_labels = Ground_truth_labels[tru_index]
                if tru_index ==0:
                    pred_ct = 'Fibroblast'
                    fib_pred_dict = {'Celltype':pred_ct}
                    pred_fib_labels = [cellid_Fib_general,cellid_Fib_spec,cellid_Fib_yilv,cellid_Fib_union]
                    for pred_index in range(len(pred_fib_labels)):
                        predicted_labels = pred_fib_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            fib_pred_dict.setdefault('Marker',[]).append('General')
                        if pred_index ==1:
                            fib_pred_dict.setdefault('Marker',[]).append('TISCH')
                        if pred_index ==2:
                            fib_pred_dict.setdefault('Marker',[]).append('Yan')
                        if pred_index ==3:
                            fib_pred_dict.setdefault('Marker',[]).append('Union')
                        fib_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        fib_pred_dict.setdefault('Precision',[]).append(precision)
                        fib_pred_dict.setdefault('Recall',[]).append(recall)
                        fib_pred_dict.setdefault('F1',[]).append(f1)
                if tru_index ==1:
                    pred_ct = 'Endothelial'
                    endo_pred_dict = {'Celltype':pred_ct}
                    pred_endo_labels = [cellid_Endo_general,cellid_Endo_spec,cellid_Endo_union]
                    for pred_index in range(len(pred_endo_labels)):
                        predicted_labels = pred_endo_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            endo_pred_dict.setdefault('Marker',[]).append('General')
                        if pred_index ==1:
                            endo_pred_dict.setdefault('Marker',[]).append('TISCH')
                        if pred_index ==2:
                            endo_pred_dict.setdefault('Marker',[]).append('Union')
                        endo_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        endo_pred_dict.setdefault('Precision',[]).append(precision)
                        endo_pred_dict.setdefault('Recall',[]).append(recall)
                        endo_pred_dict.setdefault('F1',[]).append(f1)
                if tru_index ==2:
                    pred_ct = 'Mono/Macro'
                    momac_pred_dict = {'Celltype':pred_ct}
                    pred_momac_labels = [cellid_MoMac_general,cellid_MoMac_spec,cellid_MoMac_union]
                    for pred_index in range(len(pred_momac_labels)):
                        predicted_labels = pred_momac_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            momac_pred_dict.setdefault('Marker',[]).append('General')
                        if pred_index ==1:
                            momac_pred_dict.setdefault('Marker',[]).append('TISCH')
                        if pred_index ==2:
                            momac_pred_dict.setdefault('Marker',[]).append('Union')
                        momac_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        momac_pred_dict.setdefault('Precision',[]).append(precision)
                        momac_pred_dict.setdefault('Recall',[]).append(recall)
                        momac_pred_dict.setdefault('F1',[]).append(f1)
            result = pd.concat([pd.DataFrame(fib_pred_dict),pd.DataFrame(endo_pred_dict),pd.DataFrame(momac_pred_dict)],ignore_index=True)
            result['dataset'] = dataset
            result['thresh'] = thresh_tmp
            husch_acc_df_tmp = pd.concat([husch_acc_df_tmp, result], ignore_index=True)
            if thresh_tmp == 0.2:
                adata.obs['Fib_pred'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(index_Fib_union),'Fib_pred' ] = 'Fibroblast' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Endo_pred'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(index_Endo_union),'Endo_pred' ] = 'Endothelial' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Momac_pred'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(index_MoMac_union),'Momac_pred' ] = 'Mono/Macro' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                #### proportion统计的时候还涉及到一个取哪个 thresh_hold来做
                if 'Celltype_level3' in adata.obs.columns:
                    proportion_list = [ adata.obs['Celltype_level3'].str.contains('Fibroblast').sum()/adata.obs.shape[0],adata.obs['Fib_pred'].str.contains('Fibroblast').sum()/adata.obs.shape[0],
                       adata.obs['Celltype_level3'].str.contains('Endothelial').sum()/adata.obs.shape[0] , adata.obs['Endo_pred'].str.contains('Endothelial').sum()/adata.obs.shape[0], 
                       adata.obs['Celltype_level3'].str.contains('Mono/Macro').sum()/adata.obs.shape[0], adata.obs['Momac_pred'].str.contains('Mono/Macro').sum()/adata.obs.shape[0]]
                    proportion_list = [round(num, 2) for num in proportion_list]
                    proportion_data =  {
        'celltype': ['Fibroblast', 'Fibroblast', 'Endothelial', 'Endothelial', 'Mono/Macro', 'Mono/Macro'],
        'type': ['curated', 'predict', 'curated', 'predict', 'curated', 'predict'],
        'proportion': proportion_list}
                    proportion_ct = pd.DataFrame(proportion_data)
                else:
                    proportion_list = [ adata.obs['Celltype_curated'].str.contains('Fibroblast').sum()/adata.obs.shape[0],adata.obs['Fib_pred'].str.contains('Fibroblast').sum()/adata.obs.shape[0],
                       adata.obs['Celltype_curated'].str.contains('Endothelial').sum()/adata.obs.shape[0] , adata.obs['Endo_pred'].str.contains('Endothelial').sum()/adata.obs.shape[0], 
                       adata.obs['Celltype_curated'].str.contains('Mono/Macro').sum()/adata.obs.shape[0], adata.obs['Momac_pred'].str.contains('Mono/Macro').sum()/adata.obs.shape[0]]
                    proportion_list = [round(num, 2) for num in proportion_list]
                    proportion_data =  {
        'celltype': ['Fibroblasts', 'Fibroblasts', 'Endothelial', 'Endothelial', 'Mono/Macro', 'Mono/Macro'],
        'type': ['curated', 'predict', 'curated', 'predict', 'curated', 'predict'],
        'proportion': proportion_list }
                    proportion_ct = pd.DataFrame(proportion_data) 
        data_list_tmp = {'recall_df':husch_acc_df_tmp , 'adata':adata, 'proportion':proportion_ct}
        data_list.append(data_list_tmp)
            



################################## 产完之后下面这个是画图的function，分开不同的 cell lineage 来画
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
###### 对于celltype的画板,需要先统计所有celltype
############ 读取HUSCH的数据
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
###### 对于celltype的画板,需要先统计所有celltype
import pickle
pickle_file = '<external-project>/project/LLM/LLM_Aging/small_file/husch_32dataset_marker_deg_aveExp.pkl'    ## 后面只需要换数据就好
with open(pickle_file, 'rb') as file:
    data_list = pickle.load(file)

ct_unique_all = []
for i in range(len(data_list)):
    adata_tmp = data_list[i]['adata']
    ct_unique = sorted(list(adata_tmp.obs['Celltype_level3'].unique()))
    ct_unique_all = ct_unique_all + ct_unique

ct_unique_all = sorted(list(set(ct_unique_all)))
DefaulfColorPalette = [
    "#E58606", "#5D69B1", "#52BCA3", "#99C945", "#CC61B0", "#24796C",
    "#DAA51B", "#2F8AC4", "#764E9F", "#ED645A", "#A5AA99", "#BCBD22",
    "#B279A2", "#EECA3B", "#17BECF", "#FF9DA6", "#778AAE", "#1B9E77",
    "#A6761D", "#526A83", "#B82E2E", "#80B1D3", "#68855C", "#D95F02",
    "#BEBADA", "#AF6458", "#D9AF6B", "#9C9C5E", "#625377", "#8C785D",
    "#88CCEE", "#E73F74", "#FFFFB3", "#CCEBC5", "#332288", "#A65628"
]  ## 之前TISCH画UMAP图的默认🎨，好看的
import matplotlib.pyplot as plt
import colorsys
def generate_100_colors():
    num_colors = 100
    colors = []
    for i in range(num_colors):
        # 使用 HSL 色彩空间均匀分布颜色
        hue = i / num_colors  # 色相 (0-1)，通过步长确保均匀
        saturation = 0.65     # 饱和度，固定值
        lightness = 0.55      # 亮度，固定值
        rgb = colorsys.hls_to_rgb(hue, lightness, saturation)  # 转换为 RGB
        # 转换为十六进制颜色格式
        hex_color = '#%02X%02X%02X' % (int(rgb[0] * 255), int(rgb[1] * 255), int(rgb[2] * 255))
        colors.append(hex_color)
    return colors

# 生成颜色列表
color_list = generate_100_colors()  # 需要多少种颜色就产生多少种颜色
color_list.remove('#4147D6')  ## 先删除掉 3种颜色，后面复制给3个lineage
color_list.remove('#D64141')
color_list.remove('#A7D641')
Palette_dict = {k: v for k, v in zip(ct_unique_all, color_list)}

# adata_list_new =[data_list[i] for i in [7,8,9,11,12,13]]  #  data_list[1:7]   ### 0:4  4:8  8:12  12:16   16:20   

# 假设 data_list 是包含 4 个单细胞数据集的信息，形式如下：
# 每个数据集是一个字典，包含 'recall_df' (DataFrame) 和 'adata' (AnnData)

adata_list_new = data_list[0:4]   ### 0:4  4:8  8:12  12:16   16:20   
# 创建一个 3 行 4 列的画布
fig, axes = plt.subplots(3, 4, figsize=(24, 14))

# 遍历每个数据集
for col, data in enumerate(adata_list_new):
    # 第一行：画 Recall 折线图
    recall_df = data['recall_df'][data['recall_df']['Celltype']=='Fibroblast']
    # print(recall_df)
    ax = axes[0, col]
    # for column in recall_df.columns[1:]:
    for marker in recall_df['Marker'].unique():
        marker_data = recall_df[recall_df['Marker'] == marker]
        ax.plot(marker_data['thresh'], marker_data['Recall'], label=marker, marker='o')
        # ax.plot(recall_df['thresh'], recall_df['Recall'], label='Marker', marker='o')
        ax.set_ylim(0,1.1)
        ax.set_title(f"Recall of "+ list(recall_df['dataset'].unique())[0])
        ax.set_xlabel("Threshold")
        ax.set_ylabel("Recall")
        ax.legend()

    # 第二行：UMAP (cell types)
    adata = data['adata']
    sc.pl.umap(adata, color="Celltype_level3", ax=axes[1, col],palette = DefaulfColorPalette, show=False)
    axes[1, col].set_title(f"Celltype of "+ list(recall_df['dataset'].unique())[0])

    # 第三行：UMAP (source)
    sc.pl.umap(adata, color="MS_Fib_union", ax=axes[2, col], show=False)
    axes[2, col].set_title(f"Fib score of "+list(recall_df['dataset'].unique())[0])
    
    # 第四行，预测的celltype 
    # adata.obs['Fib_pred'] = 'None'
    # adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'] ='Fibroblast'
    # sc.pl.umap(adata, color="Fib_pred", ax=axes[3, col], show=False)
    # axes[2, col].set_title(f"Fib predict of "+list(recall_df['dataset'].unique())[0])
    
# 调整布局
plt.tight_layout()
plt.savefig('<PROJECT_PARENT>/small_file/husch_fibroblast_0.2_union.pdf',format='pdf', bbox_inches='tight')
plt.show()



######################################### 这个是用husch_dataset_display根据marker & deg然后通过logFC的不同值来得到的结果   ##### 
data_list = []
x = thresh_value = [i / 10 for i in range(5, 31,5)]   ### 设定9个thresh hold
# husch_acc_df_tmp = pd.DataFrame()


Fib_deg_df = pd.read_csv('/mnt/Saturn/home/wangyuting/Project/LLM/LLM_Aging/data/scalex/fibro/human/TISCH_HUSCH_Fib_degs_rank.tsv',sep='\t')
Fib_marker_deg = Fib_deg_df['names'].to_list()[0:10]
Endo_deg_df = pd.read_csv('/mnt/Saturn/home/wangyuting/Project/LLM/LLM_Aging/data/scalex/endo/human/TISCH_HUSCH_Endo_degs_rank.tsv',sep='\t')
Endo_marker_deg = Endo_deg_df['names'].to_list()[0:10]
MoMac_deg_df = pd.read_csv('/mnt/Saturn/home/wangyuting/Project/LLM/LLM_Aging/data/scalex/momac/human/TISCH_HUSCH_Momac_degs_rank.tsv',sep='\t')
MoMac_marker_deg = MoMac_deg_df['names'].to_list()[0:10]

for dataset in husch_dataset_display[13:len(husch_dataset_display)]: 
    husch_acc_df_tmp = pd.DataFrame()  
    print(dataset)
    os.chdir(directory + dataset)
    files = os.listdir(directory+ dataset)
    h5_file = [f for f in files if f.endswith(dataset+'_gene_count.h5')]
    json_file = [f for f in files if f.endswith(dataset+'_umap.json')]
    if(len(h5_file)==1  and len(json_file)==1):
        adata = sc.read_10x_h5(h5_file[0],gex_only=False) 
        with open(json_file[0], 'r') as file:  ## 有风险，可能有2个 _umap.json 结尾的文件,但只有一个是需要的
            meta_tmp = json.load(file)
        meta_df = pd.DataFrame(meta_tmp)
        meta_df.index = meta_df['Cell'].to_list()
        adata.obs = meta_df
        #### 再做scanpy的一般流程
        cells = adata.shape[0]
        if cells <= 5000:
            n_pcs = 15
            resolution = 0.6
        elif cells <= 10000:
            n_pcs = 20
            resolution = 0.8
        elif cells <= 40000:
            n_pcs = 30
            resolution = 1
        elif cells <= 80000:
            n_pcs = 40
            resolution =1
        elif cells <= 150000:
            n_pcs = 50
            resolution = 1
        else:
            n_pcs = 75
            resolution = 1
        adata.var_names_make_unique()   #### gene name unique
        adata.obs_names_make_unique()
        ###### Next do the scanpy pipeline
        sc.pl.highest_expr_genes(adata, n_top=20)
        #### basic filtering, quality control
        sc.pp.filter_cells(adata, min_genes=200)
        sc.pp.filter_genes(adata, min_cells=3)  #### LLM 中是 min_cells是 500, 这步会filter掉  gene
        adata.var["mt"] = adata.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)  ### mito genes
        sc.pp.normalize_total(adata, target_sum=1e4)   ### do normalization
        sc.pp.log1p(adata)
        # sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)  ## 跑完这步会丢失很多gene
        adata.raw = adata
        # adata = adata[:, adata.var.highly_variable]  ## 只挑选 highly_variable也不对,其实跑完sc.pp.highly_variable_genes, adata的维度就变了
        sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
        sc.pp.scale(adata, max_value=10)
        sc.tl.pca(adata, svd_solver="arpack")   ### PCA
        sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs) #### Find neighborhoods
        sc.tl.umap(adata)
        sc.tl.leiden( adata, resolution=resolution,random_state=0,n_iterations=2, directed=False)
        sc.tl.rank_genes_groups(adata, groupby='leiden', method='wilcoxon')
        groups = adata.obs['leiden'].cat.categories
        df = sc.get.rank_genes_groups_df(adata, group=groups)
        df_fib_marker = df[df['names'].isin(Fib_marker_union)]
        df_fib_deg = df[df['names'].isin(Fib_marker_deg)]
        df_endo_marker = df[df['names'].isin(Endo_marker_union)]
        df_endo_deg = df[df['names'].isin(Endo_marker_deg)]
        df_momac_marker = df[df['names'].isin(MoMac_marker_union)]
        df_momac_deg = df[df['names'].isin(MoMac_marker_deg)]
        for thresh in thresh_value:
            Fib_marker = df_fib_marker.groupby(['group'])['logfoldchanges'] \
                                    .agg(['sum', 'mean']) \
                                    .reset_index()
            Fib_marker = Fib_marker.rename(columns={'sum': 'logFC_sum', 
                                            'mean': 'logFC_mean'})
            Fib_marker_leiden = list(Fib_marker[Fib_marker['logFC_mean']>thresh]['group'].unique())
            Fib_deg = df_fib_deg.groupby(['group'])['logfoldchanges'] \
                                    .agg(['sum', 'mean']) \
                                    .reset_index()
            Fib_deg = Fib_deg.rename(columns={'sum': 'logFC_sum', 
                                            'mean': 'logFC_mean'})
            Fib_deg_leiden = list(Fib_deg[Fib_deg['logFC_mean']>thresh]['group'].unique())
            Endo_marker = df_endo_marker.groupby(['group'])['logfoldchanges'] \
                                    .agg(['sum', 'mean']) \
                                    .reset_index()
            Endo_marker = Endo_marker.rename(columns={'sum': 'logFC_sum', 
                                            'mean': 'logFC_mean'})
            Endo_marker_leiden = list(Endo_marker[Endo_marker['logFC_mean']>thresh]['group'].unique())
            Endo_deg = df_endo_deg.groupby(['group'])['logfoldchanges'] \
                                    .agg(['sum', 'mean']) \
                                    .reset_index()
            Endo_deg = Endo_deg.rename(columns={'sum': 'logFC_sum', 
                                            'mean': 'logFC_mean'})
            Endo_deg_leiden = list(Endo_deg[Endo_deg['logFC_mean']>thresh]['group'].unique())
            Momac_marker = df_momac_marker.groupby(['group'])['logfoldchanges'] \
                                    .agg(['sum', 'mean']) \
                                    .reset_index()
            Momac_marker = Momac_marker.rename(columns={'sum': 'logFC_sum', 
                                            'mean': 'logFC_mean'})
            Momac_marker_leiden = list(Momac_marker[Momac_marker['logFC_mean']>thresh]['group'].unique())
            Momac_deg = df_momac_deg.groupby(['group'])['logfoldchanges'] \
                                    .agg(['sum', 'mean']) \
                                    .reset_index()
            Momac_deg = Momac_deg.rename(columns={'sum': 'logFC_sum', 
                                            'mean': 'logFC_mean'})
            Momac_deg_leiden = list(Momac_deg[Momac_deg['logFC_mean']>thresh]['group'].unique())
            Fib_pred_marker =(adata.obs['leiden'].isin(Fib_marker_leiden)).to_list()  #  adata[adata.obs['leiden'].isin(Fib_marker_leiden)].obs.index.to_list()  
            Fib_pred_deg = (adata.obs['leiden'].isin(Fib_deg_leiden)).to_list()   
            Endo_pred_marker = (adata.obs['leiden'].isin(Endo_marker_leiden)).to_list() 
            Endo_pred_deg = (adata.obs['leiden'].isin(Endo_deg_leiden)).to_list() 
            Momac_pred_marker = (adata.obs['leiden'].isin(Momac_marker_leiden)).to_list() 
            Momac_pred_deg = (adata.obs['leiden'].isin(Momac_deg_leiden)).to_list()  
            #  adata[adata.obs['leiden'].isin(Fib_marker_leiden)].obs.index.to_list()  #### 挑选leiden对应的CellID
            Fib_cellID_GT =(adata.obs['Celltype_level3']=='Fibroblast').to_list()  # adata[adata.obs['Celltype_curated']=='Fibroblasts'].obs.index.to_list()  ## 这样是返回 cellID,不对，应该返回逻辑值
            MoMac_cellID_GT = (adata.obs['Celltype_level3']=='Mono/Macro').to_list() 
            Endo_cellID_GT =(adata.obs['Celltype_level3']=='Endothelial').to_list() 
            from sklearn.metrics import confusion_matrix, accuracy_score, precision_score, recall_score, f1_score
            Ground_truth_labels = [Fib_cellID_GT,Endo_cellID_GT, MoMac_cellID_GT]
            for tru_index in range(len(Ground_truth_labels)):
                print(tru_index)
                true_labels = Ground_truth_labels[tru_index]
                if tru_index ==0:
                    pred_ct = 'Fibroblast'
                    fib_pred_dict = {'Celltype':pred_ct}
                    pred_fib_labels = [Fib_pred_marker,Fib_pred_deg]
                    for pred_index in range(len(pred_fib_labels)):
                        predicted_labels = pred_fib_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            fib_pred_dict.setdefault('Marker',[]).append('Marker')
                        if pred_index ==1:
                            fib_pred_dict.setdefault('Marker',[]).append('DEG')
                        fib_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        fib_pred_dict.setdefault('Precision',[]).append(precision)
                        fib_pred_dict.setdefault('Recall',[]).append(recall)
                        fib_pred_dict.setdefault('F1',[]).append(f1)
                if tru_index ==1:
                    pred_ct = 'Endothelial'
                    endo_pred_dict = {'Celltype':pred_ct}
                    pred_endo_labels = [Endo_pred_marker, Endo_pred_deg]
                    for pred_index in range(len(pred_endo_labels)):
                        predicted_labels = pred_endo_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            endo_pred_dict.setdefault('Marker',[]).append('Marker')
                        if pred_index ==1:
                            endo_pred_dict.setdefault('Marker',[]).append('DEG')
                        endo_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        endo_pred_dict.setdefault('Precision',[]).append(precision)
                        endo_pred_dict.setdefault('Recall',[]).append(recall)
                        endo_pred_dict.setdefault('F1',[]).append(f1)
                if tru_index ==2:
                    pred_ct = 'Mono/Macro'
                    momac_pred_dict = {'Celltype':pred_ct}
                    pred_momac_labels = [Momac_pred_marker,Momac_pred_deg]
                    for pred_index in range(len(pred_momac_labels)):
                        predicted_labels = pred_momac_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            momac_pred_dict.setdefault('Marker',[]).append('Marker')
                        if pred_index ==1:
                            momac_pred_dict.setdefault('Marker',[]).append('DEG')
                        momac_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        momac_pred_dict.setdefault('Precision',[]).append(precision)
                        momac_pred_dict.setdefault('Recall',[]).append(recall)
                        momac_pred_dict.setdefault('F1',[]).append(f1)
            result = pd.concat([pd.DataFrame(fib_pred_dict),pd.DataFrame(endo_pred_dict),pd.DataFrame(momac_pred_dict)],ignore_index=True)
            result['dataset'] = dataset
            result['thresh'] = thresh
            husch_acc_df_tmp = pd.concat([husch_acc_df_tmp, result], ignore_index=True)
            if thresh  == 1:
                adata.obs['Fib_marker'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(Fib_marker_leiden),'Fib_marker' ] = 'Fibroblast' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Fib_deg'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(Fib_deg_leiden),'Fib_deg' ] = 'Fibroblast' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Endo_marker'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(Endo_marker_leiden),'Endo_marker' ] = 'Endothelial' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Endo_deg'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(Endo_deg_leiden),'Endo_deg' ] = 'Endothelial' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Momac_marker'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(Momac_marker_leiden),'Momac_marker' ] = 'Mono/Macro' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Momac_deg'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(Momac_deg_leiden),'Momac_deg' ] = 'Mono/Macro' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                #### proportion统计的时候还涉及到一个取哪个 thresh_hold来做
                if 'Celltype_level3' in adata.obs.columns:
                    proportion_list = [ adata.obs['Celltype_level3'].str.contains('Fibroblast').sum()/adata.obs.shape[0],adata.obs['Fib_marker'].str.contains('Fibroblast').sum()/adata.obs.shape[0],
                                       adata.obs['Fib_deg'].str.contains('Fibroblast').sum()/adata.obs.shape[0],
                       adata.obs['Celltype_level3'].str.contains('Endothelial').sum()/adata.obs.shape[0] , adata.obs['Endo_marker'].str.contains('Endothelial').sum()/adata.obs.shape[0], 
                                        adata.obs['Endo_deg'].str.contains('Endothelial').sum()/adata.obs.shape[0],
                       adata.obs['Celltype_level3'].str.contains('Mono/Macro').sum()/adata.obs.shape[0], adata.obs['Momac_marker'].str.contains('Mono/Macro').sum()/adata.obs.shape[0],
                                      adata.obs['Momac_deg'].str.contains('Mono/Macro').sum()/adata.obs.shape[0] ]
                    proportion_list = [round(num, 2) for num in proportion_list]
                    proportion_data =  {
        'celltype': ['Fibroblast', 'Fibroblast','Fibroblast', 'Endothelial', 'Endothelial', 'Endothelial', 'Mono/Macro','Mono/Macro', 'Mono/Macro'],
        'type': ['curated', 'marker','deg', 'curated',  'marker','deg', 'curated', 'marker','deg'],
        'proportion': proportion_list}
                    proportion_ct = pd.DataFrame(proportion_data)
                else:
                    proportion_list = [ adata.obs['Celltype_curated'].str.contains('Fibroblasts').sum()/adata.obs.shape[0],adata.obs['Fib_marker'].str.contains('Fibroblast').sum()/adata.obs.shape[0],
                                       adata.obs['Fib_deg'].str.contains('Fibroblast').sum()/adata.obs.shape[0],
                       adata.obs['Celltype_curated'].str.contains('Endothelial').sum()/adata.obs.shape[0] , adata.obs['Endo_marker'].str.contains('Endothelial').sum()/adata.obs.shape[0], 
                                        adata.obs['Endo_deg'].str.contains('Endothelial').sum()/adata.obs.shape[0],
                       adata.obs['Celltype_curated'].str.contains('Mono/Macro').sum()/adata.obs.shape[0], adata.obs['Momac_marker'].str.contains('Mono/Macro').sum()/adata.obs.shape[0],
                                      adata.obs['Momac_deg'].str.contains('Mono/Macro').sum()/adata.obs.shape[0] ]
                    proportion_list = [round(num, 2) for num in proportion_list]
                    proportion_data =  {
        'celltype': ['Fibroblast', 'Fibroblast','Fibroblast', 'Endothelial', 'Endothelial', 'Endothelial', 'Mono/Macro','Mono/Macro', 'Mono/Macro'],
        'type': ['curated', 'marker','deg', 'curated',  'marker','deg', 'curated', 'marker','deg'],
        'proportion': proportion_list}
                    proportion_ct = pd.DataFrame(proportion_data)
        data_list_tmp = {'recall_df':husch_acc_df_tmp ,  'adata':adata,'proportion':proportion_ct}  # 
        data_list.append(data_list_tmp)
            
import pickle
pickle_file = '<PROJECT_PARENT>/small_file/husch_23dataset_marker_deg_logFC.pkl'
with open(pickle_file, 'wb') as file:
    pickle.dump(data_list, file)


##################### 下面是用husch_dataset_display的数据集用marker & deg通过 average expression的不同thresh来看accuracy这些  
data_list = []
x = thresh_value = [i / 10 for i in range(1, 10)]   ### 设定9个thresh hold
# husch_acc_df_tmp = pd.DataFrame()
for dataset in husch_dataset_display:  ##  tisch_dataset_use[0:4]
    husch_acc_df_tmp = pd.DataFrame()  
    print(dataset)
    os.chdir(directory + dataset)
    files = os.listdir(directory+ dataset)
    h5_file = [f for f in files if f.endswith(dataset+'_gene_count.h5')]
    json_file = [f for f in files if f.endswith(dataset+'_umap.json')]
    if(len(h5_file)==1  and len(json_file)==1):
        adata = sc.read_10x_h5(h5_file[0],gex_only=False) 
        with open(json_file[0], 'r') as file:  ## 有风险，可能有2个 _umap.json 结尾的文件,但只有一个是需要的
            meta_tmp = json.load(file)
        meta_df = pd.DataFrame(meta_tmp)
        meta_df.index = meta_df['Cell'].to_list()
        adata.obs = meta_df
        #### 再做scanpy的一般流程
        cells = adata.shape[0]
        if cells <= 5000:
            n_pcs = 15
            resolution = 0.6
        elif cells <= 10000:
            n_pcs = 20
            resolution = 0.8
        elif cells <= 40000:
            n_pcs = 30
            resolution = 1
        elif cells <= 80000:
            n_pcs = 40
            resolution =1
        elif cells <= 150000:
            n_pcs = 50
            resolution = 1
        else:
            n_pcs = 75
            resolution = 1
        adata.var_names_make_unique()   #### gene name unique
        adata.obs_names_make_unique()
        ###### Next do the scanpy pipeline
        sc.pl.highest_expr_genes(adata, n_top=20)
        #### basic filtering, quality control
        sc.pp.filter_cells(adata, min_genes=200)
        sc.pp.filter_genes(adata, min_cells=3)  #### LLM 中是 min_cells是 500, 这步会filter掉  gene
        adata.var["mt"] = adata.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)  ### mito genes
        sc.pp.normalize_total(adata, target_sum=1e4)   ### do normalization
        sc.pp.log1p(adata)
        # sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)  ## 跑完这步会丢失很多gene
        adata.raw = adata
        # adata = adata[:, adata.var.highly_variable]  ## 只挑选 highly_variable也不对,其实跑完sc.pp.highly_variable_genes, adata的维度就变了
        sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
        sc.pp.scale(adata, max_value=10)
        sc.tl.pca(adata, svd_solver="arpack")   ### PCA
        sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs) #### Find neighborhoods
        sc.tl.umap(adata)
        sc.tl.leiden( adata, resolution=resolution,random_state=0,# flavor="igraph",  # 加上这个参数会报错,
            n_iterations=2, directed=False)
        Fib_cellID_GT = (adata.obs['Celltype_level3']=='Fibroblast').to_list() # adata.obs.index[adata.obs['Celltype_level3']=='Fibroblast'].tolist()  ## 改成T & F label
        MoMac_cellID_GT = (adata.obs['Celltype_level3']=='Mono/Macro').to_list() # adata.obs.index[adata.obs['Celltype_level3']=='Mono/Macro'].tolist()
        Endo_cellID_GT =(adata.obs['Celltype_level3']=='Endothelial').to_list()  # adata.obs.index[adata.obs['Celltype_level3']=='Endothelial'].tolist()
        adata_var_index_upper = [x.upper() for x in adata.var.index]
        Fib_general_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_deg)
        index_in_df = [adata_var_index_upper.index(x) for x in Fib_general_gene_inter]
        Fib_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Fib_union_gene_inter = set(adata_var_index_upper).intersection(Fib_marker_union)
        index_in_df = [adata_var_index_upper.index(x) for x in Fib_union_gene_inter]
        Fib_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Endo_general_gene_inter = set(adata_var_index_upper).intersection(Endo_marker_deg)
        index_in_df = [adata_var_index_upper.index(x) for x in Endo_general_gene_inter]
        Endo_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
        Endo_union_gene_inter = set(adata_var_index_upper).intersection(Endo_marker_union)
        index_in_df = [adata_var_index_upper.index(x) for x in Endo_union_gene_inter]
        Endo_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
        MoMac_general_gene_inter = set(adata_var_index_upper).intersection(MoMac_marker_deg)
        index_in_df = [adata_var_index_upper.index(x) for x in MoMac_general_gene_inter]
        MoMac_general_geneset = adata.var.iloc[index_in_df,].index.to_list()
        MoMac_union_gene_inter = set(adata_var_index_upper).intersection(MoMac_marker_union)
        index_in_df = [adata_var_index_upper.index(x) for x in MoMac_union_gene_inter]
        MoMac_union_geneset = adata.var.iloc[index_in_df,].index.to_list()
        if len(Fib_general_geneset) > 0:
            sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fib_deg', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
            # sc.tl.score_genes(adata, Fib_general_geneset, score_name='MS_Fibro_raw', use_raw=True)  ## 转成大小写会有unique的基因的情况
        if len(Fib_union_geneset) > 0:
            sc.tl.score_genes(adata, Fib_union_geneset, score_name='MS_Fib_union', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
        if len(Endo_general_geneset) > 0:
            sc.tl.score_genes(adata, Endo_general_geneset, score_name='MS_Endo_deg', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
        if len(Endo_union_geneset) > 0:
            sc.tl.score_genes(adata, Endo_union_geneset, score_name='MS_Endo_union', use_raw=False)  
        if len(MoMac_general_geneset) > 0:
            sc.tl.score_genes(adata, MoMac_general_geneset, score_name='MS_MoMac_deg', use_raw=False)  ### 没有这个函数  sc.tl.score_geneset
        if len(MoMac_union_geneset) > 0:
            sc.tl.score_genes(adata, MoMac_union_geneset, score_name='MS_MoMac_union', use_raw=False)  
        grouped_leiden_all = adata.obs.groupby('leiden')[['MS_Fib_deg','MS_Fib_union','MS_Endo_deg','MS_Endo_union','MS_MoMac_deg','MS_MoMac_union']].describe()  ### adata.obs.groupby(['GSE
        for thresh_tmp in thresh_value:
            index_Fib_general = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_deg',  'mean')]>thresh_tmp].to_list()
            index_Fib_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Fib_union',  'mean')]>thresh_tmp].to_list()
            index_Endo_general = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Endo_deg',  'mean')]>thresh_tmp].to_list()
            index_Endo_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_Endo_union',  'mean')]>thresh_tmp].to_list()
            index_MoMac_general = grouped_leiden_all.index[grouped_leiden_all[(    'MS_MoMac_deg',  'mean')]>thresh_tmp].to_list()
            index_MoMac_union = grouped_leiden_all.index[grouped_leiden_all[(    'MS_MoMac_union',  'mean')]>thresh_tmp].to_list()
            cellid_Fib_general =adata.obs['leiden'].isin(index_Fib_general).to_list() # adata.obs.index[adata.obs['leiden'].isin(index_Fib_general)].tolist()  #直接变成F & T label
            cellid_Fib_union =adata.obs['leiden'].isin(index_Fib_union).to_list()  # adata.obs.index[adata.obs['leiden'].isin(index_Fib_union)].tolist()
            cellid_Endo_general =adata.obs['leiden'].isin(index_Endo_general).to_list()   # adata.obs.index[adata.obs['leiden'].isin(index_Endo_general)].tolist()
            cellid_Endo_union = adata.obs['leiden'].isin(index_Endo_union).to_list() # adata.obs.index[adata.obs['leiden'].isin(index_Endo_union)].tolist()
            cellid_MoMac_general =adata.obs['leiden'].isin(index_MoMac_general).to_list()  # adata.obs.index[adata.obs['leiden'].isin(index_MoMac_general)].tolist()
            cellid_MoMac_union = adata.obs['leiden'].isin(index_MoMac_union).to_list() 
            from sklearn.metrics import confusion_matrix, accuracy_score, precision_score, recall_score, f1_score
            Ground_truth_labels = [Fib_cellID_GT,Endo_cellID_GT, MoMac_cellID_GT]
            for tru_index in range(len(Ground_truth_labels)):
                print(tru_index)
                true_labels = Ground_truth_labels[tru_index]
                if tru_index ==0:
                    pred_ct = 'Fibroblast'
                    fib_pred_dict = {'Celltype':pred_ct}
                    pred_fib_labels = [cellid_Fib_general,cellid_Fib_union]
                    for pred_index in range(len(pred_fib_labels)):
                        predicted_labels = pred_fib_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            fib_pred_dict.setdefault('Marker',[]).append('DEG')
                        if pred_index ==1:
                            fib_pred_dict.setdefault('Marker',[]).append('Marker')
                        fib_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        fib_pred_dict.setdefault('Precision',[]).append(precision)
                        fib_pred_dict.setdefault('Recall',[]).append(recall)
                        fib_pred_dict.setdefault('F1',[]).append(f1)
                if tru_index ==1:
                    pred_ct = 'Endothelial'
                    endo_pred_dict = {'Celltype':pred_ct}
                    pred_endo_labels = [cellid_Endo_general,cellid_Endo_union]
                    for pred_index in range(len(pred_endo_labels)):
                        predicted_labels = pred_endo_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            endo_pred_dict.setdefault('Marker',[]).append('DEG')
                        if pred_index ==1:
                            endo_pred_dict.setdefault('Marker',[]).append('Marker')
                        endo_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        endo_pred_dict.setdefault('Precision',[]).append(precision)
                        endo_pred_dict.setdefault('Recall',[]).append(recall)
                        endo_pred_dict.setdefault('F1',[]).append(f1)
                if tru_index ==2:
                    pred_ct = 'Mono/Macro'
                    momac_pred_dict = {'Celltype':pred_ct}
                    pred_momac_labels = [cellid_MoMac_general, cellid_MoMac_union]
                    for pred_index in range(len(pred_momac_labels)):
                        predicted_labels = pred_momac_labels[pred_index]
                        cm = confusion_matrix(true_labels,predicted_labels , labels=[True,False])
                        accuracy = accuracy_score(true_labels, predicted_labels)
                        precision = precision_score(true_labels, predicted_labels,pos_label=True ) 
                        recall = recall_score(true_labels, predicted_labels, pos_label=True)
                        f1 = f1_score(true_labels, predicted_labels, pos_label=True)
                        if pred_index ==0:
                            momac_pred_dict.setdefault('Marker',[]).append('DEG')
                        if pred_index ==1:
                            momac_pred_dict.setdefault('Marker',[]).append('Marker')
                        momac_pred_dict.setdefault('Accuracy',[]).append(accuracy)
                        momac_pred_dict.setdefault('Precision',[]).append(precision)
                        momac_pred_dict.setdefault('Recall',[]).append(recall)
                        momac_pred_dict.setdefault('F1',[]).append(f1)
            result = pd.concat([pd.DataFrame(fib_pred_dict),pd.DataFrame(endo_pred_dict),pd.DataFrame(momac_pred_dict)],ignore_index=True)
            result['dataset'] = dataset
            result['thresh'] = thresh_tmp
            husch_acc_df_tmp = pd.concat([husch_acc_df_tmp, result], ignore_index=True)
            if thresh_tmp == 0.2:
                adata.obs['Fib_marker'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(index_Fib_union),'Fib_marker' ] = 'Fibroblast' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Fib_deg'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(index_Fib_general),'Fib_deg' ] = 'Fibroblast' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Endo_marker'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(index_Endo_union),'Endo_marker' ] = 'Endothelial' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Endo_deg'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(index_Endo_general),'Endo_deg' ] = 'Endothelial' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Momac_marker'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(index_MoMac_union),'Momac_marker' ] = 'Mono/Macro' ## adata.obs[adata.obs['leiden'].isin(index_Fib_general)]['Fib_pred'].str.replace('None', 'Fibroblast')
                adata.obs['Momac_deg'] = 'None'
                adata.obs.loc[adata.obs['leiden'].isin(index_MoMac_general),'Momac_deg' ] = 'Mono/Macro' 
                if 'Celltype_level3' in adata.obs.columns:
                    proportion_list = [ adata.obs['Celltype_level3'].str.contains('Fibroblast').sum()/adata.obs.shape[0],adata.obs['Fib_marker'].str.contains('Fibroblast').sum()/adata.obs.shape[0],
                                       adata.obs['Fib_deg'].str.contains('Fibroblast').sum()/adata.obs.shape[0],
                       adata.obs['Celltype_level3'].str.contains('Endothelial').sum()/adata.obs.shape[0] , adata.obs['Endo_marker'].str.contains('Endothelial').sum()/adata.obs.shape[0], 
                                        adata.obs['Endo_deg'].str.contains('Endothelial').sum()/adata.obs.shape[0],
                       adata.obs['Celltype_level3'].str.contains('Mono/Macro').sum()/adata.obs.shape[0], adata.obs['Momac_marker'].str.contains('Mono/Macro').sum()/adata.obs.shape[0],
                                      adata.obs['Momac_deg'].str.contains('Mono/Macro').sum()/adata.obs.shape[0] ]
                    proportion_list = [round(num, 2) for num in proportion_list]
                    proportion_data =  {
        'celltype': ['Fibroblast', 'Fibroblast','Fibroblast', 'Endothelial', 'Endothelial', 'Endothelial', 'Mono/Macro','Mono/Macro', 'Mono/Macro'],
        'type': ['curated', 'marker','deg', 'curated',  'marker','deg', 'curated', 'marker','deg'],
        'proportion': proportion_list}
                    proportion_ct = pd.DataFrame(proportion_data)
                else:
                    proportion_list = [ adata.obs['Celltype_curated'].str.contains('Fibroblasts').sum()/adata.obs.shape[0],adata.obs['Fib_marker'].str.contains('Fibroblast').sum()/adata.obs.shape[0],
                                       adata.obs['Fib_deg'].str.contains('Fibroblast').sum()/adata.obs.shape[0],
                       adata.obs['Celltype_curated'].str.contains('Endothelial').sum()/adata.obs.shape[0] , adata.obs['Endo_marker'].str.contains('Endothelial').sum()/adata.obs.shape[0], 
                                        adata.obs['Endo_deg'].str.contains('Endothelial').sum()/adata.obs.shape[0],
                       adata.obs['Celltype_curated'].str.contains('Mono/Macro').sum()/adata.obs.shape[0], adata.obs['Momac_marker'].str.contains('Mono/Macro').sum()/adata.obs.shape[0],
                                      adata.obs['Momac_deg'].str.contains('Mono/Macro').sum()/adata.obs.shape[0] ]
                    proportion_list = [round(num, 2) for num in proportion_list]
                    proportion_data =  {
        'celltype': ['Fibroblast', 'Fibroblast','Fibroblast', 'Endothelial', 'Endothelial', 'Endothelial', 'Mono/Macro','Mono/Macro', 'Mono/Macro'],
        'type': ['curated', 'marker','deg', 'curated',  'marker','deg', 'curated', 'marker','deg'],
        'proportion': proportion_list}
                    proportion_ct = pd.DataFrame(proportion_data)
        data_list_tmp = {'recall_df':husch_acc_df_tmp , 'adata':adata, 'proportion':proportion_ct}
        data_list.append(data_list_tmp)


import pickle
pickle_file = '<PROJECT_PARENT>/small_file/husch_23dataset_marker_deg_aveExp.pkl'
with open(pickle_file, 'wb') as file:
    pickle.dump(data_list, file)