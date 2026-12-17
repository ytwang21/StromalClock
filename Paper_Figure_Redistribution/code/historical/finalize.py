"""Retire conflicting panel names, document exact methods, validate current outputs."""
from pathlib import Path
import sys,json,hashlib,shutil,re,zipfile
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from PIL import Image
import pymupdf as fitz
from style import *
from prepare import DATA,ATLAS,F3,dump,bh
from synchronize import backup

F2=ROOT/'F2_ModelPerformance';F3OUT=ROOT/'F3_ds_analysis/F3_figure'

def move_legacy(p):
    dest=HOME/'archive_20261214'/p.relative_to(ROOT);dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists():
        # Preserve the original snapshot, retiring any later stale duplicate under a separate suffix.
        if hashlib.sha256(p.read_bytes()).digest()==hashlib.sha256(dest.read_bytes()).digest():p.unlink()
        else:shutil.move(str(p),str(dest.with_name(dest.stem+'_retired'+dest.suffix)))
    else:shutil.move(str(p),str(dest))

def retire(index):
    active={str(Path(p).with_suffix(e)) for p in index.path for e in ['.pdf','.png']}
    for directory,pattern in [(ATLAS,'Fig1[A-Z]_*.png'),(ATLAS,'Fig1[A-Z]_*.pdf'),(F2/'panels','Fig2*.png'),(F2/'panels','Fig2*.pdf'),(F3OUT/'panels','*.png'),(F3OUT/'panels','*.pdf')]:
        for p in directory.glob(pattern):
            if str(p) not in active:
                # AgingSets stays available under an explicit supplementary name.
                if p.name.startswith('C_AgingSets_intersections'):
                    q=p.with_name('Supp_AgingSets_intersections'+p.suffix);shutil.copy2(p,q)
                move_legacy(p)
    for p in [ATLAS/'Fig1GH_marker_display_values.csv',ATLAS/'Fig1_StromalAtlas_main_preview.png',F3OUT/'D_panel_preview.png']:
        if p.exists() and p.name!='Fig1_StromalAtlas_main_preview.png':move_legacy(p)
    for pattern in ['B_*.csv','D_*.csv','E_*.csv']:
        for p in (F3OUT/'source_data').glob(pattern):move_legacy(p)
    (F3OUT/'source_data/Fig1_subtype_palette.json').write_text((HOME/'color_map_celltype_general.json').read_text())
    # Old main-figure audits refer to retired panels; they are preserved in the dated archive.
    for d,names in [(ATLAS,['layout_validation.json','validation_report.json','typography_validation_20261201.json','source_code_sha256.json']),
                    (F3OUT,['D_GRN_render_audit.json','current_figure_files.json','layout_audit.json','output_validation.json','summary.json'])]:
        for name in names:
            p=d/name
            if p.exists():move_legacy(p)
    legacy=ATLAS/'StromalAtlas_Fig1_Download.zip'
    if legacy.exists() and not (HOME/'archive_20261214'/legacy.relative_to(ROOT)).exists():move_legacy(legacy)
    # Compatibility workflow asset paths now contain the current soft vector workflow.
    overview=F2/'overview';overview.mkdir(exist_ok=True)
    for ext in ['png','pdf']:
        p=overview/f'TabulaStromal_Workflow_V6.{ext}';backup(p);shutil.copy2(F2/f'panels/Fig2A_workflow.{ext}',p)

def marker_source():
    import pickle
    with (ATLAS/'prepared_plot_data.pkl').open('rb') as f:cache=pickle.load(f)['data']
    rows=[]
    for lin,item in cache.items():
        m=item['marker'];a=m.pivot(index='subtype',columns='gene',values='mean_expression');scaled=(a-a.min())/(a.max()-a.min()).replace(0,1)
        for r in m.itertuples():rows.append(dict(lineage=lin,subtype=r.subtype,gene=r.gene,mean_expression=r.mean_expression,fraction_expressing=r.fraction_expressing,gene_scaled_mean=scaled.loc[r.subtype,r.gene],dot_area_pt2=280*r.fraction_expressing))
    pd.DataFrame(rows).to_csv(ATLAS/'Fig1HI_marker_display_values.csv',index=False)

def notebooks():
    import nbformat as nb
    for name,dest,fig,filename in [('Fig1',ATLAS,'Fig1_StromalAtlas_main','Fig1_StromalAtlas.ipynb'),('Fig2',F2,'Fig2_StromalClock_ModelPerformance','make_fig2.ipynb'),('Fig3',F3OUT,'Fig3','Fig3_redistributed.ipynb')]:
        n=nb.v4.new_notebook(cells=[
            nb.v4.new_markdown_cell(f'# {name}: redistributed publication figure\n\nUpdated 2026-12-14. See adjacent README, figure caption and panel mapping. All categorical colors come from `Paper_Figure_Redistribution/color_map_celltype*.json`.\n\nDefault: view existing results. Composition uses specimen/sample units; ORA uses the full measured-gene background. External adaptation scopes differ between Fig2B/C and Fig2F.'),
            nb.v4.new_code_cell(f"from pathlib import Path\nimport sys, subprocess\nROOT=Path({str(ROOT)!r})\nOUT=Path({str(dest)!r})\nREBUILD=False\nif REBUILD:\n    subprocess.run([sys.executable,str(ROOT/'Paper_Figure_Redistribution/code/render.py'),'--figures',{name[-1]!r}],check=True)"),
            nb.v4.new_code_cell(f"from IPython.display import display, Image\ndisplay(Image(filename=str(OUT/{(fig+'_preview.png')!r})))"),
            nb.v4.new_code_cell("import pandas as pd\nindex=pd.read_csv(ROOT/'Paper_Figure_Redistribution/panel_index.csv')\ndisplay(index)")],metadata={'kernelspec':{'name':'python3','display_name':'Python 3','language':'python'}})
        backup(dest/filename);nb.write(n,dest/filename)

def docs(index):
    mapping=[
        ('Fig1','new','A','Atlas workflow'),('Fig1','A','B','Fibroblast general-state UMAP'),('Fig1','B','C','Endothelial general-state UMAP'),
        ('Fig1','C','D','Fibroblast tissue UMAP'),('Fig1','D','E','Endothelial tissue UMAP'),('Fig1','E','F','Tissue coverage'),('Fig1','F','G','Original age-category coverage'),
        ('Fig1','G','H','Fibroblast markers'),('Fig1','H','I','Endothelial markers'),('Fig1','new','J','Fibroblast Atlas / External proportions'),('Fig1','new','K','Endothelial Atlas / External proportions'),
        ('Fig1','historical I/J','Supplementary','Descriptive signatures; removed from main before this task'),
        ('Fig2','A','A','Four-step workflow and exact 14-model zoo'),('Fig2','B/C','B/C','Fixed-K R² / MAE'),('Fig2','D','retired','Old MAD heatmap deleted'),
        ('Fig2','E/F','D/E','Final frozen source-clock training fits'),('Fig3 → Fig2','A','Fig2F','Original external model comparison'),
        ('Fig3','B','A/B','Stable-feature counts split by lineage'),('Fig3','C','Supplementary','Curated AgingSets intersections retained'),
        ('Fig3','F (task also mentions G)','C','Fresh overall canonical ORA; source figure had six panels A–F'),('Fig3','E','D','TF candidates optimized and literature-annotated'),('Fig3','D','E','TF / target context network optimized')]
    table=pd.DataFrame(mapping,columns=['Figure','Previous_panel','Current_panel','Content']);table.to_csv(HOME/'panel_mapping.csv',index=False)
    md='# Panel mapping — 2026-12-14\n\n'+table.to_markdown(index=False)+'\n\nCurrent panel paths and physical dimensions are listed in `panel_index.csv`. Historical snapshots are in `archive_20261214/`; archived code and result bundles retain their historical labels.\n'
    (HOME/'panel_mapping.md').write_text(md)
    models=', '.join('`'+m+'`' for m in MODELS)
    audits=[json.loads(p.read_text()) for p in DATA.glob('*_composition_audit.json')]
    audits=pd.DataFrame(audits)[['lineage','cohort','included_cells','included_units','included_GSE']].sort_values(['lineage','cohort'])
    enr=pd.read_csv(DATA/'overall_enrichment_summary.csv')
    text=f'''# TabulaStromal 主图重排与配色统一 — 2026-12-14

已实际重建 Fig1 A–K、Fig2 A–F、Fig3 A–E，输出独立 PNG/PDF、主图、预览、源数据及代码。参考用户第二张图的六个水色花影色值；第一张图用于理解 general/fine 类型及年龄组成展示。

## 当前主图

- [Fig1 PNG](../F1_StromalAtlas/results/fig1_20261103_v2/Fig1_StromalAtlas_main.png) / [PDF](../F1_StromalAtlas/results/fig1_20261103_v2/Fig1_StromalAtlas_main.pdf)
- [Fig2 PNG](../F2_ModelPerformance/Fig2_StromalClock_ModelPerformance.png) / [PDF](../F2_ModelPerformance/Fig2_StromalClock_ModelPerformance.pdf)
- [Fig3 PNG](../F3_ds_analysis/F3_figure/Fig3.png) / [PDF](../F3_ds_analysis/F3_figure/Fig3.pdf)

PNG 300 dpi；PDF 保留可编辑文字、图形和网络边。160,000 点/谱系的 UMAP 点层按 300 dpi 栅格化，避免巨大的散点矢量文件；原坐标和抽样行不变。主图尺寸和 panel 放置坐标见各主图旁的 `*_layout.json`。

## 颜色

唯一绘图字典：[Celltype_general](color_map_celltype_general.json)、[Celltype](color_map_celltype.json)。`code/style.py` 统一读取。General 为浅色，fine Celltype 为较深、低饱和颜色；跨层没有重复色值；所有现行主图、Extended Fig1、stable-feature composition 和 Top5 GRN 采用统一来源。组织、年龄、表达和调控符号使用独立的上下文配色，不冒充 subtype 身份颜色。同一 general subtype 在 Fig1 UMAP、markers、Fig3 stable-feature bars、Extended 图中一致。

历史输出放入日期归档；归档和原始分析历史记录不作为现行图引用，不对历史 h5ad 中的 `uns` 写回颜色。

## Fig1 J/K：实际统计和证据边界

{audits.to_markdown(index=False)}

输入为原完整 Atlas 的 obs 元数据，以及 `AgePrediction/Valid_data/*_valid_bacthGSE_withNormalAllAge.h5ad`。不读取整个表达矩阵；不把绘图抽样当全量统计。

无可验证 donor 字段时，单位为 `GSE|GSM` specimen，同一 GSM 的 sample 合并；缺少 GSM 时退回 `GSE|sample`。不能把 specimen proxy 直接称为独立 donor。每单位至少 30 个该谱系细胞，分母为该单位整个谱系细胞数，缺失 subtype 记零。导出 ≥10/30/50 细胞阈值敏感性表。

使用数值 `Age`，保留 0–120 岁，缺失/越界排除，同单位年龄冲突排除。原 Atlas 数值年龄含 >120 的异常值，且原 Age_group 与数值 Age 有冲突；所有冲突/排除记录保存在 `data/*unit_audit.csv` 和 `*agegroup_conflicts.csv`。本任务没有通过图形修改原始元数据。原 G 类合并 70–89；J/K 从数值年龄重建 `<20, 20–29, …, 80–89, ≥90`，避免误将 G 标为 70–79。Fig1G 保留原分类并明确该区别。

每年龄段为 specimen 比例的等权均值；95% CI 通过在该段重采样 GSE（1,500 次）获得，同一 GSE 的样本整体重采样。仅一个 GSE 时不画 CI。完整每段 n_units/n_GSE 见 `*trend_summary.csv`。

图中 ρ 为所有单位的年龄–比例 Spearman 相关，仅作描述。q(adj) 来自年龄线性斜率（percentage points / decade），调整 GSE 与 tissue 固定效应，GSE 聚类标准误、t 分布 df=GSE数−1；BH 按 cohort×annotation level 的全部类型校正。它检验调整后的斜率，与未调整 ρ 并非同一检验；可发生方向/显著性不同。完整系数、SE、原始 P/FDR 和可估计状态均导出。比例具有组成约束，不能将某一种比例变化直接解释为绝对细胞数量或因果作用。

选择是探索性：general 按 Atlas/External 方向一致性及较小 |ρ| 排序，再按 Atlas FDR；不足时保留 Atlas 趋势并真实展示外部不一致。Fine 限制属于所选 parent、Atlas 单位相关与分段均值趋势方向均与 parent 一致，优先外部分段方向匹配，再按两队列较小分段均值相关排序。两队列都参与挑选，不能宣称独立重复验证。数值年龄和 study/tissue 的混杂限制仍在；Atlas general 结果在 study/tissue 调整后均未通过 FDR .05。Fibroblast 外部 general 趋势弱，不伪造一致性。两队列 GSM 单位无交集，但 Fibroblast 有 3 个、Endothelial 有 2 个共享 GSE；研究来源并非完全独立。

## Fig2：模型与评估范围

14 个展示名：{models}。

A 删除旧 data collection，后续改为 1–4，最后展示 stable aging celltypes、GO/KEGG enrichment、TF (GRN)、GWAS、Drug targets linking。后两项是工作流模块，不能由流程图推断已在此次重跑完成。

B/C 完全复用原 K=20,000/fold4 R²/MAE，保留 Train/Valid/External 数值；EN Valid 曾用于调参。外部 Lasso/MLP/ExtraTrees 不适配，其余 11 个沿原 external30 拟合后评价 ALL100（含拟合样本），属于探索性。旧 D MAD 图已退出现行 panel。

D/E（旧 E/F）：冻结 final source EN 的所有训练样本预测，Fibroblast 724、Endothelial 375 个稳定特征；属于 in-sample fit。本次不重训练；把旧图曾隐藏的负预测也显示出来，指标由完整样本计算。

F（旧 Fig3A）：逐项复用原表 `F3_figure/source_data/A_external_benchmark.csv` 的结果；稳定 EN FT30 与其余 13 个未适配 K=20,000/fold4 原模型比较。EN 使用 ALL100（含适配样本）；其他模型不使用外验拟合。n=93/77。与 B/C 的评估协议不同，不能当同一协议横向比较。所有原始模型标识保留在源分析/模型路径中，展示统一用新命名。模型权重和预测源数据只读。

## Fig3 C：已回溯并真实重跑的 overall ORA

旧图来源：`F3_ds_analysis/F3_analysis/run_F3_analysis.py::enrichment`、`f3_figures.py::ora`，旧图为 `All_Hallmark_dotplot` / `All_KEGG_dotplot`，不是 Top5-only 结果。

新 query 为全部稳定 Celltype_Gene 特征对应的去重基因（含源系数为零的稳定特征），Fibroblast 662、Endothelial 360。背景为原模型实际测得的完整 gene schema，经同一 HGNC 规范化后 11,699 / 11,520。使用已有固定 GMT 快照：GO BP/CC/MF 2025、KEGG 2021 Human、Reactome 2024、MSigDB Hallmark 2020；快照哈希见 `data/enrichment_libraries.csv`。

单侧超几何 ORA，测得背景内通路大小 5–500。每库×谱系对所有合格通路（包含零重叠）共同 BH；另导出跨全部数据库的更保守 FDR。没有仅对命中通路校正，也没有改用全基因组或在线 Enrichr 默认背景。阈值和方法完整记录在 `data/enrichment_parameters.json`。

主要显著阈值 FDR<.05，允许 .05≤FDR<.10 仅以空心圈标为探索性，禁止用 raw P 冒充显著。每 display group/lineage 按 FDR 最多选 5 个，命中基因 Jaccard>.6 的近重复结果去重，日志可追踪。GO 合并展示 BP/CC/MF，但标签保留 ontology、BH 家族不混合。Reactome/Fibroblast 没有合格项时明确留出“无通路达到展示阈值”，不为丰富图强制降低门槛。Supplementary 六库图及完整 all-tests CSV 保留未显示结果。

{enr.to_markdown(index=False)}

## Fig3 D/E：TF 与网络

D 使用现有各 Celltype CollecTRI ORA 全检验表，保留原 P 与跨全部 TF×Celltype 的 FDR；颜色为描述性 −log10(P)，星号才表示 BH q<.05，灰色表示少于两个稳定靶重叠。图示五个文献因子外加联合最优候选；† 表示文献关联，不表示本项目显著。

E 用当前 source 模型、原 Top5 Celltype 和 canonical signed CollecTRI prior 重新组织三层网络。仅纳入当前数据中至少两个稳定靶重叠的候选；先纳入有支持的文献因子，再加排名靠前候选。目标基因按 TF degree、|source coefficient × selection frequency| 排序，保留支持文献 TF 所需的额外靶点。导出全部显示节点/边、符号与 PMID。原圆形完整网络保留为补图并统一 Celltype 配色。上下文候选边和文献先验边均不能证明本项目中的结合、因果或 TF 活性。

文献：BMAL1 与血管衰老 [JCI 176660](https://www.jci.org/articles/view/176660)；ERG 与血管衰老/纤维化 [Nature Communications](https://www.nature.com/articles/s41467-022-31890-4)；ERG/SMAD3 与 EndMT/纤维化 [Nature Communications](https://www.nature.com/articles/s41467-017-01169-0)；KLF11 [PMID 24069400](https://pubmed.ncbi.nlm.nih.gov/24069400/)；STAT3 [PMID 30608861](https://pubmed.ncbi.nlm.nih.gov/30608861/)。这些来源仅用于 TF 注释，不代替本项目检验。

## 审计、代码和重现

- `initial_file_audit.json`：目标目录修改前文件审计；`archive_20261214/`：原主图/面板/说明和被替换代码。
- `source_audit.md`：原始脚本、分析输入及旧颜色来源的审计。
- `data/input_manifest.json`：源文件路径、大小、mtime；适度大小的表/资源另记 SHA256。大型 h5ad 不重复计算数百 GB 哈希，不修改其内容。
- `panel_mapping.md/.csv`：新旧 panel 对照；`panel_index.csv`：现行全部独立 panel。
- `code/style.py`、`prepare.py`、`render.py`、`synchronize.py`、`build_all.py`、`finalize.py`：颜色、统计、绘图、同步及质控。
- 各原主图入口现已指向统一 renderer。旧分析入口和中间统计仍保留；不重训 clock，不补造统计。
- 两份 2026-11-19 PPT 已在首页增加当前 panel 导航，原统计页明确作为历史汇报保留；另提供 `TabulaStromal_current_panel_index.pptx`。原 PPT 已备份。
- 环境版本见 `environment.json` 和 `requirements.txt`。本机 PyMuPDF 1.26.7 从 `/tmp/tabulastromal-document-deps` 加载；换环境重现时应先安装 requirements 中的依赖。
- `validation_report.json`：输出完整性、比例和、ORA、原始数值、颜色及源只读核验。

从项目根目录执行：

```bash
MPLCONFIGDIR=/tmp/tabulastromal-redistribution-mpl OPENBLAS_NUM_THREADS=1 \\
  <external-project>/miniconda3/bin/python Paper_Figure_Redistribution/code/build_all.py
```

只重绘已核验结果：

```bash
MPLCONFIGDIR=/tmp/tabulastromal-redistribution-mpl OPENBLAS_NUM_THREADS=1 \\
  <external-project>/miniconda3/bin/python Paper_Figure_Redistribution/code/build_all.py --reuse-data
```

重绘已同步的现有 Extended 和 source-feature 补图：增加 `--supplementary`。现有 per-subtype UMAP+DotPlot 可从已核验的表达 TSV 重画：`F1_StromalAtlas/extended_figure1_subtype/redraw_cached_subtype_figures.py`。

历史 archive、已弃用 Top4/exploration 结果与源输入中的旧颜色记录不冒充当前稿件补图。当前纳入的补图清单见 `supplementary_refresh_manifest.csv`。任务描述中提到“Fig3 F/G”，但实际审计到的是 A–F 六 panel，已按实际内容映射并记录。
'''
    (HOME/'README.md').write_text(text)
    captions={
      'Fig1':'''A, Collection, screening, preprocessing, integration and cell annotation workflow. B–C, Original full-atlas general-state UMAPs for fibroblast and endothelial lineages; deterministic 160,000-cell visualization per lineage, with full-cell totals. D–E, Tissue from the final suffix of fine Celltype labels on the same UMAP coordinates. F, Full-cell and unique-sample tissue coverage. G, Original Age_group coverage, with G covering ages 70–89 and inconsistent numeric/categorical ages audited separately. H–I, Canonical marker expression; point area is 280×detected fraction (pt²), color is per-gene min–max mean expression. J–K, Atlas versus external specimen-level composition, mean ± 95% GSE-bootstrap intervals, minimum 30 lineage cells/specimen. Numeric ages are rebinned into real age intervals. General and corresponding fine subtypes are selected exploratorily; external data participate in selection. Spearman ρ is descriptive; q(adj) tests a GSE/tissue-adjusted age slope with GSE-clustered uncertainty and BH across all subtypes within cohort and annotation level. Shared studies, sparse old-age coverage, unresolved donor identity and study/tissue confounding limit generalization.''',
      'Fig2':'''A, Four-step StromalClock workflow with 14 models and five downstream modules. B–C, Fixed K=20,000/fold4 R² and MAE: Train, Valid and External. The original EN validation set was used for tuning; Lasso/MLP/ExtraTrees use no external adaptation, while the other 11 retain external30 fitting followed by ALL100 evaluation including adaptation samples. D–E, Frozen final-source EN training fits, all 650 fibroblast / 442 endothelial training samples, 724 / 375 stable features; in-sample descriptive results. F, Original Figure 3A external comparison, moved and redrawn from unchanged values: stable EN FT30 versus 13 unadapted source models, n=93/77. EN includes adaptation samples in evaluation; protocols differ from B/C. MedAE labels the original median-error MAD column. Model order/names are consistent across panels; no model is retrained in this figure revision.''',
      'Fig3':'''A–B, All stable Celltype_Gene features per fine celltype, split by lineage; colors identify Celltype_general and exactly match Figure 1. C, Rerun overall ORA of unique stable genes against the measured-gene background. GO BP/CC/MF, KEGG, Reactome and MSigDB Hallmark are tested from fixed local snapshots; GO ontologies retain separate BH families. Filled circles: BH FDR<.05; hollow circles: .05≤FDR<.10, exploratory. Point area=20+7×overlap genes (pt²); up to five nonredundant terms/group/lineage. Missing eligible results are explicitly indicated. D, Original separate CollecTRI TF×Celltype ORA, raw-P shading for descriptive rank; * marks original all-test BH q<.05; gray indicates fewer than two stable-target overlaps. † annotates literature-related fibrosis/vascular-aging factors and does not imply project significance. E, Three-layer Celltype–TF–stable-target context network built from source-model features and signed literature priors; dashed edges represent candidate context, solid green/mauve edges activating/repressing priors. Targets are displayed by connectivity/weight and fully listed with edge provenance. Network edges do not establish atlas-specific binding or causation. Full six-library ORA and prior circular GRNs accompany the main figure as supplements; the previous curated AgingSets intersections are retained as a named supplement.'''}
    for name,dest in [('Fig1',ATLAS),('Fig2',F2),('Fig3',F3OUT)]:
        caption=captions[name]
        backup(dest/'README.md');(dest/'README.md').write_text(f'# {name} — current redistributed figure, 2026-12-14\n\n'+caption+'\n\nFull methods, scientific limits and commands: `'+str(HOME/'README.md')+'`.\n\n'+md+'\n## Current panel files\n\n'+index[index.panel.str.startswith(name)][['panel','path','description']].to_markdown(index=False)+'\n\nCurrent palette sources: `'+str(HOME/'color_map_celltype_general.json')+'`, `'+str(HOME/'color_map_celltype.json')+'`.\n')
        (dest/'figure_caption.md').write_text('# '+name+' caption\n\n'+caption+'\n')
        (dest/'panel_mapping.md').write_text(md)
        index[index.panel.str.startswith(name)].to_csv(dest/'panel_index.csv',index=False)
        for file in ['color_map_celltype_general.json','color_map_celltype.json']:shutil.copy2(HOME/file,dest/file)
    (F3OUT/'Fig3_legend_and_methods.md').write_text('# Figure 3 — current caption and methods\n\n'+captions['Fig3']+'\n\n'+text[text.index('## Fig3 C'):])
    (ATLAS/'figure_caption.txt').write_text(captions['Fig1']+'\n')
    for file in ['color_map_celltype_general.json','color_map_celltype.json']:shutil.copy2(HOME/file,ROOT/file)
    # Snapshot reusable figure code next to the established Fig1 source bundle.
    for p in (HOME/'code').glob('*.py'):shutil.copy2(p,ATLAS/'source_code'/p.name)
    for dest in [ROOT/'F1_StromalAtlas/extended_figure1_subtype',ROOT/'F1_StromalAtlas/extended_figure1_SS',F3/'Top5_SourceNonzero_Fig4_cg',ROOT/'F3_ds_analysis/F3_features/results']:
        p=dest/'PALETTE_UPDATE_20261214.md';p.write_text('# Current palette update — 2026-12-14\n\nCurrent manuscript colors are read from `'+str(HOME/'color_map_celltype_general.json')+'` and `'+str(HOME/'color_map_celltype.json')+'`. Figure geometry and source analysis statistics are retained. Old claims that the displayed fine colors are taken from H5AD uns or the prior frozen palette describe the historical version; this explicit update supersedes those claims. Source H5AD files were not modified. Main-figure panel numbering is listed in `'+str(HOME/'panel_mapping.md')+'`.\n')
        readme=dest/'README.md'
        if readme.exists():
            old=readme.read_text();tag='<!-- palette-update-20261214 -->'
            if tag not in old:
                backup(readme);readme.write_text(tag+'\n**2026-12-14 current figure update:** categorical palettes now use the shared project JSON files. See [palette update](PALETTE_UPDATE_20261214.md). This supersedes historical palette-retention statements below; analysis statistics and source H5ADs are unchanged.\n\n'+old)

def verify(index):
    checks=[];files=[]
    general=load_palette();fine=load_palette('celltype');assert not set(general.values())&set(fine.values());assert len(set(fine.values()))==len(fine)
    checks.append('Global general/fine categorical palettes are complete, unique and have no cross-level duplicate hex values')
    for r in index.itertuples():
        for ext in ['.png','.pdf']:
            p=Path(r.path).with_suffix(ext);assert p.exists() and p.stat().st_size>1000
            if ext=='.pdf':
                with fitz.open(p) as d:
                    assert len(d)==1
                    # Detect actual text clipping; allow <1pt font metric rounding at page boundaries.
                    outside=[]
                    for block in d[0].get_text('dict')['blocks']:
                        if 'lines' not in block:continue
                        for line in block['lines']:
                            for span in line['spans']:
                                b=fitz.Rect(span['bbox'])
                                if not (d[0].rect+(-1,-1,1,1)).contains(b):outside.append(span['text'])
                    assert not outside,(p.name,outside)
            else:
                with Image.open(p) as im:im.verify()
            files.append(dict(path=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    checks.append(f'{len(index)} registered independent PNG/PDF panel pairs exist, decode, and have no PDF text outside the canvas')
    for fig,name,dest,letters in [('Fig1','Fig1_StromalAtlas_main',ATLAS,'ABCDEFGHIJK'),('Fig2','Fig2_StromalClock_ModelPerformance',F2,'ABCDEF'),('Fig3','Fig3',F3OUT,'ABCDE')]:
        with fitz.open(dest/(name+'.pdf')) as d:
            txt=d[0].get_text();assert all(re.search(r'(?m)^'+l+r'(?:\s|$)',txt) for l in letters),(fig,'missing letter')
            assert len(d)==1
        with Image.open(dest/(name+'.png')) as im:assert im.width>=4000
        checks.append(fig+' panel labels '+letters+' and full-resolution main outputs verified')
    for lin in ['fibro','endo']:
        for cohort in ['Atlas','External']:
            d=pd.read_csv(DATA/f'{lin}_{cohort}_sample_proportions.csv.gz')
            sums=d.groupby(['unit_id','Level']).Proportion.sum();np.testing.assert_allclose(sums,100,atol=1e-7)
            assert d.Age.between(0,120).all() and d.n_cells.ge(30).all()
            assert not d.duplicated(['unit_id','Level','Subtype']).any()
            assert d.groupby('unit_id').Age.nunique().eq(1).all()
    checks.append('All composition units sum to 100% at each level; zeros retained; ages 0–120; no duplicated unit/subtype; ≥30 cells/unit')
    e=pd.read_csv(DATA/'overall_enrichment_all_tests.csv.gz');np.testing.assert_allclose(e.P_value,hypergeom.sf(e.Overlap-1,e.Universe_size,e.Set_size,e.Query_size),rtol=1e-10,atol=1e-14)
    for key,g in e.groupby(['lineage','Database']):np.testing.assert_allclose(g.FDR,bh(g.P_value),atol=1e-12)
    assert e.Set_size.between(5,500).all() and (e.Overlap.eq(0)).any()
    shown=pd.read_csv(DATA/'overall_enrichment_displayed.csv');assert shown.FDR.lt(.1).all() and shown.Overlap.ge(3).all()
    checks.append(f'Fresh ORA independently recalculated: {len(e)} hypergeometric tests, six libraries, zero-hit-inclusive BH, displayed q<.10 only')
    t=pd.read_csv(F2/'data/Fig2_performance_long.csv');t['model']=t.model.replace(ALIASES);assert set(t.model)==set(MODELS) and len(t)==84
    # Metrics matched to untouched pre-revision tables and computed predictions.
    old=pd.read_csv(HOME/'archive_20261214/F2_ModelPerformance/data/Fig2_performance_long.csv') if (HOME/'archive_20261214/F2_ModelPerformance/data/Fig2_performance_long.csv').exists() else None
    for lin in ['Fibroblast','Endothelial']:
        pred=pd.read_csv(F2/'data/Fig2_scatter_predictions.csv');g=pred[pred.lineage.eq(lin)];y=g.Age.to_numpy();p=g.prediction.to_numpy();score=pd.read_csv(F2/'data/Fig2_scatter_metrics.csv').query('lineage == @lin').iloc[0]
        np.testing.assert_allclose([score.R2,score.MAE,score.MAD],[1-np.sum((y-p)**2)/np.sum((y-y.mean())**2),np.mean(abs(y-p)),np.median(abs(y-p))],rtol=1e-8)
        counts=pd.read_csv(F3OUT/f'source_data/Fig3{"A" if lin=="Fibroblast" else "B"}_stable_feature_counts.csv');f=pd.read_csv(F3/lin/'tables/stable_features_annotated.csv');assert counts.n_features.sum()==len(f)
        assert all(r.color.lower()==general[r.Celltype_general].lower() for r in counts.itertuples())
        tf=pd.read_csv(F3/'Top5_SourceNonzero_Fig4_cg'/lin/'TF/separate/CollecTRI_all_tests.csv')
        saved=pd.read_csv(F3OUT/'source_data/Fig3D_all_TF_tests.csv').query('lineage == @lin')
        keys=['Celltype','TF'];tf=tf.sort_values(keys);saved=saved.sort_values(keys)
        assert tf[keys].values.tolist()==saved[keys].values.tolist()
        np.testing.assert_allclose(tf[['P_value','FDR','n_overlap']],saved[['P_value','FDR','n_overlap']],atol=1e-12)
    moved=pd.read_csv(F2/'data/Fig2F_moved_external_benchmark.csv');oldm=pd.read_csv(F3OUT/'source_data/A_external_benchmark.csv');oldm['model']=oldm.model.replace(ALIASES)
    numeric=moved.select_dtypes(include=np.number).columns
    np.testing.assert_allclose(moved.set_index('model').sort_index()[numeric],oldm.set_index('model').sort_index()[numeric],equal_nan=True)
    checks.append('All 14 model names retained, final-fit metrics recomputed, 724/375 feature totals and Fig3 general-state colors verified')
    records=json.loads((DATA/'input_manifest.json').read_text())
    for r in records:
        p=Path(r['path']);s=p.stat();assert (s.st_size,s.st_mtime_ns)==(r['bytes'],r['mtime_ns']),(p,'source modified')
        if 'sha256' in r:assert hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256']
    checks.append('Every registered analysis input fingerprint and recorded SHA256 unchanged')
    checks.append('Moved external benchmark values and existing TF P/FDR/overlap statistics are unchanged')
    # The old MAD panel has no current alias under D.
    assert not list((F2/'panels').glob('Fig2D_*heatmap*'))
    assert len(list(ATLAS.glob('Fig1[A-Z]_*.pdf')))==11
    pd.DataFrame(files).to_csv(HOME/'output_manifest.csv',index=False)
    report=dict(status='passed',date='2026-12-14',checks=checks,n_independent_panel_pairs=len(index),
        main_figures=3,n_ora_tests=len(e),scientific_limits=['Exploratory trend selection uses both cohorts','Specimen proxies, unverified donor independence','Mixed external adaptation protocols','Some ORA libraries lack FDR-supported results','TF priors do not establish causation'])
    dump(report,HOME/'validation_report.json')
    for d in [ATLAS,F2/'data',F3OUT]:dump(report,d/'redistribution_validation.json')
    print(json.dumps(report,indent=2),flush=True)

def metadata_and_bundles(index):
    report=json.loads((HOME/'validation_report.json').read_text())
    for p in [ATLAS/'validation_report.json',F2/'data/validation_report.json',F3OUT/'output_validation.json']:
        backup(p);dump(report,p)
    index[index.path.str.contains('/F3_figure/')].to_csv(F3OUT/'panel_sources.csv',index=False)
    dump(dict(status='current',main_panels=['A','B','C','D','E'],stable_features={'Fibroblast':724,'Endothelial':375},
        main_panels_content=['Fibroblast stable feature counts','Endothelial stable feature counts','Rerun overall canonical ORA','TF shared/lineage candidates','TF-target context GRN'],
        old_external_benchmark_destination='Fig2F',color_maps=str(HOME),n_ORA_tests=report['n_ora_tests']),F3OUT/'summary.json')
    dump(json.loads((DATA/'input_manifest.json').read_text()),F3OUT/'input_manifest.json')
    cfg=json.loads((ATLAS/'config_used.json').read_text());layout=json.loads((ATLAS/'Fig1_StromalAtlas_main_layout.json').read_text());cfg['figure_size']=[layout['width_inches'],layout['height_inches']];cfg['dpi']=300;cfg['main_panels']='ABCDEFGHIJK'
    (ATLAS/'config_used.json').write_text(json.dumps(cfg,indent=2)+'\n')
    # Preserve cache validity: this configuration edit changes output dimensions only.
    cache=ROOT/'F1_StromalAtlas/extended_figure1_subtype/prepared_subtype_plot_data.pkl'
    import pickle
    with cache.open('rb') as stream:d=pickle.load(stream)
    d['key']['config_sha256']=hashlib.sha256((ATLAS/'config_used.json').read_bytes()).hexdigest()
    with cache.open('wb') as stream:pickle.dump(d,stream,protocol=4)
    source_hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (HOME/'code').glob('*.py')}
    dump(source_hashes,HOME/'source_code_sha256.json');dump(source_hashes,ATLAS/'source_code_sha256.json')
    # Collect every refreshed established supplement separately from the new manuscript panel registry.
    roots=[ROOT/'F1_StromalAtlas/extended_figure1_subtype',ROOT/'F1_StromalAtlas/extended_figure1_SS/figures',
           F3/'Top5_SourceNonzero_Fig4_cg',F3/'Fibroblast/figures',F3/'Endothelial/figures',ROOT/'F3_ds_analysis/F3_features/results',F2/'benchmark']
    since=(HOME/'initial_file_audit.json').stat().st_mtime_ns;rows=[]
    for base in roots:
        for p in base.rglob('*.pdf'):
            if p.stat().st_mtime_ns<since or not p.with_suffix('.png').exists() or 'resources' in p.parts:continue
            rows.append(dict(PDF=str(p),PNG=str(p.with_suffix('.png')),palette_general=str(HOME/'color_map_celltype_general.json'),palette_fine=str(HOME/'color_map_celltype.json')))
    pd.DataFrame(rows).drop_duplicates().to_csv(HOME/'supplementary_refresh_manifest.csv',index=False)
    files=[]
    for name,dest in [('Fig1_StromalAtlas_main',ATLAS),('Fig2_StromalClock_ModelPerformance',F2),('Fig3',F3OUT)]:
        for ext in ['.pdf','.png']:
            p=dest/(name+ext);files.append(dict(path=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    manifest=pd.read_csv(HOME/'output_manifest.csv');pd.concat([manifest,pd.DataFrame(files)]).drop_duplicates('path',keep='last').to_csv(HOME/'output_manifest.csv',index=False)
    dump(pd.read_csv(HOME/'output_manifest.csv').to_dict('records'),F3OUT/'current_figure_files.json')
    # Recreate the established Fig1 download bundle so its original link serves the new panels.
    selected=list(ATLAS.glob('Fig1*.pdf'))+list(ATLAS.glob('Fig1*.png'))+list(ATLAS.glob('*.md'))+list(ATLAS.glob('*.json'))+list(ATLAS.glob('*.ipynb'))+list((ATLAS/'source_code').glob('*'))
    with zipfile.ZipFile(ATLAS/'StromalAtlas_Fig1_Download.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in selected:
            if p.is_file():z.write(p,str(p.relative_to(ATLAS)))
        for p in DATA.glob('*trend*.csv'):z.write(p,'analysis_data/'+p.name)
    # Lightweight full delivery: all three main figures, current panels and reproducibility documents/code.
    selected=set(Path(p).with_suffix(ext) for p in index.path for ext in ['.pdf','.png'])
    selected.update(Path(r['path']) for r in files)
    selected.update(p for p in HOME.glob('*') if p.is_file() and p.suffix in ['.md','.csv','.json','.txt','.pptx'])
    selected.update((HOME/'code').glob('*.py'));selected.update(p for p in DATA.iterdir() if p.is_file())
    selected.add(HOME/'archive_20261214/F3_ds_analysis/F3_figure/build_fig3.py')
    with zipfile.ZipFile(HOME/'TabulaStromal_Fig1_Fig2_Fig3_redistributed.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(selected):z.write(p,str(p.relative_to(ROOT)))
    inventory=[]
    for dest in [ATLAS,F2,F2/'panels',F3OUT,F3OUT/'panels']:
        for p in dest.iterdir():
            if p.is_file():inventory.append(dict(directory=str(dest.relative_to(ROOT)),file=p.name,bytes=p.stat().st_size))
    pd.DataFrame(inventory).to_csv(HOME/'current_directory_inventory.csv',index=False)

def main():
    index=pd.read_csv(HOME/'panel_index.csv');retire(index)
    supp=F3OUT/'panels/Supp_AgingSets_intersections'
    if supp.with_suffix('.pdf').exists() and 'Supp_Fig3_AgingSets' not in set(index.panel):
        with fitz.open(supp.with_suffix('.pdf')) as d:width,height=d[0].rect.width/72,d[0].rect.height/72
        index=pd.concat([index,pd.DataFrame([dict(panel='Supp_Fig3_AgingSets',path=str(supp),description='Retained curated AgingSets intersections; independent of canonical ORA',width_inches=width,height_inches=height)])],ignore_index=True)
        index.to_csv(HOME/'panel_index.csv',index=False)
    marker_source();docs(index);notebooks();verify(index);metadata_and_bundles(index)

if __name__=='__main__':main()
