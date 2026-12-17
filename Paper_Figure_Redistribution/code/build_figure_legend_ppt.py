"""Build the five-figure manuscript deck with editable legends and Chinese notes.

Source figures are embedded intact. Preview and validation files go to /tmp.
"""
from pathlib import Path
import hashlib
import json
import re
import zipfile
import xml.etree.ElementTree as ET

from PIL import Image, ImageDraw, ImageFont
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import MSO_ANCHOR

Image.MAX_IMAGE_PIXELS = None
BASE = Path(__file__).resolve().parents[1]
MAIN = BASE / 'Main_Fig'
OUT = BASE / 'TabulaStromal_Figure.pptx'
QA = Path('/tmp/tabulastromal_figure_ppt_review')
QA.mkdir(exist_ok=True)

FIGURES = [
    dict(number=1, file='Fig1/Fig1_StromalAtlas_main.png',
         title='A stromal atlas of cellular diversity and age-associated composition',
         boundary=6.15, fontsize=22,
         legend='Figure 1. A stromal atlas of cellular diversity and age-associated composition. '
         '(A) Atlas construction through automated GEO retrieval, metadata harmonization and sample/dataset quality control, marker-based fibroblast and endothelial filtering, BBKNN integration, and cell-type annotation. '
         '(B, C) UMAP embeddings of fibroblast and endothelial cells colored by subtype, respectively. '
         '(D, E) Corresponding embeddings colored by tissue labels derived from cell-type annotation suffixes. '
         '(F, G) Numbers of cells and samples across tissue annotations and age groups, respectively. '
         '(H, I) Marker expression across fibroblast and endothelial subtypes; dot size denotes the percentage of expressing cells and color denotes gene-wise normalized mean expression. '
         '(J, K) Age-associated proportions of eFibro and ArtEC, respectively, in the Atlas and External cohorts. Proportions use all cells of the corresponding lineage within each sample/specimen as the denominator; units with at least 30 lineage cells are included. Curves show age-bin means, with study-bootstrap 95% confidence intervals where at least two studies contribute. Panel annotations report Spearman correlations and adjusted age slopes (percentage points per decade), with study/tissue adjustment, study-clustered standard errors, and Benjamini–Hochberg correction within lineage, cohort, and annotation level. These displayed subtype comparisons are exploratory.',
         notes='''【本页讲述重点】
本图展示 TabulaStromal 的构建、细胞异质性与年龄组成分析。公开 GEO 数据经自动爬取、元数据统一、样本/数据集 QC、谱系 marker 阈值过滤、BBKNN 整合后完成注释。Fibroblast 纳入 5,916,760 个细胞、4,818 个样本、848 个研究；Endothelial 纳入 2,239,277 个细胞、3,553 个样本、748 个研究。两个谱系的研究/样本可能重叠，不能简单相加当作独立研究/独立供者总数。UMAP 各抽取 160,000 个代表性细胞展示，计数面板使用全量细胞。

【结果与结论】
亚型、标志基因和注释来源标签共同呈现谱系内部的异质性，为后续细胞类型分辨率的衰老建模提供资源。J/K 主图仅展示 eFibro 与 ArtEC 的 Atlas/External 比较，不包含独立 full 或 30–90 敏感性图中的细 Celltype 曲线。eFibro 的调整后斜率在 Atlas 为 −1.72 个百分点/十年（q=0.393），External 为 −2.31（q=0.639），两者均未达显著。ArtEC 在 Atlas 调整后斜率约 0.039（q=0.936），External 为 +1.29（q=0.028）。因此，目前不能概括为两个队列均验证了稳定一致的年龄组成变化。

【证据边界】
D/E/F 的组织标签来自 Celltype 名称后缀；pan 表示跨组织注释，并非独立解剖器官。样本数不等同于独立供者数。J/K 的展示选择具有探索性，且不同研究的年龄、组织、疾病及平台构成可能不同。曲线反映相对组成，不能直接解释为绝对细胞数量增减；单研究年龄箱不展示置信区间。

【可进一步挖掘】
1. 在同组织内分析年龄效应，并检验研究、性别、疾病状态和技术平台等混杂因素。
2. 统一样本与供者身份后，采用组成数据模型或混合模型，评估亚型之间的相对替代关系。
3. 预先指定候选亚型，开展留研究验证和独立队列复现；比较全年龄与 30–90 岁敏感性分析，并检查稀疏年龄区间的稳定性。

【结果依据】
Main_Fig/Fig1/data_provenance.json；data/fibro_all_trend_tests.csv；data/endo_all_trend_tests.csv。相对路径均以本 PPT 所在目录为基准。'''),
    dict(number=2, file='Fig2/Fig2_StromalClock_ModelPerformance.png',
         title='Development and evaluation of lineage-specific StromalClock models',
         boundary=13.5, fontsize=18,
         legend='Figure 2. Development and evaluation of lineage-specific StromalClock models. '
         '(A) Workflow comprising data processing and feature construction, training and evaluation of 14 candidate models, external validation/adaptation, and downstream biological analyses. '
         '(B, C) R² and mean absolute error (MAE, years), respectively, across candidate models, lineages, and training, validation, and external datasets in the saved K=20,000, fold-4 benchmark. '
         '(D, E) Observed versus predicted age for the final stable-feature ElasticNet clocks in the fibroblast and endothelial development datasets, respectively. Points represent samples; dashed lines indicate identity and solid lines show linear fits of predicted on observed age. These are in-sample fits. '
         '(F) External model comparisons and rankings based on R², MAE, Pearson correlation coefficient (PCC), and median absolute prediction error (MAD). External results retain their original adaptation protocols: in B/C, 11 models were fitted on 30% of the external data and evaluated on the full cohort, whereas in F only the final ElasticNet clock received this adaptation. Adaptation samples are included in evaluation; these rankings are descriptive and do not constitute a uniformly held-out comparison.',
         notes='''【本页讲述重点】
本图连接多模型筛选、稳定特征 ElasticNet 拟合及外部评估。模型共 14 种：XGBoost、ExtraTrees、ElasticNet、MLP、Ridge、Lasso、RandomForest、GradientBoosting、Supervised_PCA_Ridge、SVR、IdealAge(DeepSets)、IdealAge(Pseudobulk)、Ensemble 和 JungClock。

【结果与结论】
最终 Fibroblast 时钟使用 724 个特征、650 个开发集样本，训练 R²=0.953、MAE=4.90 年、PCC=0.977；Endothelial 使用 375 个特征、442 个样本，训练 R²=0.905、MAE=6.71 年、PCC=0.952。这些数字说明开发集内拟合较好，不等同于未知队列预测能力。最终 ElasticNet 经外部 30% 样本适配后，Fibroblast 外部 R²=0.249、MAE=9.92 年（n=93），Endothelial 外部 R²=0.318、MAE=11.13 年（n=77）；外部性能较训练明显下降，提示队列迁移仍是关键问题。在保存的 F 表中 ElasticNet 两谱系及 Overall 排名均为第 1，但不能据此宣称其无偏泛化性能优于所有模型。

【必须说明的评估边界】
B/C 为原 K=20,000、fold-4 benchmark；D/E 为最终稳定特征模型开发集内拟合，F 为另一套最终外部比较。B/C 中 Lasso、MLP、ExtraTrees 不进行外部适配，其余 11 个模型使用外部 30% 样本拟合后对全体外部样本评估。F 中只有最终 ElasticNet 接受 30% 外部适配，其余 13 个模型保留未适配结果。两处均不能视为统一协议、完全独立留出的泛化验证；用于适配的样本包含在外部评估中。图中 MAD 指绝对预测误差的中位数，即 median absolute error，不是平均绝对偏差。

【可进一步挖掘】
1. 对全部模型统一无适配或相同适配协议，严格仅在外部剩余 70% 上评估，并重复抽样给出区间。
2. 采用按研究/供者分组拆分和留组织验证，检查是否存在研究身份、年龄结构或细胞组成驱动的性能。
3. 分析不同年龄区间的校准、误差偏倚和置信度；在真正留出的样本中研究年龄加速与疾病关联。
4. 比较特征稳定性和删减特征后的性能，平衡预测精度、可解释性及跨队列稳健性。

【结果依据】
../F2_ModelPerformance/data/Fig2_scatter_metrics.csv；../F2_ModelPerformance/data/Fig2_workflow_external_metrics.csv；../F2_ModelPerformance/benchmark/benchmark.csv。'''),
    dict(number=3, file='Fig3/Fig3.png',
         title='Stable aging features, functional enrichment, and regulatory candidates',
         boundary=9.7, fontsize=20,
         legend='Figure 3. Stable aging features, functional enrichment, and regulatory candidates. '
         '(A, B) Numbers of stable features assigned to fibroblast and endothelial cell types, respectively, colored by subtype. '
         '(C, D) Overlap of lineage-specific stable genes with seven aging/senescence reference sets. Upper bars denote exact intersections and side bars denote the marginal numbers of stable genes overlapping each reference set; SASP is excluded. '
         '(E, F) Representative over-representation results for fibroblast and endothelial stable genes, integrating GO, KEGG, Reactome, and Hallmark terms. Redundant terms retain the statistics of the lowest-FDR original representative, without recomputing pooled enrichment. Dot size denotes gene overlap and color shows the original Benjamini–Hochberg false discovery rate (FDR); filled and open dots indicate FDR <0.05 and 0.05–0.10, respectively. '
         '(G, H) Transcription-factor (TF) candidate enrichment across the five cell types with the most stable features per lineage. Rows are clustered by their enrichment profiles; color shows −log10(over-representation P value). Circles mark cell-type-specific top-five candidates, asterisks indicate FDR <0.05, and gray denotes fewer than two prior-target overlaps. '
         '(I, J) Fibroblast and endothelial TF/target networks, respectively. Squares, circles, and triangles represent cell types, genes, and TFs. Dashed, dotted, and solid edges denote TF–cell type, TF–gene, and cell type–gene links. Cell-type colors follow the atlas palette; gene colors summarize signed model coefficients weighted by selection frequency. Networks depict prior-supported candidate relationships rather than experimentally established causal regulation.',
         notes='''【本页讲述重点】
本图由模型特征进入基因集注释、功能富集和 TF/GRN 候选机制。Fibroblast 的 724 个稳定特征对应 662 个唯一基因，Endothelial 的 375 个特征对应 360 个唯一基因；特征数不能直接当作唯一基因数。单个 Celltype 中特征最多的是 eFibro_COL6A3_pan（86）和 VenEC_DKK3_eye（64）。

【结果与结论】
与七个衰老/衰老细胞相关参考集任一重叠的基因为 Fibroblast 174/662（26.3%）、Endothelial 77/360（21.4%），表明特征与既有知识部分交集，同时保留未被这些列表覆盖的候选基因。交集数量本身不是富集显著性检验。Fibroblast 代表性富集包括 Myogenesis（FDR=0.033）、含胶原细胞外基质（0.041）、Inflammatory response 与 EMT（均约 0.048）；Endothelial 包括 Mineral absorption（0.0011）、Glial cell migration（0.019）、金属离子/镉响应相关条目（约 0.024）及 Neutrophil degranulation（0.046）。这些结果提示不同谱系的稳定基因涉及不同功能背景，不能将通路名称直接解读为该细胞执行了相应疾病/组织过程。
TF 检验中，eFibro_COL6A3_pan 的 BMAL1 与 CLOCK 均有 5 个靶基因交集、FDR≈0.020，是值得关注的昼夜节律候选；Endothelial 当前 TF 表无 BH FDR<0.05 的结果，因此其网络主要用于提出候选假说。

【证据边界】
C/D 使用 SenMayo、CellAge、SigRS、SenUp、AgingAtlas、ASIG、GenAge，不含 SASP。E/F 使用原始 FDR 颜色；相近数据库条目保留代表项及最低原始 FDR，并未合并基因后重算统计。G/H 是先验靶基因重叠的 ORA 证据，颜色为 −log10(P)，不是直接测量的 TF activity；聚类表示统计模式相似，不构成功能类别注释。I/J 基因颜色是模型系数×选择频率的汇总，不是 TF 激活/抑制的因果方向。

【可进一步挖掘】
1. 针对 eFibro_COL6A3_pan 检验 BMAL1/CLOCK 相关基因随年龄的变化，控制采样时间、研究和批次等混杂。
2. 用独立表达、染色质可及性或 TF 扰动数据验证靶基因和细胞类型特异性；开展特征消融检验。
3. 区分 Endothelial 金属响应与环境暴露、一般应激、细胞组成的关系，并在独立队列复现。

【结果依据】
Main_Fig/Fig3/source_data/C_seven_set_audit.json；D_merged_enrichment_displayed.csv；Fig3E_all_TF_tests.csv（后两文件同目录）。'''),
    dict(number=4, file='Fig4/Fig4.png',
         title='Genetic associations of stromal aging signatures',
         boundary=12.35, fontsize=19,
         legend='Figure 4. Genetic associations of stromal aging signatures. '
         '(A) Numbers of significant GWAS Catalog trait labels and gene-based GWAS studies across 18 prespecified lineage/subtype gene sets; counts use a log10(1+count) scale and labels report unique-gene totals. '
         '(B) Representative GWAS Catalog associations across gene sets. Dot size denotes overlapping genes and color denotes −log10(FDR), capped at 4; filled dots indicate FDR <0.05 and open dots indicate nonsignificant positive overlaps. '
         '(C) Contributions of individual genes to significant iFibro Catalog trait labels, highlighting the concentration of overlapping labels at FADS2 and FADS1. '
         '(D) Subtype membership of genes overlapping four eye-disease-related traits significant for the global fibroblast set; the refractive-error gene display is a subset of the complete overlap. '
         '(E) Comparison of saved reference-pipeline and all-testable-trait adjusted P values for explicitly aging-related traits. No such association passes FDR <0.05 under the all-testable correction. '
         '(F) Gene-based Z-statistic distributions for the three significant one-sided Mann–Whitney comparisons of signature genes against other measured genes, ordered as fibroblast then endothelial results. Benjamini–Hochberg correction is applied across testable studies within each gene set. Catalog and gene-based associations identify candidate genetic links and do not establish cell-type-specific causal effects.',
         notes='''【本页讲述重点】
本图将稳定衰老基因集与 GWAS Catalog 注释及基因水平 GWAS Z 统计量连接，区分不同检验背景和多重比较范围。A 包括 18 个预设集合；MCs 没有稳定基因，不能将其零结果解释为生物学上没有关联。Catalog 分析为基于 SNP 注释基因的超几何交集检验，使用保存的 29,863 基因背景及 all-testable 校正。

【结果与结论】
Fibroblast 全局 662 基因对应 1,175 个显著 Catalog trait 标签；iFibro 58 基因对应 1,629 个，eFibro 为 13 个、Myfibro 为 4 个。Endothelial 全局 360 基因对应 3 个，VenEC 为 1 个。标签数量差异受基因集大小、位点注释和性状相关性影响，不能直接解释为某谱系对疾病更重要。iFibro 的 1,629 个显著标签中，FADS2 出现在 1,622 个（99.6%），FADS1 出现在 1,578 个，说明大量标签由少数共享基因/位点驱动，远非 1,629 个独立发现。
全局 Fibroblast 结果包含四类眼病相关性状，但这并不直接定位到某一细胞亚型的致病作用。显式衰老性状在 all-testable 校正后均未达到 FDR<0.05，因此当前结果不支持已确证的衰老特异遗传富集。
基因水平单侧 Mann–Whitney 分析的三个显著关联为：Myfibro_FMN1_eye—妊娠/胎儿生长（q=0.0139）、Myfibro—冒险行为（q=0.0348）、VenEC—秃发（q=0.0208）。每个基因集分别对所有可检验研究校正（783 或 784，取决于可用结果）；这些性状并非衰老特异，名称含 eye 的 Celltype 也不能自动推断为眼组织特异机制。

【可进一步挖掘】
1. 移除 FADS1/FADS2 或按共享位点合并标签，检验 iFibro 结果是否仍稳健。
2. 使用匹配大小、表达水平和基因长度的对照集，评估谱系/亚型间统计功效差异。
3. 对优先候选位点开展精细定位、eQTL/染色质证据整合及共定位，明确基因映射和细胞背景。
4. 在独立 GWAS 数据和严格预定义的衰老性状中复现；将当前遗传关联作为候选线索而非因果结论。

【结果依据】
Main_Fig/Fig4/selected_findings.json；Main_Fig/Fig4/source_data/；本地 GWAS Catalog 2026-12-08 版本。'''),
    dict(number=5, file='Fig5/Fig5.png',
         title='Drug-response associations of stromal aging signatures',
         boundary=11.0, fontsize=19,
         legend='Figure 5. Drug-response associations of stromal aging signatures. '
         '(A) Drug-profile counts with negative Pearson correlations and query-level FDR <0.10 (light bars), and counts meeting the original robust-negative criteria (dark bars), across two global and ten cell-type signatures. '
         '(B) Complete response matrix of 54 drugs and 12 signatures, retaining drug/target, indication, mechanism-of-action, subtype, lineage, and significance annotations. One representative Broad batch per drug is used across signatures; drugs and non-global signatures are clustered within their lineage blocks. Color shows −Pearson r between stable-gene ssGSEA scores and response AUC; red denotes association with lower AUC. Asterisks mark robust-negative associations and dots mark query-level FDR <0.10. '
         '(C) Three drugs robust for both global signatures, showing raw Pearson correlations with Fisher 95% confidence intervals and cancer-lineage-adjusted correlations as squares. Filled symbols indicate the corresponding global FDR <0.05. '
         '(D) Six representative associations across raw Pearson, lineage-adjusted Pearson, Spearman, median-AUC, and MTS010-preferred-AUC analyses, with original global adjusted P values. '
         '(E–H) Pairwise-complete cancer-cell-line observations and linear fits for Myfibro_TAGLN_pan/talazoparib, Endothelial Global/dasatinib, ArtEC_ABCB1_brain/navitoclax, and ArtEC_LDB2_pan/poziotinib, respectively. Robust-negative calls require coverage eligibility, query/raw-global/adjusted-global FDR <0.10, and consistently negative correlations across the sensitivity analyses. These are cancer-cell-line pharmacogenomic associations, not demonstrated therapeutic effects in normal or aging stromal cells.',
         notes='''【本页讲述重点】
本图主要依据 Drug/drug_response 的 CCLE/PRISM 分析，研究稳定基因 ssGSEA 分数与癌细胞系药物 AUC 的关系。12 个 signature 包括两个谱系 Global 和各自前五个稳定 Celltype；每个 query 有 1,501 个药物 profile，共 18,012 个可检验配对。负相关表示较高 signature 分数伴随较低 AUC、在该测定中更敏感；signature 分数不等于预测年龄，也不等于衰老细胞数量。

【结果与结论】
Myfibro_TAGLN_pan 的负相关候选数量最多：170 个 query-level 显著负相关 profile，其中 28 个满足稳健条件；Fibroblast Global 为 21/4，Endothelial Global 为 11/5。完整 B 保留 54 种药物×12 个 signature 的矩阵，共有 56 个稳健 profile–signature 配对；配对数量不能视为独立药物数量。两个 Global 共享的稳健候选为 dasatinib、7-hydroxystaurosporine、CHIR-98014。
代表性结果：Myfibro_TAGLN_pan/talazoparib，n=476，原始 r=−0.238、global q=9.79×10⁻⁵，谱系调整 r=−0.197、q=0.00536；Endothelial Global/dasatinib，n=467，r=−0.325、q=1.10×10⁻⁸，调整 r=−0.259、q=9.73×10⁻⁵。ArtEC_ABCB1_brain/navitoclax，n=414，r=−0.181，调整 q=0.0447；ArtEC_LDB2_pan/poziotinib，n=455，r=−0.214，调整 q=0.0127。Myfibro_TAGLN_pan 另有 niraparib 候选，和 talazoparib 形成 PARP 注释的描述性汇合，尚无正式药物类别富集证据。

【证据边界】
这些结果来自癌细胞系而非原代正常间质细胞，更不是临床疗效或抗衰老实验。癌谱系调整后部分负相关保留，但效应量有限，仍可能受增殖、肿瘤背景和其他混杂影响。多个敏感性指标使用重叠数据，不属于独立重复队列；矩阵聚类仅改变顺序，不增加统计证据。AUC>1 的原始观测保留，未截断。当前不能据此宣称药物具有 senolytic、逆转衰老或特定正常细胞清除作用。

【可进一步挖掘】
1. 进行癌谱系内、控制增殖特征及留癌谱系验证，在独立药物响应数据中复现。
2. 在原代 Fibroblast/Endothelial 及诱导衰老对照中做剂量–反应、存活率和细胞状态实验，评估选择性与毒性。
3. 优先验证 Myfibro_TAGLN–PARP 候选及 Endothelial/ArtEC 候选，并通过靶点扰动检验作用依赖。
4. 区分基因集合分数、真实年龄、衰老标志及药物反应，避免把相关性替代机制。

【结果依据】
Main_Fig/Fig5/selected_findings.json；Main_Fig/Fig5/source_data/；../F5_durg_gwas/Drug/drug_response/ 原始得分、AUC 和癌谱系注释表。'''),
]

FONT_REG = '<external-project>/fonts/Arial/arial.ttf'
FONT_BOLD = '<external-project>/fonts/Arial/arialbd.ttf'
if not Path(FONT_BOLD).exists():
    FONT_BOLD = '/usr/share/fonts/dejavu-sans-fonts/DejaVuSans-Bold.ttf'
NAVY = '18354A'
INK = '263442'
GRAY = '637586'
SLIDE_W, SLIDE_H = 9., 15.
# Portrait pages: intact source image above its editable English legend.
LAYOUTS = {
    1: dict(image=(.35,1.10,8.3,9.95), legend=(.35,11.22,8.3,3.28), font=12.3),
    2: dict(image=(.35,1.10,8.3,5.68), legend=(.35,7.10,8.3,7.4), font=17.),
    3: dict(image=(.35,1.10,8.3,9.15), legend=(.35,10.55,8.3,3.95), font=12.5),
    4: dict(image=(.35,1.10,8.3,6.9), legend=(.35,8.30,8.3,6.2), font=16.),
    5: dict(image=(.35,1.10,8.3,9.25), legend=(.35,10.65,8.3,3.85), font=12.),
}

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def wrap_caption(text, width_in, font_pt, dpi=144):
    font = ImageFont.truetype(FONT_REG, round(font_pt * dpi / 72))
    # Account for bold panel labels and small font-metric differences in Office.
    maxwidth = width_in * dpi * .965
    lines, line = [], ''
    for word in text.split():
        proposed = (line + ' ' + word).strip()
        if font.getlength(proposed) > maxwidth and line:
            lines.append(line)
            line = word
        else:
            line = proposed
    if line:
        lines.append(line)
    return lines

def textbox(slide, x, y, w, h, text, size, color=INK, bold=False):
    shape = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = shape.text_frame
    tf.clear()
    tf.margin_left = tf.margin_right = 0
    tf.margin_top = tf.margin_bottom = 0
    p = tf.paragraphs[0]
    p.text = text
    p.font.name = 'Arial'
    p.font.size = Pt(size)
    p.font.bold = bold
    p.font.color.rgb = RGBColor.from_string(color)
    return shape

def main():
    inputs = [MAIN / fig['file'] for fig in FIGURES]
    inputs += [p.with_suffix('.pdf') for p in inputs]
    before = {str(p): digest(p) for p in inputs}
    old_notes = None
    if OUT.exists():
        existing = Presentation(OUT)
        if len(existing.slides) == 5:
            old_notes = [s.notes_slide.notes_text_frame.text for s in existing.slides]
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(SLIDE_W), Inches(SLIDE_H)
    # Request that PowerPoint retain the original embedded image data on save.
    prs._element.set('autoCompressPictures', '0')
    prs.core_properties.title = 'TabulaStromal — Figures and Figure Legends'
    prs.core_properties.subject = 'Five main figures, editable English legends, and Chinese speaker notes'
    prs.core_properties.author = 'TabulaStromal'
    prs.core_properties.keywords = 'stromal atlas; aging; StromalClock; GWAS; drug response'
    layout_records = []
    for f in FIGURES:
        slide = prs.slides.add_slide(prs.slide_layouts[6])
        slide.background.fill.solid()
        slide.background.fill.fore_color.rgb = RGBColor(255, 255, 255)
        title = f"Figure {f['number']}  |  {f['title']}"
        title_font = ImageFont.truetype(FONT_BOLD, 32)
        title_lines, line = [], ''
        for word in title.split():
            proposed = (line + ' ' + word).strip()
            if title_font.getlength(proposed) > 8.4 * 144 and line:
                title_lines.append(line)
                line = word
            else:
                line = proposed
        title_lines.append(line)
        assert len(title_lines) <= 2
        title = '\n'.join(title_lines)
        textbox(slide, .30, .20, 8.4, .68, title, 16, NAVY, True)
        rule = slide.shapes.add_shape(1, Inches(.30), Inches(.96), Inches(8.4), Inches(.02))
        rule.fill.solid()
        rule.fill.fore_color.rgb = RGBColor.from_string('CCD7DF')
        rule.line.fill.background()
        # Source image is preserved at native resolution and its aspect ratio.
        layout = LAYOUTS[f['number']]
        image_box = layout['image']
        source = MAIN / f['file']
        with Image.open(source) as im:
            iw, ih = im.size
        x, y, bw, bh = image_box
        scale = min(bw / iw, bh / ih)
        w, h = iw * scale, ih * scale
        px, py = x + (bw - w) / 2, y + (bh - h) / 2
        slide.shapes.add_picture(str(source), Inches(px), Inches(py), Inches(w), Inches(h))
        lx, ly, lw, lh = layout['legend']
        size = layout['font']
        lines = wrap_caption(f['legend'], lw, size)
        estimated_height = len(lines) * size * 1.2 / 72 + .15
        assert estimated_height < lh, (f['number'], estimated_height, lh)
        shape = textbox(slide, lx, ly, lw, lh, '', size)
        tf = shape.text_frame
        tf.word_wrap = True
        tf.vertical_anchor = MSO_ANCHOR.TOP
        p = tf.paragraphs[0]
        p.line_spacing = Pt(size * 1.2)
        p.space_before = p.space_after = Pt(0)
        # One editable paragraph; emphasize title and panel references only.
        for i, part in enumerate(re.split(r'(\([A-K](?:[–,] ?[A-K])?\))', f['legend'])):
            if not part:
                continue
            run = p.add_run()
            run.text = part
            run.font.name = 'Arial'
            run.font.size = Pt(size)
            run.font.color.rgb = RGBColor.from_string(INK)
            run.font.bold = i == 0 or bool(re.fullmatch(r'\([A-K](?:[–,] ?[A-K])?\)', part))
        note = f['notes'] + '\n\n【当前图文件】\n' + str(source) + '\n' + str(source.with_suffix('.pdf'))
        slide.notes_slide.notes_text_frame.text = old_notes[f['number']-1] if old_notes else note
        textbox(slide, .30, 14.75, 7.6, .18,
                'TabulaStromal  |  English figure legend · 中文结果与研究方向见演讲者备注', 8, GRAY)
        # Set CJK font for the single bilingual footer, preserving English font.
        footer = slide.shapes[-1].text_frame.paragraphs[0]
        from pptx.oxml.xmlchemy import OxmlElement
        for run in footer.runs:
            ea = OxmlElement('a:ea')
            ea.set('typeface', 'Noto Sans CJK SC')
            run._r.get_or_add_rPr().append(ea)
        textbox(slide, 8.12, 14.72, .55, .23, f"{f['number']} / 5", 9, GRAY)
        layout_records.append(dict(number=f['number'], title=title, image=str(source),
                                   image_rect=[px, py, w, h], legend_rect=[lx, ly, lw, lh],
                                   fontsize=size, estimated_lines=len(lines),
                                   estimated_caption_height=estimated_height))
    staged = OUT.with_name('.TabulaStromal_Figure.9x15.pptx')
    prs.save(staged)
    check = Presentation(staged)
    if old_notes:
        assert old_notes == [s.notes_slide.notes_text_frame.text for s in check.slides]
    staged.replace(OUT)
    validate(prs, before, layout_records)
    make_previews(layout_records)
    print(json.dumps({'output': str(OUT), 'bytes': OUT.stat().st_size,
                      'slides': len(prs.slides), 'review': str(QA)}, ensure_ascii=False))

def validate(prs, before, records):
    ns = {'a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
    with zipfile.ZipFile(OUT) as z:
        assert ET.fromstring(z.read('ppt/presentation.xml')).attrib['autoCompressPictures'] == '0'
        notes = [n for n in z.namelist() if re.fullmatch(r'ppt/notesSlides/notesSlide\d+.xml', n)]
        slides = [n for n in z.namelist() if re.fullmatch(r'ppt/slides/slide\d+.xml', n)]
        assert len(notes) == len(slides) == 5
        for f in FIGURES:
            n = f['number']
            note_xml = ET.fromstring(z.read(f'ppt/notesSlides/notesSlide{n}.xml'))
            note_text = ''.join(note_xml.itertext())
            assert '可进一步挖掘' in note_text and '结果依据' in note_text
            sx = ET.fromstring(z.read(f'ppt/slides/slide{n}.xml'))
            st = ''.join(el.text or '' for el in sx.findall('.//a:t', ns))
            assert f['legend'] in st
        # Every source PNG is included without image resampling.
        media_hashes = {hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist() if n.startswith('ppt/media/')}
        assert all(before[str(MAIN / f['file'])] in media_hashes for f in FIGURES)
    for slide in prs.slides:
        for sh in slide.shapes:
            assert sh.left >= 0 and sh.top >= 0
            assert sh.left + sh.width <= prs.slide_width + 10
            assert sh.top + sh.height <= prs.slide_height + 10
            if sh.shape_type == 13:
                assert sh.crop_left == sh.crop_right == sh.crop_top == sh.crop_bottom == 0
    assert prs.slide_width * 15 == prs.slide_height * 9
    assert all(digest(Path(p)) == h for p, h in before.items())
    (QA / 'validation.json').write_text(json.dumps(dict(
        output=str(OUT), slides=5, notes=5, source_figures_unchanged=True,
        native_images_preserved=True, image_compression_disabled=True,
        slide_size_inches=[SLIDE_W, SLIDE_H], aspect_ratio='9:15',
        layouts=records, source_hashes=before),
        ensure_ascii=False, indent=2))
    (QA / 'legends_and_notes.json').write_text(json.dumps(FIGURES, ensure_ascii=False, indent=2))

def make_previews(records):
    # Geometric/font-metric preview, not a claim of native Office rendering.
    dpi = 120
    previews = []
    for rec, f in zip(records, FIGURES):
        canvas = Image.new('RGB', (round(SLIDE_W*dpi), round(SLIDE_H*dpi)), 'white')
        draw = ImageDraw.Draw(canvas)
        draw.text((.30*dpi, .20*dpi), rec['title'], font=ImageFont.truetype(FONT_BOLD, 27), fill='#'+NAVY, spacing=4)
        draw.line((.30*dpi,.96*dpi,8.70*dpi,.96*dpi), fill='#CCD7DF', width=2)
        x,y,w,h = rec['image_rect']
        with Image.open(rec['image']) as im:
            im.thumbnail((round(w*dpi), round(h*dpi)), Image.Resampling.LANCZOS)
            canvas.paste(im.convert('RGB'), (round(x*dpi),round(y*dpi)))
        lx,ly,lw,lh = rec['legend_rect']
        font = ImageFont.truetype(FONT_REG,round(rec['fontsize']*dpi/72))
        for row,line in enumerate(wrap_caption(f['legend'],lw,rec['fontsize'],dpi)):
            draw.text((lx*dpi,ly*dpi+row*rec['fontsize']*1.2*dpi/72),line,font=font,fill='#'+INK)
        canvas.save(QA / f"slide_{f['number']}_preview.png")
        canvas.thumbnail((540,900))
        previews.append(canvas)
    contact = Image.new('RGB',(1620,1800),'#DEE4E9')
    for i, im in enumerate(previews):
        contact.paste(im,((i%3)*540,(i//3)*900))
    contact.save(QA / 'contact_sheet.png')

if __name__ == '__main__':
    main()
