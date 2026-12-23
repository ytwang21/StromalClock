# StromalAtlas Fig1 主图修改 — Codex 执行提示词

请基于我已有的 **StromalAtlas 主图 Fig1** 分析流程，重新修改并生成 **Atlas 主图 Fig1**。
你的任务不是给建议，而是要**实际完成图形修改、代码更新和结果输出**。

## 1. 总任务目标

我现在需要重新制作 **StromalAtlas 的主图 Fig1**，用于展示 **Fibroblast lineage** 和 **Endothelial lineage** 的 atlas 结果。
请在已有 pipeline 基础上修改 Fig1 的面板内容、颜色映射和排版风格，使整张图更加统一、清晰、适合论文发表。

最终请输出：

- 更新后的 **Fig1 主图**
- 单独 panel 图（如有必要）
- 完整可复现的 `.py` 和 `.ipynb`
- 高清 `PNG`
- 矢量 `PDF`
- `README`
- terminal 可运行命令

## 2. 基本执行要求

1. **先检查真实数据结构和已有代码**，不要凭空假设字段存在。
2. 必须基于我已有的 StromalAtlas 分析代码和 atlas 数据对象进行修改。
3. 若已有 Fig1 的生成脚本，请优先复用和修改，而不是完全重写无关版本。
4. 所有字体、标题、标签、图例、坐标轴文字尽量**放大且清晰**，要求在较远距离下仍能看清。
5. 所有子图配色必须**前后一致**，不能每个 panel 使用一套独立配色。

## 3. 需要使用的数据对象

请使用之前用于 StromalAtlas atlas 展示的 Fibroblast 和 Endothelial `.h5ad` 对象。

如果已有固定路径，请直接检查并读取真实文件；不要假设对象中的字段名和内容，必须先核实：

- `adata.obs['Celltype_general']`
- `adata.obs['Celltype']`
- `adata.obs['Age_group']`
- sample / donor 对应字段
- UMAP 坐标

## 4. Fig1 面板布局修改要求

请将 Fig1 改成 **A–J** 面板，具体如下。

### A–D：UMAP 展示

#### A：Fibroblast UMAP（按 `adata.obs['Celltype_general']` 着色）

- 展示 Fibroblast 的 UMAP。
- 颜色依据 `adata.obs['Celltype_general']`。
- 这是 Fibroblast subtype 的主展示图。

#### B：Endothelial UMAP（按 `adata.obs['Celltype_general']` 着色）

- 展示 Endothelial 的 UMAP。
- 颜色依据 `adata.obs['Celltype_general']`。

#### C：Fibroblast UMAP（按新定义的 `Tissue` 着色）

- 注意：这里的 `Tissue` **不是** `adata.obs['tissue']`。
- 而是要从 `adata.obs['Celltype']` 中提取。
- 规则：将 `adata.obs['Celltype']` 按 `'_'` 分割，取**最后一个字符串**作为 `Tissue`。
- 例如：
  - `'Myfibro_TPM1_pan'` → `pan`
  - `'eFibro_HNRNPA1_pan'` → `pan`
  - `'eFibro_COL1A2_pan'` → `pan`

#### D：Endothelial UMAP（按新定义的 `Tissue` 着色）

- 同样使用上面相同规则。
- 也是从 `adata.obs['Celltype']` 中提取最后一个 `_` 分隔字段作为 `Tissue`。

#### 重要要求

- 请显式在代码中构建这个新的 `Tissue` 列，例如：

```python
adata.obs['Tissue_from_Celltype'] = adata.obs['Celltype'].astype(str).str.split('_').str[-1]
```

- 后续所有涉及 Tissue 的图，**都必须统一使用这个新定义的 Tissue**。
- 不要混用 `adata.obs['tissue']`。

### E–F：数据 summary 图

这两个 panel 保持之前 summary 图的逻辑，但 **Tissue 必须改成使用上面新定义的 Tissue**。

#### E：不同 Tissue 的分布情况

同时展示：

- cell number
- sample number

要求：

- Fibroblast 和 Endothelial 都要展示。
- Tissue 使用上面从 `Celltype` 提取的新定义。
- 尽量紧凑清晰。
- 可以继续沿用之前 summary 图风格，但需要更论文化、更易读。

#### F：不同 Age_group 的分布情况

同时展示：

- cell number
- sample number

要求：

- Fibroblast 和 Endothelial 都要展示。
- 使用真实 `Age_group`。
- 与 E 图风格统一。

### G–J：marker 与 signature score 图

这部分整体延续之前的设计思路。

#### G、H：marker 分布图

- 按之前定义的 marker 展示。
- 一个 panel 用于 Fibroblast，一个 panel 用于 Endothelial。
- 形式可以继续使用之前的 dot plot / matrix plot / heatmap 风格。
- 要求同 subtype 的 marker 放在一起，逻辑清楚。

#### I、J：signature score 图

- 按之前定义的 subtype signature score 展示。
- 一个 panel 用于 Fibroblast，一个 panel 用于 Endothelial。
- 风格与 marker 图保持一致。

## 5. 配色统一规则（非常重要）

整张 Fig1 的配色必须全局统一。

### 5.1 Fibroblast subtype 配色一致性

Fibroblast 的 subtype 为：

```python
['Myfibro', 'eFibro', 'iFibro', 'qFibro']
```

要求：

- 在 **A 图**（Fibroblast UMAP, `Celltype_general`）中，每个 subtype 的颜色固定。
- 同时在 **G 图**（Fibroblast marker dot plot）中：
  - 顶部 subtype 分组横线颜色；
  - subtype 标签颜色。
- 以及 **I 图**（Fibroblast signature score），都必须与 A 图中该 subtype 的颜色保持一致。

也就是说：**Fibroblast 的 subtype 颜色在整张大图中必须是一套统一映射。**

### 5.2 Endothelial subtype 配色一致性

Endothelial 的 subtype 同理：

- 在 **B 图** 中定义 subtype 颜色。
- 在对应 marker 图 / signature 图中保持一致。
- subtype 标签、顶部横线、相关分类都要使用同一配色系统。

### 5.3 Tissue 配色

- C、D、E 图中涉及 Tissue 的配色也要统一。
- Fibro 与 Endo 中如果出现相同 Tissue 名称，尽量使用同一颜色体系。
- 整体参考之前给出的参考图风格，颜色清爽、柔和、适合论文展示。

## 6. 视觉风格要求

整张 Fig1 需要尽量接近 **Cell / Nature / Nature Aging** 的风格：

- 白色背景。
- 配色简洁统一。
- 去除多余边框。
- 线条和图例尽量清晰。
- 字号明显增大。
- panel label（A–J）要清晰醒目。
- 子图标题、坐标轴标签、图例标题、分类标签等都要尽量大。
- 保证图在缩放或投影时仍可辨认。

请特别注意：

- marker 名字要尽量清晰，不要太小。
- subtype 标签要醒目。
- UMAP 标题和图例不能过小。
- summary 图中的类别标签要避免难以辨认。

## 7. 参考图要求

请参考我提供的示意图 / 之前生成的 Atlas 主图风格，尤其是：

- UMAP 面板布局。
- marker / signature panel 的整体样式。
- 颜色美观度。
- 整体论文感。

但必须严格按照本次新的 A–J 面板定义进行修改。

## 8. 输出文件要求

请在 StromalAtlas 项目目录下保存并返回以下内容：

1. 更新后的主图：
   - `Fig1_StromalAtlas_main.png`
   - `Fig1_StromalAtlas_main.pdf`
2. 如有必要，保存单独子图：
   - `Fig1A_...png/pdf`
   - `Fig1B_...png/pdf`
   - 等等。
3. 完整代码：
   - `.py`
   - `.ipynb`
4. 说明文档：
   - `README.md`
5. 终端运行命令。

## 9. Codex 的执行顺序

请按以下顺序执行，不要跳步：

### Step 1
检查真实 `.h5ad` 对象和已有 Fig1 相关代码。

### Step 2
确认并生成新的 `Tissue_from_Celltype` 字段：

```python
adata.obs['Tissue_from_Celltype'] = adata.obs['Celltype'].astype(str).str.split('_').str[-1]
```

### Step 3
重做 A–D 的 UMAP 图。

### Step 4
重做 E–F 的 summary 图，并确保 Tissue 使用新定义。

### Step 5
保留并优化 G–J 的 marker / signature score 图。

### Step 6
统一全图配色，尤其保证：

- Fibro subtype 配色在 A/G/I 一致。
- Endo subtype 配色在 B/H/J 一致。

### Step 7
整合为最终 Fig1 大图，调整字体和版式到论文级标准。

### Step 8
导出 PNG / PDF / 代码 / README / 命令。

## 10. 特别注意事项

1. `Tissue` 的定义必须来自 `adata.obs['Celltype']` 的最后一个 `_` 分隔字段。
2. 不允许错误使用 `adata.obs['tissue']` 替代这个新定义。
3. 整张图最重要的是：
   - 结构清晰；
   - 颜色统一；
   - 字体足够大；
   - 论文发表风格。
4. 请不要只返回思路，请**实际完成修改并输出结果文件**。
