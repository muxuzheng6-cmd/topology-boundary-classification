# Topology-defined tumor boundary analysis for Visium HD

这个项目用于在用户通过邻域识别工具预先确定的肿瘤边界邻域内，依据空间拓扑表型将边界分为侵袭性样和非侵袭性样亚域，并比较两类边界的细胞组成、差异基因和 GO/KEGG 富集通路。

The pipeline is designed for Visium HD data. The user provides pre-identified tumor-boundary neighborhoods and deconvolution-derived spot-level cell proportions. The pipeline does not perform neighborhood identification.

## 研究设计

1. 合并 N2 和 N5 spot，保留每张切片的空间坐标。
2. 根据 N2-N5 八邻域接触关系提取边界界面。
3. 将界面分割成局部边界片段。
4. 使用反卷积结果中所有 `EP_*` 亚型比例之和构建独立肿瘤占位概率。
5. 计算局部拓扑特征，包括 LCF、FI、边界粗糙度、肿瘤-外周混合指数、局部细胞组成熵、外侧边界中的肿瘤比例和肿瘤向外侧延伸程度。
6. 使用二维 Gaussian mixture model 对边界片段进行二分类，用于识别侵袭性边缘与非侵袭性边缘。
7. 使用反卷积细胞组成、表达差异和通路富集进行独立验证。

## 输入文件

运行配置中需要提供以下文件。

```text
niche_assignments.csv.gz
deconvolution_features.npz
<processed_data_dir>/<slide>/<slide>_processed.h5ad
```

`niche_assignments.csv.gz` 至少需要包含 `slide`、`barcode`、`array_row`、`array_col` 和 `niche` 列。

`deconvolution_features.npz` 需要包含 `ids`、`fractions` 和 `types` 数组。`ids` 需要与 niche assignments 的 index 对齐。该文件可以来自任意反卷积工具，只要提供每个 spot 的细胞比例矩阵。

每张 h5ad 需要包含 `obs_names`、`layers["counts"]`、`obsm["spatial"]` 和 `uns["spatial"][slide]`。

## 安装

推荐使用 conda 环境。

```bash
conda env create -f environment.yml
conda activate topology-boundary
```

也可以使用 pip。

```bash
python -m pip install -r requirements.txt
```

GO 和 KEGG 富集使用 gseapy 的 Enrichr 接口。首次运行需要网络连接。

## 配置和运行

复制示例配置并修改路径。

```bash
cp config/config.example.json config/config.local.json
python run_pipeline.py --config config/config.local.json
```

也可以只运行部分步骤。

```bash
python run_pipeline.py --config config/config.local.json --steps classify spatial
python run_pipeline.py --config config/config.local.json --steps compare plots
```

示例配置中的默认参数如下。

| 参数 | 说明 | 默认值 |
|---|---|---:|
| `inner_niche` | 肿瘤内侧边界 niche | `N2` |
| `outer_niche` | 肿瘤外侧边界 niche | `N5` |
| `tumor_threshold` | 肿瘤占位概率阈值 | `0.5` |
| `segment_tile_bins` | 边界片段的空间 tile 宽度 | `32` |
| `min_interface_component` | 保留的最小界面片段 spot 数 | `50` |
| `band_bins` | 计算局部拓扑特征的边界带宽 | `12` |
| `de_sample_per_class_per_slide` | 每张切片每类用于差异分析的 spot 数 | `5000` |

## 输出文件

主要输出位于配置中的 `output_dir`。

```text
N2N5_topology_boundary_segments.csv
N2N5_topology_boundary_spot_assignments.csv.gz
N2N5_topology_boundary_class_summary.csv
N2N5_topology_boundary_feature_summary.csv
N2N5_topology_boundary_spatial.pdf
topology_boundary_RCTD_composition_comparison.csv
topology_boundary_DE_filtered_log2FC025_padj005.csv
topology_boundary_enrichment/GO_BP_top20_summary.csv
topology_boundary_enrichment/KEGG_top20_summary.csv
topology_boundary_comparison.pdf
topology_boundary_KEGG_comparison.pdf
```

空间图为三张切片的 2×3 排版。上排为侵袭性样边界，下排为非侵袭性样边界。

## 结果解释和统计注意事项

侵袭性样边界的命名依据是拓扑特征综合方向，通常表现为肿瘤区域连续性下降、碎片化增强、局部混合程度升高或边界结构更加复杂。非侵袭性样边界表示相对连续和规则的边界拓扑表型。

`invasive_like_boundary` 和 `non_invasive_like_boundary` 是计算表型名称，不等同于病理学确认的浸润型和推挤型肿瘤边界。

- Visium HD bin 是空间采样单位，不等同于单个细胞。
- spot 之间存在空间自相关。spot 级 Wilcoxon 和 Mann-Whitney p 值适合探索性分析，正式研究建议使用边界片段或患者层面的伪 bulk、混合效应模型进行复核。
- 建议测试 `tumor_threshold`、`segment_tile_bins` 和 `band_bins` 的敏感性。
- 建议使用病理边界、肿瘤标记、EMT、ECM 和免疫抑制标记进行独立验证。
- 非侵袭性样边界中出现的神经退行性疾病 KEGG 名称可能由线粒体和氧化磷酸化基因驱动，不能直接解释为神经退行性疾病生物学。

## GitHub 发布建议

不要把 h5ad、npz、WSI、原始矩阵、密码或访问令牌提交到 GitHub。使用 `.gitignore` 排除大文件，并只上传代码、配置模板、README 和必要的小型示例结果。

```bash
git init
git add README.md run_pipeline.py src config requirements.txt environment.yml .gitignore results/.gitkeep
git commit -m "Add topology-defined tumor boundary analysis pipeline"
git branch -M main
git remote add origin https://github.com/<YOUR_ACCOUNT>/<YOUR_REPOSITORY>.git
git push -u origin main
```

建议使用 GitHub Personal Access Token 或 SSH key 完成认证。不要在脚本、配置文件或 commit 历史中保存账户密码。
