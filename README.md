# IBD-BloodOmics 源代码分类包

> 本文件夹包含构建 IBD-BloodOmics 在线分析平台的全部代码，按功能模块分类整理。
> 总计 **224** 个文件
> 打包时间: 2026-07-29

---

## 目录结构

### 01_Shiny应用 (91 个文件)
部署版 Shiny Web 应用主程序及配套数据文件

```
├── app.R                          # Shiny 主应用（UI + Server）
├── metadata_index.json            # 52 个数据集元数据索引
├── deg_data.json                  # DEG 差异基因数据
├── gene_names.json                # 基因名称映射表
├── clinical_roc_data.json         # ROC 诊断分析数据
├── deg_comparison_mapping.json    # DEG 比较组映射
├── www/                           # 静态资源（84 张分析图表）
│   └── plots/GSE*/                # 各数据集的 heatmap/PCA/volcano
└── rsconnect/                     # shinyapps.io 部署配置
```

### 02_R数据处理脚本 (44 个文件)
R 语言数据处理脚本：基因ID转换、DEG分析、甲基化/单细胞处理、元数据管理

```
├── 基因ID转换/      # Ensembl/GPL 探针 → 基因 Symbol 转换 (11 个脚本)
├── DEG差异分析/     # limma 差异基因分析 pipeline (10 个脚本)
├── 数据处理/        # 甲基化/单细胞/新数据集处理 + 修复脚本 (18 个脚本)
└── 元数据与下载/    # GEO 元数据下载与校验 (6 个脚本)
```

### 03_Python数据处理脚本 (31 个文件)
Python 语言数据处理脚本：数据探索、统计计算、验证检查、元数据生成

```
├── 数据探索/      # GEO 数据探索与扫描 (11 个脚本)
├── 统计计算/      # 样本/基因统计计算 (11 个脚本)
├── 数据验证/      # DEG/特征/元数据验证 (4 个脚本)
└── 元数据与构建/  # Dashboard 统计与元数据生成 (5 个脚本)
```

### 04_分析流水线 (4 个文件)
完整分析流水线脚本：NGS/芯片数据全套分析、主流程控制、依赖安装

```
├── GSE_NGS数据全套分析.R     # NGS 测序数据完整分析流程
├── GSE_芯片数据全套分析.R    # 芯片数据完整分析流程
├── master_process.R          # 主流程控制脚本
└── install_epic.R            # 依赖包安装脚本
```

### 05_平台搭建与部署 (18 个文件)
平台搭建、ShinyApps 部署配置、元数据生成、服务器启动脚本

```
├── deploy_to_shinyapps.R          # shinyapps.io 部署脚本
├── shiny_deploy_config.R          # 部署配置
├── shiny_deploy_guide.md          # 部署指南
├── generate_metadata.R            # 元数据生成
├── generate_metadata_fast.R       # 元数据快速生成
├── gen_deg_map.R                  # DEG 映射生成
├── start_server.py                # 本地服务器启动
├── run_server.py                  # 服务器运行
├── app_R_早期版本.R               # 早期 app.R 版本
├── index_早期版本.html            # 早期 HTML 版本
├── metadata_index_*.json          # 早期元数据版本
├── dashboard_stats.json           # Dashboard 统计
├── stats_summary.json             # 统计摘要
└── 启动*.bat                      # Windows 启动脚本
```

### 06_文档与论文 (23 个文件)
项目文档、论文手稿、参考文献、交接文档、投稿材料

```
├── IBD_BloodOmics_manuscript_v2.md/docx   # 论文手稿 v2
├── IBD_BloodOmics_Nature_style.md/docx    # Nature 格式手稿
├── IBD_BloodAtlas_manuscript*.md/docx     # 早期手稿
├── Abstract_Structured.md                # 结构化摘要
├── FINAL_REPORT.md                       # 最终报告
├── 交接文档.md                            # 项目交接文档
├── 投稿材料清单.md                        # 投稿材料清单
├── 借鉴文献*.pdf                         # 参考文献及翻译
├── 副本核对GEO数据集.xlsx                # 数据集核对表
└── README_*.md                           # 项目说明
```

### 07_开发测试脚本 (13 个文件)
开发过程中的测试与验证脚本：组织来源核查、图表测试、模块测试、元数据更新

```
├── check_types.R              # 数据集类型分布核查
├── check_tissue*.R            # 组织来源核查 (5 个版本)
├── check_series_matrix.R      # GEO 系列矩阵检查
├── check_more_tissue.R        # 补充组织核查
├── test_all_modules.R         # 全模块功能测试
├── test_charts.R/test_charts2.R  # 图表渲染测试
├── test_pie.R                 # 饼图标签测试
├── update_tissue_source.R     # 元数据组织来源字段更新
└── rerun_deg_gse237994.R      # GSE237994 DEG 重跑
```

---

## 项目概述

**IBD-BloodOmics** 是一个基于 R Shiny 构建的炎症性肠病 (IBD) 血液组学在线分析平台，
整合了来自 GEO 的 52 个外周血多组学数据集，涵盖转录组、单细胞、甲基化、miRNA、VDJ、SNP 六种组学类型。

## 在线访问

- **应用地址**: https://ibdbioinfo.shinyapps.io/IBD-BloodOmics-v3/

## 技术栈

- **前端/UI**: R Shiny + bslib + shinydashboard
- **可视化**: ggplot2 + plotly + DT
- **数据处理**: R (limma, Seurat) + Python (pandas)
- **部署**: shinyapps.io

## 数据来源

- **原始数据**: C:\7.22_GEO_IBD\ (52 个 GSE 数据集)
- **部署目录**: C:\ibd_deploy\
- **源代码包**: C:\IBD-BloodOmics-SourceCode\ (本文件夹)
