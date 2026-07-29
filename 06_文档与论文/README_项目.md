# IBD外周血数据分析平台

## 概述

本平台整合了GEO数据库中 **53个炎症性肠病(IBD)外周血数据集**，涵盖多种测序技术和数据类型。

## 数据集类型

| 类型 | 数量 | 说明 |
|------|------|------|
| 转录组芯片 | ~25 | Affymetrix, Illumina 表达谱芯片 |
| 转录组测序 | ~10 | RNA-seq 高通量测序 |
| DNA甲基化 | 1 | 850K 甲基化芯片 (GSE87648) |
| miRNA表达 | 2 | 小RNA测序 (GSE155302, GSE237994) |
| 单细胞测序 | 4 | scRNA-seq (GSE125527, GSE163314, GSE250488, GSE330122) |
| 蛋白质组 | 1 | SomaScan (GSE317366) |

## 目录结构

```
C:\7.22_GEO_IBD\
├── GSE100833\          # 各数据集文件夹
│   ├── GSE100833_expression_matrix.xlsx      # 表达矩阵
│   ├── GSE100833_sample_info.xlsx            # 样本信息
│   ├── GSE100833_expression_and_sample_info.xlsx  # 合并导出
│   └── DEG_results\                          # 差异分析结果 (如有)
├── GSE...
├── 脚本\
│   ├── GSE_NGS数据全套分析.R                  # NGS数据分析参考脚本
│   └── GSE_芯片数据全套分析.R                 # 芯片数据分析参考脚本
├── master_process.R                          # 主处理脚本
├── app.R                                     # Shiny交互式分析平台
├── index.html                                # HTML数据浏览平台
├── 启动平台.bat                              # 启动脚本
├── README.md                                 # 本文件
└── processing_log.txt                        # 处理日志
```

## 处理结果

### 已生成文件
- **88个Excel文件**，涵盖31个数据集的表达矩阵和样本信息
- 其中 **30个数据集** 有完整的表达矩阵
- **2个数据集** (GSE32273, GSE81961) 已完成差异表达分析
- 更多DEG分析正在进行中

### 已处理的数据集

有表达矩阵的数据集 (31个):
- GSE100833 (54715 probes x 1717 samples)
- GSE100922 (18547 x 42), GSE107865 (24351 x 22)
- GSE11499 (54675 x 11), GSE126124 (33297 x 176)
- GSE138009 (43267 x 443), GSE155301 (53801 x 12)
- GSE155302 (1978 x 12 miRNA), GSE159034 (21760 x 25)
- GSE161031 (57773 x 32), GSE169568 (11727 x 205)
- GSE171770, GSE177044 (63677 x 493)
- GSE186507 (56632 x 1030), GSE186963 (19572 x 72)
- GSE191331, GSE21231 (21176 x 40)
- GSE214600 (38925 x 403), GSE237994 (miRNA)
- GSE242140 (58341 x 20), GSE247146
- GSE274965, GSE317366 (SomaScan)
- GSE32148 (485577 x 48), GSE32149 (485577 x 73)
- GSE32273 (7752 x 132), GSE33943 (54675 x 58)
- GSE66824 (54715 x 66), GSE81961 (485512 x 40)
- GSE86434 (46835 x 251), GSE87648 (甲基化)

## 使用方法

### 1. HTML数据浏览平台 (最简单)
直接双击打开 `index.html`，在浏览器中浏览所有数据集。

### 2. Shiny交互式分析平台 (推荐)
```bash
Rscript -e "shiny::runApp('C:/7.22_GEO_IBD/app.R', port=3838, launch.browser=TRUE)"
```
或双击 `启动平台.bat`，选择选项1。

### 3. 重新运行数据处理
```bash
Rscript "C:/7.22_GEO_IBD/master_process.R"
```
或双击 `启动平台.bat`，选择选项3。

## 差异分析方法

- **芯片数据**: limma, |log2FC| > log2(1.5), P < 0.05
- **测序数据**: DESeq2, |log2FC| > log2(1.5), P < 0.05

## 平台功能

### Shiny App (app.R)
- 数据集概览与浏览
- 表达矩阵查看与下载
- 样本信息查看
- 差异分析结果可视化 (火山图)
- PCA分析
- 基因表达分布图
- 跨数据集基因搜索
- 数据集对比分析

### HTML平台 (index.html)
- 数据集卡片浏览
- 按类型筛选
- 搜索功能
- 数据集详情查看
- 汇总统计
- 图表展示

## 参考脚本

目录 `脚本/` 中有两个完整的分析脚本:
- `GSE_NGS数据全套分析.R` - DESeq2差异分析、PCA、趋势分析、富集分析、HTML报告
- `GSE_芯片数据全套分析.R` - limma差异分析、趋势分析、富集分析、HTML报告

## 依赖包

### R包
```
GEOquery, limma, DESeq2, writexl, readxl, dplyr, tidyr, tibble, ggplot2
shiny, DT, plotly, shinythemes, shinyWidgets
```

### 安装
```R
install.packages(c("writexl", "readxl", "dplyr", "tidyr", "ggplot2",
                   "shiny", "DT", "plotly", "shinythemes", "shinyWidgets"))
BiocManager::install(c("GEOquery", "limma", "DESeq2"))
```

## 项目信息
- 创建日期: 2026-07-24
- 数据来源: GEO (Gene Expression Omnibus)
- 疾病: 炎症性肠病 (IBD) - 克罗恩病(CD)和溃疡性结肠炎(UC)
- 样本类型: 外周血 (whole blood, PBMC)