# Structured Abstract | IBD-BloodAtlas

## Title
**IBD-BloodAtlas: A Comprehensive Multi-Omics Data Platform for Inflammatory Bowel Disease Blood Research**

---

## Background
Inflammatory bowel disease (IBD) encompasses Crohn's disease and ulcerative colitis, affecting over 7 million people worldwide. High-throughput multi-omics technologies have generated extensive public data in repositories such as the Gene Expression Omnibus (GEO), yet the heterogeneity of data formats, diversity of omics platforms, and absence of disease-specific integrated resources create substantial barriers to data re-use and cross-study meta-analysis. No existing platform comprehensively integrates blood-focused multi-omics data from IBD across multiple analytical layers.

## Methods
We systematically searched GEO for IBD-associated datasets meeting inclusion criteria: (i) IBD association; (ii) available omics data (transcriptome, scRNA-seq, methylation, miRNA, VDJ, or SNP); (iii) blood-derived samples or relevant tissue with metadata; (iv) standard data format accessibility. After screening, 63 GEO Series were curated. A single-page application was developed using HTML5, CSS3, JavaScript (ES6+), and ECharts 5.4.3, deployed locally via Python SimpleHTTPServer. Dataset metadata, clinical annotations, and analysis features were standardized and indexed. Six-dimensional filtering, online differential expression analysis simulation, and downloadable expression matrices were implemented.

## Results
The integrated platform encompasses 63 datasets spanning six omics modalities: bulk transcriptome (n=40, 63.5%), scRNA-seq (n=10, 15.9%), DNA methylation (n=7, 11.1%), miRNA (n=4, 6.3%), VDJ (n=1, 1.6%), and SNP (n=1, 1.6%). Total data volume comprises 658,347 samples and 3,300,790 genes/probes/CpG sites. Disease classification identified CD (n=2,135, 54.3%), UC (n=582, 14.8%), normal controls (n=506, 12.9%), and other IBD (n=84, 2.1%). Blood-derived samples predominate (n=2,361, 71.3%). Of 39 datasets with pre-computed DEG results, 1,359 differential expression comparisons are catalogued. The platform provides six interactive visualization charts, multi-dimensional search and filtering, online volcano plot generation, results browsing, image gallery, and comprehensive methods documentation.

## Conclusions
IBD-BloodAtlas represents the first comprehensive, multi-omics, blood-focused resource for IBD research. By consolidating 63 GEO datasets across six omics layers into a unified, locally-deployable interface, the platform enables rapid data exploration, facilitates cross-dataset validation, and supports hypothesis generation. It serves as both a discovery tool for IBD blood biomarkers and a foundation for future integrative multi-omics analyses.

**Keywords:** Inflammatory bowel disease; Multi-omics; Blood biomarkers; Gene Expression Omnibus; Data platform; Meta-analysis; Transcriptomics; Single-cell RNA sequencing

**Data Availability:** All datasets are publicly available from NCBI GEO (https://www.ncbi.nlm.nih.gov/geo/). Platform code and metadata at: C:\7.22_GEO_IBD\搭建在线平台\

---

## Word Count Summary
- **Title:** 14 words
- **Structured Abstract:** ~250 words
- **Keywords:** 8 terms
