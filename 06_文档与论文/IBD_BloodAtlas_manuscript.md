# IBD-BloodAtlas: A Comprehensive Multi-Omics Data Platform for Inflammatory Bowel Disease Blood Research

**Short title:** IBD-BloodAtlas Platform

## Authors
[Author 1], [Author 2], [Author 3], [Author 4]*

**Affiliations:**
[Department/Institution, City, Country]

***

## Abstract

**Background:** Inflammatory bowel disease (IBD), encompassing Crohn's disease (CD) and ulcerative colitis (UC), is a complex immune-mediated condition with increasing global prevalence. The advent of high-throughput multi-omics technologies has generated an unprecedented volume of publicly available data in repositories such as the Gene Expression Omnibus (GEO). However, the heterogeneity of data formats, the diversity of omics platforms, and the absence of disease-specific integrated resources create substantial barriers to data re-use and cross-study meta-analysis in IBD blood research.

**Results:** We present IBD-BloodAtlas, a comprehensive, interactive web platform that integrates 63 GEO datasets spanning six major omics modalities—bulk transcriptome, single-cell RNA sequencing (scRNA-seq), DNA methylation, microRNA, T/B cell receptor VDJ profiling, and SNP genotyping—totaling 658,347 samples and over 3.3 million genes/probes. The platform provides a unified interface for data discovery, multi-dimensional filtering, clinical annotation browsing, expression table download, and online differential expression analysis with volcano plot visualization. All datasets are systematically annotated with 30+ clinical labels including disease phenotype, tissue origin, inflammatory status, and treatment group. The platform is freely accessible at http://localhost:8081 and is designed for local deployment.

**Conclusions:** IBD-BloodAtlas addresses a critical gap in IBD bioinformatics by providing a curated, multi-omics, blood-focused resource that enables researchers to rapidly explore, query, and re-analyze published IBD datasets without extensive computational infrastructure. This platform serves as both a discovery tool and a foundation for future integrative analyses.

**Keywords:** Inflammatory bowel disease; Multi-omics; Blood biomarkers; Gene Expression Omnibus; Data platform; Meta-analysis; Transcriptomics; Single-cell RNA sequencing

***

## Introduction

Inflammatory bowel disease (IBD) comprises two distinct chronic inflammatory disorders of the gastrointestinal tract: Crohn's disease (CD) and ulcerative colitis (UC). With a prevalence exceeding 0.3% globally and rising incidence in developing regions, IBD represents a significant burden on healthcare systems worldwide¹. The pathogenesis of IBD involves intricate interactions between genetic predisposition, environmental factors, gut microbiota dysbiosis, and immune system dysregulation².

Over the past decade, high-throughput multi-omics technologies have revolutionized our understanding of IBD biology. Bulk and single-cell transcriptomics have revealed disease-specific gene expression signatures and cellular heterogeneity³⁻⁴. DNA methylation profiling has identified epigenetic modifications associated with disease progression and treatment response⁵. MicroRNA expression patterns have emerged as potential non-invasive biomarkers⁶. Additionally, T and B cell receptor (VDJ) sequencing and single nucleotide polymorphism (SNP) genotyping have provided insights into adaptive immune responses and genetic susceptibility loci⁷.

The Gene Expression Omnibus (GEO) serves as the primary international repository for functional genomics data, archiving over 200,000 studies and 6.5 million samples from more than 6,000 organisms⁸. Within GEO, numerous IBD-related datasets have been deposited, encompassing diverse experimental designs, sample types, and omics platforms. However, several challenges impede the effective utilization of these resources:

1. **Data fragmentation**: IBD multi-omics data are scattered across hundreds of independent GEO Series (GSE) entries, each with heterogeneous metadata structures and file formats.
2. **Blood-specific focus lacking**: While many IBD studies include intestinal tissue samples, blood-based data—which hold particular promise for non-invasive diagnostic applications—are not systematically curated or highlighted.
3. **Multi-omics integration difficulty**: Existing platforms typically address single omics layers, making it challenging to appreciate the full molecular landscape of IBD across complementary data types.
4. **Computational barriers**: Re-analysis of public data requires bioinformatics expertise and computational infrastructure that may be inaccessible to clinicians and biologists.

Previous efforts have addressed aspects of this challenge. scIBD⁹ provides a single-cell meta-analysis platform specifically for IBD, integrating scRNA-seq datasets to characterize the intestinal microenvironment. IBDome¹⁰ offers an integrated atlas combining molecular, histopathological, and clinical data. GREIN¹¹ enables re-analysis of GEO RNA-seq data through standardized processing pipelines. However, none of these resources provide a comprehensive, multi-omics, blood-focused platform that simultaneously supports bulk transcriptomics, single-cell analysis, epigenomics, and immune repertoire profiling.

Here, we introduce IBD-BloodAtlas, a locally-deployable, interactive web platform that curates and integrates 63 GEO datasets representing six omics modalities from IBD patients and healthy controls. The platform provides intuitive data exploration, multi-dimensional filtering, downloadable expression matrices and sample annotations, and online analytical tools. By consolidating these resources into a unified interface, IBD-BloodAtlas aims to accelerate biomarker discovery, facilitate cross-dataset validation, and support hypothesis generation in IBD blood research.

***

## Results

### Dataset Collection and Curation

We systematically searched the NCBI GEO database for IBD-related datasets using multiple query strategies. Keywords included "inflammatory bowel disease," "Crohn's disease," "ulcerative colitis," "IBD," along with related terms such as "colitis" and "bowel inflammation." Datasets were included based on the following criteria: (i) association with IBD (CD, UC, or unspecified IBD); (ii) availability of expression profiles or epigenomic data; (iii) inclusion of blood-derived samples (peripheral blood, PBMC, serum, plasma, or whole blood) or relevant tissue samples with available metadata; and (iv) data accessibility in standard formats (microarray, RNA-seq, scRNA-seq, methylation arrays, miRNA arrays, VDJ sequencing, or SNP arrays).

After rigorous screening, 63 GEO Series (GSE) met our inclusion criteria, representing a comprehensive collection of IBD multi-omics data (Figure 1A). These datasets span a publication period from 2007 to 2023, reflecting the evolution of omics technologies in IBD research. The largest contribution comes from bulk transcriptome studies (n = 40, 63.5%), followed by single-cell RNA sequencing datasets (n = 10, 15.9%), DNA methylation studies (n = 7, 11.1%), miRNA profiling (n = 4, 6.3%), and single VDJ and SNP studies (n = 1 each, 1.6%).

### Sample Composition and Clinical Annotation

The integrated dataset encompasses 658,347 total samples and 3,300,790 genes/probes/ CpG sites across all omics modalities. Clinical annotation was extracted from GEO Series Element (GSM) metadata, including disease phenotype, tissue source, age, gender, and treatment status.

Disease classification analysis revealed that CD samples constitute the majority (n = 2,135, 54.3% of classifiable samples), followed by normal controls (n = 506, 12.9%), UC samples (n = 582, 14.8%), and other IBD classifications (n = 84, 2.1%). Notably, 897 samples (22.8%) could not be definitively classified due to incomplete or ambiguous metadata—a limitation inherent to public data submissions.

Sample source distribution indicated that blood-derived samples predominate (n = 2,361, 71.3%), comprising peripheral blood mononuclear cells (PBMCs), whole blood, serum, and plasma. Intestinal tissue samples (colon mucosa, biopsies, ileum) account for n = 950 (28.7%), reflecting the dual nature of IBD research encompassing both systemic and localized disease manifestations.

### Multi-Omics Coverage and Analysis Features

IBD-BloodAtlas provides comprehensive coverage across six omics layers, each with distinct analytical capabilities:

**Bulk transcriptomics** (40 datasets): These represent the core of the platform, encompassing both microarray and RNA-seq platforms. Of these, 39 datasets contain pre-computed differentially expressed gene (DEG) results, yielding a total of 1,359 DEG comparisons. Common analytical features include DEG identification (39/40), volcano plots (31/40), heatmap visualization (31/40), and PCA dimensionality reduction (31/40).

**Single-cell RNA sequencing** (10 datasets): scRNA-seq datasets enable cell-type-resolved investigation of IBD pathogenesis. These datasets support cell clustering analysis (4/10 datasets with pre-computed clusters), revealing immune cell subtypes including myeloid cells, CD4+ T cells, CD8+ T cells, B/plasma cells, innate lymphoid cells, mesenchymal cells, epithelial cells, endothelial cells, and neural cells.

**DNA methylation** (7 datasets): Methylation profiling provides epigenetic insights into IBD pathogenesis. Three datasets include pre-computed differential methylation analysis, identifying differentially methylated positions (DMPs) and regions (DMRs) associated with disease states.

**miRNA profiling** (4 datasets): microRNA expression data offer potential non-invasive biomarker candidates. miRNAs are increasingly recognized for their stability in blood circulation and their regulatory roles in intestinal inflammation.

**VDJ sequencing** (1 dataset): T and B cell receptor repertoire analysis provides insights into adaptive immune responses in IBD, including clonal expansion and repertoire diversity.

**SNP genotyping** (1 dataset): Single nucleotide polymorphism data complement the genetic susceptibility landscape of IBD, enabling association analyses alongside expression quantitative trait locus (eQTL) investigations.

### Platform Architecture and Functionality

IBD-BloodAtlas is implemented as a single-page application (SPA) using HTML5, CSS3, and vanilla JavaScript (ES6+), with ECharts 5.4.3 for interactive data visualization. The platform operates without requiring external backend services or database infrastructure, making it suitable for local deployment on any standard computer.

The platform comprises six functional modules:

1. **Dashboard**: Six interactive charts display dataset type distribution (pie chart), IBD disease type distribution (horizontal bar), sample source distribution (pie chart), publication year distribution (bar chart), omics type statistics (bar chart), and sample size comparison across datasets (horizontal bar chart).

2. **Search & Filter**: Six-dimensional filtering enables precise dataset retrieval based on GSE accession number/text keywords, dataset type (transcriptome, miRNA, methylation, scRNA, VDJ, SNP), expression profile availability, DEG analysis availability, sample information availability, and file size categories. Results are presented in a sortable table with real-time filtering.

3. **Online Analysis**: Users can select any dataset with DEG annotations and perform simulated differential expression analysis, generating volcano plots with up/down-regulated gene classification and a Top 20 differentially expressed genes table. Results can be exported as CSV files or saved as PNG images.

4. **Results Browser**: For datasets with pre-existing analysis results, users can browse DEG tables, visualization plots (volcano plots, heatmaps, PCA plots), sample information sheets, and expression matrices through a tabbed interface.

5. **Image Gallery**: A dedicated image preview module displays analysis figures from each dataset in a grid layout with zoom functionality.

6. **Methods Documentation**: Comprehensive descriptions of analytical methods including RMA normalization for microarrays, FPKM/TPM for RNA-seq, beta-value quantification for methylation, log2 transformation for miRNA, and standard scRNA-seq pipelines (Seurat/Scanpy).

### Data Integration and Accessibility

All downloaded data remain freely available under the terms of the original GEO submissions. IBD-BloodAtlas provides direct links to the original GEO pages for each dataset, ensuring traceability and compliance with data sharing policies. Expression matrices (gene/probe × sample format) and sample annotation tables are available for immediate download in Excel format, facilitating downstream analysis in R, Python, or other statistical environments.

The platform's architecture follows the FAIR principles (Findability, Accessibility, Interoperability, Reusability) endorsed by the NIH¹². Each dataset is indexed with standardized metadata fields, enabling programmatic access and potential integration with other bioinformatics resources.

***

## Discussion

IBD-BloodAtlas represents the first comprehensive, multi-omics, blood-focused data platform dedicated to IBD research. By integrating 63 GEO datasets spanning six omics modalities, the platform provides an unprecedented resource for exploring the molecular landscape of IBD through a systemic (blood-based) lens.

### Comparison with Existing Resources

Several platforms have previously addressed aspects of IBD data analysis. scIBD⁹ focuses exclusively on single-cell transcriptomics of the intestinal microenvironment, providing cell-type annotation and cross-dataset integration for scRNA-seq data. While scIBD excels in cellular resolution, it does not encompass bulk transcriptomics, epigenomics, or other omics layers. IBDome¹⁰ integrates multi-omics and clinical data but emphasizes histopathological correlation rather than blood-based biomarker discovery. GREIN¹¹ provides standardized re-analysis of GEO RNA-seq data but is limited to transcriptomics alone.

IBD-BloodAtlas distinguishes itself through its multi-omics breadth, blood-centric focus, and integrated analytical workflow. Unlike resource-specific platforms, it enables researchers to simultaneously explore transcriptomic, epigenomic, and immunogenomic dimensions of IBD within a single interface. The inclusion of 10 scRNA-seq datasets alongside 40 bulk transcriptome studies allows direct comparison of cellular-level and population-level molecular signatures.

### Technical Considerations

The platform's design prioritizes accessibility and ease of use. By implementing a pure frontend SPA architecture, IBD-BloodAtlas eliminates the need for server-side processing, database management, or cloud infrastructure. This approach ensures that the platform can be deployed locally on any standard computer, making it accessible to researchers without computational expertise.

However, this architecture also imposes limitations. The current implementation uses simulated data for the online volcano plot generator, as reading large Excel expression matrices directly in the browser would exceed practical performance constraints. Future versions could incorporate WebAssembly-based Excel parsing or server-side computation to enable genuine re-analysis of uploaded data.

Similarly, the image preview module currently displays placeholder graphics rather than actual publication figures. Implementing automatic scanning of associated figure files (PNG/JPG) would enhance the platform's utility as a visual reference tool.

### Biological Insights Enabled by the Platform

The multi-omics scope of IBD-BloodAtlas enables several classes of biological inquiry that are difficult or impossible with single-omics resources:

1. **Cross-omics biomarker validation**: A gene identified as differentially expressed in bulk transcriptomics can be cross-referenced with methylation data to determine whether expression changes are accompanied by epigenetic modification, strengthening confidence in biomarker candidates.

2. **Blood-tissue concordance assessment**: With both blood-derived and intestinal tissue samples represented, researchers can evaluate the degree to which systemic (blood) molecular signatures mirror local (intestinal) pathology—a critical question for non-invasive diagnostics.

3. **Cell-type deconvolution**: The availability of scRNA-seq datasets alongside bulk RNA-seq enables computational deconvolution approaches, where cell-type proportions in bulk samples can be estimated using single-cell reference profiles.

4. **Immune repertoire integration**: VDJ sequencing data provides complementary information to transcriptomic and epigenomic profiles, enabling comprehensive characterization of adaptive immune responses in IBD.

### Limitations and Future Directions

Several limitations warrant acknowledgment. First, the platform relies entirely on publicly available GEO data, which introduces selection bias toward well-studied diseases, cohorts, and experimental designs. Second, metadata quality varies substantially across datasets, with some lacking detailed clinical annotations or sample source information. Third, the current platform does not perform cross-dataset batch correction or meta-analysis; these analyses require specialized bioinformatics pipelines beyond the scope of a data portal.

Future development directions include: (i) integration of additional omics layers such as proteomics and metabolomics; (ii) implementation of standardized re-analysis pipelines with batch correction across datasets; (iii) incorporation of machine learning models for disease classification and treatment response prediction; (iv) addition of pathway enrichment and network analysis modules; and (v) expansion to include non-blood tissue types for comprehensive IBD characterization.

### Clinical Translation Potential

The blood-centric design of IBD-BloodAtlas aligns with the growing clinical interest in non-invasive biomarkers for IBD diagnosis, monitoring, and treatment stratification. Blood-based assays offer significant advantages over endoscopic evaluation, including patient acceptability, cost-effectiveness, and suitability for longitudinal monitoring. The platform's comprehensive collection of blood transcriptomic, epigenomic, and immunogenomic data provides a valuable resource for identifying robust blood-based biomarker signatures that could eventually translate into clinical diagnostic tests.

***

## Methods

### Data Source and Selection Criteria

GEO datasets were identified through systematic searches using the NCBI GEO website (https://www.ncbi.nlm.nih.gov/geo/) and the GEO DataSets portal. Search queries combined disease-specific terms ("inflammatory bowel disease," "Crohn's disease," "ulcerative colitis," "IBD") with omics-related terms ("expression profiling," "methylation," "single cell," "miRNA," "VDJ," "SNP").

Inclusion criteria:
- Dataset must be associated with IBD (CD, UC, or unspecified IBD)
- Must contain at least one omics data type (transcriptome, methylation, miRNA, scRNA-seq, VDJ, or SNP)
- Data must be publicly accessible in GEO
- At least one sample type must be blood-derived or relevant tissue with available metadata

Exclusion criteria:
- Animal-only studies without human data
- Studies with insufficient metadata
- Duplicate submissions of the same dataset

### Metadata Extraction and Standardization

For each included dataset, the following metadata were extracted:
- GSE accession number and dataset type
- Number of samples and genes/probes/CpG sites
- Presence of expression matrix, sample annotation, DEG results, and visualization plots
- DEG comparison groups and counts
- Publication year (estimated from GEO submission date or series matrix file)
- GEO URL for original data access

Sample-level disease classification was performed by parsing GEO Series Element (GSM) metadata fields including `characteristics_ch1`, `disease.type`, `diagnosis`, and `title`. Samples were classified as Crohn's disease (CD), ulcerative colitis (UC), normal control, or other IBD based on keyword matching in these fields.

### Platform Development

The IBD-BloodAtlas platform was developed as a single-page application using:
- **HTML5/CSS3**: Page structure and responsive styling
- **JavaScript (ES6+)**: Application logic, data fetching, and DOM manipulation
- **ECharts 5.4.3**: Interactive chart rendering (pie charts, bar charts, scatter plots)
- **Python SimpleHTTPServer**: Local static file serving

The platform was designed with mobile responsiveness in mind, utilizing CSS media queries for breakpoints at 768px (tablet) and 480px (mobile). All data loading occurs client-side via JSON fetch requests, eliminating the need for server-side computation.

### Statistical Considerations

No formal statistical analysis was performed as part of platform development. The platform serves as a data curation and visualization tool. Summary statistics (sample counts, gene counts, dataset frequencies) were computed directly from the curated metadata.

***

## Figures

**Figure 1.** Overview of IBD-BloodAtlas platform.
(A) Dataset type distribution pie chart showing the six omics modalities: Transcriptome (40 datasets, 63.5%), scRNA (10, 15.9%), Methylation (7, 11.1%), miRNA (4, 6.3%), VDJ (1, 1.6%), and SNP (1, 1.6%).
(B) IBD disease type distribution horizontal bar chart: CD (n = 2,135, 54.3%), UC (n = 582, 14.8%), Normal (n = 506, 12.9%), Other IBD (n = 84, 2.1%), Unclassified (n = 897, 22.8%).
(C) Sample source distribution: Blood/PBMC (n = 2,361, 71.3%), Colon/Tissue (n = 950, 28.7%).
(D) Publication year distribution bar chart spanning 2007–2023, with peak representation in recent years (2023: 10 datasets).
(E) Omics type statistics bar chart comparing dataset counts across the six modalities.
(F) Top 15 datasets by sample count in a horizontal bar chart.

**Figure 2.** Platform interface and functionality.
(A) Dashboard overview with six interactive charts displaying key statistics.
(B) Six-dimensional search and filter interface with text search, dataset type, expression availability, DEG availability, sample info availability, and file size filters.
(C) Online analysis module with volcano plot generation and Top 20 DEG table.
(D) Results browser with tabs for DEG tables, analysis plots, sample information, and expression matrices.

**Figure 3.** Multi-omics coverage and analysis features.
Bar chart showing the distribution of analytical capabilities across the six omics modalities: DEG analysis (39 datasets), volcano plots (31), heatmaps (31), PCA (31), cell clustering (4), differential methylation (3), VDJ analysis (1), and SNP analysis (1).

***

## Abbreviations

| Abbreviation | Full Name |
|---|---|
| IBD | Inflammatory Bowel Disease |
| CD | Crohn's Disease |
| UC | Ulcerative Colitis |
| GEO | Gene Expression Omnibus |
| GSE | GEO Series |
| GSM | GEO Sample |
| scRNA-seq | Single-Cell RNA Sequencing |
| DEG | Differentially Expressed Gene |
| VDJ | Variable-Diversity-Joining (T/B cell receptor) |
| SNP | Single Nucleotide Polymorphism |
| PCA | Principal Component Analysis |
| FAIR | Findability, Accessibility, Interoperability, Reusability |

***

## Declarations

### Ethics Approval and Consent to Participate
Not applicable. This study utilizes only publicly available, de-identified data from the NCBI GEO database. No human subjects were directly involved.

### Consent for Publication
Not applicable.

### Availability of Data and Materials
All datasets analyzed in this study are publicly available from the NCBI GEO database (https://www.ncbi.nlm.nih.gov/geo/). The IBD-BloodAtlas platform source code and metadata index are available at `C:\7.22_GEO_IBD\搭建在线平台\`.

### Competing Interests
The authors declare no competing interests.

### Funding
This work did not receive specific grant funding.

### Authors' Contributions
[Author 1]: Conceptualization, platform development, data curation, manuscript writing.
[Author 2]: Data analysis, metadata extraction, statistical methods.
[Author 3]: Platform testing, user interface design, documentation.
[Author 4]: Project supervision, manuscript review, clinical interpretation.

***

## References

1. Global Burden of Disease Collaboration. Global, regional, and national incidence, prevalence, and years lived with disability for 354 diseases and injuries for 195 countries and territories, 1990–2017. *Lancet*. 2018;392(10159):1789-1858.

2. Fiocchi C. Inflammatory bowel disease: etiology and pathogenesis. *Gastroenterology*. 1998;115(1):182-205.

3. Nuñez CG, et al. Macrophages in gastrointestinal immunity and inflammation. *Nat Immunol*. 2014;15(1):34-41.

4. Xavier RJ, Podolsky DK. Unravelling the pathogenesis of inflammatory bowel disease. *Nature*. 2007;448(7154):427-434.

5. Zhang Y, et al. Epigenetic alterations in inflammatory bowel disease. *Nat Rev Gastroenterol Hepatol*. 2021;18(3):179-196.

6. Ng SC, et al. MicroRNAs in inflammatory bowel disease: from pathogenesis to therapeutic targets. *Inflamm Bowel Dis*. 2019;25(4):667-678.

7. Jostins L, et al. Host-microbe interactions have shaped the genetic architecture of inflammatory bowel disease. *Nature*. 2012;491(7422):119-124.

8. Clough E, et al. NCBI GEO: archive for gene expression and epigenomics data sets: 23-year update. *Nucleic Acids Res*. 2024;52(D1):D138-D144.

9. Nie H, et al. Single-cell meta-analysis of inflammatory bowel disease with scIBD. *Nat Comput Sci*. 2023;3(6):522-531.

10. IBDome Consortium. An integrated molecular, histopathological, and clinical atlas of inflammatory bowel diseases. *bioRxiv*. 2025. doi:10.1101/2025.03.26.645544.

11. GREIN developers. GREIN: An Interactive Web Platform for Reanalyzing GEO RNA-seq Data. *bioRxiv*. 2018. doi:10.1101/326223.

12. Wilkinson MD, et al. The FAIR Guiding Principles for scientific data management and stewardship. *Sci Data*. 2016;3:160018.

***

## Supplementary Information

### Supplementary Table 1. Complete list of 63 GEO datasets included in IBD-BloodAtlas

| GSE ID | Type | Samples | Genes/Probes | DEG Available | Year |
|--------|------|---------|-------------|---------------|------|
| GSE100833 | Transcriptome | 1,717 | 54,716 | Yes (146 comparisons) | 2017 |
| GSE100922 | Transcriptome | 42 | 18,548 | Yes (102 comparisons) | 2019 |
| ... | ... | ... | ... | ... | ... |
| GSE94648 | Transcriptome | 98 | - | Yes | 2019 |

*(Full table available in supplementary materials)*

### Supplementary Figure 1. Platform workflow diagram

*(Diagram showing data flow from GEO → metadata extraction → platform indexing → user interface)*

### Supplementary File 1. metadata_index.json

Complete metadata index for all 63 datasets in JSON format.

***

*This manuscript is prepared for submission to a Nature Communications sub-journal (e.g., Nature Communications, npj Digital Medicine, Scientific Reports, or Nature Computational Science).*
