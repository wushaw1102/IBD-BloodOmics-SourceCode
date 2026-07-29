# GSE3365: PBMC transcriptome — CD vs UC vs Control (PBMC)
# PMID:16436634 | GPL96 (Affymetrix U133A) | 127 samples
rm(list=ls()); setwd("G:/溃结数据库/3365-全血PBMC-芯片【血液】")

suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(ggplot2); library(ggrepel); library(patchwork)
  library(pheatmap); library(dplyr); library(tidyr); library(tibble); library(writexl); library(base64enc); library(readxl)
  library(clusterProfiler); library(org.Hs.eg.db)
})

png_b64 <- function(path, w=NULL, h=NULL) {
  if(!file.exists(path)) return("")
  raw <- readBin(path, "raw", file.info(path)$size)
  s <- if(!is.null(w)) sprintf('style="max-width:%spx;max-height:%spx;"',w,h) else 'style="max-width:100%;"'
  sprintf('<img src="data:image/png;base64,%s" %s>', base64encode(raw), s)
}

# ============ Part 1: Load ============
cat("=== Part 1 ===\n")
eSet <- getGEO(filename="GSE3365_series_matrix.txt.gz", getGPL=FALSE)
exp <- exprs(eSet); pd <- pData(eSet)
cat(sprintf("Expression: %.0f probes x %d samples, range: %.3f-%.0f\n", nrow(exp), ncol(exp), min(exp), max(exp)))
if(max(exp,na.rm=TRUE)>100){cat("log2 transform\n"); exp <- log2(exp+1)}else{cat("already log2\n")}

# Groups from source_name_ch1
source_name <- as.character(pd$source_name_ch1)
group_label <- case_when(
  grepl("Normal", source_name) ~ "Control",
  grepl("Crohn", source_name) ~ "CD",
  grepl("Ulcerative", source_name) ~ "UC",
  TRUE ~ NA_character_)
Group <- factor(group_label, levels=c("Control","UC","CD"))
cat("Group:\n"); print(table(Group))

# Boxplot
exp_long <- as.data.frame(exp) %>% rownames_to_column("Probe") %>% pivot_longer(-Probe, names_to="Sample", values_to="Expression")
ggsave("boxplot_all_samples.pdf",
  ggplot(exp_long, aes(x=Sample,y=Expression)) + geom_boxplot(fill="lightblue",outlier.size=0.2,alpha=0.7) +
    theme_bw()+theme(axis.text.x=element_text(angle=90,hjust=1,size=3))+labs(title="GSE3365 PBMC (n=127)"),width=22,height=6)
ggsave("boxplot_all_samples.png", last_plot(), width=22, height=6, dpi=200)
save(pd, exp, Group, file="step1output.Rdata"); cat("step1 done\n")

# ============ Part 2: Annotation ============
cat("=== Part 2 ===\n")
load("step1output.Rdata")

gpl <- read.delim("GPL96-57554.txt", comment.char="#", stringsAsFactors=FALSE)
ids_raw <- data.frame(probe=gpl$ID, symbol_raw=gpl$Gene.Symbol, stringsAsFactors=FALSE)
ids_raw$symbol <- sapply(strsplit(ids_raw$symbol_raw, " /// "), `[`, 1)
ids_raw <- ids_raw[!is.na(ids_raw$symbol) & ids_raw$symbol!="",]
ids_raw <- ids_raw[!duplicated(ids_raw$probe),]
cat("Mapped:", nrow(ids_raw), "\n")

lookup <- setNames(ids_raw$symbol, ids_raw$probe)
matched <- lookup[rownames(exp)]
cat(sprintf("Match: %d/%d (%.1f%%)\n", sum(!is.na(matched)),length(matched),sum(!is.na(matched))/length(matched)*100))
matched[is.na(matched)] <- rownames(exp)[is.na(matched)]
rownames(exp) <- matched
if(any(duplicated(rownames(exp)))) exp <- avereps(exp, ID=rownames(exp))
cat(sprintf("Genes: %d\n", nrow(exp)))

si <- data.frame(Sample=colnames(exp), Group=Group, stringsAsFactors=FALSE); rownames(si) <- colnames(exp)
save(exp, si, Group, file="step2output.Rdata"); cat("step2 done\n")

# ============ Part 3: PCA ============
cat("=== Part 3 ===\n")
exp_z <- t(scale(t(exp))); exp_z <- exp_z[complete.cases(exp_z),]
exp_df <- as.data.frame(exp) %>% cbind(Gene=rownames(.),.)
writexl::write_xlsx(list(Expression_Matrix=exp_df, SampleInfo=si), "表达谱和样本信息和芯片平台.xlsx")
exp_z_df <- as.data.frame(exp_z) %>% cbind(Gene=rownames(.),.)
writexl::write_xlsx(list(Zscore=exp_z_df, SampleInfo=si), "表达谱_Zscore标准化和样本信息.xlsx")

pca_res <- prcomp(t(exp_z), scale.=FALSE)
pve1 <- round(100*summary(pca_res)$importance[2,1],1); pve2 <- round(100*summary(pca_res)$importance[2,2],1)
pca_sc <- as.data.frame(pca_res$x); pca_sc$Group <- Group

gc <- c("Control"="#2E9FDF","UC"="#E7B800","CD"="#E74C3C")
p1a <- ggplot(pca_sc,aes(PC1,PC2,color=Group))+geom_point(alpha=0.7,size=2.5)+stat_ellipse(level=0.95)+
  scale_color_manual(values=gc)+labs(x=paste0("PC1(",pve1,"%)"),y=paste0("PC2(",pve2,"%)"),title="A  PCA — PBMC (n=127)")+
  theme_bw()+theme(legend.position="bottom",plot.title=element_text(face="bold"))
dd <- data.frame(Group=names(table(Group)),Count=as.integer(table(Group)))
dd$Group <- factor(dd$Group,levels=levels(Group))
p1b <- ggplot(dd,aes(Group,Count,fill=Group))+geom_col(width=0.5,color="black",linewidth=0.3)+
  geom_text(aes(label=Count),vjust=-0.5,size=5,fontface="bold")+scale_fill_manual(values=gc,guide="none")+
  labs(title="B  Sample Distribution",y="Count",x="")+theme_bw()+ylim(0,max(dd$Count)*1.25)+theme(plot.title=element_text(face="bold"))
fig1 <- p1a/p1b+plot_layout(heights=c(2,1))+plot_annotation(title="Figure 1. GSE3365 PBMC Transcriptome",theme=theme(plot.title=element_text(face="bold",size=14)))
ggsave("Figure1_Study_Overview.pdf",fig1,width=10,height=9); ggsave("Figure1_Study_Overview.png",fig1,width=10,height=9,dpi=200)
cat("Figure1 saved\n")

# ============ Part 4: DEG ============
cat("=== Part 4 ===\n")
run_deg <- function(ctr_grp, test_grp, label, odir) {
  dir.create(odir,showWarnings=FALSE,recursive=TRUE)
  keep <- Group %in% c(ctr_grp, test_grp); e <- exp[,keep]
  g <- relevel(droplevels(Group[keep]), ref=ctr_grp)
  design <- model.matrix(~g); fit <- lmFit(e,design) %>% eBayes()
  deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
  deg$FC <- 2^deg$logFC
  deg$change <- "NS"; deg$change[deg$P.Value<0.05 & deg$logFC>log2(1.5)] <- "Up"; deg$change[deg$P.Value<0.05 & deg$logFC< -log2(1.5)] <- "Down"
  nu<-sum(deg$change=="Up"); nd<-sum(deg$change=="Down")
  cat(sprintf("  %s: Up=%d Down=%d\n",label,nu,nd))
  tu<-deg%>%filter(change=="Up")%>%arrange(P.Value)%>%slice_head(n=15)
  td<-deg%>%filter(change=="Down")%>%arrange(P.Value)%>%slice_head(n=15)
  xm<-max(abs(deg$logFC),na.rm=TRUE)*1.05
  p<-ggplot(deg,aes(logFC,-log10(P.Value),color=change))+geom_point(alpha=0.35,size=2)+
    scale_color_manual(values=c("Down"="#42B1DA","NS"="grey85","Up"="#DD7077"),guide="none")+
    geom_vline(xintercept=c(-log2(1.5),log2(1.5)),lty=4,linewidth=0.5)+geom_hline(yintercept=-log10(0.05),lty=4,linewidth=0.5)+
    geom_text_repel(data=bind_rows(tu,td),aes(label=gene),size=2.2,max.overlaps=12)+
    xlim(-xm,xm)+theme_bw()+labs(x="log2(FC)",y="-log10(P)",title=label,subtitle=paste0("Up:",nu," Down:",nd))+
    theme(plot.title=element_text(face="bold",size=9))
  ggsave(file.path(odir,"volcano.pdf"),p,width=8,height=6); ggsave(file.path(odir,"volcano.png"),p,width=8,height=6,dpi=200)
  writexl::write_xlsx(deg,file.path(odir,"DEG_results.xlsx"))

  # Enrichment
  s2e <- bitr(deg$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
  deg <- left_join(deg, s2e, by=c("gene"="SYMBOL"))
  gene_diff <- deg$ENTREZID[deg$change!="NS"]; gene_diff <- gene_diff[!is.na(gene_diff)]
  if(length(gene_diff)>=10){
    ekk <- tryCatch({e<-enrichKEGG(gene_diff,organism='hsa');setReadable(e,org.Hs.eg.db,"ENTREZID")},error=function(e)NULL)
    ego <- tryCatch(enrichGO(gene_diff,OrgDb=org.Hs.eg.db,ont="ALL",readable=TRUE),error=function(e)NULL)
    if(!is.null(ekk)&&nrow(ekk@result)>0){rk<-ekk@result%>%mutate(HR=sapply(strsplit(GeneRatio,"/"),function(x)as.numeric(x[1])/as.numeric(x[2])),nlp=-log10(pvalue));tk<-rk%>%arrange(pvalue)%>%slice_head(n=10);ggplot(rk,aes(HR,nlp,size=Count,fill=nlp))+geom_point(shape=21,alpha=0.8,color="black")+scale_size_continuous(range=c(1,10))+scale_fill_gradient(low="yellow",high="red")+theme_classic()+geom_text_repel(data=tk,aes(label=Description),size=3,max.overlaps=10)+labs(title=paste(label,"-KEGG"))+theme(plot.title=element_text(hjust=0.5));ggsave(file.path(odir,"KEGG_enrichment.pdf"),width=8,height=8);ggsave(file.path(odir,"KEGG_enrichment.png"),width=8,height=8,dpi=200)}
    if(!is.null(ego)&&nrow(ego@result)>0){rg<-ego@result%>%mutate(HR=sapply(strsplit(GeneRatio,"/"),function(x)as.numeric(x[1])/as.numeric(x[2])),nlp=-log10(pvalue));tg<-rg%>%group_by(ONTOLOGY)%>%arrange(pvalue,.by_group=TRUE)%>%slice_head(n=10)%>%ungroup();ggplot(rg,aes(HR,nlp,size=Count,fill=nlp))+geom_point(shape=21,alpha=0.8,color="black")+scale_size_continuous(range=c(1,8))+scale_fill_gradient(low="yellow",high="red")+theme_classic()+geom_text_repel(data=tg,aes(label=Description),size=2.5,max.overlaps=10)+facet_grid(ONTOLOGY~.,scales="free_y",space="free_y")+labs(title=paste(label,"-GO"))+theme(plot.title=element_text(hjust=0.5));ggsave(file.path(odir,"GO_enrichment.pdf"),width=8,height=12);ggsave(file.path(odir,"GO_enrichment.png"),width=8,height=12,dpi=200)}
    el<-list();if(!is.null(ego)&&nrow(ego@result)>0)el[["GO"]]<-ego@result;if(!is.null(ekk)&&nrow(ekk@result)>0)el[["KEGG"]]<-ekk@result;if(length(el)>0)writexl::write_xlsx(el,file.path(odir,"enrichment.xlsx"))
  }
  return(list(deg=deg, nu=nu, nd=nd))
}

r1 <- run_deg("Control","CD","CD vs Control","CD_vs_Control")
r2 <- run_deg("Control","UC","UC vs Control","UC_vs_Control")
r3 <- run_deg("CD","UC","UC vs CD","UC_vs_CD")
# IBD merged comparison
Group_merge <- as.character(Group); Group_merge[Group_merge %in% c("UC","CD")] <- "IBD"
Group_merge <- factor(Group_merge, levels=c("Control","IBD"))
keep_m <- !is.na(Group_merge); em <- exp[,keep_m]; gm <- relevel(droplevels(Group_merge[keep_m]), ref="Control")
design_m <- model.matrix(~gm); fit_m <- lmFit(em, design_m) %>% eBayes()
deg_m <- topTable(fit_m, coef=2, number=Inf) %>% rownames_to_column("gene"); deg_m$FC <- 2^deg_m$logFC
deg_m$change <- "NS"; deg_m$change[deg_m$P.Value<0.05 & deg_m$logFC>log2(1.5)] <- "Up"; deg_m$change[deg_m$P.Value<0.05 & deg_m$logFC< -log2(1.5)] <- "Down"
r4 <- list(deg=deg_m, nu=sum(deg_m$change=="Up"), nd=sum(deg_m$change=="Down"))
cat(sprintf("  IBD vs Control: Up=%d Down=%d\n", r4$nu, r4$nd))
# Volcano
tu<-deg_m%>%filter(change=="Up")%>%arrange(P.Value)%>%slice_head(n=15)
td<-deg_m%>%filter(change=="Down")%>%arrange(P.Value)%>%slice_head(n=15)
xm<-max(abs(deg_m$logFC),na.rm=TRUE)*1.05
p_m<-ggplot(deg_m,aes(logFC,-log10(P.Value),color=change))+geom_point(alpha=0.35,size=2)+
  scale_color_manual(values=c("Down"="#42B1DA","NS"="grey85","Up"="#DD7077"),guide="none")+
  geom_vline(xintercept=c(-log2(1.5),log2(1.5)),lty=4,linewidth=0.5)+geom_hline(yintercept=-log10(0.05),lty=4,linewidth=0.5)+
  geom_text_repel(data=bind_rows(tu,td),aes(label=gene),size=2.2,max.overlaps=12)+
  xlim(-xm,xm)+theme_bw()+labs(x="log2(FC)",y="-log10(P)",title="IBD vs Control",subtitle=paste0("Up:",r4$nu," Down:",r4$nd))+
  theme(plot.title=element_text(face="bold",size=9))
dir.create("IBD_vs_Control",showWarnings=FALSE)
ggsave("IBD_vs_Control/volcano.pdf",p_m,width=8,height=6); ggsave("IBD_vs_Control/volcano.png",p_m,width=8,height=6,dpi=200)
writexl::write_xlsx(deg_m,"IBD_vs_Control/DEG_results.xlsx")

# Figure 2
mkv <- function(rd,tl){df<-rd$deg; nu<-rd$nu; nd<-rd$nd; tu<-df%>%filter(change=="Up")%>%arrange(P.Value)%>%slice_head(n=8); td<-df%>%filter(change=="Down")%>%arrange(P.Value)%>%slice_head(n=8); xm<-max(abs(df$logFC),na.rm=TRUE)*1.05; ggplot(df,aes(logFC,-log10(P.Value),color=change))+geom_point(alpha=0.3,size=1.3)+scale_color_manual(values=c("Down"="#42B1DA","NS"="grey85","Up"="#DD7077"),guide="none")+geom_vline(xintercept=c(-log2(1.5),log2(1.5)),lty=4,linewidth=0.4)+geom_hline(yintercept=-log10(0.05),lty=4,linewidth=0.4)+geom_text_repel(data=bind_rows(tu,td),aes(label=gene),size=1.8,max.overlaps=6)+xlim(-xm,xm)+theme_bw(base_size=8)+labs(x="log2(FC)",y="-log10(P)",title=tl,subtitle=paste0("Up:",nu," Down:",nd))+theme(plot.title=element_text(face="bold",size=8),plot.subtitle=element_text(size=7))}
fig2 <- (mkv(r1,"A CD vs Control")|mkv(r2,"B UC vs Control"))/(mkv(r3,"C UC vs CD")|mkv(r4,"D IBD vs Control"))+plot_layout(heights=c(1,1))+
  plot_annotation(title="Figure 2. GSE3365 PBMC Differential Expression",theme=theme(plot.title=element_text(face="bold",size=14)))
ggsave("Figure2_DEG_Overview.pdf",fig2,width=14,height=11); ggsave("Figure2_DEG_Overview.png",fig2,width=14,height=11,dpi=200)

# ============ Part 5: Trend Control -> UC -> CD ============
cat("=== Part 5: Trend ===\n")
tg <- c("Control","UC","CD"); kt <- Group %in% tg; et <- exp[,kt]; Gt <- droplevels(Group[kt])
cat("Trend:\n"); print(table(Gt))
Gt_num <- as.numeric(Gt)
ft <- lmFit(et, model.matrix(~Gt_num)) %>% eBayes(); tt <- topTable(ft, coef=2, number=Inf); tt$gene <- rownames(tt)
m1<-rowMeans(et[,Gt=="Control"]); m2<-rowMeans(et[,Gt=="UC"]); m3<-rowMeans(et[,Gt=="CD"])
tdf<-data.frame(gene=rownames(et),m1=m1,m2=m2,m3=m3,dt=m3-m1,stringsAsFactors=FALSE)
gi<-tdf%>%filter(m1<m2&m2<m3)%>%pull(gene); gd<-tdf%>%filter(m1>m2&m2>m3)%>%pull(gene)
ts<-tt%>%filter(P.Value<0.05)%>%pull(gene)
incS<-intersect(gi,ts); decS<-intersect(gd,ts)
rval<-round(length(decS)/max(1,length(incS)),1)
cat(sprintf("Inc:%d Dec:%d Ratio:%sx\n",length(incS),length(decS),rval))

od<-"趋势分析_PBMC疾病谱"; dir.create(od,showWarnings=FALSE)
id<-tdf%>%filter(gene%in%incS)%>%arrange(desc(dt))%>%left_join(tt[,c("gene","logFC","P.Value")],by="gene")
dd2<-tdf%>%filter(gene%in%decS)%>%arrange(dt)%>%left_join(tt[,c("gene","logFC","P.Value")],by="gene")
writexl::write_xlsx(list(Increasing=id,Decreasing=dd2),file.path(od,"trend_genes.xlsx"))

# Lineplot
pg<-c(head(id$gene,15),head(rev(dd2$gene),15)); pg<-intersect(pg,rownames(et))
if(length(pg)>0){
  pd<-et[pg,,drop=FALSE]%>%as.data.frame()%>%rownames_to_column("gene")%>%pivot_longer(-gene,names_to="s",values_to="e")%>%mutate(Group=Gt[match(s,colnames(et))])
  ps<-pd%>%group_by(gene,Group)%>%summarise(me=mean(e),se=sd(e)/sqrt(n()),.groups="drop")
  dt_map<-setNames(tdf$dt[match(pg,tdf$gene)],pg)
  ps$td<-ifelse(dt_map[ps$gene]>0,"Increasing","Decreasing")
  pl<-ggplot(ps,aes(Group,me,group=gene,color=td))+geom_line(linewidth=0.8,alpha=0.7)+geom_point(size=2)+
    geom_errorbar(aes(ymin=me-se,ymax=me+se),width=0.1)+facet_wrap(~gene,scales="free_y",ncol=5)+
    scale_color_manual(values=c("Increasing"="#DD7077","Decreasing"="#42B1DA"))+theme_bw(base_size=11)+
    theme(axis.text.x=element_text(angle=45,hjust=1,size=7),strip.text=element_text(size=7,face="bold"),legend.position="bottom")+
    labs(title="PBMC: Control -> UC -> CD",subtitle=paste0("Top ",length(unique(ps$gene))," genes"),y="log2 Expression",x="")
  ggsave(file.path(od,"lineplot_trend_genes.pdf"),pl,width=14,height=12); ggsave(file.path(od,"lineplot_trend_genes.png"),pl,width=14,height=12,dpi=300)
}

# GO BP
run_go_bp <- function(gv, lb, ol) {
  if (length(gv) < 10) return(0)
  s2e <- bitr(gv, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
  ego <- tryCatch(enrichGO(gene=s2e$ENTREZID, OrgDb=org.Hs.eg.db, ont="BP", readable=TRUE), error=function(e) NULL)
  if (!is.null(ego) && nrow(ego@result) > 0) {
    writexl::write_xlsx(ego@result, file.path(od, paste0("GO_BP_", lb, ".xlsx")))
    res <- ego@result %>% arrange(pvalue) %>% slice_head(n=15)
    res$Description <- factor(res$Description, levels=rev(res$Description))
    res$nlp <- -log10(res$pvalue)
    pp <- ggplot(res, aes(nlp, Description, fill=nlp)) + geom_bar(stat="identity") +
      scale_fill_gradient(low="#f39c12", high="#e74c3c") + theme_bw() +
      labs(title=paste("GO BP -", ol), x="-Log10(P)", y="") + theme(legend.position="none")
    ggsave(file.path(od, paste0("GO_BP_", lb, ".pdf")), pp, width=10, height=6)
    ggsave(file.path(od, paste0("GO_BP_", lb, ".png")), pp, width=10, height=6, dpi=300)
    return(nrow(ego@result))
  }
  return(0)
}
nf<-min(500,max(nrow(id),nrow(dd2))); n_inc_go<-run_go_bp(head(id$gene,nf),"increasing","Inc"); n_dec_go<-run_go_bp(head(dd2$gene,nf),"decreasing","Dec")
cat(sprintf("GO: inc=%d dec=%d\n",n_inc_go,n_dec_go))

# ============ Part 6: HTML ============
cat("=== HTML ===\n")
html<-paste0('<!DOCTYPE html><html lang="zh-CN"><head><meta charset="UTF-8"><title>GSE3365 PBMC</title>
<style>*{box-sizing:border-box;margin:0;padding:0}body{font-family:sans-serif;background:#f5f5f5;color:#333;line-height:1.8}
.container{max-width:1200px;margin:0 auto;padding:20px}
.header{background:linear-gradient(135deg,#1a5276,#2e86c1);color:white;padding:40px;border-radius:8px;margin-bottom:30px;text-align:center}
.section{background:white;border-radius:8px;padding:25px;margin-bottom:25px}
h2{color:#1a5276;border-bottom:3px solid #2e86c1;padding-bottom:8px}
figure{margin:20px 0;text-align:center}figure img{max-width:100%}
figcaption{margin-top:12px;padding:12px 15px;background:#f8f9fa;border-left:4px solid #2e86c1;font-size:13px;color:#555}
table{width:100%;border-collapse:collapse;margin:15px 0}th{background:#1a5276;color:white;padding:10px}td{padding:8px;border-bottom:1px solid #e0e0e0}
.stats-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(140px,1fr));gap:10px}
.stat-card{background:#f0f4f8;padding:12px;border-radius:6px;text-align:center}.stat-card .number{font-size:22px;font-weight:bold;color:#1a5276}
.fb{background:#e8f4fd;border-left:4px solid #2e86c1;padding:15px;margin:15px 0}</style></head><body><div class="container">
<div class="header"><h1>GSE3365: PBMC Transcriptome in IBD</h1><p>PMID:16436629 | GPL96 (Affymetrix U133A) | n=127 PBMC | Control=',sum(Group=="Control"),' CD=',sum(Group=="CD"),' UC=',sum(Group=="UC"),'</p></div>

<div class="section"><h2>1. Study Design</h2>
<table><tr><th>Group</th><th>n</th><th>Sample Type</th></tr>
<tr><td style="color:#2E9FDF">Control</td><td>42</td><td>PBMC (peripheral blood mononuclear cells)</td></tr>
<tr><td style="color:#E7B800">UC</td><td>26</td><td>PBMC</td></tr>
<tr><td style="color:#E74C3C">CD</td><td>59</td><td>PBMC</td></tr></table>
<div class="fb">The earliest IBD PBMC transcriptome dataset (2006). PBMCs represent the immune cell fraction of blood — potentially more disease-relevant than whole blood for IBD.</div></div>

<div class="section"><h2>2. PCA</h2><figure>',png_b64("Figure1_Study_Overview.png",1000,900),'</figure></div>

<div class="section"><h2>3. DEG (limma, FC>1.5, P<0.05)</h2>
<div class="stats-grid">
<div class="stat-card"><div class="number">',r1$nu,'/',r1$nd,'</div><div class="label">CD vs Control</div></div>
<div class="stat-card"><div class="number">',r2$nu,'/',r2$nd,'</div><div class="label">UC vs Control</div></div>
<div class="stat-card"><div class="number">',r3$nu,'/',r3$nd,'</div><div class="label">UC vs CD</div></div>
<div class="stat-card"><div class="number">',r4$nu,'/',r4$nd,'</div><div class="label">IBD vs Control</div></div></div>
<figure>',png_b64("Figure2_DEG_Overview.png",900,710),'</figure></div>

<div class="section"><h2>4. Trend: Control -> UC -> CD (PBMC disease spectrum)</h2>
<div class="stats-grid">
<div class="stat-card"><div class="number">',length(incS),'</div><div class="label">Increasing</div></div>
<div class="stat-card"><div class="number">',length(decS),'</div><div class="label">Decreasing</div></div>
<div class="stat-card"><div class="number">',rval,'x</div><div class="label">Ratio</div></div></div>
<figure>',png_b64("趋势分析_PBMC疾病谱/lineplot_trend_genes.png",1100,940),'</figure>
<figure>',png_b64("趋势分析_PBMC疾病谱/GO_BP_increasing.png",850,510),'</figure>
<figure>',png_b64("趋势分析_PBMC疾病谱/GO_BP_decreasing.png",850,510),'</figure></div>

<footer style="text-align:center;padding:30px;color:#999;"><p>GSE3365 PBMC Analysis | 2026-06-14</p></footer>
</div></body></html>')
writeLines(html,"GSE3365_分析报告.html")
cat(sprintf("HTML: %.1f MB\n",file.info("GSE3365_分析报告.html")$size/1e6))
cat("=== Done ===\n")
