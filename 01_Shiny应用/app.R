# IBD-BloodOmics R Shiny Application v3
# 交互式多组学数据平台 — 精美优化版

library(shiny)
library(shinydashboard)
library(DT)
library(ggplot2)
library(ggrepel)
library(scales)
library(jsonlite)
library(openxlsx)

# ===================== CONFIGURATION =====================
META_FILE <- "metadata_index.json"
DEG_MAP_FILE <- "deg_comparison_mapping.json"

# Load data
meta_raw <- fromJSON(META_FILE, simplifyVector = TRUE)
deg_map <- fromJSON(DEG_MAP_FILE, simplifyVector = TRUE)

# Load pre-extracted real DEG data (top 200 significant + 300 random genes per dataset)
DEG_DATA_FILE <- "deg_data.json"
if (file.exists(DEG_DATA_FILE)) {
  deg_data <- fromJSON(DEG_DATA_FILE, simplifyVector = FALSE)
} else {
  deg_data <- list()
  warning("deg_data.json not found. Analysis will show empty state.")
}

# Load clinical ROC and prognosis data
CLINICAL_ROC_FILE <- "clinical_roc_data.json"
if (file.exists(CLINICAL_ROC_FILE)) {
  clinical_roc_data <- fromJSON(CLINICAL_ROC_FILE, simplifyVector = FALSE)
} else {
  clinical_roc_data <- list()
  warning("clinical_roc_data.json not found. Diagnostic/Prognosis tabs will show empty state.")
}

# Build display dataframe with friendly column names
meta <- data.frame(
  GSE = meta_raw$gse,
  Type = meta_raw$dataset_type,
  Samples = meta_raw$sample_rows,
  Genes = meta_raw$expr_rows,
  DEGs = meta_raw$deg_count,
  Plots = meta_raw$plot_count,
  Features = meta_raw$feature_count,
  scRNA = meta_raw$is_scrna,
  Methylation = meta_raw$is_methylation,
  miRNA = meta_raw$is_mirna,
  has_DEG = meta_raw$has_deg,
  has_expr = meta_raw$has_expression,
  has_plots = meta_raw$has_plots,
  gene_desc = meta_raw$gene_desc,
  gene_source = meta_raw$gene_source,
  tissue_source = if (!is.null(meta_raw$tissue_source)) meta_raw$tissue_source else NA_character_,
  geo_url = meta_raw$geo_url,
  stringsAsFactors = FALSE
)
meta$tissue_source[is.na(meta$tissue_source)] <- "Mixed/Unknown (see GEO)"
meta$DEGs[is.na(meta$DEGs)] <- 0

# Color palette
COLORS <- list(
  primary = "#2563eb",
  blue = "#3b82f6",
  green = "#10b981",
  orange = "#f59e0b",
  red = "#ef4444",
  purple = "#8b5cf6",
  teal = "#14b8a6",
  pink = "#ec4899",
  grey = "#6b7280",
  bg_light = "#f0f4f8",
  card_shadow = "0 1px 3px rgba(0,0,0,0.08), 0 1px 2px rgba(0,0,0,0.04)",
  card_shadow_hover = "0 10px 25px rgba(0,0,0,0.1), 0 4px 10px rgba(0,0,0,0.05)"
)

# Custom ggplot2 theme
theme_ibd <- function(base_size = 13) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = 14, color = "#1e293b", hjust = 0),
      plot.subtitle = element_text(color = "#64748b", size = 11),
      axis.title = element_text(color = "#475569", size = 11, face = "bold"),
      axis.text = element_text(color = "#64748b", size = 10),
      axis.line = element_line(color = "#e2e8f0", linewidth = 0.5),
      panel.grid.major = element_line(color = "#f1f5f9", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "#ffffff", color = NA),
      plot.background = element_rect(fill = "#ffffff", color = NA),
      plot.margin = margin(10, 18, 10, 10),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 11, color = "#475569"),
      legend.text = element_text(size = 10, color = "#64748b"),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key = element_rect(fill = "transparent", color = NA),
      strip.text = element_text(face = "bold", size = 11, color = "#475569"),
      strip.background = element_rect(fill = "#f8fafc", color = "#e2e8f0")
    )
}

# Type color mapping for consistent chart colors
TYPE_COLORS <- c(
  "Transcriptome" = "#3b82f6",
  "scRNA" = "#8b5cf6",
  "Methylation" = "#10b981",
  "miRNA" = "#f59e0b",
  "VDJ" = "#ec4899",
  "SNP" = "#ef4444"
)

# Type label mapping
TYPE_LABELS <- c(
  "Transcriptome" = "Transcriptome",
  "scRNA" = "scRNA-seq",
  "Methylation" = "Methylation",
  "miRNA" = "miRNA",
  "VDJ" = "VDJ (Immune Repertoire)",
  "SNP" = "SNP (Genomics)"
)

# ===================== UI =====================
header <- dashboardHeader(
  title = tagList(
    tags$span(class = "logo-text", "IBD-BloodOmics")
  ),
  titleWidth = 280,
  tags$li(class = "dropdown",
    tags$a(href = "https://www.ncbi.nlm.nih.gov/geo/", target = "_blank",
      tags$i(class = "fa fa-external-link"),
      " GEO"
    )
  )
)

sidebar <- dashboardSidebar(width = 250,
  sidebarMenu(id = "tabs",
    menuItem("Dashboard", tabName = "dashboard", icon = icon("chart-bar")),
    menuItem("Search & Filter", tabName = "search", icon = icon("search")),
    menuItem("Clinical Tags", tabName = "tags", icon = icon("tags")),
    menuItem("Online Analysis", tabName = "analysis", icon = icon("flask")),
    menuItem("Diagnostic Analysis", tabName = "diagnostic", icon = icon("stethoscope")),
    menuItem("Prognosis Analysis", tabName = "prognosis", icon = icon("heartbeat")),
    tags$hr(style = "border-color: rgba(255,255,255,0.1); margin: 8px 15px;"),
    menuItem("Methods", tabName = "methods", icon = icon("book"))
  )
)

body <- dashboardBody(
  tags$head(
    # ==================== COMPREHENSIVE CSS ====================
    tags$style(HTML("
      /* ===== Font Import & Base ===== */
      @import url('https://fonts.googleapis.com/css2?family=Inter:wght@300;400;500;600;700;800&display=swap');

      * { font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; }

      body { background-color: #f0f4f8; }

      /* ===== Header ===== */
      .skin-blue .main-header .navbar {
        background: linear-gradient(135deg, #1e40af 0%, #2563eb 100%);
        border: none;
        box-shadow: 0 2px 8px rgba(30,64,175,0.2);
      }
      .skin-blue .main-header .navbar .nav > li > a {
        color: rgba(255,255,255,0.9);
        font-weight: 500;
        transition: all 0.2s;
      }
      .skin-blue .main-header .navbar .nav > li > a:hover {
        background: rgba(255,255,255,0.12);
        color: #fff;
      }
      .skin-blue .main-header .logo {
        background: linear-gradient(135deg, #1e3a8a 0%, #2563eb 100%);
        font-weight: 800;
        font-size: 18px;
        letter-spacing: -0.3px;
      }
      .skin-blue .main-header .logo:hover { background: linear-gradient(135deg, #1e3a8a 0%, #1d4ed8 100%); }

      /* ===== Sidebar ===== */
      .skin-blue .main-sidebar {
        background: linear-gradient(180deg, #1e293b 0%, #0f172a 100%);
      }
      .skin-blue .sidebar-menu > li > a {
        border-left: 3px solid transparent;
        color: rgba(255,255,255,0.7);
        font-weight: 500;
        padding: 12px 18px;
        transition: all 0.2s ease;
      }
      .skin-blue .sidebar-menu > li > a:hover {
        color: #fff;
        background: rgba(255,255,255,0.06);
        border-left-color: rgba(255,255,255,0.3);
      }
      .skin-blue .sidebar-menu > li.active > a {
        color: #fff;
        background: rgba(37,99,235,0.25);
        border-left-color: #60a5fa;
        font-weight: 600;
      }
      .skin-blue .sidebar-menu > li > a > i { width: 22px; text-align: center; }

      /* ===== Content Area ===== */
      .content-wrapper { background-color: #f0f4f8; }
      .content { padding: 18px 20px 40px; }

      /* ===== Boxes ===== */
      .box {
        border: none;
        border-radius: 12px;
        box-shadow: 0 1px 3px rgba(0,0,0,0.06), 0 1px 2px rgba(0,0,0,0.03);
        margin-bottom: 16px;
        transition: box-shadow 0.2s ease;
        background: #fff;
      }
      .box:hover { box-shadow: 0 4px 12px rgba(0,0,0,0.08), 0 2px 4px rgba(0,0,0,0.03); }
      .box-header {
        border-bottom: 1px solid #f1f5f9;
        padding: 14px 18px;
        background: #fff;
        border-radius: 12px 12px 0 0;
      }
      .box-header .box-title {
        font-weight: 700;
        font-size: 15px;
        color: #1e293b;
      }
      .box-header .box-title i { color: #3b82f6; margin-right: 6px; }
      .box-body { padding: 16px 18px; }

      /* ===== Info Boxes ===== */
      .info-box {
        border-radius: 14px;
        box-shadow: 0 1px 3px rgba(0,0,0,0.08), 0 1px 2px rgba(0,0,0,0.04);
        transition: all 0.2s ease;
        border: none;
        overflow: hidden;
      }
      .info-box:hover {
        transform: translateY(-4px);
        box-shadow: 0 12px 28px rgba(0,0,0,0.12), 0 4px 10px rgba(0,0,0,0.05);
      }
      .info-box-icon {
        border-radius: 14px 0 0 14px;
        display: flex; align-items: center; justify-content: center;
      }
      .info-box-icon i { font-size: 28px; opacity: 0.85; }
      .info-box-content { padding: 12px 16px; }
      .info-box-text {
        font-size: 12px; font-weight: 600; color: #64748b;
        text-transform: uppercase; letter-spacing: 0.5px;
      }
      .info-box-number { font-size: 26px; font-weight: 800; color: #1e293b; }
      .info-box-subtitle { font-size: 11px; color: #94a3b8; margin-top: 2px; }

      /* ===== Hero Banner ===== */
      .hero-banner {
        background: linear-gradient(135deg, #1e40af 0%, #3b82f6 50%, #6366f1 100%);
        border-radius: 16px;
        padding: 28px 32px;
        color: #fff;
        margin-bottom: 18px;
        position: relative;
        overflow: hidden;
        box-shadow: 0 4px 16px rgba(30,64,175,0.2);
      }
      .hero-banner::before {
        content: '';
        position: absolute;
        right: -40px; top: -40px;
        width: 200px; height: 200px;
        border-radius: 50%;
        background: rgba(255,255,255,0.06);
      }
      .hero-banner::after {
        content: '';
        position: absolute;
        right: 40px; bottom: -60px;
        width: 120px; height: 120px;
        border-radius: 50%;
        background: rgba(255,255,255,0.04);
      }
      .hero-title { font-size: 24px; font-weight: 800; margin: 0 0 6px; letter-spacing: -0.3px; }
      .hero-desc { font-size: 14px; opacity: 0.9; margin: 0; font-weight: 400; line-height: 1.6; }
      .hero-stats { display: flex; gap: 28px; margin-top: 16px; }
      .hero-stat-num { font-size: 22px; font-weight: 800; }
      .hero-stat-label { font-size: 11px; opacity: 0.8; text-transform: uppercase; letter-spacing: 0.5px; }

      /* ===== Quick Access Cards ===== */
      .quick-card {
        background: #fff;
        border-radius: 12px;
        padding: 18px;
        cursor: pointer;
        transition: all 0.2s ease;
        border: 1px solid #e2e8f0;
        height: 100%;
      }
      .quick-card:hover {
        transform: translateY(-3px);
        box-shadow: 0 8px 20px rgba(0,0,0,0.08);
        border-color: #93c5fd;
      }
      .quick-card-icon {
        width: 44px; height: 44px;
        border-radius: 10px;
        display: flex; align-items: center; justify-content: center;
        font-size: 20px;
        margin-bottom: 10px;
      }
      .quick-card-title { font-weight: 700; font-size: 14px; color: #1e293b; margin: 0; }
      .quick-card-desc { font-size: 12px; color: #64748b; margin: 4px 0 0; line-height: 1.5; }

      /* ===== Charts ===== */
      .clickable-chart { cursor: pointer; }
      .chart-tooltip {
        position: absolute; pointer-events: none; z-index: 1000;
        background: rgba(15,23,42,0.94); color: #fff;
        padding: 8px 14px; border-radius: 8px;
        font-size: 12px; font-weight: 500; max-width: 300px;
        box-shadow: 0 4px 12px rgba(0,0,0,0.15);
        line-height: 1.5;
      }
      .dash-hint { color: #3b82f6; font-size: 11px; font-weight: 600; margin-top: 2px; margin-bottom: 8px; }
      .dash-hint i { margin-right: 3px; }

      /* ===== DT Tables ===== */
      .dataTables_wrapper { font-size: 13px; }
      .dataTables_filter input { border-radius: 8px; border: 1px solid #e2e8f0; padding: 4px 12px; }
      .table.dataTable {
        border-collapse: separate !important;
        border-spacing: 0;
      }
      .table.dataTable thead th {
        border-bottom: 2px solid #e2e8f0 !important;
        font-weight: 700; font-size: 12px;
        color: #475569; text-transform: uppercase; letter-spacing: 0.3px;
        padding: 10px 12px !important;
        background: #f8fafc;
      }
      .table.dataTable thead th:first-child { border-radius: 8px 0 0 0; }
      .table.dataTable thead th:last-child { border-radius: 0 8px 0 0; }
      .table.dataTable tbody td {
        border-bottom: 1px solid #f1f5f9 !important;
        padding: 9px 12px !important;
        color: #334155;
      }
      .table-hover tbody tr:hover {
        cursor: pointer;
        background-color: #eff6ff !important;
      }
      .table.dataTable tbody tr:hover td {
        color: #1e40af;
      }
      .dataTables_paginate .paginate_button {
        border-radius: 6px !important; margin: 2px !important;
        border: none !important; padding: 5px 11px !important;
      }
      .dataTables_paginate .paginate_button.current {
        background: #2563eb !important; color: #fff !important;
        border: none !important; font-weight: 600;
      }
      .dataTables_paginate .paginate_button:hover {
        background: #dbeafe !important; border: none !important; color: #2563eb !important;
      }
      .dataTables_info { color: #94a3b8; font-size: 12px; }
      .dataTables_length select { border-radius: 6px; border: 1px solid #e2e8f0; }

      /* ===== Tags ===== */
      .tag-btn {
        border-radius: 22px !important;
        font-size: 13px; font-weight: 600;
        padding: 8px 18px;
        transition: all 0.25s ease;
        opacity: 0.5;
        border: 2px solid transparent !important;
        position: relative;
      }
      .tag-btn:hover { opacity: 0.8; transform: translateY(-1px); }
      .tag-btn.active {
        opacity: 1;
        transform: scale(1.05);
        box-shadow: 0 4px 12px rgba(0,0,0,0.15);
        border-width: 2px !important;
      }
      .tag-count-badge {
        display: inline-block; min-width: 20px; height: 20px;
        line-height: 20px; text-align: center;
        background: rgba(0,0,0,0.15); color: #fff;
        border-radius: 10px; font-size: 11px; font-weight: 700;
        margin-left: 6px; padding: 0 5px;
      }
      .tag-btn.active .tag-count-badge { background: rgba(255,255,255,0.3); }

      /* ===== Detail Cards ===== */
      .detail-card {
        background: linear-gradient(135deg, #f8fafc 0%, #f1f5f9 100%);
        border-radius: 10px; padding: 14px 16px;
        margin-bottom: 8px;
        border-left: 4px solid #3b82f6;
        transition: all 0.2s;
      }
      .detail-card:hover { border-left-color: #1d4ed8; background: linear-gradient(135deg, #eff6ff 0%, #dbeafe 100%); }
      .detail-label { color: #64748b; font-size: 11px; text-transform: uppercase; font-weight: 700; letter-spacing: 0.5px; }
      .detail-value { font-size: 16px; font-weight: 700; color: #1e293b; margin-top: 4px; }

      /* ===== Tissue Source Badges ===== */
      .tissue-badge.blood {
        background: linear-gradient(135deg, #d1fae5 0%, #a7f3d0 100%);
        color: #065f46; border: 1px solid #10b981;
      }
      .tissue-badge.mixed {
        background: linear-gradient(135deg, #fef3c7 0%, #fde68a 100%);
        color: #92400e; border: 1px solid #f59e0b;
      }
      .tissue-badge.unknown {
        background: linear-gradient(135deg, #e5e7eb 0%, #d1d5db 100%);
        color: #374151; border: 1px solid #9ca3af;
      }

      /* ===== Download Info ===== */
      .dl-info p { margin: 4px 0; font-size: 13px; color: #475569; }
      .dl-info strong { color: #1e293b; font-weight: 600; }

      /* ===== Feature Badges ===== */
      .feature-badge {
        display: inline-flex; align-items: center; gap: 4px;
        padding: 5px 14px; border-radius: 14px;
        font-size: 12px; margin: 3px; font-weight: 600;
      }
      .feature-yes { background: #d1fae5; color: #065f46; border: 1px solid #6ee7b7; }
      .feature-no { background: #f8fafc; color: #cbd5e1; border: 1px solid #e2e8f0; }

      /* ===== Buttons ===== */
      .btn-jump {
        border-radius: 22px; font-size: 13px;
        padding: 7px 20px; font-weight: 600;
        transition: all 0.2s ease;
      }
      .btn-jump:hover { transform: translateY(-1px); box-shadow: 0 4px 12px rgba(0,0,0,0.1); }
      .btn-primary { background: #2563eb; border: none; }
      .btn-primary:hover { background: #1d4ed8; }
      .btn-success { background: #10b981; border: none; }
      .btn-success:hover { background: #059669; }
      .btn-info { background: #3b82f6; border: none; }
      .btn-info:hover { background: #2563eb; }

      /* ===== Modals ===== */
      .modal-dialog { max-width: 720px; }
      .modal-content {
        border: none; border-radius: 16px;
        box-shadow: 0 20px 60px rgba(0,0,0,0.15);
        overflow: hidden;
      }
      .modal-header {
        border-bottom: 1px solid #f1f5f9;
        padding: 18px 24px;
      }
      .modal-body { padding: 24px; }
      .modal-footer { border-top: 1px solid #f1f5f9; padding: 14px 24px; }

      /* ===== Method Cards ===== */
      .method-card {
        background: #fff;
        border-radius: 12px;
        padding: 22px;
        margin-bottom: 14px;
        border: 1px solid #e2e8f0;
        transition: all 0.2s ease;
      }
      .method-card:hover { border-color: #93c5fd; box-shadow: 0 4px 12px rgba(0,0,0,0.06); }
      .method-icon {
        width: 48px; height: 48px; border-radius: 12px;
        display: flex; align-items: center; justify-content: center;
        font-size: 22px; margin-bottom: 12px;
      }
      .method-title { font-size: 16px; font-weight: 700; color: #1e293b; margin: 0 0 6px; }
      .method-desc { font-size: 13px; color: #64748b; line-height: 1.7; margin: 0; }

      /* ===== Empty State ===== */
      .empty-state {
        text-align: center; padding: 48px 20px;
        color: #94a3b8;
      }
      .empty-state i { font-size: 48px; margin-bottom: 16px; opacity: 0.5; }
      .empty-state h4 { color: #64748b; font-weight: 600; margin-bottom: 6px; }
      .empty-state p { font-size: 13px; max-width: 380px; margin: 0 auto; line-height: 1.6; }

      /* ===== Data Info Bar (Analysis) ===== */
      .data-info-bar {
        display: flex; flex-wrap: wrap; gap: 8px;
        margin-bottom: 14px; padding: 10px 14px;
        background: #f8fafc; border-radius: 8px;
        border: 1px solid #e2e8f0;
      }
      .data-info-tag {
        display: inline-flex; align-items: center; gap: 4px;
        padding: 4px 12px; border-radius: 16px;
        font-size: 12px; font-weight: 600;
        background: #eff6ff; color: #2563eb;
      }
      .data-info-real { background: #d1fae5; color: #059669; }
      .data-info-warn { background: #fef3c7; color: #d97706; }

      /* ===== Analysis Tab Images ===== */
      .tab-content img {
        max-width: 100%;
        height: auto;
        border-radius: 8px;
        box-shadow: 0 2px 8px rgba(0,0,0,0.08);
      }
      .shiny-image-output { overflow: hidden; }

      /* ===== Footer ===== */
      .app-footer {
        text-align: center; padding: 20px;
        color: #94a3b8; font-size: 12px;
        border-top: 1px solid #e2e8f0;
        margin-top: 20px;
        background: #fff;
        border-radius: 12px;
      }
      .app-footer a { color: #3b82f6; text-decoration: none; font-weight: 600; }

      /* ===== Notifications ===== */
      .shiny-notification {
        border-radius: 10px !important;
        box-shadow: 0 4px 16px rgba(0,0,0,0.12) !important;
        border: none !important;
        font-weight: 500;
      }
      .shiny-notification-message { background: #2563eb !important; }
      .shiny-notification-success { background: #10b981 !important; }
      .shiny-notification-error { background: #ef4444 !important; }

      /* ===== Custom Scrollbar ===== */
      ::-webkit-scrollbar { width: 8px; height: 8px; }
      ::-webkit-scrollbar-track { background: #f1f5f9; border-radius: 4px; }
      ::-webkit-scrollbar-thumb { background: #cbd5e1; border-radius: 4px; }
      ::-webkit-scrollbar-thumb:hover { background: #94a3b8; }

      /* ===== Slider Styling ===== */
      .irs--shiny .irs-bar { background: #2563eb; border: none; }
      .irs--shiny .irs-bar-edge { background: #2563eb; border: none; border-radius: 4px 0 0 4px; }
      .irs--shiny .irs-line { background: #e2e8f0; border: none; }
      .irs--shiny .irs-single { background: #2563eb; border-radius: 4px; }
      .irs--shiny .irs-grid-text { font-size: 11px; color: #94a3b8; }
      .irs--shiny .irs-min, .irs--shiny .irs-max { font-size: 11px; }

      /* ===== Tab Panel ===== */
      .nav-tabs > li > a {
        border: none;
        color: #64748b;
        font-weight: 600;
        font-size: 13px;
        padding: 10px 18px;
        transition: all 0.2s;
      }
      .nav-tabs > li > a:hover {
        color: #2563eb;
        background: transparent;
        border: none;
      }
      .nav-tabs > li.active > a {
        background-color: #fff;
        border: none;
        border-bottom: 3px solid #2563eb !important;
        color: #2563eb;
        font-weight: 700;
      }
      .tab-content { padding: 16px 4px; }

      /* ===== Stat Box for Analysis ===== */
      .stat-mini-box {
        border-radius: 12px; padding: 16px;
        text-align: center; transition: all 0.2s;
      }
      .stat-mini-box:hover { transform: translateY(-2px); }
      .stat-mini-num { font-size: 24px; font-weight: 800; }
      .stat-mini-label { font-size: 11px; font-weight: 600; opacity: 0.8; text-transform: uppercase; letter-spacing: 0.5px; margin-top: 2px; }

      /* ===== Result Count Badge ===== */
      .result-badge {
        display: inline-flex; align-items: center; gap: 6px;
        background: #eff6ff; color: #2563eb;
        padding: 5px 14px; border-radius: 20px;
        font-size: 13px; font-weight: 700;
        border: 1px solid #bfdbfe;
      }

      /* ===== Section Divider ===== */
      .section-divider {
        display: flex; align-items: center; gap: 12px;
        margin: 8px 0 16px;
      }
      .section-divider-line { flex: 1; height: 1px; background: #e2e8f0; }
      .section-divider-text {
        font-size: 12px; font-weight: 700; color: #94a3b8;
        text-transform: uppercase; letter-spacing: 1px;
      }
    ")),

    # ==================== JavaScript ====================
    tags$script(HTML("
      // Tag button interaction with count badges
      $(document).on('click', '.tag-btn', function(e) {
        e.preventDefault();
        $(this).toggleClass('active');
        var activeTags = [];
        $('.tag-btn.active').each(function() {
          activeTags.push($(this).data('tag'));
        });
        Shiny.setInputValue('active_tags', activeTags);
      });

      // Handle row clicks in search table
      $(document).on('click', '#results_table tbody tr', function() {
        var info = $(this).find('td:first').text();
        Shiny.setInputValue('search_row_clicked', info, {priority: 'event'});
      });

      // Smooth tab transitions
      $(document).on('shiny:value', function(event) {
        if (event.target && event.target.id) {
          $('#' + event.target.id).css('opacity', 0).animate({opacity: 1}, 300);
        }
      });
    "))
  ),

  tabItems(
    # ==================== Dashboard ====================
    tabItem(tabName = "dashboard",
      # Hero Banner
      tags$div(class = "hero-banner",
        tags$h1(class = "hero-title", "IBD-BloodOmics"),
        tags$p(class = "hero-desc",
          "炎症性肠病(IBD)外周血多组学整合数据平台 — 整合 GEO 数据库中的转录组、单细胞、甲基化、miRNA、免疫组库和基因组数据，提供一站式检索、筛选与在线分析。"),
        tags$div(class = "hero-stats",
          tags$div(
            tags$div(class = "hero-stat-num", length(meta$GSE)),
            tags$div(class = "hero-stat-label", "数据集")
          ),
          tags$div(
            tags$div(class = "hero-stat-num", format(sum(meta$Samples, na.rm=TRUE), big.mark=",")),
            tags$div(class = "hero-stat-label", "总样本")
          ),
          tags$div(
            tags$div(class = "hero-stat-num", format(59760, big.mark=",")),
            tags$div(class = "hero-stat-label", "去重基因")
          ),
          tags$div(
            tags$div(class = "hero-stat-num", sum(meta$has_expr, na.rm=TRUE)),
            tags$div(class = "hero-stat-label", "表达谱")
          )
        )
      ),

      # Info Boxes
      fluidRow(
        tags$div(style = "cursor:pointer;",
          onclick = "Shiny.setInputValue('info_click', 'datasets', {priority:'event'})",
          infoBox("数据集", length(meta$GSE), icon = icon("database"), color = "blue", width = 4,
                  subtitle = tags$span(style="font-size:11px;", "点击查看全部"))
        ),
        tags$div(style = "cursor:pointer;",
          onclick = "Shiny.setInputValue('info_click', 'samples', {priority:'event'})",
          infoBox("总样本", format(sum(meta$Samples, na.rm=TRUE), big.mark=","), icon = icon("users"), color = "green", width = 4,
                  subtitle = tags$span(style="font-size:11px;", "点击按样本排序"))
        ),
        tags$div(style = "cursor:pointer;",
          onclick = "Shiny.setInputValue('info_click', 'genes', {priority:'event'})",
          infoBox("去重基因符号", format(59760, big.mark=","), icon = icon("dna"), color = "orange", width = 4,
                  subtitle = tags$span(style="font-size:11px;", "20个数据集去重 — 点击查看详情"))
        )
      ),

      # Expression & Sample Info Download Module
      fluidRow(
        box(title = tagList(icon("download"), "表达谱与样本信息下载"), width = 12, solidHeader = TRUE, status = "success",
            tags$div(class = "dash-hint", icon("info-circle"), "选择数据集，查看表达谱与样本信息文件详情，通过GEO链接下载原始数据"),
            fluidRow(
              column(3,
                selectInput("dl_gse", "选择数据集", choices = meta$GSE, selected = meta$GSE[1])
              ),
              column(4,
                uiOutput("dl_expr_info")
              ),
              column(5,
                uiOutput("dl_sample_info")
              )
            ),
            fluidRow(
              column(12, style = "text-align: center; padding-top: 10px;",
                uiOutput("dl_geo_link"),
                br(),
                downloadButton("dl_expr_meta", "下载表达谱元信息", class = "btn-success btn-sm", style = "margin-right: 10px;"),
                downloadButton("dl_sample_meta", "下载样本信息元数据", class = "btn-info btn-sm")
              )
            )
        )
      ),

      # Charts Row: 3 charts side by side
      fluidRow(
        box(title = tagList(icon("chart-bar"), "数据集类型分布"), width = 4, solidHeader = TRUE, status = "primary",
            tags$div(class = "dash-hint", icon("hand-pointer"), "点击柱子可按类型筛选"),
            plotOutput("chart_type", height = 300, click = "click_type", hover = hoverOpts("hover_type", delay = 80, delayType = "throttle")),
            uiOutput("tt_type")),
        box(title = tagList(icon("chart-pie"), "组学类型统计"), width = 4, solidHeader = TRUE, status = "primary",
            tags$div(class = "dash-hint", icon("hand-pointer"), "点击扇区可按组学筛选"),
            plotOutput("chart_omics", height = 300, click = "click_omics", hover = hoverOpts("hover_omics", delay = 80, delayType = "throttle")),
            uiOutput("tt_omics")),
        box(title = tagList(icon("trophy"), "数据集样本量排名 (Top 15)"), width = 4, solidHeader = TRUE, status = "primary",
            tags$div(class = "dash-hint", icon("hand-pointer"), "点击柱子查看数据集详情"),
            plotOutput("chart_samples", height = 300, click = "click_samples", hover = hoverOpts("hover_samples", delay = 80, delayType = "throttle")),
            uiOutput("tt_samples"))
      ),

      # Quick Access Cards
      tags$div(class = "section-divider",
        tags$span(class = "section-divider-text", "快速入口"),
        tags$div(class = "section-divider-line")
      ),
      fluidRow(
        column(4,
          tags$div(class = "quick-card",
            onclick = "Shiny.setInputValue('info_click', 'datasets', {priority:'event'})",
            tags$div(class = "quick-card-icon", style = "background:#dbeafe; color:#2563eb;",
              icon("search")),
            tags$p(class = "quick-card-title", "搜索数据集"),
            tags$p(class = "quick-card-desc", "按关键词、类型、组学筛选52个IBD外周血数据集")
          )
        ),
        column(4,
          tags$div(class = "quick-card",
            onclick = "Shiny.setInputValue('quick_go', 'analysis', {priority:'event'})",
            tags$div(class = "quick-card-icon", style = "background:#fce7f3; color:#ec4899;",
              icon("flask")),
            tags$p(class = "quick-card-title", "在线差异分析"),
            tags$p(class = "quick-card-desc", "选择数据集和对比组，交互式火山图分析")
          )
        ),
        column(4,
          tags$div(class = "quick-card",
            onclick = "Shiny.setInputValue('quick_go', 'tags', {priority:'event'})",
            tags$div(class = "quick-card-icon", style = "background:#d1fae5; color:#10b981;",
              icon("tags")),
            tags$p(class = "quick-card-title", "临床标签筛选"),
            tags$p(class = "quick-card-desc", "多标签组合筛选，快速定位目标数据集")
          )
        )
      ),
      fluidRow(
        column(4,
          tags$div(class = "quick-card",
            onclick = "Shiny.setInputValue('quick_go', 'diagnostic', {priority:'event'})",
            tags$div(class = "quick-card-icon", style = "background:#e0e7ff; color:#4f46e5;",
              icon("stethoscope")),
            tags$p(class = "quick-card-title", "诊断分析"),
            tags$p(class = "quick-card-desc", "基于基因表达绘制ROC曲线，评估诊断效能")
          )
        ),
        column(4,
          tags$div(class = "quick-card",
            onclick = "Shiny.setInputValue('quick_go', 'prognosis', {priority:'event'})",
            tags$div(class = "quick-card-icon", style = "background:#fce7f3; color:#be185d;",
              icon("heartbeat")),
            tags$p(class = "quick-card-title", "预后分析"),
            tags$p(class = "quick-card-desc", "治疗应答预测与疾病演进生存分析")
          )
        ),
        column(4,
          tags$div(class = "quick-card",
            onclick = "Shiny.setInputValue('quick_go', 'download', {priority:'event'})",
            tags$div(class = "quick-card-icon", style = "background:#fef3c7; color:#f59e0b;",
              icon("download")),
            tags$p(class = "quick-card-title", "数据下载"),
            tags$p(class = "quick-card-desc", "在线下载表达谱与样本信息元数据")
          )
        )
      )
    ),

    # ==================== Search & Filter ====================
    tabItem(tabName = "search",
      fluidRow(
        box(title = tagList(icon("filter"), "筛选条件"), width = 12, solidHeader = TRUE, collapsible = TRUE, status = "primary",
          fluidRow(
            column(2, textInput("search_text", "关键词 / GSE编号", placeholder = "GSE100833")),
            column(2, selectInput("filter_type", "数据集类型", c("全部", unique(meta$Type)))),
            column(2, selectInput("filter_omics", "组学类型", c("全部", "转录组", "单细胞", "甲基化", "miRNA", "免疫组库(VDJ)", "基因组(SNP)"))),
            column(2, selectInput("filter_tissue", "组织来源", c("全部", "外周血", "外周血（含分选细胞）", "混合组织", "未知"))),
            column(1, selectInput("filter_deg", "含DEG分析", c("全部", "是", "否"))),
            column(2, selectInput("filter_sort", "排序方式", c("GSE编号", "样本数降序", "基因数降序", "DEG数降序"))),
            column(1, br(),
              actionButton("clear_filters", "", icon = icon("undo"),
                           class = "btn-outline-secondary btn-sm",
                           title = "清空所有筛选"))
          )
        )
      ),
      fluidRow(
        box(title = tagList(icon("database"), "数据集列表"), width = 12, solidHeader = TRUE, status = "primary",
          uiOutput("search_result_count"),
          DTOutput("results_table"),
          hr(),
          fluidRow(
            column(4,
              actionButton("jump_to_analysis", "跳转到在线分析", class = "btn-jump btn-primary",
                           icon = icon("arrow-right"))
            ),
            column(4,
              actionButton("jump_to_download", "跳转到数据下载", class = "btn-jump btn-info",
                           icon = icon("arrow-right"))
            ),
            column(4,
              downloadButton("download_filtered", "下载筛选结果", class = "btn-jump btn-success")
            )
          ),
          tags$small(class = "text-muted", icon("info-circle"), " 点击表格任意行查看数据集详情")
        )
      )
    ),

    # ==================== Clinical Tags ====================
    tabItem(tabName = "tags",
      fluidRow(
        box(title = tagList(icon("tags"), "临床与组学标签筛选"), width = 12, solidHeader = TRUE, status = "primary",
          p(class = "text-muted", icon("info-circle"),
            " 点击标签进行筛选，支持多标签组合（AND 逻辑）。再次点击取消选择。"),
          div(id = "tag_container", style = "display:flex; flex-wrap:wrap; gap:8px; margin:15px 0;",
              tags$button(class = "btn btn-primary tag-btn", `data-tag` = "Transcriptome",
                "转录组", tags$span(class = "tag-count-badge", textOutput("cnt_transcriptome"))),
              tags$button(class = "btn btn-info tag-btn", `data-tag` = "VDJ",
                "免疫组库(VDJ)", tags$span(class = "tag-count-badge", textOutput("cnt_vdj"))),
              tags$button(class = "btn btn-danger tag-btn", `data-tag` = "SNP",
                "基因组(SNP)", tags$span(class = "tag-count-badge", textOutput("cnt_snp"))),
              tags$button(class = "btn btn-info tag-btn", `data-tag` = "scRNA",
                "单细胞", tags$span(class = "tag-count-badge", textOutput("cnt_scrna"))),
              tags$button(class = "btn btn-success tag-btn", `data-tag` = "Methylation",
                "甲基化", tags$span(class = "tag-count-badge", textOutput("cnt_methylation"))),
              tags$button(class = "btn btn-warning tag-btn", `data-tag` = "miRNA",
                "miRNA", tags$span(class = "tag-count-badge", textOutput("cnt_mirna"))),
              tags$button(class = "btn btn-danger tag-btn", `data-tag` = "has_DEG",
                "含DEG分析", tags$span(class = "tag-count-badge", textOutput("cnt_deg"))),
              tags$button(class = "btn btn-primary tag-btn", `data-tag` = "has_expr",
                "含表达矩阵", tags$span(class = "tag-count-badge", textOutput("cnt_expr"))),
              tags$button(class = "btn btn-info tag-btn", `data-tag` = "has_plots",
                "含分析图片", tags$span(class = "tag-count-badge", textOutput("cnt_plots"))),
              tags$button(class = "btn btn-success tag-btn", `data-tag` = "large_sample",
                "大样本(>500)", tags$span(class = "tag-count-badge", textOutput("cnt_large"))),
              tags$button(class = "btn btn-warning tag-btn", `data-tag` = "high_genes",
                "高基因数(>20000)", tags$span(class = "tag-count-badge", textOutput("cnt_high_genes"))),
              tags$button(class = "btn btn-danger tag-btn", `data-tag` = "many_degs",
                "多DEG(>100)", tags$span(class = "tag-count-badge", textOutput("cnt_many_degs")))
          ),
          hr(),
          fluidRow(
            column(3, uiOutput("tag_summary")),
            column(9, DTOutput("tag_filtered_table"))
          )
        )
      )
    ),

    # ==================== Online Analysis ====================
    tabItem(tabName = "analysis",
      fluidRow(
        box(title = tagList(icon("flask"), "在线差异表达分析"), width = 12, solidHeader = TRUE, status = "primary",
          fluidRow(
            column(4, selectInput("analysis_gse", "1. 选择数据集",
                  choices = meta$GSE[meta$has_DEG == TRUE])),
            column(4, uiOutput("analysis_comp_ui")),
            column(4, align = "center", br(),
                   actionButton("run_analysis", "运行分析", class = "btn-primary btn-lg",
                                icon = icon("play")))
          ),
          hr(),
          # Empty state when no analysis has been run
          uiOutput("analysis_main")
        )
      )
    ),

    # ==================== Diagnostic Analysis ====================
    tabItem(tabName = "diagnostic",
      tags$div(class = "section-divider",
        tags$span(class = "section-divider-text", "诊断分析 — ROC 曲线"),
        tags$div(class = "section-divider-line")
      ),
      fluidRow(
        column(3,
          box(title = tagList(icon("sliders"), "参数设置"), width = 12, solidHeader = TRUE, collapsible = TRUE, status = "primary",
            selectInput("diag_dataset", "选择数据集", choices = NULL),
            uiOutput("diag_var_ui"),
            uiOutput("diag_group_ui"),
            selectInput("diag_gene", "选择基因/标志物", choices = NULL),
            actionButton("diag_run", "绘制 ROC 曲线", class = "btn-primary btn-block")
          )
        ),
        column(9,
          box(title = tagList(icon("chart-line"), "ROC 曲线"), width = 12, solidHeader = TRUE, status = "info",
            plotOutput("diag_roc_plot", height = "450px"),
            fluidRow(
              column(3, uiOutput("diag_auc_box")),
              column(3, uiOutput("diag_cutoff_box")),
              column(3, uiOutput("diag_sens_box")),
              column(3, uiOutput("diag_spec_box"))
            )
          ),
          box(title = tagList(icon("chart-bar"), "基因表达对比"), width = 12, solidHeader = TRUE, status = "success",
            plotOutput("diag_boxplot", height = "350px"),
            DTOutput("diag_gene_table")
          )
        )
      )
    ),

    # ==================== Prognosis Analysis ====================
    tabItem(tabName = "prognosis",
      tags$div(class = "section-divider",
        tags$span(class = "section-divider-text", "预后分析 — 治疗应答与疾病演进"),
        tags$div(class = "section-divider-line")
      ),
      fluidRow(
        column(3,
          box(title = tagList(icon("sliders"), "分析设置"), width = 12, solidHeader = TRUE, collapsible = TRUE, status = "primary",
            selectInput("prog_type", "分析类型", choices = list(
              "治疗应答预测 (GSE207465)" = "treatment",
              "疾病演进分析 (GSE94648)" = "progression"
            )),
            selectInput("prog_gene", "选择基因", choices = NULL),
            selectInput("prog_split", "分组方式", choices = list(
              "中位数 (High vs Low)" = "median",
              "三分位 (High vs Mid vs Low)" = "tertile"
            )),
            actionButton("prog_run", "执行分析", class = "btn-primary btn-block")
          )
        ),
        column(9,
           conditionalPanel(
            "input.prog_type == 'treatment'",
            box(title = tagList(icon("chart-line"), "治疗应答 ROC — 基线表达预测缓解"), width = 12, solidHeader = TRUE, status = "info",
              plotOutput("prog_roc_plot", height = "400px"),
              fluidRow(
                column(4, uiOutput("prog_auc_box")),
                column(4, uiOutput("prog_ci_box")),
                column(4, uiOutput("prog_n_box"))
              )
            ),
            box(title = tagList(icon("chart-bar"), "高/低表达组缓解率"), width = 12, solidHeader = TRUE, status = "success",
              plotOutput("prog_bar_plot", height = "300px"),
              uiOutput("prog_chi_box")
            )
          ),
          conditionalPanel(
            "input.prog_type == 'progression'",
            box(title = tagList(icon("chart-line"), "Kaplan-Meier 生存曲线 — 疾病演进时间"), width = 12, solidHeader = TRUE, status = "info",
              plotOutput("prog_km_plot", height = "450px"),
              fluidRow(
                column(6, uiOutput("prog_logrank_box")),
                column(6, uiOutput("prog_hr_box"))
              )
            ),
            box(title = tagList(icon("table"), "风险表"), width = 12, solidHeader = TRUE, status = "success",
              DTOutput("prog_risk_table")
            )
          )
        )
      )
    ),

    # ==================== Methods ====================
    tabItem(tabName = "methods",
      tags$div(class = "section-divider",
        tags$span(class = "section-divider-text", "数据分析方法"),
        tags$div(class = "section-divider-line")
      ),
      fluidRow(
        column(6,
          tags$div(class = "method-card",
            tags$div(class = "method-icon", style = "background:#dbeafe; color:#2563eb;", icon("cogs")),
            tags$h4(class = "method-title", "数据预处理"),
            tags$p(class = "method-desc",
              "所有原始表达数据经过标准化处理：微阵列数据采用 RMA 标准化，RNA-seq 数据采用 TPM/FPKM 标准化，甲基化数据采用 beta 值量化。质量控制包括样本完整性检查、批次效应校正和异常值剔除。")
          )
        ),
        column(6,
          tags$div(class = "method-card",
            tags$div(class = "method-icon", style = "background:#fce7f3; color:#ec4899;", icon("chart-bar")),
            tags$h4(class = "method-title", "差异表达分析"),
            tags$p(class = "method-desc",
              "使用 limma 包进行微阵列数据的差异表达分析，使用 DESeq2 进行 RNA-seq 数据的差异表达分析。差异基因判定标准：|log2FC| > 1 且 FDR < 0.05。多重检验校正采用 Benjamini-Hochberg 方法。")
          )
        ),
        column(6,
          tags$div(class = "method-card",
            tags$div(class = "method-icon", style = "background:#d1fae5; color:#10b981;", icon("image")),
            tags$h4(class = "method-title", "可视化分析"),
            tags$p(class = "method-desc",
              "火山图、热图、PCA 图等可视化基于 ggplot2 和 pheatmap 包生成。单细胞数据使用 UMAP/t-SNE 降维聚类，免疫组库分析使用 VDJtools 和 ImmCANO管道。")
          )
        ),
        column(6,
          tags$div(class = "method-card",
            tags$div(class = "method-icon", style = "background:#fef3c7; color:#f59e0b;", icon("info-circle")),
            tags$h4(class = "method-title", "平台说明"),
            tags$p(class = "method-desc",
              "本平台整合了 GEO 数据库中 IBD（炎症性肠病）相关多组学数据集，提供一站式数据检索、筛选和在线分析功能。所有数据集均来自外周血样本的人类研究。")
          )
        )
      ),
      fluidRow(
        column(12,
          tags$div(class = "app-footer",
            tags$p(
              tags$strong("IBD-BloodOmics"), " | ",
              "数据来源：", tags$a(href = "https://www.ncbi.nlm.nih.gov/geo/", target="_blank", "NCBI GEO"), " | ",
              "分析工具：R + Bioconductor | ",
              "部署平台：shinyapps.io"
            ),
            tags$p(style = "margin-top: 6px; font-size: 11px;",
              "© 2026 IBD-BloodOmics. All data is publicly available through NCBI GEO."
            )
          )
        )
      )
    )
  )
)

ui <- dashboardPage(header, sidebar, body, skin = "blue")

# ===================== SERVER =====================
server <- function(input, output, session) {

  # --- Shared reactive value ---
  rv <- reactiveValues(
    selected_gse = NULL,
    analysis_data = NULL,
    analysis_meta = NULL
  )

  # --- Reactive: filtered data for search ---
  filtered_data <- reactive({
    df <- meta

    if (!is.null(input$search_text) && nchar(trimws(input$search_text)) > 0) {
      q <- tolower(trimws(input$search_text))
      df <- df[grepl(q, tolower(df$GSE)) | grepl(q, tolower(df$Type)) | grepl(q, tolower(df$gene_desc)), ]
    }

    if (input$filter_type != "全部") {
      df <- df[df$Type == input$filter_type, ]
    }

    if (input$filter_omics == "转录组") {
      df <- df[df$Type == "Transcriptome", ]
    } else if (input$filter_omics == "单细胞") {
      df <- df[df$Type == "scRNA", ]
    } else if (input$filter_omics == "甲基化") {
      df <- df[df$Type == "Methylation", ]
    } else if (input$filter_omics == "miRNA") {
      df <- df[df$Type == "miRNA", ]
    } else if (input$filter_omics == "免疫组库(VDJ)") {
      df <- df[df$Type == "VDJ", ]
    } else if (input$filter_omics == "基因组(SNP)") {
      df <- df[df$Type == "SNP", ]
    }

    # Tissue source filter
    if (input$filter_tissue == "外周血") {
      df <- df[grepl("^Peripheral Blood", df$tissue_source), ]
    } else if (input$filter_tissue == "外周血（含分选细胞）") {
      df <- df[grepl("sorted cells|Whole Blood", df$tissue_source), ]
    } else if (input$filter_tissue == "混合组织") {
      df <- df[grepl("^Mixed", df$tissue_source), ]
    } else if (input$filter_tissue == "未知") {
      df <- df[grepl("^Unknown", df$tissue_source), ]
    }

    if (input$filter_deg == "是") {
      df <- df[df$has_DEG == TRUE, ]
    } else if (input$filter_deg == "否") {
      df <- df[df$has_DEG == FALSE, ]
    }

    # Sorting
    if (input$filter_sort == "样本数降序") {
      df <- df[order(-df$Samples), ]
    } else if (input$filter_sort == "基因数降序") {
      df <- df[order(-df$Genes), ]
    } else if (input$filter_sort == "DEG数降序") {
      df <- df[order(-df$DEGs), ]
    } else {
      df <- df[order(df$GSE), ]
    }

    df
  })

  # --- Clear filters ---
  observeEvent(input$clear_filters, {
    updateTextInput(session, "search_text", value = "")
    updateSelectInput(session, "filter_type", selected = "全部")
    updateSelectInput(session, "filter_deg", selected = "全部")
    updateSelectInput(session, "filter_omics", selected = "全部")
    updateSelectInput(session, "filter_tissue", selected = "全部")
    updateSelectInput(session, "filter_sort", selected = "GSE编号")
  })

  # --- Quick access navigation ---
  observeEvent(input$quick_go, {
    tab <- input$quick_go
    if (tab == "analysis") updateTabsetPanel(session, "tabs", selected = "analysis")
    else if (tab == "tags") updateTabsetPanel(session, "tabs", selected = "tags")
    else if (tab == "diagnostic") updateTabsetPanel(session, "tabs", selected = "diagnostic")
    else if (tab == "prognosis") updateTabsetPanel(session, "tabs", selected = "prognosis")
    else if (tab == "download") updateTabsetPanel(session, "tabs", selected = "dashboard")
  })

  # --- Search result count badge ---
  output$search_result_count <- renderUI({
    n <- nrow(filtered_data())
    tags$div(class = "result-badge",
      icon("database"), paste0(n, " 个数据集")
    )
  })

  # ==================== Dashboard Charts ====================
  output$chart_type <- renderPlot({
    df <- as.data.frame(table(meta$Type))
    colnames(df) <- c("Type", "Count")
    ggplot(df, aes(x = reorder(Type, Count), y = Count, fill = Type)) +
      geom_bar(stat = "identity", width = 0.65, show.legend = FALSE) +
      geom_text(aes(label = Count), hjust = -0.3, size = 4, fontface = "bold", color = "#1e293b") +
      coord_flip() +
      scale_fill_manual(values = TYPE_COLORS) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
      labs(title = NULL, x = NULL, y = NULL) +
      theme_ibd(13) +
      theme(legend.position = "none")
  })

  output$chart_omics <- renderPlot({
    omics_counts <- as.data.frame(table(meta$Type))
    colnames(omics_counts) <- c("Type", "Count")
    omics_counts <- omics_counts[omics_counts$Count > 0, ]
    omics_counts <- omics_counts[order(-omics_counts$Count), ]
    omics_counts$Label <- TYPE_LABELS[as.character(omics_counts$Type)]
    omics_counts$Label <- factor(omics_counts$Label, levels = omics_counts$Label)
    omics_counts$Pct <- omics_counts$Count / sum(omics_counts$Count) * 100

    # Calculate mid-angle positions for outer labels
    omics_counts$cumsum <- cumsum(omics_counts$Count)
    omics_counts$mid_y <- omics_counts$cumsum - omics_counts$Count / 2
    total_n <- sum(omics_counts$Count)
    omics_counts$angle <- 90 - 360 * omics_counts$mid_y / total_n
    omics_counts$hjust <- ifelse(abs(omics_counts$angle) > 90, 1, 0)

    ggplot() +
      geom_bar(data = omics_counts, aes(x = 0.5, y = Count, fill = Label),
               stat = "identity", width = 1, color = "white", linewidth = 1.5) +
      coord_polar("y") +
      geom_text(data = omics_counts,
                aes(x = 1.15, y = mid_y,
                    label = paste0(Count, " (", round(Pct, 0), "%)"),
                    hjust = hjust),
                size = 3, fontface = "bold", color = "#1e293b") +
      scale_fill_manual(values = setNames(TYPE_COLORS[as.character(omics_counts$Type)], omics_counts$Label)) +
      xlim(0, 1.5) +
      labs(title = NULL) +
      theme_void(base_size = 11) +
      theme(legend.position = "right",
            legend.text = element_text(size = 9, color = "#475569"),
            legend.title = element_blank(),
            legend.key.size = unit(0.7, "cm"))
  })

  output$chart_samples <- renderPlot({
    df <- meta[order(-meta$Samples), ][1:min(15, nrow(meta)), ]
    ggplot(df, aes(x = reorder(GSE, Samples), y = Samples, fill = Samples)) +
      geom_bar(stat = "identity", width = 0.65) +
      geom_text(aes(label = format(Samples, big.mark=",")), hjust = -0.15, size = 3, color = "#475569") +
      coord_flip() +
      scale_fill_gradient(low = "#93c5fd", high = "#1e40af") +
      scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
      labs(title = NULL, x = NULL, y = NULL) +
      theme_ibd(11) +
      theme(legend.position = "none",
            axis.text.y = element_text(size = 9, color = "#475569", family = "mono"))
  })

  # --- Dashboard: Hover tooltips ---
  output$tt_type <- renderUI({
    req(input$hover_type)
    hp <- input$hover_type
    df <- as.data.frame(table(meta$Type))
    colnames(df) <- c("Type", "Count")
    df <- df[order(df$Count), ]
    idx <- ceiling(hp$y)
    if (idx >= 1 && idx <= nrow(df)) {
      row <- df[idx, ]
      tags$div(class = "chart-tooltip",
        tags$strong(row$Type), " | ", row$Count, " 个数据集")
    }
  })

  output$tt_omics <- renderUI({
    req(input$hover_omics)
    hp <- input$hover_omics
    df <- as.data.frame(table(meta$Type))
    colnames(df) <- c("Type", "Count")
    df <- df[df$Count > 0, ]
    df <- df[order(-df$Count), ]
    total <- sum(df$Count)
    cum <- cumsum(df$Count) / total * 360
    start_angle <- c(0, head(cum, -1))
    angle <- (atan2(hp$y - 0.5, hp$x - 0.5) * 180 / pi + 360) %% 360
    for (i in seq_len(nrow(df))) {
      if (angle >= start_angle[i] && angle < cum[i]) {
        pct <- round(df$Count[i] / total * 100, 1)
        label <- TYPE_LABELS[as.character(df$Type[i])]
        return(tags$div(class = "chart-tooltip",
          tags$strong(label), " | ", df$Count[i], " 个 (", pct, "%)"))
      }
    }
    NULL
  })

  output$tt_samples <- renderUI({
    req(input$hover_samples)
    hp <- input$hover_samples
    df <- meta[order(-meta$Samples), ][1:min(15, nrow(meta)), ]
    df <- df[order(df$Samples), ]
    idx <- ceiling(hp$y)
    if (idx >= 1 && idx <= nrow(df)) {
      row <- df[idx, ]
      tags$div(class = "chart-tooltip",
        tags$strong(row$GSE), " | 样本: ", format(row$Samples, big.mark = ","),
        " | 类型: ", row$Type)
    }
  })

  # --- Dashboard: Chart click navigation ---
  observeEvent(input$click_type, {
    hp <- input$click_type
    df <- as.data.frame(table(meta$Type))
    colnames(df) <- c("Type", "Count")
    df <- df[order(df$Count), ]
    idx <- ceiling(hp$y)
    if (idx >= 1 && idx <= nrow(df)) {
      sel_type <- as.character(df$Type[idx])
      updateSelectInput(session, "filter_type", selected = sel_type)
      updateSelectInput(session, "filter_omics", selected = "全部")
      updateTabsetPanel(session, "tabs", selected = "search")
    }
  })

  observeEvent(input$click_omics, {
    hp <- input$click_omics
    df <- as.data.frame(table(meta$Type))
    colnames(df) <- c("Type", "Count")
    df <- df[df$Count > 0, ]
    df <- df[order(-df$Count), ]
    total <- sum(df$Count)
    cum <- cumsum(df$Count) / total * 360
    start_angle <- c(0, head(cum, -1))
    angle <- (atan2(hp$y - 0.5, hp$x - 0.5) * 180 / pi + 360) %% 360
    for (i in seq_len(nrow(df))) {
      if (angle >= start_angle[i] && angle < cum[i]) {
        sel_type <- as.character(df$Type[i])
        omics_label <- switch(sel_type,
          "Transcriptome" = "\u8f6c\u5f55\u7ec4",
          "scRNA" = "\u5355\u7ec6\u80de",
          "Methylation" = "\u7532\u57fa\u5316",
          "miRNA" = "miRNA",
          "VDJ" = "\u514d\u75ab\u7ec4\u5e93(VDJ)",
          "SNP" = "\u57fa\u56e0\u7ec4(SNP)",
          "\u5168\u90e8")
        updateSelectInput(session, "filter_type", selected = "全部")
        updateSelectInput(session, "filter_omics", selected = omics_label)
        updateTabsetPanel(session, "tabs", selected = "search")
        return()
      }
    }
  })

  observeEvent(input$click_samples, {
    hp <- input$click_samples
    df <- meta[order(-meta$Samples), ][1:min(15, nrow(meta)), ]
    df <- df[order(df$Samples), ]
    idx <- ceiling(hp$y)
    if (idx >= 1 && idx <= nrow(df)) {
      gse <- as.character(df$GSE[idx])
      rv$selected_gse <- gse
      row <- meta[meta$GSE == gse, ]
      showModal(modalDialog(
        title = tags$span(style = "font-size:20px; font-weight:800; color:#2563eb;",
                          paste0(gse, " — 数据集详情")),
        size = "l", easyClose = TRUE,
        fluidRow(
          column(6,
            div(class = "detail-card",
              span(class = "detail-label", "数据集类型"), br(),
              span(class = "detail-value", row$Type)),
            div(class = "detail-card",
              span(class = "detail-label", "样本数"), br(),
              span(class = "detail-value", format(row$Samples, big.mark = ","))),
            div(class = "detail-card",
              span(class = "detail-label", "基因数"), br(),
              span(class = "detail-value", format(row$Genes, big.mark = ",")))
          ),
          column(6,
            div(class = "detail-card",
              span(class = "detail-label", "DEG 差异基因数"), br(),
              span(class = "detail-value", ifelse(row$DEGs > 0, format(row$DEGs, big.mark = ","), "无"))),
            div(class = "detail-card",
              span(class = "detail-label", "分析图片数"), br(),
              span(class = "detail-value", ifelse(row$Plots > 0, row$Plots, "无"))),
            div(class = "detail-card",
              span(class = "detail-label", "分析功能数"), br(),
              span(class = "detail-value", row$Features))
          )
        ),
        hr(),
        h5(tags$i(class="fa fa-dna"), " 组学特征"),
        fluidRow(
          column(3, p(strong("单细胞: "), ifelse(row$scRNA, "是", "否"))),
          column(3, p(strong("甲基化: "), ifelse(row$Methylation, "是", "否"))),
          column(3, p(strong("miRNA: "), ifelse(row$miRNA, "是", "否"))),
          column(3, p(strong("基因描述: "), row$gene_desc))
        ),
        hr(),
        fluidRow(
          column(6,
            if (row$has_DEG) {
              actionButton("dash_modal_analysis", "前往在线分析",
                           class = "btn-primary btn-jump", icon = icon("flask"))
            }
          ),
          column(6,
            tags$a(href = row$geo_url, target = "_blank",
                   class = "btn btn-info btn-jump", icon("external-link"), " GEO 页面")
          )
        )
      ))
    }
  })

  observeEvent(input$dash_modal_analysis, {
    removeModal()
    updateSelectInput(session, "analysis_gse", selected = rv$selected_gse)
    updateTabsetPanel(session, "tabs", selected = "analysis")
  })

  # --- Dashboard: InfoBox clicks ---
  observeEvent(input$info_click, {
    cmd <- input$info_click
    if (cmd == "datasets") {
      updateSelectInput(session, "filter_type", selected = "全部")
      updateSelectInput(session, "filter_omics", selected = "全部")
      updateSelectInput(session, "filter_deg", selected = "全部")
      updateSelectInput(session, "filter_sort", selected = "GSE编号")
      updateTabsetPanel(session, "tabs", selected = "search")
    } else if (cmd == "samples") {
      updateSelectInput(session, "filter_type", selected = "全部")
      updateSelectInput(session, "filter_omics", selected = "全部")
      updateSelectInput(session, "filter_deg", selected = "全部")
      updateSelectInput(session, "filter_sort", selected = "样本数降序")
      updateTabsetPanel(session, "tabs", selected = "search")
    } else if (cmd == "genes") {
      showModal(modalDialog(
        title = tags$span(style = "font-size:20px; font-weight:800; color:#f59e0b;",
                          icon("dna"), " 去重基因符号统计"),
        size = "m", easyClose = TRUE,
        h5(tags$strong(style="color:#1e293b;", "59,760 个唯一基因符号")),
        p("来自 20 个使用标准基因符号注释的数据集，去重取并集后得到。仅统计符合 HGNC 命名规范的基因符号，排除全名描述、Excel日期乱码和非人类基因。"),
        hr(),
        h6(tags$strong("包含类型：")),
        tags$ul(
          tags$li("蛋白编码基因 (如 TP53, BRCA1)"),
          tags$li("长链非编码RNA (lncRNA, 如 A1BG-AS1)"),
          tags$li("假基因及其他非编码RNA")
        ),
        hr(),
        h6(tags$strong("未计入的数据集 (5个)：")),
        tags$ul(
          tags$li("使用基因全名描述的数据集 (如 1-acylglycerol-3-phosphate O-acyltransferase)"),
          tags$li("使用非人类基因命名的数据集 (如 aga-miR 蚊虫miRNA)"),
          tags$li("miRNA数据集 (hsa-miR-xxx) 单独统计，共1,671个")
        ),
        p(class = "text-muted", tags$i(class="fa fa-info-circle"),
          " 原数字979,052是所有数据集行数直接加总，存在重叠基因重复计算和探针误算，已修正为仅统计标准基因符号。")
      ))
    } else if (cmd == "deg") {
      updateSelectInput(session, "filter_type", selected = "全部")
      updateSelectInput(session, "filter_omics", selected = "全部")
      updateSelectInput(session, "filter_deg", selected = "是")
      updateSelectInput(session, "filter_sort", selected = "DEG数降序")
      updateTabsetPanel(session, "tabs", selected = "search")
    }
  })

  # ==================== Search & Filter ====================
  output$results_table <- renderDT({
    df <- filtered_data()
    display <- df[, c("GSE", "Type", "Samples", "Genes", "DEGs", "Plots", "Features")]
    datatable(display,
      options = list(
        pageLength = 10,
        scrollX = TRUE,
        dom = 'frtip',
        columnDefs = list(list(className = "dt-center", targets = "_all"))
      ),
      rownames = FALSE,
      selection = "single",
      class = "display hover"
    ) %>%
      formatCurrency(c("Samples", "Genes", "DEGs"), currency = "", interval = 3, mark = ",")
  })

  # Row click detail modal
  observeEvent(input$search_row_clicked, {
    rv$selected_gse <- input$search_row_clicked
    row <- meta[meta$GSE == input$search_row_clicked, ]

    showModal(modalDialog(
      title = tags$span(style = "font-size:20px; font-weight:800; color:#2563eb;",
                        paste0(row$GSE, " — 数据集详情")),
      size = "l", easyClose = TRUE,
      fluidRow(
        column(6,
          div(class = "detail-card",
            span(class = "detail-label", "数据集类型"), br(),
            span(class = "detail-value", row$Type)
          ),
          div(class = "detail-card",
            span(class = "detail-label", "样本数"), br(),
            span(class = "detail-value", format(row$Samples, big.mark = ","))
          ),
          div(class = "detail-card",
            span(class = "detail-label", "基因数"), br(),
            span(class = "detail-value", format(row$Genes, big.mark = ","))
          )
        ),
        column(6,
          div(class = "detail-card",
            span(class = "detail-label", "DEG 差异基因数"), br(),
            span(class = "detail-value", ifelse(row$DEGs > 0, format(row$DEGs, big.mark = ","), "无"))
          ),
          div(class = "detail-card",
            span(class = "detail-label", "分析图片数"), br(),
            span(class = "detail-value", ifelse(row$Plots > 0, row$Plots, "无"))
          ),
          div(class = "detail-card",
            span(class = "detail-label", "分析功能数"), br(),
            span(class = "detail-value", row$Features)
          )
        )
      ),
      hr(),
      h5(tags$i(class="fa fa-tint"), " 组织来源"),
      div(style = "padding: 8px 0;",
        tissue <- row$tissue_source,
        ts_class <- if (grepl("^Peripheral Blood", tissue)) {
          "tissue-badge blood"
        } else if (grepl("^Mixed", tissue)) {
          "tissue-badge mixed"
        } else if (grepl("^Unknown", tissue)) {
          "tissue-badge unknown"
        } else {
          "tissue-badge unknown"
        },
        tags$span(class = ts_class, style = "display:inline-block; padding:6px 14px; border-radius:14px; font-size:13px; font-weight:600;",
          icon(if (grepl("^Peripheral Blood", tissue)) "check-circle" else if (grepl("^Mixed", tissue)) "exclamation-triangle" else "question-circle"),
          paste0(" ", tissue)
        )
      ),
      hr(),
      h5(tags$i(class="fa fa-dna"), " 组学特征"),
      fluidRow(
        column(3, p(strong("单细胞: "), ifelse(row$scRNA, "是", "否"))),
        column(3, p(strong("甲基化: "), ifelse(row$Methylation, "是", "否"))),
        column(3, p(strong("miRNA: "), ifelse(row$miRNA, "是", "否"))),
        column(3, p(strong("基因描述: "), row$gene_desc))
      ),
      hr(),
      fluidRow(
        column(6,
          if (row$has_DEG) {
            actionButton("modal_jump_analysis", "前往在线分析",
                         class = "btn-primary btn-jump", icon = icon("flask"))
          }
        ),
        column(6,
          tags$a(href = row$geo_url, target = "_blank",
                 class = "btn btn-info btn-jump", icon("external-link"), " GEO 页面")
        )
      )
    ))
  })

  observeEvent(input$jump_to_analysis, {
    sel <- input$results_table_rows_selected
    if (length(sel) > 0) {
      gse <- filtered_data()$GSE[sel]
      updateSelectInput(session, "analysis_gse", selected = gse)
    }
    updateTabsetPanel(session, "tabs", selected = "analysis")
  })

  observeEvent(input$jump_to_download, {
    sel <- input$results_table_rows_selected
    if (length(sel) > 0) {
      gse <- filtered_data()$GSE[sel]
      updateSelectInput(session, "dl_gse", selected = gse)
    }
    updateTabsetPanel(session, "tabs", selected = "dashboard")
  })

  observeEvent(input$modal_jump_analysis, {
    removeModal()
    updateSelectInput(session, "analysis_gse", selected = rv$selected_gse)
    updateTabsetPanel(session, "tabs", selected = "analysis")
  })

  output$download_filtered <- downloadHandler(
    filename = function() "IBD_filtered_datasets.xlsx",
    content = function(file) {
      df <- filtered_data()[, c("GSE", "Type", "Samples", "Genes", "DEGs", "Plots", "Features")]
      write.xlsx(df, file)
    }
  )

  # ==================== Download Module (Dashboard) ====================
  output$dl_expr_info <- renderUI({
    gse <- input$dl_gse
    req(gse)
    raw <- meta_raw[meta_raw$gse == gse, ]

    expr_file <- raw$expr_file
    if (is.null(expr_file) || is.na(expr_file) || nchar(expr_file) == 0) {
      return(tags$div(class = "dl-info",
        tags$p(tags$strong("表达谱文件: "), tags$span(style="color:#94a3b8;", "无")),
        tags$p(tags$strong("行数: "), tags$span(style="color:#94a3b8;", "—"))
      ))
    }

    expr_rows <- raw$expr_rows
    expr_cols <- ifelse(is.null(raw$expr_cols) || is.na(raw$expr_cols), raw$sample_rows, raw$expr_cols)

    tags$div(class = "dl-info",
      tags$p(tags$strong("表达谱文件: "), expr_file),
      tags$p(tags$strong("行数: "), format(expr_rows, big.mark=","),
             " | ", tags$strong("列数: "), format(expr_cols, big.mark=",")),
      tags$p(tags$strong("基因描述: "), raw$gene_desc)
    )
  })

  output$dl_sample_info <- renderUI({
    gse <- input$dl_gse
    req(gse)
    raw <- meta_raw[meta_raw$gse == gse, ]

    sample_file <- raw$sample_file
    if (is.null(sample_file) || is.na(sample_file) || nchar(sample_file) == 0) {
      return(tags$div(class = "dl-info",
        tags$p(tags$strong("样本信息文件: "), tags$span(style="color:#94a3b8;", "无")),
        tags$p(tags$strong("样本数: "), tags$span(style="color:#94a3b8;", "—"))
      ))
    }

    tags$div(class = "dl-info",
      tags$p(tags$strong("样本信息文件: "), sample_file),
      tags$p(tags$strong("样本数: "), format(raw$sample_rows, big.mark=",")),
      tags$p(tags$strong("数据集类型: "), raw$dataset_type)
    )
  })

  output$dl_geo_link <- renderUI({
    gse <- input$dl_gse
    req(gse)
    raw <- meta_raw[meta_raw$gse == gse, ]
    tags$a(href = raw$geo_url, target = "_blank",
           class = "btn btn-warning btn-lg",
           icon("external-link"),
           paste0(" 在 GEO 下载 ", gse, " 原始数据"))
  })

  output$dl_expr_meta <- downloadHandler(
    filename = function() paste0(input$dl_gse, "_expression_metadata.xlsx"),
    content = function(file) {
      gse <- input$dl_gse
      raw <- meta_raw[meta_raw$gse == gse, ]
      expr_cols_val <- ifelse(is.null(raw$expr_cols) || is.na(raw$expr_cols), raw$sample_rows, raw$expr_cols)
      df <- data.frame(
        Field = c("GSE编号", "数据集类型", "表达谱文件名", "基因行数", "样本列数",
                  "基因描述", "基因来源", "有基因符号版", "GEO链接"),
        Value = c(raw$gse, raw$dataset_type, raw$expr_file,
                  format(raw$expr_rows, big.mark=","),
                  format(expr_cols_val, big.mark=","),
                  raw$gene_desc, raw$gene_source,
                  ifelse(isTRUE(raw$has_genesymbol_expr), "是", "否"),
                  raw$geo_url),
        stringsAsFactors = FALSE
      )
      write.xlsx(df, file)
    }
  )

  output$dl_sample_meta <- downloadHandler(
    filename = function() paste0(input$dl_gse, "_sample_metadata.xlsx"),
    content = function(file) {
      gse <- input$dl_gse
      raw <- meta_raw[meta_raw$gse == gse, ]
      deg_cnt <- ifelse(is.null(raw$deg_count) || is.na(raw$deg_count), 0, raw$deg_count)
      plot_cnt <- ifelse(is.null(raw$plot_count) || is.na(raw$plot_count), 0, raw$plot_count)
      df <- data.frame(
        Field = c("GSE编号", "数据集类型", "样本信息文件名", "样本数",
                  "有表达数据", "有DEG分析", "DEG数量", "分析图片数", "GEO链接"),
        Value = c(raw$gse, raw$dataset_type, raw$sample_file,
                  format(raw$sample_rows, big.mark=","),
                  ifelse(isTRUE(raw$has_expression), "是", "否"),
                  ifelse(isTRUE(raw$has_deg), "是", "否"),
                  format(deg_cnt, big.mark=","),
                  format(plot_cnt, big.mark=","),
                  raw$geo_url),
        stringsAsFactors = FALSE
      )
      write.xlsx(df, file)
    }
  )

  # ==================== Clinical Tags ====================
  # Tag count outputs
  output$cnt_transcriptome <- renderText(sum(meta$Type == "Transcriptome"))
  output$cnt_vdj <- renderText(sum(meta$Type == "VDJ"))
  output$cnt_snp <- renderText(sum(meta$Type == "SNP"))
  output$cnt_scrna <- renderText(sum(meta$Type == "scRNA"))
  output$cnt_methylation <- renderText(sum(meta$Type == "Methylation"))
  output$cnt_mirna <- renderText(sum(meta$Type == "miRNA"))
  output$cnt_deg <- renderText(sum(meta$has_DEG == TRUE))
  output$cnt_expr <- renderText(sum(meta$has_expr == TRUE))
  output$cnt_plots <- renderText(sum(meta$has_plots == TRUE))
  output$cnt_large <- renderText(sum(meta$Samples > 500, na.rm = TRUE))
  output$cnt_high_genes <- renderText(sum(meta$Genes > 20000, na.rm = TRUE))
  output$cnt_many_degs <- renderText(sum(meta$DEGs > 100, na.rm = TRUE))

  tag_filtered <- reactive({
    df <- meta
    tags <- input$active_tags
    if (is.null(tags) || length(tags) == 0) return(df)
    for (t in tags) {
      if (t == "Transcriptome") df <- df[df$Type == "Transcriptome", ]
      else if (t == "VDJ") df <- df[df$Type == "VDJ", ]
      else if (t == "SNP") df <- df[df$Type == "SNP", ]
      else if (t == "scRNA") df <- df[df$Type == "scRNA", ]
      else if (t == "Methylation") df <- df[df$Type == "Methylation", ]
      else if (t == "miRNA") df <- df[df$Type == "miRNA", ]
      else if (t == "has_DEG") df <- df[df$has_DEG == TRUE, ]
      else if (t == "has_expr") df <- df[df$has_expr == TRUE, ]
      else if (t == "has_plots") df <- df[df$has_plots == TRUE, ]
      else if (t == "large_sample") df <- df[df$Samples > 500, ]
      else if (t == "high_genes") df <- df[df$Genes > 20000, ]
      else if (t == "many_degs") df <- df[df$DEGs > 100, ]
    }
    df
  })

  output$tag_summary <- renderUI({
    n <- nrow(tag_filtered())
    total <- nrow(meta)
    infoBox(
      "匹配结果", paste0(n, " / ", total),
      subtitle = if (is.null(input$active_tags) || length(input$active_tags) == 0) "未选择标签" else paste0("已选 ", length(input$active_tags), " 个标签"),
      icon = icon("filter"), color = if (n > 0) "green" else "red"
    )
  })

  output$tag_filtered_table <- renderDT({
    df <- tag_filtered()
    if (nrow(df) == 0) return(NULL)
    display <- df[, c("GSE", "Type", "Samples", "Genes", "DEGs", "Features")]
    datatable(display,
      options = list(pageLength = 8, scrollX = TRUE,
                     columnDefs = list(list(className = "dt-center", targets = "_all"))),
      rownames = FALSE, class = "display hover") %>%
      formatCurrency(c("Samples", "Genes", "DEGs"), currency = "", interval = 3, mark = ",")
  })

  # ==================== Online Analysis ====================
  output$analysis_comp_ui <- renderUI({
    gse <- input$analysis_gse
    comps <- deg_map[[gse]]
    if (is.null(comps) || length(comps) == 0) {
      comps <- c("暂无对比组数据")
    }
    # Default to best comparison from deg_data if available
    best_comp <- if (!is.null(deg_data[[gse]])) deg_data[[gse]]$comparison else comps[1]
    if (!best_comp %in% comps) best_comp <- comps[1]
    selectInput("analysis_comp", "2. 选择对比组", choices = comps, selected = best_comp)
  })

  # Main analysis area: shows empty state or full analysis
  output$analysis_main <- renderUI({
    if (is.null(rv$analysis_data)) {
      # Empty state prompt
      tags$div(class = "empty-state",
        tags$i(class = "fa fa-flask"),
        tags$h4("开始你的分析"),
        tags$p("选择数据集和对比组，点击「运行分析」按钮生成交互式火山图和差异基因表格。")
      )
    } else {
      # Full analysis layout
      data_info <- if (!is.null(rv$analysis_meta)) {
        tags$div(class = "data-info-bar",
          tags$span(class = "data-info-tag",
            icon("database"), paste0(" ", rv$analysis_meta$gse)
          ),
          tags$span(class = "data-info-tag",
            icon("git-compare"), paste0(" ", rv$analysis_meta$comp)
          ),
          tags$span(class = "data-info-tag",
            icon("list"), paste0(" ", format(rv$analysis_meta$total_genes, big.mark=","), " 总基因")
          ),
          if (isTRUE(rv$analysis_meta$is_real_data)) {
            tags$span(class = "data-info-tag data-info-real", icon("check-circle"), " 真实基因符号")
          } else {
            tags$span(class = "data-info-tag data-info-warn", icon("exclamation-triangle"), " 探针ID")
          }
        )
      } else NULL

      tagList(
        data_info,
        fluidRow(
          column(3,
            sliderInput("thr_logfc", "log2FC 阈值", min = 0.5, max = 3, value = 1, step = 0.1),
            sliderInput("thr_pval", "-log10(P) 阈值", min = 0.5, max = 5, value = 1.3, step = 0.1)
          ),
          column(9,
            fluidRow(
              column(4, uiOutput("stat_up")),
              column(4, uiOutput("stat_down")),
              column(4, uiOutput("stat_ns"))
            ),
            br(),
            tabsetPanel(
              tabPanel(tagList(icon("chart-scatter"), " 火山图"),
                plotOutput("volcano_plot", height = 400, click = "volcano_click")
              ),
              tabPanel(tagList(icon("image"), " 热图"),
                div(style = "text-align: center; padding: 10px;",
                  imageOutput("heatmap_img", height = 420)
                )
              ),
              tabPanel(tagList(icon("chart-pie"), " PCA降维图"),
                div(style = "text-align: center; padding: 10px;",
                  imageOutput("pca_img", height = 420)
                )
              )
            )
          )
        ),
        hr(),
        fluidRow(
          column(12,
            textInput("gene_search", "搜索基因名（可选）", placeholder = "输入基因名筛选表格..."),
            DTOutput("top20_table")
          )
        )
      )
    }
  })

  observeEvent(input$run_analysis, {
    gse <- input$analysis_gse
    comp <- input$analysis_comp
    comp_label <- if (is.null(comp) || comp == "") "(未选择)" else comp

    # Load real DEG data from pre-extracted JSON
    d <- deg_data[[gse]]
    if (is.null(d)) {
      showNotification(
        tags$span(icon("exclamation-triangle"), paste0(" 未找到 ", gse, " 的DEG数据")),
        type = "error", duration = 5
      )
      return()
    }

    # Convert nested list to data frame
    gene_list <- d$genes
    n <- length(gene_list)
    rv$analysis_data <- data.frame(
      Gene = vapply(gene_list, function(x) x$gene, character(1)),
      logFC = vapply(gene_list, function(x) as.numeric(x$logFC), numeric(1)),
      negLogP = vapply(gene_list, function(x) as.numeric(x$negLogP), numeric(1)),
      P.Value = vapply(gene_list, function(x) as.numeric(x$P.Value), numeric(1)),
      adj.P.Val = vapply(gene_list, function(x) as.numeric(x$adj.P.Val), numeric(1)),
      Change = vapply(gene_list, function(x) ifelse(is.null(x$change), "NS", x$change), character(1)),
      stringsAsFactors = FALSE
    )

    # Store metadata about the analysis
    rv$analysis_meta <- list(
      gse = gse,
      comp = d$comparison,
      total_genes = d$total_genes,
      is_real_data = d$is_real_data,
      selected_comp_label = comp_label
    )

    data_type_msg <- if (isTRUE(d$is_real_data)) "真实基因符号" else "探针ID (需映射)"
    showNotification(
      tags$span(icon("check-circle"),
        paste0(" 分析完成：", gse, " | ", d$comparison, " | ", n, " 基因 | ", data_type_msg)),
      type = "message", duration = 5
    )
  })

  output$volcano_plot <- renderPlot({
    req(rv$analysis_data)
    df <- rv$analysis_data
    lfc_thr <- input$thr_logfc
    p_thr <- input$thr_pval

    # Compute category based on user thresholds
    df$Category <- ifelse(df$logFC > lfc_thr & df$negLogP > p_thr, "Up",
                          ifelse(df$logFC < -lfc_thr & df$negLogP > p_thr, "Down", "NS"))

    n_up <- sum(df$Category == "Up")
    n_down <- sum(df$Category == "Down")
    n_ns <- sum(df$Category == "NS")

    # Title with comparison info
    title_str <- if (!is.null(rv$analysis_meta)) {
      paste0("Volcano Plot — ", rv$analysis_meta$gse, " | ", rv$analysis_meta$comp)
    } else {
      paste0("Volcano Plot — ", input$analysis_gse)
    }

    # Get top 10 significant genes for labeling
    sig_genes <- df[df$Category != "NS", ]
    if (nrow(sig_genes) > 0) {
      sig_genes <- sig_genes[order(-abs(sig_genes$logFC)), ]
      top_labels <- head(sig_genes, 10)
    } else {
      top_labels <- df[0, ]
    }

    p <- ggplot(df, aes(x = logFC, y = negLogP, color = Category)) +
      geom_point(alpha = 0.4, size = 1.5) +
      scale_color_manual(values = c("Up" = "#ef4444", "Down" = "#3b82f6", "NS" = "#cbd5e1"),
                         labels = c("Up" = paste0("Up (", n_up, ")"),
                                    "Down" = paste0("Down (", n_down, ")"),
                                    "NS" = paste0("NS (", n_ns, ")"))) +
      geom_hline(yintercept = p_thr, linetype = "dashed", color = "#64748b", linewidth = 0.5, alpha = 0.6) +
      geom_vline(xintercept = c(-lfc_thr, lfc_thr), linetype = "dashed", color = "#64748b", linewidth = 0.5, alpha = 0.6) +
      annotate("text", x = max(df$logFC) * 0.7, y = max(df$negLogP) * 0.95,
               label = paste0("Up: ", n_up), color = "#ef4444", fontface = "bold", size = 5) +
      annotate("text", x = min(df$logFC) * 0.7, y = max(df$negLogP) * 0.95,
               label = paste0("Down: ", n_down), color = "#3b82f6", fontface = "bold", size = 5)

    # Add gene name labels for top significant genes (only if real gene symbols)
    if (nrow(top_labels) > 0 && isTRUE(rv$analysis_meta$is_real_data)) {
      p <- p + ggrepel::geom_text_repel(data = top_labels,
        aes(label = Gene), size = 3, max.overlaps = 15,
        color = "#1e293b", bg.color = "white", bg.r = 0.15, segment.color = "#94a3b8")
    }

    p + labs(title = title_str,
             x = expression(log[2]~Fold~Change),
             y = expression(-log[10]~(italic(p)~value)),
             color = NULL) +
      theme_ibd(13) +
      theme(legend.position = "right")
  })

  output$stat_up <- renderUI({
    req(rv$analysis_data)
    lfc_thr <- input$thr_logfc; p_thr <- input$thr_pval
    n <- sum(rv$analysis_data$logFC > lfc_thr & rv$analysis_data$negLogP > p_thr)
    tags$div(class = "stat-mini-box", style = "background: linear-gradient(135deg, #fee2e2, #fecaca);",
      tags$div(class = "stat-mini-num", style = "color: #dc2626;", format(n, big.mark=",")),
      tags$div(class = "stat-mini-label", style = "color: #991b1b;", "上调基因")
    )
  })
  output$stat_down <- renderUI({
    req(rv$analysis_data)
    lfc_thr <- input$thr_logfc; p_thr <- input$thr_pval
    n <- sum(rv$analysis_data$logFC < -lfc_thr & rv$analysis_data$negLogP > p_thr)
    tags$div(class = "stat-mini-box", style = "background: linear-gradient(135deg, #dbeafe, #bfdbfe);",
      tags$div(class = "stat-mini-num", style = "color: #2563eb;", format(n, big.mark=",")),
      tags$div(class = "stat-mini-label", style = "color: #1e40af;", "下调基因")
    )
  })
  output$stat_ns <- renderUI({
    req(rv$analysis_data)
    lfc_thr <- input$thr_logfc; p_thr <- input$thr_pval
    n <- nrow(rv$analysis_data) -
         sum(rv$analysis_data$logFC > lfc_thr & rv$analysis_data$negLogP > p_thr) -
         sum(rv$analysis_data$logFC < -lfc_thr & rv$analysis_data$negLogP > p_thr)
    tags$div(class = "stat-mini-box", style = "background: linear-gradient(135deg, #f1f5f9, #e2e8f0);",
      tags$div(class = "stat-mini-num", style = "color: #475569;", format(n, big.mark=",")),
      tags$div(class = "stat-mini-label", style = "color: #334155;", "无显著变化")
    )
  })

  output$top20_table <- renderDT({
    req(rv$analysis_data)
    df <- rv$analysis_data
    lfc_thr <- input$thr_logfc
    p_thr <- input$thr_pval

    df$Significance <- ifelse(df$logFC > lfc_thr & df$negLogP > p_thr, "Up",
                              ifelse(df$logFC < -lfc_thr & df$negLogP > p_thr, "Down", "NS"))

    df <- df[order(-abs(df$logFC)), ]
    df$negLogP <- NULL

    # Rename columns for display
    colnames(df) <- c("Gene", "logFC", "P.Value", "adj.P.Val", "Change", "Significance")

    search_term <- input$gene_search
    if (!is.null(search_term) && nchar(trimws(search_term)) > 0) {
      df <- df[grepl(trimws(search_term), df$Gene, ignore.case = TRUE), ]
    }

    datatable(df,
      options = list(pageLength = 15, scrollX = TRUE,
                     columnDefs = list(list(className = "dt-center", targets = "_all"))),
      rownames = FALSE) %>%
      formatRound(c("logFC", "P.Value", "adj.P.Val"), 3) %>%
      formatStyle("Significance",
        target = "row",
        backgroundColor = styleEqual(c("Up", "Down", "NS"), c("#fef2f2", "#eff6ff", "#f8fafc"))
      ) %>%
      formatStyle("Change",
        target = "cell",
        color = styleEqual(c("Up", "Down", "NS"), c("#dc2626", "#2563eb", "#64748b")),
        fontWeight = styleEqual(c("Up", "Down"), c("bold", "bold"))
      )
  })

  observeEvent(input$volcano_click, {
    req(rv$analysis_data)
    click <- input$volcano_click
    df <- rv$analysis_data
    near_pt <- which.min((df$logFC - click$x)^2 + (df$negLogP - click$y)^2)
    gene <- df[near_pt, ]
    showModal(modalDialog(
      title = tags$span(style = "font-weight:700; color:#2563eb;", gene$Gene),
      size = "s", easyClose = TRUE,
      div(class = "detail-card",
        span(class = "detail-label", "log2 Fold Change"), br(),
        span(class = "detail-value", round(gene$logFC, 4))),
      div(class = "detail-card",
        span(class = "detail-label", "-log10(P-value)"), br(),
        span(class = "detail-value", round(gene$negLogP, 4))),
      div(class = "detail-card",
        span(class = "detail-label", "P-value"), br(),
        span(class = "detail-value", signif(gene$P.Value, 4))),
      div(class = "detail-card",
        span(class = "detail-label", "Adjusted P-value (FDR)"), br(),
        span(class = "detail-value", signif(gene$adj.P.Val, 4))),
      div(class = "detail-card",
        span(class = "detail-label", "Change Direction"), br(),
        span(class = "detail-value",
          style = ifelse(gene$Change == "Up", "color:#dc2626; font-weight:700;",
                  ifelse(gene$Change == "Down", "color:#2563eb; font-weight:700;", "color:#64748b;")),
          gene$Change))
    ))
  })

  # ==================== Heatmap & PCA Image Outputs ====================
  output$heatmap_img <- renderImage({
    req(rv$analysis_meta)
    gse <- rv$analysis_meta$gse
    img_path <- file.path("www", "plots", gse, "heatmap.png")
    if (!file.exists(img_path)) {
      # Return a placeholder message
      temp <- tempfile(fileext = ".png")
      png(temp, width = 600, height = 300)
      plot.new()
      text(0.5, 0.5, "热图暂不可用\n(预渲染图片未找到)", cex = 1.2, col = "#94a3b8")
      dev.off()
      return(list(src = temp, contentType = "image/png", width = "100%", deleteFile = TRUE))
    }
    list(src = img_path, contentType = "image/png", width = "100%", deleteFile = FALSE)
  }, deleteFile = FALSE)

  output$pca_img <- renderImage({
    req(rv$analysis_meta)
    gse <- rv$analysis_meta$gse
    img_path <- file.path("www", "plots", gse, "PCA.png")
    if (!file.exists(img_path)) {
      temp <- tempfile(fileext = ".png")
      png(temp, width = 600, height = 300)
      plot.new()
      text(0.5, 0.5, "PCA降维图暂不可用\n(预渲染图片未找到)", cex = 1.2, col = "#94a3b8")
      dev.off()
      return(list(src = temp, contentType = "image/png", width = "100%", deleteFile = TRUE))
    }
    list(src = img_path, contentType = "image/png", width = "100%", deleteFile = FALSE)
  }, deleteFile = FALSE)

  # ==================== Diagnostic Analysis (ROC) ====================
  
  # Helper: compute ROC from scratch
  compute_roc <- function(scores, labels) {
    pos_idx <- labels == 1
    neg_idx <- labels == 0
    n_pos <- sum(pos_idx)
    n_neg <- sum(neg_idx)
    if (n_pos == 0 || n_neg == 0) return(NULL)
    
    ord <- order(scores, decreasing = TRUE)
    scores_sorted <- scores[ord]
    labels_sorted <- labels[ord]
    
    cum_tp <- cumsum(labels_sorted)
    cum_fp <- cumsum(1 - labels_sorted)
    tpr <- c(0, cum_tp / n_pos)
    fpr <- c(0, cum_fp / n_neg)
    
    auc <- sum(diff(fpr) * (tpr[-1] + tpr[-length(tpr)]) / 2)
    j_stat <- tpr[-1] - fpr[-1]
    best_idx <- which.max(j_stat)
    
    list(
      tpr = tpr, fpr = fpr, auc = auc,
      cutoff = scores_sorted[best_idx],
      sensitivity = tpr[best_idx + 1],
      specificity = 1 - fpr[best_idx + 1]
    )
  }
  
  # Populate dataset selector
  observe({
    diag_datasets <- names(clinical_roc_data)
    diag_datasets <- diag_datasets[!grepl("prognosis", diag_datasets)]
    if (length(diag_datasets) > 0) {
      ds_labels <- sapply(diag_datasets, function(gse) {
        d <- clinical_roc_data[[gse]]
        paste0(gse, " (", d$n_samples, " samples)")
      })
      names(diag_datasets) <- ds_labels
      updateSelectInput(session, "diag_dataset", choices = diag_datasets)
    }
  })
  
  # Populate variable selector when dataset changes
  output$diag_var_ui <- renderUI({
    gse <- input$diag_dataset
    if (is.null(gse) || gse == "" || !gse %in% names(clinical_roc_data)) return(NULL)
    d <- clinical_roc_data[[gse]]
    vars <- names(d$clinical_variables)
    if (length(vars) == 0) return(NULL)
    selectInput("diag_var", "选择分组变量", choices = vars)
  })
  
  # Populate group selectors when variable changes
  output$diag_group_ui <- renderUI({
    gse <- input$diag_dataset
    var <- input$diag_var
    if (is.null(gse) || is.null(var) || !gse %in% names(clinical_roc_data)) return(NULL)
    d <- clinical_roc_data[[gse]]
    if (!var %in% names(d$clinical_variables)) return(NULL)
    unique_vals <- d$clinical_variables[[var]]$unique_values
    fluidRow(
      column(6, selectInput("diag_group_a", "Group A (阳性)", choices = unique_vals, selected = unique_vals[1])),
      column(6, selectInput("diag_group_b", "Group B (阴性)", choices = unique_vals, selected = unique_vals[2]))
    )
  })
  
  # Populate gene selector when dataset changes
  observe({
    gse <- input$diag_dataset
    if (is.null(gse) || gse == "" || !gse %in% names(clinical_roc_data)) return(NULL)
    d <- clinical_roc_data[[gse]]
    genes <- names(d$gene_expression)
    if (length(genes) > 0) {
      gene_labels <- sapply(genes, function(g) {
        stats <- d$deg_stats[[g]]
        if (!is.null(stats)) {
          paste0(g, " (logFC=", round(stats$logFC, 2), ", P=", format(stats$P.Value, digits=2), ")")
        } else {
          g
        }
      })
      names(genes) <- gene_labels
      updateSelectInput(session, "diag_gene", choices = genes)
    }
  })
  
  # ROC analysis reactive
  diag_result <- eventReactive(input$diag_run, {
    gse <- input$diag_dataset
    var <- input$diag_var
    gene <- input$diag_gene
    group_a <- input$diag_group_a
    group_b <- input$diag_group_b
    
    if (is.null(gse) || is.null(var) || is.null(gene) || is.null(group_a) || is.null(group_b)) return(NULL)
    if (group_a == group_b) return(NULL)
    
    d <- clinical_roc_data[[gse]]
    if (is.null(d)) return(NULL)
    
    var_data <- d$clinical_variables[[var]]$values
    expr_data <- d$gene_expression[[gene]]
    if (is.null(expr_data)) return(NULL)
    
    # Build scores and labels
    scores <- c()
    labels <- c()
    for (sid in names(var_data)) {
      val <- var_data[[sid]]
      expr <- expr_data[[sid]]
      if (!is.null(expr) && !is.na(expr)) {
        scores <- c(scores, expr)
        labels <- c(labels, if (val == group_a) 1 else if (val == group_b) 0 else NA)
      }
    }
    
    valid <- !is.na(labels)
    scores <- scores[valid]
    labels <- labels[valid]
    
    if (length(scores) < 5 || sum(labels) < 2 || sum(1-labels) < 2) return(NULL)
    
    roc <- compute_roc(scores, labels)
    if (is.null(roc)) return(NULL)
    
    list(roc = roc, scores = scores, labels = labels, 
         group_a = group_a, group_b = group_b, gene = gene, gse = gse,
         n_a = sum(labels == 1), n_b = sum(labels == 0))
  })
  
  # ROC plot
  output$diag_roc_plot <- renderPlot({
    res <- diag_result()
    if (is.null(res)) {
      return(ggplot() + theme_void() + 
               annotate("text", x=0.5, y=0.5, label="点击「绘制 ROC 曲线」开始分析", size=5, color="#94a3b8"))
    }
    
    roc <- res$roc
    df_roc <- data.frame(FPR = roc$fpr, TPR = roc$tpr)
    
    ggplot(df_roc, aes(x = FPR, y = TPR)) +
      geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#94a3b8", linewidth = 0.8) +
      geom_line(color = "#2563eb", linewidth = 1.2) +
      geom_area(aes(fill = "AUC"), alpha = 0.15, fill = "#3b82f6") +
      scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
      scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
      labs(title = paste0("ROC: ", res$gene, " — ", res$group_a, " vs ", res$group_b),
           subtitle = paste0(res$gse, " | AUC = ", format(roc$auc, digits=3)),
           x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)") +
      theme_minimal(base_size = 13) +
      theme(plot.title = element_text(face = "bold", size = 14),
            plot.subtitle = element_text(face = "bold", color = "#2563eb", size = 12),
            panel.grid.minor = element_blank())
  })
  
  output$diag_auc_box <- renderUI({
    res <- diag_result()
    if (is.null(res)) return(NULL)
    auc_val <- res$roc$auc
    quality <- if (auc_val >= 0.9) "excellent" else if (auc_val >= 0.8) "good" else if (auc_val >= 0.7) "fair" else "poor"
    tags$div(class = "detail-card",
      tags$div(class = "detail-label", "AUC"),
      tags$div(class = "detail-value", style = "color:#2563eb;", format(auc_val, digits=3)),
      tags$div(style="font-size:11px; color:#64748b;", quality)
    )
  })
  
  output$diag_cutoff_box <- renderUI({
    res <- diag_result()
    if (is.null(res)) return(NULL)
    tags$div(class = "detail-card",
      tags$div(class = "detail-label", "最佳截断值"),
      tags$div(class = "detail-value", format(res$roc$cutoff, digits=3))
    )
  })
  
  output$diag_sens_box <- renderUI({
    res <- diag_result()
    if (is.null(res)) return(NULL)
    tags$div(class = "detail-card",
      tags$div(class = "detail-label", "灵敏度"),
      tags$div(class = "detail-value", style="color:#dc2626;", paste0(format(res$roc$sensitivity * 100, digits=2), "%"))
    )
  })
  
  output$diag_spec_box <- renderUI({
    res <- diag_result()
    if (is.null(res)) return(NULL)
    tags$div(class = "detail-card",
      tags$div(class = "detail-label", "特异度"),
      tags$div(class = "detail-value", style="color:#059669;", paste0(format(res$roc$specificity * 100, digits=2), "%"))
    )
  })
  
  # Box plot
  output$diag_boxplot <- renderPlot({
    res <- diag_result()
    if (is.null(res)) {
      return(ggplot() + theme_void())
    }
    
    df <- data.frame(
      Expression = res$scores,
      Group = ifelse(res$labels == 1, res$group_a, res$group_b)
    )
    df$Group <- factor(df$Group, levels = c(res$group_b, res$group_a))
    
    ggplot(df, aes(x = Group, y = Expression, fill = Group)) +
      geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.7) +
      geom_jitter(width = 0.15, alpha = 0.5, size = 1.5, aes(color = Group)) +
      scale_fill_manual(values = c("#10b981", "#ef4444")) +
      scale_color_manual(values = c("#059669", "#dc2626")) +
      labs(title = paste0(res$gene, " 表达水平对比"),
           subtitle = paste0("Group A (n=", res$n_a, ") vs Group B (n=", res$n_b, ")"),
           y = "Expression Level", x = "") +
      theme_minimal(base_size = 13) +
      theme(legend.position = "none",
            plot.title = element_text(face = "bold"))
  })
  
  # Gene info table
  output$diag_gene_table <- renderDT({
    res <- diag_result()
    if (is.null(res)) return(NULL)
    gse <- res$gse
    gene <- res$gene
    d <- clinical_roc_data[[gse]]
    stats <- d$deg_stats[[gene]]
    if (is.null(stats)) return(NULL)
    
    df <- data.frame(
      Metric = c("Gene", "logFC", "P.Value", "adj.P.Val", "Direction", "ROC AUC", "Cutoff", "Sensitivity", "Specificity"),
      Value = c(gene, format(stats$logFC, digits=3), format(stats$P.Value, digits=3),
                format(stats$adj.P.Val, digits=3), stats$change,
                format(res$roc$auc, digits=3), format(res$roc$cutoff, digits=3),
                paste0(format(res$roc$sensitivity*100, digits=2), "%"),
                paste0(format(res$roc$specificity*100, digits=2), "%"))
    )
    datatable(df, options = list(dom = "t", pageLength = 10), rownames = FALSE) %>%
      formatStyle("Value", target = "row", fontWeight = styleEqual(c("ROC AUC"), "bold"))
  })
  
  # ==================== Prognosis Analysis ====================
  
  # Populate gene selector based on analysis type
  observe({
    prog_type <- input$prog_type
    if (is.null(prog_type)) return(NULL)
    
    if (prog_type == "treatment") {
      key <- "GSE207465_prognosis"
    } else {
      key <- "GSE94648"
    }
    
    if (!key %in% names(clinical_roc_data)) return(NULL)
    d <- clinical_roc_data[[key]]
    genes <- names(d$gene_expression)
    if (length(genes) > 0) {
      gene_labels <- sapply(genes, function(g) {
        stats <- d$deg_stats[[g]]
        if (!is.null(stats)) {
          paste0(g, " (logFC=", round(stats$logFC, 2), ")")
        } else g
      })
      names(genes) <- gene_labels
      updateSelectInput(session, "prog_gene", choices = genes)
    }
  })
  
  # Prognosis analysis reactive
  prog_result <- eventReactive(input$prog_run, {
    prog_type <- input$prog_type
    gene <- input$prog_gene
    split <- input$prog_split
    if (is.null(prog_type) || is.null(gene)) return(NULL)
    
    if (prog_type == "treatment") {
      key <- "GSE207465_prognosis"
      d <- clinical_roc_data[[key]]
      if (is.null(d)) return(NULL)
      
      expr_data <- d$gene_expression[[gene]]
      outcome_data <- d$outcome
      if (is.null(expr_data)) return(NULL)
      
      # Build data
      scores <- c()
      labels <- c()
      for (sid in names(outcome_data)) {
        expr <- expr_data[[sid]]
        outcome <- outcome_data[[sid]]
        if (!is.null(expr) && !is.na(expr) && outcome %in% c("Y", "N")) {
          scores <- c(scores, expr)
          labels <- c(labels, if (outcome == "Y") 1 else 0)
        }
      }
      
      if (length(scores) < 10) return(NULL)
      
      # ROC
      roc <- compute_roc(scores, labels)
      
      # Split by median
      med <- median(scores)
      high_group <- scores > med
      remission_high <- sum(labels[high_group] == 1) / sum(high_group)
      remission_low <- sum(labels[!high_group] == 1) / sum(!high_group)
      
      # Chi-square
      tab <- matrix(c(sum(labels[high_group]==1), sum(labels[high_group]==0),
                      sum(labels[!high_group]==1), sum(labels[!high_group]==0)),
                    nrow = 2)
      chi_test <- chisq.test(tab, correct = FALSE)
      
      list(type = "treatment", roc = roc, scores = scores, labels = labels,
           median = med, remission_high = remission_high, remission_low = remission_low,
           chi_p = chi_test$p.value, gene = gene,
           n_high = sum(high_group), n_low = sum(!high_group),
           n_total = length(scores))
      
    } else if (prog_type == "progression") {
      key <- "GSE94648"
      d <- clinical_roc_data[[key]]
      if (is.null(d)) return(NULL)
      
      expr_data <- d$gene_expression[[gene]]
      clinical <- d$clinical_variables
      continuous <- d$continuous_variables
      if (is.null(expr_data)) return(NULL)
      
      # Get endoscopic activity (categorical) and ibd evolution time (continuous)
      activity_var <- "endoscopic_activity"
      if (!activity_var %in% names(clinical)) return(NULL)
      
      activity_data <- clinical[[activity_var]]$values
      
      # Get ibd_evolution_time from continuous variables
      time_data <- NULL
      if (!is.null(continuous) && "ibd_evolution_time__years_" %in% names(continuous)) {
        time_data <- continuous[["ibd_evolution_time__years_"]]
      }
      
      # Build survival data
      times <- c()
      events <- c()
      expr_vals <- c()
      
      for (sid in names(activity_data)) {
        act <- activity_data[[sid]]
        expr <- expr_data[[sid]]
        if (is.null(expr) || is.na(expr)) next
        
        # Event: Active disease = 1, Inactive = 0
        if (act %in% c("Active", "Inactive")) {
          event <- if (act == "Active") 1 else 0
          # Use real disease evolution time if available
          if (!is.null(time_data) && sid %in% names(time_data)) {
            time_val <- time_data[[sid]]
            if (is.na(time_val) || time_val <= 0) next
          } else {
            next  # Skip if no time data
          }
          times <- c(times, time_val)
          events <- c(events, event)
          expr_vals <- c(expr_vals, expr)
        }
      }
      
      if (length(times) < 10) return(NULL)
      
      # Split by median
      med <- median(expr_vals)
      group <- ifelse(expr_vals > med, "High", "Low")
      
      # KM curve computation
      km_data <- list()
      for (g in c("High", "Low")) {
        idx <- group == g
        t <- times[idx]
        e <- events[idx]
        ord <- order(t)
        t <- t[ord]
        e <- e[ord]
        
        event_times <- sort(unique(t[e == 1]))
        surv <- 1
        surv_times <- c(0)
        surv_probs <- c(1)
        n_at_risk <- c(sum(idx))
        
        for (et in event_times) {
          at_risk <- sum(t >= et)
          events_at <- sum(e[t == et])
          surv <- surv * (1 - events_at / at_risk)
          surv_times <- c(surv_times, et)
          surv_probs <- c(surv_probs, surv)
          n_at_risk <- c(n_at_risk, at_risk)
        }
        
        max_t <- max(t)
        if (tail(surv_times, 1) < max_t) {
          surv_times <- c(surv_times, max_t)
          surv_probs <- c(surv_probs, tail(surv_probs, 1))
        }
        
        km_data[[g]] <- list(time = surv_times, surv = surv_probs, n = sum(idx))
      }
      
      # Log-rank test (simplified)
      # Use chi-square approximation
      all_times <- sort(unique(times[events == 1]))
      O1 <- E1 <- O2 <- E2 <- 0
      for (t in all_times) {
        n1 <- sum(times[group=="High"] >= t)
        n2 <- sum(times[group=="Low"] >= t)
        d <- sum(events[times == t])
        n_total <- n1 + n2
        if (n_total > 0) {
          e1 <- d * n1 / n_total
          e2 <- d * n2 / n_total
          o1 <- sum(events[group=="High" & times == t])
          o2 <- sum(events[group=="Low" & times == t])
          O1 <- O1 + o1
          E1 <- E1 + e1
          O2 <- O2 + o2
          E2 <- E2 + e2
        }
      }
      
      chi_stat <- if (E1 > 0 && E2 > 0) (O1 - E1)^2 / E1 + (O2 - E2)^2 / E2 else 0
      logrank_p <- 1 - pchisq(chi_stat, 1)
      
      list(type = "progression", km_data = km_data, gene = gene,
           median = med, logrank_p = logrank_p, chi_stat = chi_stat,
           n_high = sum(group == "High"), n_low = sum(group == "Low"),
           times = times, events = events, group = group)
    }
  })
  
  # Prognosis ROC plot (treatment response)
  output$prog_roc_plot <- renderPlot({
    res <- prog_result()
    if (is.null(res) || res$type != "treatment") {
      return(ggplot() + theme_void() + 
               annotate("text", x=0.5, y=0.5, label="点击「执行分析」开始", size=5, color="#94a3b8"))
    }
    
    roc <- res$roc
    df_roc <- data.frame(FPR = roc$fpr, TPR = roc$tpr)
    
    ggplot(df_roc, aes(x = FPR, y = TPR)) +
      geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#94a3b8", linewidth = 0.8) +
      geom_line(color = "#7c3aed", linewidth = 1.2) +
      geom_area(alpha = 0.1, fill = "#8b5cf6") +
      scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
      scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
      labs(title = paste0("ROC: ", res$gene, " — 预测治疗缓解"),
           subtitle = paste0("GSE207465 | AUC = ", format(roc$auc, digits=3)),
           x = "1 - Specificity", y = "Sensitivity") +
      theme_minimal(base_size = 13) +
      theme(plot.title = element_text(face = "bold"),
            plot.subtitle = element_text(face = "bold", color = "#7c3aed"))
  })
  
  output$prog_auc_box <- renderUI({
    res <- prog_result()
    if (is.null(res) || res$type != "treatment") return(NULL)
    tags$div(class = "detail-card",
      tags$div(class = "detail-label", "AUC"),
      tags$div(class = "detail-value", style="color:#7c3aed;", format(res$roc$auc, digits=3))
    )
  })
  
  output$prog_ci_box <- renderUI({
    res <- prog_result()
    if (is.null(res) || res$type != "treatment") return(NULL)
    tags$div(class = "detail-card",
      tags$div(class = "detail-label", "最佳截断值"),
      tags$div(class = "detail-value", format(res$roc$cutoff, digits=3))
    )
  })
  
  output$prog_n_box <- renderUI({
    res <- prog_result()
    if (is.null(res) || res$type != "treatment") return(NULL)
    tags$div(class = "detail-card",
      tags$div(class = "detail-label", "样本数"),
      tags$div(class = "detail-value", res$n_total)
    )
  })
  
  # Prognosis bar plot (remission rate by group)
  output$prog_bar_plot <- renderPlot({
    res <- prog_result()
    if (is.null(res) || res$type != "treatment") {
      return(ggplot() + theme_void())
    }
    
    df <- data.frame(
      Group = c("High Expression", "Low Expression"),
      Remission = c(res$remission_high * 100, res$remission_low * 100),
      N = c(res$n_high, res$n_low)
    )
    
    ggplot(df, aes(x = Group, y = Remission, fill = Group)) +
      geom_bar(stat = "identity", width = 0.6, alpha = 0.85) +
      geom_text(aes(label = paste0(format(Remission, digits=1), "%\n(n=", N, ")")), vjust = -0.5, size = 4, fontface = "bold") +
      scale_fill_manual(values = c("#7c3aed", "#06b6d4")) +
      labs(title = paste0(res$gene, " — 高/低表达组治疗缓解率"),
           subtitle = paste0("Chi-square p = ", format(res$chi_p, digits=3)),
           y = "Remission Rate (%)", x = "") +
      theme_minimal(base_size = 13) +
      theme(legend.position = "none",
            plot.title = element_text(face = "bold"),
            plot.subtitle = element_text(face = "bold", color = if (res$chi_p < 0.05) "#dc2626" else "#64748b")) +
      ylim(0, 100)
  })
  
  output$prog_chi_box <- renderUI({
    res <- prog_result()
    if (is.null(res) || res$type != "treatment") return(NULL)
    sig <- if (res$chi_p < 0.05) "显著" else "不显著"
    tags$div(class = "detail-card",
      tags$div(class = "detail-label", "Chi-square 检验"),
      tags$div(class = "detail-value", style = if (res$chi_p < 0.05) "color:#dc2626;" else "color:#64748b;", 
               paste0("p = ", format(res$chi_p, digits=3))),
      tags$div(style="font-size:11px; color:#64748b;", sig)
    )
  })
  
  # KM plot (disease progression)
  output$prog_km_plot <- renderPlot({
    res <- prog_result()
    if (is.null(res) || res$type != "progression") {
      return(ggplot() + theme_void() + 
               annotate("text", x=0.5, y=0.5, label="点击「执行分析」开始", size=5, color="#94a3b8"))
    }
    
    km <- res$km_data
    df_list <- list()
    for (g in names(km)) {
      df_list[[g]] <- data.frame(
        Time = km[[g]]$time,
        Survival = km[[g]]$surv,
        Group = g
      )
    }
    df_km <- do.call(rbind, df_list)
    
    ggplot(df_km, aes(x = Time, y = Survival, color = Group, group = Group)) +
      geom_step(linewidth = 1.2) +
      scale_color_manual(values = c("High" = "#dc2626", "Low" = "#2563eb")) +
      labs(title = paste0("Kaplan-Meier: ", res$gene, " — 疾病活动度演进"),
           subtitle = paste0("GSE94648 | Log-rank p = ", format(res$logrank_p, digits=3), 
                             " | High(n=", res$n_high, ") vs Low(n=", res$n_low, ")"),
           x = "IBD Evolution Time (years)", y = "Probability of Active Disease") +
      theme_minimal(base_size = 13) +
      theme(plot.title = element_text(face = "bold"),
            plot.subtitle = element_text(face = "bold", color = if (res$logrank_p < 0.05) "#dc2626" else "#64748b"),
            legend.position = c(0.85, 0.85),
            legend.background = element_rect(fill = "white", color = "#e2e8f0"))
  })
  
  output$prog_logrank_box <- renderUI({
    res <- prog_result()
    if (is.null(res) || res$type != "progression") return(NULL)
    sig <- if (res$logrank_p < 0.05) "显著" else "不显著"
    tags$div(class = "detail-card",
      tags$div(class = "detail-label", "Log-rank 检验"),
      tags$div(class = "detail-value", style = if (res$logrank_p < 0.05) "color:#dc2626;" else "color:#64748b;", 
               paste0("p = ", format(res$logrank_p, digits=3))),
      tags$div(style="font-size:11px; color:#64748b;", sig)
    )
  })
  
  output$prog_hr_box <- renderUI({
    res <- prog_result()
    if (is.null(res) || res$type != "progression") return(NULL)
    tags$div(class = "detail-card",
      tags$div(class = "detail-label", "Chi-square 统计量"),
      tags$div(class = "detail-value", format(res$chi_stat, digits=3))
    )
  })
  
  output$prog_risk_table <- renderDT({
    res <- prog_result()
    if (is.null(res) || res$type != "progression") return(NULL)
    
    km <- res$km_data
    df <- data.frame(
      Group = character(),
      Time = numeric(),
      At_Risk = numeric(),
      Events = numeric(),
      Survival = numeric(),
      stringsAsFactors = FALSE
    )
    
    for (g in names(km)) {
      k <- km[[g]]
      t <- k$time
      s <- k$surv
      events <- c(0, diff(1 - s) * k$n[1])
      df <- rbind(df, data.frame(
        Group = rep(g, length(t)),
        Time = round(t, 1),
        At_Risk = round(k$n * c(1, s[-length(s)])),
        Events = round(events),
        Survival = round(s, 3)
      ))
    }
    
    datatable(df, options = list(pageLength = 15), rownames = FALSE) %>%
      formatStyle("Group", target = "row", 
                  backgroundColor = styleEqual(c("High", "Low"), c("#fef2f2", "#eff6ff")))
  })
}

shinyApp(ui, server)
