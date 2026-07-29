import zipfile, re, os, json

base = r'C:\7.22_GEO_IBD'

def quick_parse(xlsx_path):
    z = zipfile.ZipFile(xlsx_path)
    sheet_file = None
    for name in z.namelist():
        if 'worksheets' in name and name.endswith('.xml'):
            sheet_file = name
            break
    if not sheet_file: return [], 0
    raw = z.read(sheet_file)
    text = raw.decode('utf-8', 'replace')
    data_rows = text.count('</row>')
    first_row_match = re.search(r'<row\s+r="(\d+)">(.*?)</row>', text, re.DOTALL)
    headers = []
    if first_row_match:
        row_content = first_row_match.group(2)
        header_matches = re.findall(r'<c\s+r="([A-Z]+)\d+[^>]*>(.*?)</c>', row_content, re.DOTALL)
        for col_letter, inner in header_matches:
            t_match = re.search(r'<t[^>]*>(.+?)</t>', inner)
            val = t_match.group(1).strip() if t_match else ''
            headers.append(val)
    return headers, data_rows

gse_dirs = sorted([d for d in os.listdir(base) if d.startswith('GSE')])
metadata = []

for idx, gse in enumerate(gse_dirs):
    if idx % 5 == 0: print(f"{idx}/{len(gse_dirs)}: {gse}")
    
    gse_path = os.path.join(base, gse)
    if not os.path.isdir(gse_path): continue
    
    files = os.listdir(gse_path)
    sample_file = expr_file = genesymbol_expr = None
    sample_rows = expr_rows = expr_cols = deg_count = plot_count = 0
    
    for f in files:
        fl = f.lower(); fp = os.path.join(gse_path, f)
        if not os.path.isfile(fp): continue
        
        if 'sample_info' in fl and fl.endswith('.xlsx'):
            sample_file = f
            try: _, sample_rows = quick_parse(fp)
            except: pass
        elif 'expression_matrix' in fl and fl.endswith('.xlsx') and 'genesymbol' not in fl:
            expr_file = f
            try:
                hdrs, expr_rows = quick_parse(fp)
                expr_cols = len(hdrs)
            except: pass
        elif ('expression_genesymbol' in fl or 'expression_matrix_genesymbol' in fl) and fl.endswith('.xlsx'):
            genesymbol_expr = f
    
    deg_dir = os.path.join(gse_path, 'DEG_results')
    if os.path.isdir(deg_dir):
        deg_files = os.listdir(deg_dir)
        deg_count = len([f for f in deg_files if f.endswith('.xlsx')])
        plot_count = len([f for f in deg_files if f.endswith('.png') or f.endswith('.jpg')])
    deg_plots_dir = os.path.join(gse_path, 'DEG_plots')
    if os.path.isdir(deg_plots_dir):
        plot_count += len(os.listdir(deg_plots_dir))
    
    fnames_lower = ' '.join(f.lower() for f in files)
    is_methyl = 'methyl' in fnames_lower or 'cg' in fnames_lower
    is_scrna = 'scrna' in fnames_lower or 'single_cell' in fnames_lower
    is_mirna = 'mirna' in fnames_lower or 'miRNA' in fnames_lower
    
    if is_methyl: dataset_type = "Methylation"
    elif is_scrna: dataset_type = "scRNA-seq"
    elif is_mirna: dataset_type = "miRNA"
    else: dataset_type = "Transcriptome"
    
    sample_size = os.path.getsize(os.path.join(gse_path, sample_file)) if sample_file and os.path.isfile(os.path.join(gse_path, sample_file)) else 0
    expr_size = os.path.getsize(os.path.join(gse_path, expr_file)) if expr_file and os.path.isfile(os.path.join(gse_path, expr_file)) else 0
    
    metadata.append({
        "gse": gse, "dataset_type": dataset_type,
        "is_methylation": is_methyl, "is_scrna": is_scrna, "is_mirna": is_mirna,
        "has_sample_info": sample_file is not None,
        "has_expression": expr_file is not None,
        "has_deg": deg_count > 0,
        "has_genesymbol_expr": genesymbol_expr is not None,
        "has_plots": plot_count > 0,
        "sample_file": sample_file or "", "expr_file": expr_file or "",
        "sample_rows": sample_rows, "expr_rows": expr_rows, "expr_cols": expr_cols,
        "deg_count": deg_count, "plot_count": plot_count,
        "sample_size_bytes": sample_size, "expr_size_bytes": expr_size,
        "geo_url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}"
    })

output_path = os.path.join(base, 'metadata_index.json')
with open(output_path, 'w', encoding='utf-8') as f:
    json.dump(metadata, f, ensure_ascii=False, indent=2)

print(f"Saved to {output_path}, {len(metadata)} datasets")

# Summary stats
total_samples = sum(m['sample_rows'] for m in metadata if m['sample_rows'] > 0)
total_expr_rows = sum(m['expr_rows'] for m in metadata if m['expr_rows'] > 0)
with_sample = sum(1 for m in metadata if m['has_sample_info'])
with_expr = sum(1 for m in metadata if m['has_expression'])
with_deg = sum(1 for m in metadata if m['has_deg'])

type_counts = {}
for m in metadata: type_counts[m['dataset_type']] = type_counts.get(m['dataset_type'], 0) + 1

# Tissue types from sample info
tissue_types = set()
for m in metadata:
    if m['has_sample_info']:
        sf = os.path.join(base, m['gse'], m['sample_file'])
        if os.path.isfile(sf):
            try:
                z = zipfile.ZipFile(sf)
                sheet_file = [n for n in z.namelist() if 'worksheet' in n and n.endswith('.xml')][0]
                raw = z.read(sheet_file)
                text = raw.decode('utf-8','replace')
                # Find tissue-related fields
                tissue_matches = re.findall(r'tissue[:\s]+([^<]+)', text, re.IGNORECASE)
                blood_matches = re.findall(r'blood|peripheral|PBMC|cd[4-8]|cd14|cd19|cd3|wb|white|cd8|cd4|cd8|nk|b.?cell|t.?cell|monocyte|lymphocyte', text, re.IGNORECASE)
                for t in tissue_matches:
                    tissue_types.add(t.strip())
                if blood_matches:
                    tissue_types.add("Peripheral Blood")
            except: pass

print(f"Total samples: {total_samples:,}")
print(f"Total gene/probe rows: {total_expr_rows:,}")
print(f"With sample info: {with_sample}, Expression: {with_expr}, DEG: {with_deg}")
print(f"Types: {json.dumps(type_counts)}")
print(f"Tissue types found: {tissue_types}")
