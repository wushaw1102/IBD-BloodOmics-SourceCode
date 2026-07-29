import zipfile, re, os

base = r'C:\7.22_GEO_IBD'

def parse_xlsx_headers(xlsx_path):
    z = zipfile.ZipFile(xlsx_path)
    sheet_file = None
    for name in z.namelist():
        if 'worksheets' in name and name.endswith('.xml'):
            sheet_file = name
            break
    if not sheet_file:
        return [], 0
    raw = z.read(sheet_file)
    text = raw.decode('utf-8', 'replace')
    
    row_blocks = re.findall(r'<row\s+r="(\d+)">(.*?)</row>', text, re.DOTALL)
    headers = []
    data_count = 0
    
    for row_idx_str, row_content in sorted(row_blocks, key=lambda x: int(x[0])):
        row_num = int(row_idx_str)
        cells = {}
        for cm in re.finditer(r'<c\s+r="([A-Z]+)\d+"[^>]*>(.*?)</c>', row_content, re.DOTALL):
            col = cm.group(1)
            inner = cm.group(2)
            t_match = re.search(r'<t[^>]*>(.+?)</t>', inner)
            val = t_match.group(1).strip() if t_match else ''
            cells[col] = val
        
        if cells:
            sorted_cols = sorted(cells.keys(), key=lambda c: sum((ord(ch)-64)*(26**i) for i, ch in enumerate(reversed(c))))
            values = [cells[c] for c in sorted_cols]
            if not headers:
                headers = values
            else:
                data_count += 1
    
    return headers, data_count

def extract_metadata_field(headers, data_rows, field_pattern):
    """Extract unique values matching a pattern from sample info"""
    values = set()
    for row in data_rows:
        for val in row:
            if field_pattern.lower() in val.lower():
                # Extract the value after the colon/slash
                import re as re2
                m = re2.search(field_pattern + r'\s*[:/]\s*(.+)', val, re2.IGNORECASE)
                if m:
                    values.add(m.group(1).strip())
    return values

# Full scan of all datasets
gse_dirs = sorted([d for d in os.listdir(base) if d.startswith('GSE')])

all_data = []

for gse in gse_dirs:
    gse_path = os.path.join(base, gse)
    if not os.path.isdir(gse_path):
        continue
    
    files = os.listdir(gse_path)
    
    # Find files
    sample_file = expr_file = deg_file = None
    for f in files:
        fl = f.lower()
        fp = os.path.join(gse_path, f)
        if not os.path.isfile(fp):
            continue
        if 'sample_info' in fl and fl.endswith('.xlsx'):
            sample_file = f
        elif 'expression_matrix' in fl and fl.endswith('.xlsx') and 'genesymbol' not in fl:
            expr_file = f
    
    has_deg = os.path.isdir(os.path.join(gse_path, 'DEG_results'))
    has_genesymbol_expr = any('genesymbol' in f.lower() and f.endswith('.xlsx') for f in files)
    
    # Check if methylation (cg sites) or scRNA or SNP
    is_methylation = False
    is_scrna = False
    is_snp = False
    is_mirna = False
    
    if expr_file:
        ef = os.path.join(gse_path, expr_file)
        try:
            headers, nrows = parse_xlsx_headers(ef)
            if headers and any(h.startswith('cg') for h in headers[:10]):
                is_methylation = True
        except:
            pass
    
    # Check series matrix for platform info
    series_file = None
    for f in files:
        if 'series_matrix' in f.lower():
            series_file = f
            break
    
    all_data.append({
        'gse': gse,
        'has_sample': sample_file is not None,
        'has_expr': expr_file is not None,
        'has_deg': has_deg,
        'has_genesymbol': has_genesymbol_expr,
        'is_methylation': is_methylation,
        'sample_file': sample_file,
        'expr_file': expr_file,
    })

# Print comprehensive summary
print("=== ALL DATASETS ===")
print(f"{'GSE':>10} | {'Samples':>8} | {'Expr':>5} | {'DEG':>4} | {'GeneSymbol':>11} | {'Methyl':>7} | {'SampleFile'}")
print("-" * 120)

for d in all_data:
    print(f"{d['gse']:>10} | {'Y' if d['has_sample'] else 'N':>8} | {'Y' if d['has_expr'] else 'N':>5} | {'Y' if d['has_deg'] else 'N':>4} | {'Y' if d['has_genesymbol'] else 'N':>11} | {'Y' if d['is_methylation'] else 'N':>7} | {d['sample_file'] or 'N/A'}")

# Stats
total = len(all_data)
with_sample = sum(1 for d in all_data if d['has_sample'])
with_expr = sum(1 for d in all_data if d['has_expr'])
with_deg = sum(1 for d in all_data if d['has_deg'])
methyl = sum(1 for d in all_data if d['is_methylation'])
print(f"\nTotal: {total}")
print(f"With sample info: {with_sample}")
print(f"With expression matrix: {with_expr}")
print(f"With DEG results: {with_deg}")
print(f"Methylation datasets: {methyl}")

# Identify special dataset types by checking series_matrix or file names
print("\n=== CHECKING FOR SPECIAL TYPES ===")
for d in all_data:
    gse_path = os.path.join(base, d['gse'])
    files = os.listdir(gse_path)
    fnames_lower = ' '.join(f.lower() for f in files)
    
    if 'scrna' in fnames_lower or 'scrna' in fnames_lower or 'single' in fnames_lower:
        print(f"{d['gse']}: likely scRNA-seq")
    if 'snp' in fnames_lower or 'genotype' in fnames_lower:
        print(f"{d['gse']}: likely SNP")
    if 'mirna' in fnames_lower or 'mirna' in fnames_lower or 'miRNA' in fnames_lower:
        print(f"{d['gse']}: likely miRNA")
    if 'methyl' in fnames_lower or 'methylation' in fnames_lower or 'cg' in fnames_lower:
        print(f"{d['gse']}: likely methylation")
    if 'rppa' in fnames_lower or 'protein' in fnames_lower:
        print(f"{d['gse']}: likely RPPA/protein")
