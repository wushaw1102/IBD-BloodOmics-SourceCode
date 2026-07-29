import zipfile, re, os

base = r'C:\7.22_GEO_IBD'

def quick_parse_xlsx(xlsx_path):
    """Quick parse - just get first row headers and count rows"""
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
    
    # Count </row> occurrences for data rows
    row_count = text.count('</row>')
    
    # Get first row values
    headers = []
    row_blocks = re.findall(r'<row\s+r="(\d+)">(.*?)</row>', text, re.DOTALL)
    for row_idx_str, row_content in sorted(row_blocks, key=lambda x: int(x[0]))[:1]:
        for cm in re.finditer(r'<c\s+r="([A-Z]+)\d+"[^>]*>(.*?)</c>', row_content, re.DOTALL):
            col = cm.group(1)
            inner = cm.group(2)
            t_match = re.search(r'<t[^>]*>(.+?)</t>', inner)
            val = t_match.group(1).strip() if t_match else ''
            headers.append((col, val))
    
    headers.sort(key=lambda x: x[0])
    return [v for _, v in headers], row_count

# Only check a subset quickly
gse_dirs = sorted([d for d in os.listdir(base) if d.startswith('GSE')])

print("Scanning all GSE datasets...")

for gse in gse_dirs:
    gse_path = os.path.join(base, gse)
    if not os.path.isdir(gse_path):
        continue
    
    files = os.listdir(gse_path)
    fnames_lower = ' '.join(f.lower() for f in files)
    
    has_sample = any('sample_info' in f.lower() and f.endswith('.xlsx') for f in files)
    has_expr = any('expression_matrix' in f.lower() and f.endswith('.xlsx') and 'genesymbol' not in f.lower() for f in files)
    has_deg = os.path.isdir(os.path.join(gse_path, 'DEG_results'))
    has_genesymbol = any('genesymbol' in f.lower() and f.endswith('.xlsx') for f in files)
    
    # Detect type from filenames
    is_methyl = 'cg' in fnames_lower or 'methyl' in fnames_lower
    is_scrna = 'scrna' in fnames_lower or 'single_cell' in fnames_lower
    is_snp = 'snp' in fnames_lower or 'genotype' in fnames_lower
    is_mirna = 'mirna' in fnames_lower or 'mir' in fnames_lower
    
    flags = []
    if has_sample: flags.append('S')
    if has_expr: flags.append('E')
    if has_deg: flags.append('D')
    if has_genesymbol: flags.append('G')
    if is_methyl: flags.append('METHYL')
    if is_scrna: flags.append('scRNA')
    if is_snp: flags.append('SNP')
    if is_mirna: flags.append('miRNA')
    
    print(f"{gse} | {''.join(flags):<20} | sample={has_sample} expr={has_expr} deg={has_deg}")
