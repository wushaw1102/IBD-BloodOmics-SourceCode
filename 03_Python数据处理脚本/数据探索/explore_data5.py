import zipfile, re, os

base = r'C:\7.22_GEO_IBD'

def parse_xlsx_headers(xlsx_path):
    """Parse xlsx using regex - extract header row and count data rows"""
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
    
    # The XML format: <row r="1"><c r="A1" t="inlineStr"><is><t>HeaderName</t></is></c>...</row>
    # or: <row r="1"><c r="A1"><v>1</v></c>...</row>
    
    # Extract all row blocks
    rows = []
    row_blocks = re.findall(r'<row\s+r="(\d+)">(.*?)</row>', text, re.DOTALL)
    
    headers = []
    data_count = 0
    
    for row_idx_str, row_content in sorted(row_blocks, key=lambda x: int(x[0])):
        row_num = int(row_idx_str)
        
        # Extract cell positions and values
        cells = {}
        # Match <c r="AXY"...>...</c>
        for cm in re.finditer(r'<c\s+r="([A-Z]+)\d+"[^>]*/>', row_content):
            col = cm.group(1)
            cells[col] = ''
        
        for cm in re.finditer(r'<c\s+r="([A-Z]+)\d+"[^>]*>(.*?)</c>', row_content, re.DOTALL):
            col = cm.group(1)
            inner = cm.group(2)
            t_match = re.search(r'<t[^>]*>(.+?)</t>', inner)
            val = t_match.group(1).strip() if t_match else ''
            cells[col] = val
        
        if cells:
            sorted_cols = sorted(cells.keys(), key=lambda c: sum((ord(ch)-64)*(26**i) for i, ch in enumerate(reversed(c))))
            values = [cells[c] for c in sorted_cols]
            
            if row_num == 0 or (not headers and len(headers) == 0):
                headers = values
            else:
                data_count += 1
    
    # Alternative: try to find inlineStr elements directly
    if not headers:
        # Find all <t> tags in first few rows
        is_matches = re.findall(r'<is><t>([^<]*)</t></is>', text[:50000])
        if is_matches:
            headers = [h.strip() for h in is_matches[:30]]
    
    return headers, data_count

# Test on a small sample file
test_file = r'C:\7.22_GEO_IBD\GSE32148\GSE32148_sample_info.xlsx'
headers, nrows = parse_xlsx_headers(test_file)
print(f"GSE32148 sample info: {nrows} rows")
print(f"Headers: {headers[:20]}")

# Now check a few more
gse_dirs = sorted([d for d in os.listdir(base) if d.startswith('GSE')])
for gse in ['GSE11499', 'GSE3365', 'GSE32148', 'GSE86434', 'GSE169568']:
    sf = os.path.join(base, gse, f'{gse}_sample_info.xlsx')
    if os.path.exists(sf):
        try:
            headers, nrows = parse_xlsx_headers(sf)
            clean = [h.replace('\n',' ').strip() for h in headers]
            print(f"\n{gse}: {nrows} samples | {clean}")
        except Exception as e:
            print(f"{gse}: ERROR {e}")

# Check expression matrix headers
for gse in ['GSE32148', 'GSE11499', 'GSE86434']:
    ef = os.path.join(base, gse, f'{gse}_expression_matrix.xlsx')
    if os.path.exists(ef):
        try:
            headers, nrows = parse_xlsx_headers(ef)
            print(f"\n{gse} expr: {nrows} rows, {len(headers)} cols | First 5 cols: {headers[:5]}")
        except Exception as e:
            print(f"{gse} expr: ERROR {e}")
