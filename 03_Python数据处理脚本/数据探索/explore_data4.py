import zipfile, xml.etree.ElementTree as ET
import os

base = r'C:\7.22_GEO_IBD'

def get_xlsx_headers_iterparse(xlsx_path):
    """Get column headers from xlsx using iterparse for large files"""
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
    
    headers = []
    data_rows = 0
    col_map = {}  # col_letter -> index
    col_idx = 0
    first_row_done = False
    
    import re
    # Find all row elements
    for match in re.finditer(r'<row\s+r="(\d+)"[^>]*/>', text):
        pass  # self-closing rows
    
    # Better approach: find <row>...</row> blocks
    row_pattern = re.compile(r'<row\s+r="(\d+)">(.+?)</row>', re.DOTALL)
    row_num = -1
    for m in row_pattern.finditer(text):
        row_num = int(m.group(1))
        row_content = m.group(2)
        
        # Extract cells
        cell_pattern = re.compile(r'<c\s+r="([A-Z]+)"[^>]*/>|<c\s+r="([A-Z]+)"[^>]*>(.+?)</c>')
        cols_in_row = {}
        for cm in cell_pattern.finditer(row_content):
            col_letter = cm.group(1) or cm.group(2)
            inner = cm.group(3) or ''
            
            # Get value
            val = ''
            t_match = re.search(r'<t[^>]*>(.+?)</t>', inner)
            if t_match:
                val = t_match.group(1).strip()
            
            # Parse column letter to index
            idx = 0
            for ch in col_letter:
                idx = idx * 26 + (ord(ch) - ord('A') + 1)
            cols_in_row[idx] = val
        
        if row_num == 0 or not first_row_done:
            # First row = headers
            sorted_cols = sorted(cols_in_row.items())
            headers = [v for _, v in sorted_cols]
            first_row_done = True
        else:
            data_rows += 1
    
    return headers, data_rows

# Check sample info files only (they're small)
gse_dirs = sorted([d for d in os.listdir(base) if d.startswith('GSE')])

sample_data = []
expr_data = []

for gse in gse_dirs:
    gse_path = os.path.join(base, gse)
    if not os.path.isdir(gse_path):
        continue
    files = os.listdir(gse_path)
    
    sample_file = None
    expr_file = None
    for f in files:
        fp = os.path.join(gse_path, f)
        if not os.path.isfile(fp):
            continue
        fl = f.lower()
        if 'sample_info' in fl and fl.endswith('.xlsx'):
            sample_file = f
        elif 'expression_matrix' in fl and fl.endswith('.xlsx') and 'genesymbol' not in fl:
            expr_file = f
    
    if sample_file:
        sf = os.path.join(gse_path, sample_file)
        try:
            headers, nrows = get_xlsx_headers_iterparse(sf)
            clean_headers = [h.strip() if h else '' for h in headers]
            sample_data.append((gse, sample_file, nrows, clean_headers))
        except Exception as e:
            print(f"  {gse} error: {e}")
    
    if expr_file:
        ef = os.path.join(gse_path, expr_file)
        try:
            headers, nrows = get_xlsx_headers_iterparse(ef)
            expr_data.append((gse, expr_file, nrows, len(headers)))
        except Exception as e:
            print(f"  {gse} expr error: {e}")

print("=== Sample Info Files ===")
for gse, fname, nrows, headers in sample_data[:10]:
    print(f"{gse}: {nrows} samples | {headers[:8]}")
if len(sample_data) > 10:
    print(f"... and {len(sample_data)-10} more")

print("\n=== Expression Matrix Files ===")
for gse, fname, nrows, ncols in expr_data[:10]:
    print(f"{gse}: {nrows} rows x {ncols} cols")
if len(expr_data) > 10:
    print(f"... and {len(expr_data)-10} more")

# Print total stats
print(f"\nTotal sample_info files: {len(sample_data)}")
print(f"Total expression_matrix files: {len(expr_data)}")
