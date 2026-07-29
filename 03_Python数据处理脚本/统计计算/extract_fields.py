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
        return [], []
    raw = z.read(sheet_file)
    text = raw.decode('utf-8', 'replace')
    
    row_blocks = re.findall(r'<row\s+r="(\d+)">(.*?)</row>', text, re.DOTALL)
    headers = []
    first_rows = []
    
    for row_idx_str, row_content in sorted(row_blocks, key=lambda x: int(x[0])):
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
            elif len(first_rows) < 3:
                first_rows.append(values)
    
    return headers, first_rows

# Check all sample info files to identify common clinical fields
gse_dirs = sorted([d for d in os.listdir(base) if d.startswith('GSE')])

all_fields = set()
field_values = {}

for gse in gse_dirs:
    gse_path = os.path.join(base, gse)
    if not os.path.isdir(gse_path):
        continue
    
    sf = None
    for f in os.listdir(gse_path):
        fl = f.lower()
        fp = os.path.join(gse_path, f)
        if os.path.isfile(fp) and 'sample_info' in fl and fl.endswith('.xlsx'):
            sf = fp
            break
    
    if not sf:
        continue
    
    try:
        headers, rows = parse_xlsx_headers(sf)
        clean_headers = [h.strip().lower().replace('\n',' ') for h in headers]
        
        for h in clean_headers:
            if h and h not in ['', ' ']:
                all_fields.add(h)
                if h not in field_values:
                    field_values[h] = set()
        
        for row in rows:
            for i, val in enumerate(row):
                if i < len(clean_headers) and val.strip():
                    field_values[clean_headers[i]].add(val.strip())
    except Exception as e:
        pass

print("=== ALL CLINICAL FIELDS FOUND ===")
for f in sorted(all_fields):
    vals = field_values.get(f, set())
    print(f"\n{f} ({len(vals)} unique values):")
    for v in sorted(vals)[:15]:
        print(f"  - {v}")
    if len(vals) > 15:
        print(f"  ... and {len(vals)-15} more")
