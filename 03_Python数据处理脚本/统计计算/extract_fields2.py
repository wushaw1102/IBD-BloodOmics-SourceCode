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

# Only check first 15 datasets to find field patterns
gse_dirs = sorted([d for d in os.listdir(base) if d.startswith('GSE')])[:15]

all_fields = set()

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
        print(f"{gse}: no sample file")
        continue
    
    try:
        headers, rows = parse_xlsx_headers(sf)
        clean_headers = [h.strip().lower().replace('\n',' ') for h in headers]
        
        print(f"\n=== {gse} ({len(headers)} cols, {len(rows)} rows) ===")
        for h in clean_headers[:20]:
            if h and h not in ['', ' ']:
                print(f"  [{h}]")
                all_fields.add(h)
    except Exception as e:
        print(f"{gse}: ERROR {e}")

print("\n\n=== ALL UNIQUE FIELDS ACROSS FIRST 15 DATASETS ===")
for f in sorted(all_fields):
    print(f"  - {f}")
