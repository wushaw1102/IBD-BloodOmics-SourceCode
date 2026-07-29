import zipfile, xml.etree.ElementTree as ET
import os
import glob

base = r'C:\7.22_GEO_IBD'

def parse_xlsx_sheet(xlsx_path, sheet_name='Sheet1'):
    """Parse first sheet of xlsx file"""
    z = zipfile.ZipFile(xlsx_path)
    # Find the sheet file
    sheet_file = None
    for name in z.namelist():
        if 'worksheets' in name and name.endswith('.xml'):
            sheet_file = name
            break
    if not sheet_file:
        return None, []
    raw = z.read(sheet_file)
    tree = ET.fromstring(raw)
    ns = {'ns': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    rows = []
    for row in tree.findall('.//ns:row', ns):
        cells = {}
        for c in row.findall('ns:c', ns):
            r = c.get('r', '')
            t_elem = c.find('ns:is', ns) or c.find('ns:v', ns)
            val = t_elem.text if t_elem is not None else ''
            col = ''.join(ch for ch in r if ch.isalpha())
            cells[col] = val
        rows.append(cells)
    return rows[0] if rows else {}, rows[1:] if len(rows) > 1 else []

# Check a few GSE dirs for structure
gse_dirs = sorted([d for d in os.listdir(base) if d.startswith('GSE')])
print(f"Total GSE directories: {len(gse_dirs)}")

# Sample exploration of first 5 datasets
for gse in gse_dirs[:5]:
    gse_path = os.path.join(base, gse)
    files = os.listdir(gse_path)
    print(f"\n=== {gse} ===")
    print(f"Files: {files}")
    
    # Try to find sample info and expression files
    for f in files:
        if 'sample_info' in f.lower() and f.endswith('.xlsx'):
            headers, data = parse_xlsx_sheet(os.path.join(gse_path, f))
            print(f"  {f}: columns={list(headers.keys()) if headers else 'N/A'}")
            if data:
                print(f"    First row: {data[0]}")
        elif 'expression' in f.lower() and f.endswith('.xlsx'):
            headers, data = parse_xlsx_sheet(os.path.join(gse_path, f))
            print(f"  {f}: rows={len(data)+1}, columns={len(headers) if headers else 'N/A'}")
            if headers:
                print(f"    First 3 keys: {list(headers.keys())[:3]}")
    
    # Check DEG results
    deg_dir = os.path.join(gse_path, 'DEG_results')
    if os.path.isdir(deg_dir):
        deg_files = os.listdir(deg_dir)
        print(f"  DEG files: {deg_files}")

# Also check a methylation dataset (GSE138009 has many files)
print("\n\n=== Checking GSE138009 (likely multi-omics) ===")
gse138 = os.path.join(base, 'GSE138009')
if os.path.isdir(gse138):
    for f in sorted(os.listdir(gse138)):
        fp = os.path.join(gse138, f)
        sz = os.path.getsize(fp) if os.path.isfile(fp) else 'dir'
        print(f"  {f}: {sz}")
