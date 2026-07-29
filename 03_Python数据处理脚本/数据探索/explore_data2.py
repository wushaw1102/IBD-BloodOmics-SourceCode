import zipfile, xml.etree.ElementTree as ET
import os
import glob

base = r'C:\7.22_GEO_IBD'

def parse_xlsx_simple(xlsx_path):
    """Parse xlsx - return column headers from first row and count of data rows"""
    z = zipfile.ZipFile(xlsx_path)
    sheet_file = None
    for name in z.namelist():
        if 'worksheets' in name and name.endswith('.xml'):
            sheet_file = name
            break
    if not sheet_file:
        return None, 0
    
    # Read and decompress - the XML might be large
    raw = z.read(sheet_file)
    # Use iterparse for memory efficiency on large files
    count = 0
    first_row_cols = []
    try:
        context = ET.iterparse(raw.decode('utf-8'), events=('end',))
        for event, elem in context:
            tag = elem.tag.split('}')[-1] if '}' in elem.tag else elem.tag
            if tag == 'row' and count == 0:
                # First data row - count columns
                first_row_cols = len(elem.findall('.//c'))
            elif tag == 'row':
                count += 1
            elem.clear()
    except Exception as e:
        print(f"  Error parsing {xlsx_path}: {e}")
        return None, 0
    return first_row_cols, count

# Enumerate all GSE datasets
gse_dirs = sorted([d for d in os.listdir(base) if d.startswith('GSE')])
print(f"Total GSE directories: {len(gse_dirs)}")

expression_count = 0
sample_info_count = 0
deg_count = 0
no_processed = 0

for gse in gse_dirs:
    gse_path = os.path.join(base, gse)
    if not os.path.isdir(gse_path):
        continue
    files = os.listdir(gse_path)
    
    has_expr = any('expression' in f.lower() and f.endswith('.xlsx') for f in files)
    has_sample = any('sample' in f.lower() and f.endswith('.xlsx') for f in files)
    has_deg = os.path.isdir(os.path.join(gse_path, 'DEG_results'))
    
    if has_expr: expression_count += 1
    if has_sample: sample_info_count += 1
    if has_deg: deg_count += 1
    if not has_expr and not has_sample and not has_deg: no_processed += 1
    
    # Check file sizes for a few
    if gse in ['GSE32148', 'GSE138009', 'GSE169568', 'GSE11499', 'GSE3365']:
        print(f"\n=== {gse} ===")
        for f in sorted(files):
            fp = os.path.join(gse_path, f)
            if os.path.isfile(fp):
                sz = os.path.getsize(fp)
                if sz > 1024*1024:
                    print(f"  {f}: {sz/1024/1024:.1f} MB")
                else:
                    print(f"  {f}: {sz} B")

print(f"\n\nSummary:")
print(f"  Datasets with expression matrix: {expression_count}/{len(gse_dirs)}")
print(f"  Datasets with sample info: {sample_info_count}/{len(gse_dirs)}")
print(f"  Datasets with DEG results: {deg_count}/{len(gse_dirs)}")
print(f"  Datasets without processed data: {no_processed}")
