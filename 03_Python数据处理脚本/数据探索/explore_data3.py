import zipfile, xml.etree.ElementTree as ET
import os

base = r'C:\7.22_GEO_IBD'

def get_xlsx_columns(xlsx_path):
    """Get column headers from xlsx first row"""
    z = zipfile.ZipFile(xlsx_path)
    sheet_file = None
    for name in z.namelist():
        if 'worksheets' in name and name.endswith('.xml'):
            sheet_file = name
            break
    if not sheet_file:
        return [], 0
    raw = z.read(sheet_file)
    tree = ET.fromstring(raw)
    ns = {'ns': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    
    headers = []
    data_rows = 0
    first = True
    for row in tree.findall('.//ns:row', ns):
        cols = []
        for c in row.findall('ns:c', ns):
            r = c.get('r', '')
            t_elem = c.find('ns:is', ns) or c.find('ns:v', ns)
            val = t_elem.text.strip() if t_elem is not None and t_elem.text else ''
            col_letter = ''.join(ch for ch in r if ch.isalpha())
            cols.append((col_letter, val))
        if first:
            # Sort by column letter
            cols.sort(key=lambda x: x[0])
            headers = [v for _, v in cols]
            first = False
        else:
            data_rows += 1
    return headers, data_rows

# Check all datasets that have sample_info or expression files
gse_dirs = sorted([d for d in os.listdir(base) if d.startswith('GSE')])

for gse in gse_dirs:
    gse_path = os.path.join(base, gse)
    if not os.path.isdir(gse_path):
        continue
    files = os.listdir(gse_path)
    
    # Find sample info file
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
        headers, nrows = get_xlsx_columns(sf)
        print(f"{gse} | Sample: {sample_file} | Rows:{nrows} | Cols:{headers}")
    
    if expr_file:
        ef = os.path.join(gse_path, expr_file)
        headers, nrows = get_xlsx_columns(ef)
        print(f"{gse} | Expr: {expr_file} | Rows:{nrows} | FirstCols:{headers[:5]}")
