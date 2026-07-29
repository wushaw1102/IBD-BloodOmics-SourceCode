import openpyxl
import json
import os
from collections import Counter

with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

disease_types = []
tissue_types = []
sample_sizes = []

# Scan all datasets with sample files
for m in meta:
    gse = m['gse']
    sam_file = m.get('sample_file', '')
    if sam_file and m.get('has_sample_info'):
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, sam_file)
        if not os.path.exists(fp):
            continue
        
        try:
            wb = openpyxl.load_workbook(fp, read_only=True)
            ws = wb.active
            
            # Get sheet name (could be "Expression_Matrix" or "Sheet1")
            sheet_name = ws.title
            
            # Read header row
            headers = [cell.value for cell in next(ws.iter_rows(min_row=1, max_row=1))]
            
            # Find disease/tissue columns
            disease_col = None
            tissue_col = None
            for col_name in headers:
                if col_name and 'disease' in str(col_name).lower():
                    disease_col = col_name
                if col_name and ('tissue' in str(col_name).lower() or 'source' in str(col_name).lower()):
                    tissue_col = col_name
            
            # Extract disease info
            if disease_col:
                for row in ws.iter_rows(min_row=2, values_only=True):
                    idx = headers.index(disease_col) if disease_col in headers else -1
                    if idx >= 0 and idx < len(row):
                        val = row[idx]
                        if val and str(val).strip():
                            disease_types.append(str(val).strip())
            
            # Extract tissue info
            if tissue_col:
                for row in ws.iter_rows(min_row=2, values_only=True):
                    idx = headers.index(tissue_col) if tissue_col in headers else -1
                    if idx >= 0 and idx < len(row):
                        val = row[idx]
                        if val and str(val).strip():
                            tissue_types.append(str(val).strip())
            
            # Also check characteristics columns
            for col_name in headers:
                if col_name and 'characteristics' in str(col_name).lower():
                    for row in ws.iter_rows(min_row=2, max_row=min(50, ws.max_row), values_only=True):
                        idx = headers.index(col_name) if col_name in headers else -1
                        if idx >= 0 and idx < len(row):
                            val = row[idx]
                            if val and ':' in str(val):
                                key, v = str(val).split(':', 1)
                                if 'disease' in key.lower() or 'condition' in key.lower():
                                    disease_types.append(v.strip())
                                if 'tissue' in key.lower() or 'source' in key.lower():
                                    tissue_types.append(v.strip())
            
            wb.close()
        except Exception as e:
            pass

# Count unique values
disease_counter = Counter(disease_types)
tissue_counter = Counter(tissue_types)

print("=== IBD疾病类型分布 ===")
for d, c in disease_counter.most_common(10):
    print(f"  {d}: {c}")

print("\n=== 样本来源分布 ===")
for t, c in tissue_counter.most_common(10):
    print(f"  {t}: {c}")
