import openpyxl
import json
import os
from collections import Counter

with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

disease_types = []
tissue_types = []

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
            headers = [cell.value for cell in next(ws.iter_rows(min_row=1, max_row=1))]
            
            # Find disease/condition column
            disease_col = None
            tissue_col = None
            for col_name in headers:
                if col_name and ('disease' in str(col_name).lower() or 'condition' in str(col_name).lower()):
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
                            val_str = str(val).strip().lower()
                            # Only count IBD-related diseases
                            if any(kw in val_str for kw in ['crohn', 'ulcerative', 'ibd', 'cd', 'uc']):
                                if 'crohn' in val_str or val_str == 'cd':
                                    disease_types.append('CD')
                                elif 'ulcerative' in val_str or val_str == 'uc':
                                    disease_types.append('UC')
                                else:
                                    disease_types.append('IBD')
                            elif any(kw in val_str for kw in ['healthy', 'normal', 'ref']):
                                disease_types.append('Normal')
            
            # Extract tissue info
            if tissue_col:
                for row in ws.iter_rows(min_row=2, values_only=True):
                    idx = headers.index(tissue_col) if tissue_col in headers else -1
                    if idx >= 0 and idx < len(row):
                        val = row[idx]
                        if val and str(val).strip():
                            val_str = str(val).strip().lower()
                            if any(kw in val_str for kw in ['blood', 'pbmc']):
                                tissue_types.append('Blood/PBMC')
                            elif 'colon' in val_str:
                                tissue_types.append('Colon')
                            elif 'ileum' in val_str:
                                tissue_types.append('Ileum')
                            elif 'rectum' in val_str:
                                tissue_types.append('Rectum')
                            elif 'plasma' in val_str:
                                tissue_types.append('Plasma')
            
            wb.close()
        except:
            pass

# Count results
disease_counter = Counter(disease_types)
tissue_counter = Counter(tissue_types)

print("=== IBD疾病类型分布 ===")
for d, c in disease_counter.most_common():
    print(f"  {d}: {c}")

print("\n=== 样本来源分布 ===")
for t, c in tissue_counter.most_common(10):
    print(f"  {t}: {c}")
