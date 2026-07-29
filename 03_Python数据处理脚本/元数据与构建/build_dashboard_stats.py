import json
import os
from collections import Counter

with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

# Build comprehensive statistics
stats = {
    'dataset_types': {},
    'disease_types': [],
    'tissue_types': [],
    'sample_sizes': [],
    'years': []
}

# 1. Dataset type distribution (already in metadata)
type_counts = Counter(m.get('dataset_type', 'Unknown') for m in meta)
stats['dataset_types'] = dict(type_counts.most_common())

# 2. Disease type distribution
disease_map = {
    "Crohn's Disease": "CD",
    "Ulcerative Colitis": "UC", 
    "healthy": "Normal",
    "normal": "Normal",
    "IBD": "IBD"
}

for m in meta:
    gse = m['gse']
    sam_file = m.get('sample_file', '')
    if sam_file and m.get('has_sample_info'):
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, sam_file)
        if not os.path.exists(fp):
            continue
        
        try:
            wb = __import__('openpyxl').load_workbook(fp, read_only=True)
            ws = wb.active
            headers = [cell.value for cell in next(ws.iter_rows(min_row=1, max_row=1))]
            
            # Find disease column
            disease_col = None
            for col_name in headers:
                if col_name and ('disease' in str(col_name).lower() or 'condition' in str(col_name).lower()):
                    disease_col = col_name
                    break
            
            if disease_col:
                for row in ws.iter_rows(min_row=2, values_only=True):
                    idx = headers.index(disease_col) if disease_col in headers else -1
                    if idx >= 0 and idx < len(row):
                        val = row[idx]
                        if val and str(val).strip():
                            # Map to standard categories
                            val_str = str(val).strip().lower()
                            if 'crohn' in val_str or val_str == 'cd':
                                stats['disease_types'].append('CD')
                            elif 'ulcerative' in val_str or val_str == 'uc':
                                stats['disease_types'].append('UC')
                            elif 'healthy' in val_str or 'normal' in val_str:
                                stats['disease_types'].append('Normal')
                            else:
                                stats['disease_types'].append('Other')
            
            wb.close()
        except:
            pass

# 3. Tissue type distribution
tissue_map = {}
for m in meta:
    gse = m['gse']
    sam_file = m.get('sample_file', '')
    if sam_file and m.get('has_sample_info'):
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, sam_file)
        if not os.path.exists(fp):
            continue
        
        try:
            wb = __import__('openpyxl').load_workbook(fp, read_only=True)
            ws = wb.active
            headers = [cell.value for cell in next(ws.iter_rows(min_row=1, max_row=1))]
            
            # Find tissue column
            tissue_col = None
            for col_name in headers:
                if col_name and ('tissue' in str(col_name).lower() or 'source' in str(col_name).lower()):
                    tissue_col = col_name
                    break
            
            if tissue_col:
                for row in ws.iter_rows(min_row=2, values_only=True):
                    idx = headers.index(tissue_col) if tissue_col in headers else -1
                    if idx >= 0 and idx < len(row):
                        val = row[idx]
                        if val and str(val).strip():
                            val_str = str(val).strip().lower()
                            if 'blood' in val_str or 'pbmc' in val_str:
                                tissue_map['Blood/PBMC'] = tissue_map.get('Blood/PBMC', 0) + 1
                            elif 'colon' in val_str:
                                tissue_map['Colon'] = tissue_map.get('Colon', 0) + 1
                            elif 'ileum' in val_str:
                                tissue_map['Ileum'] = tissue_map.get('Ileum', 0) + 1
                            elif 'rectum' in val_str:
                                tissue_map['Rectum'] = tissue_map.get('Rectum', 0) + 1
                            elif 'plasma' in val_str:
                                tissue_map['Plasma'] = tissue_map.get('Plasma', 0) + 1
                            else:
                                tissue_map['Other'] = tissue_map.get('Other', 0) + 1
            
            wb.close()
        except:
            pass

# 4. Sample size distribution
for m in meta:
    gse = m['gse']
    sam_file = m.get('sample_file', '')
    if sam_file and m.get('has_sample_info'):
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, sam_file)
        if not os.path.exists(fp):
            continue
        
        try:
            wb = __import__('openpyxl').load_workbook(fp, read_only=True)
            ws = wb.active
            sample_count = max(0, ws.max_row - 1)  # Subtract header
            if sample_count > 0:
                stats['sample_sizes'].append(sample_count)
            wb.close()
        except:
            pass

# 5. Year distribution (estimate from GSE number)
year_counter = Counter()
for m in meta:
    gse_num = int(__import__('re').search(r'(\d+)', m['gse']).group(1))
    if gse_num < 10000: year_counter[2002] += 1
    elif gse_num < 50000: year_counter[2008] += 1
    elif gse_num < 100000: year_counter[2012] += 1
    elif gse_num < 200000: year_counter[2016] += 1
    else: year_counter[2020] += 1
stats['years'] = dict(year_counter.most_common())

# Save stats
with open(r'C:\7.22_GEO_IBD\搭建在线平台\dashboard_stats.json', 'w') as f:
    json.dump(stats, f, indent=2, ensure_ascii=False)

print(json.dumps(stats, indent=2, ensure_ascii=False))
