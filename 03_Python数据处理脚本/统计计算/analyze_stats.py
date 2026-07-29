import pandas as pd
import json
import os
from collections import Counter
import re

# Load metadata
with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

print(f"Total datasets: {len(meta)}")
print()

# 1. Dataset type distribution (already in metadata)
type_counts = Counter(m.get('dataset_type', 'Unknown') for m in meta)
print("=== 1. 数据类型分布 ===")
for t, c in type_counts.most_common():
    print(f"  {t}: {c}")
print()

# 2. IBD disease type distribution - parse from sample files
disease_types = []
for m in meta:
    gse = m['gse']
    sam_file = m.get('sample_file', '')
    if sam_file and m.get('has_sample_info'):
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, sam_file)
        try:
            df = pd.read_excel(fp)
            # Look for disease-related columns
            for col in df.columns:
                if any(kw in col.lower() for kw in ['disease', 'diagnosis', 'condition', 'status']):
                    vals = df[col].dropna().unique()
                    for v in vals:
                        disease_types.append(str(v).strip())
                    break
            # Also check characteristics columns
            for col in df.columns:
                if 'characteristics' in col.lower():
                    vals = df[col].dropna().unique()
                    for v in vals:
                        # Extract disease info from "disease: Crohn's disease" format
                        if ':' in str(v):
                            key, val = str(v).split(':', 1)
                            if 'disease' in key.lower() or 'diagnosis' in key.lower():
                                disease_types.append(val.strip())
        except Exception as e:
            pass

disease_counter = Counter(disease_types)
print("=== 2. IBD疾病类型分布 ===")
for d, c in disease_counter.most_common(10):
    print(f"  {d}: {c}")
print()

# 3. Sample source distribution (tissue type)
tissue_types = []
for m in meta:
    gse = m['gse']
    sam_file = m.get('sample_file', '')
    if sam_file and m.get('has_sample_info'):
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, sam_file)
        try:
            df = pd.read_excel(fp)
            for col in df.columns:
                if 'characteristics' in col.lower() or 'tissue' in col.lower():
                    vals = df[col].dropna().unique()
                    for v in vals:
                        if ':' in str(v):
                            key, val = str(v).split(':', 1)
                            if 'tissue' in key.lower():
                                tissue_types.append(val.strip())
        except:
            pass

tissue_counter = Counter(tissue_types)
print("=== 3. 样本来源分布 ===")
for t, c in tissue_counter.most_common(10):
    print(f"  {t}: {c}")
print()

# 4. Publication year distribution
# Try to extract from GEO URL or metadata
years = []
for m in meta:
    geo_url = m.get('geo_url', '')
    # GEO URLs contain the accession but not year directly
    # We'll use a heuristic based on GSE number ranges
    gse_num = int(re.search(r'(\d+)', m['gse']).group(1))
    if gse_num < 10000:
        years.append(2002)  # Early GEO
    elif gse_num < 50000:
        years.append(2008)
    elif gse_num < 100000:
        years.append(2012)
    elif gse_num < 200000:
        years.append(2016)
    else:
        years.append(2020)

year_counter = Counter(years)
print("=== 4. 发布年份分布 ===")
for y, c in sorted(year_counter.items()):
    print(f"  {y}: {c}")
print()

# 5. Omics type statistics (already have this)
print("=== 5. 组学类型统计 ===")
for t, c in type_counts.most_common():
    print(f"  {t}: {c}")
print()

# 6. Sample count comparison
print("=== 6. 样本数量对比 ===")
samples_by_gse = []
for m in meta:
    gse = m['gse']
    sam_file = m.get('sample_file', '')
    if sam_file and m.get('has_sample_info'):
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, sam_file)
        try:
            df = pd.read_excel(fp)
            samples_by_gse.append((gse, len(df)))
        except:
            pass

samples_by_gse.sort(key=lambda x: x[1], reverse=True)
for gse, cnt in samples_by_gse[:15]:
    print(f"  {gse}: {cnt} samples")
