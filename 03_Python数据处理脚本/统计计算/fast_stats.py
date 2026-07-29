import json
import os
from collections import Counter
import re

with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

print(f"Total datasets: {len(meta)}")

# 1. Dataset type distribution
type_counts = Counter(m.get('dataset_type', 'Unknown') for m in meta)
print("\n=== 数据类型分布 ===")
for t, c in type_counts.most_common():
    print(f"  {t}: {c}")

# 2. Scan sample files for disease/tissue info using file names and content
disease_types = []
tissue_types = []

# Read a few sample files to understand patterns
scan_gses = ['GSE100833', 'GSE86434', 'GSE94648', 'GSE214600', 'GSE32273']
for gse in scan_gses:
    m = next((x for x in meta if x['gse'] == gse), None)
    if not m:
        continue
    sam_file = m.get('sample_file', '')
    if sam_file:
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, sam_file)
        if os.path.exists(fp):
            try:
                # Use pandas with low_memory=False and nrows to speed up
                df = pd.read_excel(fp, nrows=50)
                for col in df.columns:
                    if any(kw in col.lower() for kw in ['disease', 'diagnosis']):
                        vals = df[col].dropna().unique()
                        disease_types.extend([str(v).strip() for v in vals])
                    if 'characteristics' in col.lower() or 'tissue' in col.lower():
                        vals = df[col].dropna().unique()
                        for v in vals:
                            if ':' in str(v):
                                key, val = str(v).split(':', 1)
                                if 'tissue' in key.lower():
                                    tissue_types.append(val.strip())
            except:
                pass

print("\n=== IBD疾病类型分布 (采样) ===")
disease_counter = Counter(disease_types)
for d, c in disease_counter.most_common(10):
    print(f"  {d}: {c}")

print("\n=== 样本来源分布 (采样) ===")
tissue_counter = Counter(tissue_types)
for t, c in tissue_counter.most_common(10):
    print(f"  {t}: {c}")
