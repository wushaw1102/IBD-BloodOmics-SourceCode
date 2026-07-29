import pandas as pd
import json
import os
from collections import Counter
import re

# Load metadata
with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

print(f"Total datasets: {len(meta)}")

# Sample a few datasets to understand structure
sample_gses = ['GSE100833', 'GSE86434', 'GSE94648']
for gse in sample_gses:
    m = next((x for x in meta if x['gse'] == gse), None)
    if not m:
        continue
    sam_file = m.get('sample_file', '')
    if sam_file:
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, sam_file)
        try:
            df = pd.read_excel(fp)
            print(f"\n=== {gse} ({sam_file}) ===")
            print(f"Shape: {df.shape}")
            print(f"Columns: {list(df.columns)[:15]}")
            # Check for disease/tissue info
            for col in df.columns:
                if any(kw in col.lower() for kw in ['disease', 'diagnosis', 'tissue', 'characteristics']):
                    vals = df[col].dropna().unique()[:5]
                    print(f"{col}: {list(vals)}")
        except Exception as e:
            print(f"{gse}: Error - {e}")
