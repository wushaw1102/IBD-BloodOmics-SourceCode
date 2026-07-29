import json

with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

print(f'Total datasets: {len(meta)}')
has_si = sum(1 for m in meta if m.get('has_sample_info'))
has_expr = sum(1 for m in meta if m.get('has_expression'))
has_deg = sum(1 for m in meta if m.get('has_deg'))
has_plots = sum(1 for m in meta if m.get('has_plots'))
total_samples = sum(m.get('sample_rows', 0) for m in meta)
total_genes = sum(m.get('expr_rows', 0) for m in meta)
total_degs = sum(m.get('deg_count', 0) for m in meta)
print(f'With sample info: {has_si}')
print(f'With expression: {has_expr}')
print(f'With DEG: {has_deg}')
print(f'With plots: {has_plots}')
print(f'Total samples: {total_samples}')
print(f'Total genes: {total_genes}')
print(f'Total DEGs: {total_degs}')

types = {}
for m in meta:
    t = m.get('dataset_type', 'Unknown')
    types[t] = types.get(t, 0) + 1
print(f'Dataset types: {types}')

# Check tissue types across all datasets
tissues = set()
for m in meta:
    gse = m['gse']
    sf = m.get('sample_file', '')
    if sf:
        fp = rf'C:\7.22_GEO_IBD\{gse}\{sf}'
        try:
            import pandas as pd
            df = pd.read_excel(fp)
            for col in df.columns:
                if 'characteristics' in col or 'tissue' in col.lower():
                    vals = df[col].dropna().unique()
                    for v in vals:
                        tissues.add(str(v))
        except:
            pass

print(f'\nUnique tissue/characteristic values ({len(tissues)}):')
for t in sorted(tissues)[:50]:
    print(f'  -> {t}')
