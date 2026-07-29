import json

with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

# Compute stats from metadata (no need to read Excel files)
total_datasets = len(meta)
has_sample_info = sum(1 for m in meta if m.get('has_sample_info'))
has_expression = sum(1 for m in meta if m.get('has_expression'))
has_deg = sum(1 for m in meta if m.get('has_deg'))
has_plots = sum(1 for m in meta if m.get('has_plots'))
total_degs = sum(m.get('deg_count', 0) for m in meta)

# Dataset types
types = {}
for m in meta:
    t = m.get('dataset_type', 'Unknown')
    types[t] = types.get(t, 0) + 1

# Use file sizes to estimate dataset sizes
large_files = sum(1 for m in meta if (m.get('sample_size_bytes',0) + m.get('expr_size_bytes',0)) > 50*1024*1024)
medium_files = sum(1 for m in meta if 1*1024*1024 < (m.get('sample_size_bytes',0) + m.get('expr_size_bytes',0)) <= 50*1024*1024)
small_files = sum(1 for m in meta if (m.get('sample_size_bytes',0) + m.get('expr_size_bytes',0)) <= 1*1024*1024)

# DEG distribution
deg_datasets = [m for m in meta if m.get('deg_count', 0) > 0]
dg_bins = {'1-10':0,'11-30':0,'31-50':0,'51-100':0,'100+':0}
for d in deg_datasets:
    dc = d.get('deg_count', 0)
    if dc <= 10: dg_bins['1-10'] += 1
    elif dc <= 30: dg_bins['11-30'] += 1
    elif dc <= 50: dg_bins['31-50'] += 1
    elif dc <= 100: dg_bins['51-100'] += 1
    else: dg_bins['100+'] += 1

# Total file sizes
total_expr_size = sum(m.get('expr_size_bytes', 0) for m in meta)
total_sam_size = sum(m.get('sample_size_bytes', 0) for m in meta)

result = {
    'total_datasets': total_datasets,
    'has_sample_info': has_sample_info,
    'has_expression': has_expression,
    'has_deg': has_deg,
    'has_plots': has_plots,
    'total_degs': total_degs,
    'total_expr_size': total_expr_size,
    'total_sam_size': total_sam_size,
    'types': types,
    'size_categories': {'large(large_files>50MB)': large_files, 'medium(1-50MB)': medium_files, 'small(<1MB)': small_files},
    'deg_distribution': dg_bins
}

with open(r'C:\7.22_GEO_IBD\搭建在线平台\stats_summary.json', 'w') as f:
    json.dump(result, f, indent=2, ensure_ascii=False)

print(json.dumps(result, indent=2, ensure_ascii=False))
