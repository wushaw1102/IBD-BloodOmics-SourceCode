import json, os

with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

total_datasets = len(meta)
has_sample_info = sum(1 for m in meta if m.get('has_sample_info'))
has_expression = sum(1 for m in meta if m.get('has_expression'))
has_deg = sum(1 for m in meta if m.get('has_deg'))
has_plots = sum(1 for m in meta if m.get('has_plots'))
total_samples = sum(m.get('sample_rows', 0) for m in meta)
total_genes = sum(m.get('expr_rows', 0) for m in meta)
total_degs = sum(m.get('deg_count', 0) for m in meta)

types = {}
for m in meta:
    t = m.get('dataset_type', 'Unknown')
    types[t] = types.get(t, 0) + 1

bins = {'<20':0,'20-50':0,'50-100':0,'100-200':0,'200-500':0,'500-1000':0,'1000-5000':0,'>5000':0}
for m in meta:
    sr = m.get('sample_rows', 0)
    er = m.get('expr_rows', 0)
    if sr == 0 and er > 100000:
        bins['>5000'] += 1
    elif sr == 0 and er == 0:
        bins['<20'] += 1
    elif sr < 20:
        bins['<20'] += 1
    elif sr < 50:
        bins['20-50'] += 1
    elif sr < 100:
        bins['50-100'] += 1
    elif sr < 200:
        bins['100-200'] += 1
    elif sr < 500:
        bins['200-500'] += 1
    elif sr < 1000:
        bins['500-1000'] += 1
    else:
        bins['1000-5000'] += 1

result = {
    'total_datasets': total_datasets,
    'has_sample_info': has_sample_info,
    'has_expression': has_expression,
    'has_deg': has_deg,
    'has_plots': has_plots,
    'total_samples': total_samples,
    'total_genes': total_genes,
    'total_degs': total_degs,
    'types': types,
    'size_distribution': bins
}

with open(r'C:\7.22_GEO_IBD\搭建在线平台\stats_summary.json', 'w') as f:
    json.dump(result, f, indent=2, ensure_ascii=False)

print(json.dumps(result, indent=2, ensure_ascii=False))
