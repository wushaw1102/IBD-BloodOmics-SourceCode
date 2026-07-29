import json, os

with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

# Compute real stats from actual files for key datasets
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

# Read expression files to count genes for those that have them
total_genes = 0
total_samples = 0
expr_with_data = 0
sam_with_data = 0

for m in meta:
    gse = m['gse']
    
    # Try to read expression file
    expr_file = m.get('expr_file', '')
    if expr_file and m.get('has_expression'):
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, expr_file)
        try:
            import pandas as pd
            df = pd.read_excel(fp, nrows=2)
            if len(df.columns) > 1:
                total_genes += len(df) - 1  # first col is gene/probe ID
                total_samples += len(df.columns) - 1
                expr_with_data += 1
        except:
            pass
    
    # Try to read sample file
    sam_file = m.get('sample_file', '')
    if sam_file and m.get('has_sample_info'):
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, sam_file)
        try:
            import pandas as pd
            df = pd.read_excel(fp)
            if len(df) > 0:
                total_samples += len(df)
                sam_with_data += 1
        except:
            pass

# Size distribution based on sample_size_bytes and expr_size_bytes
bins = {'<20':0,'20-50':0,'50-100':0,'100-200':0,'200-500':0,'500-1K':0,'1K-5K':0,'>5K':0}
for m in meta:
    sr = m.get('sample_rows', 0)
    er = m.get('expr_rows', 0)
    ssb = m.get('sample_size_bytes', 0)
    esb = m.get('expr_size_bytes', 0)
    # Use bytes to estimate size category
    total_bytes = ssb + esb
    if total_bytes > 100*1024*1024:  # >100MB
        bins['>5K'] += 1
    elif total_bytes > 10*1024*1024:  # >10MB
        bins['1K-5K'] += 1
    elif total_bytes > 1*1024*1024:  # >1MB
        bins['500-1K'] += 1
    elif total_bytes > 100*1024:  # >100KB
        bins['200-500'] += 1
    else:
        bins['<20'] += 1

# DEG distribution
deg_datasets = [m for m in meta if m.get('deg_count', 0) > 0]
dg_bins = ['1-10','11-30','31-50','51-100','100+']
dg_c = [0,0,0,0,0]
for d in deg_datasets:
    dc = d.get('deg_count', 0)
    if dc <= 10: dg_c[0] += 1
    elif dc <= 30: dg_c[1] += 1
    elif dc <= 50: dg_c[2] += 1
    elif dc <= 100: dg_c[3] += 1
    else: dg_c[4] += 1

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
    'size_distribution': bins,
    'deg_distribution': dict(zip(dg_bins, dg_c)),
    'expr_with_data': expr_with_data,
    'sam_with_data': sam_with_data
}

with open(r'C:\7.22_GEO_IBD\搭建在线平台\stats_summary.json', 'w') as f:
    json.dump(result, f, indent=2, ensure_ascii=False)

print(json.dumps(result, indent=2, ensure_ascii=False))
