import json

with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

# Build enhanced feature analysis for each dataset
# Features: DEG, Volcano, Heatmap, PCA/DimReduction, Differential Methylation, Cell Clustering, VDJ Analysis, SNP Analysis
features_list = ['DEG差异分析', 'Volcano火山图', 'Heatmap热图', 'PCA降维聚类', 'DiffMeth甲基化差异', 'CellClust单细胞聚类', 'VDJ克隆分析', 'SNP关联分析']

for m in meta:
    gse = m['gse']
    dt = m.get('dataset_type', '')
    is_scrna = m.get('is_scrna', False)
    is_mirna = m.get('is_mirna', False)
    is_meth = m.get('is_methylation', False)
    
    # Base features from metadata
    has_plots = m.get('has_plots', False)
    plot_count = m.get('plot_count', 0)
    has_deg = m.get('has_deg', False)
    deg_count = m.get('deg_count', 0)
    
    # Determine available analysis features
    features = {}
    features['DEG差异分析'] = has_deg and deg_count > 0
    features['Volcano火山图'] = has_plots and plot_count > 0
    features['Heatmap热图'] = has_plots and plot_count > 0
    features['PCA降维聚类'] = has_plots and plot_count > 0
    
    if is_meth:
        features['DiffMeth甲基化差异'] = has_deg
    else:
        features['DiffMeth甲基化差异'] = False
    
    if is_scrna:
        features['CellClust单细胞聚类'] = True  # scRNA always has clustering
        # Check if there are actual scRNA files
        import os
        dirpath = os.path.join(r'C:\7.22_GEO_IBD', gse)
        if os.path.exists(dirpath):
            files = os.listdir(dirpath)
            has_h5ad = any('.h5ad' in f or '.rds' in f for f in files)
            has_metadata = any('metadata' in f.lower() or 'cluster' in f.lower() for f in files)
            features['CellClust单细胞聚类'] = has_h5ad or has_metadata
    else:
        features['CellClust单细胞聚类'] = False
    
    if dt == 'VDJ':
        features['VDJ克隆分析'] = True
    else:
        features['VDJ克隆分析'] = False
    
    if dt == 'SNP':
        features['SNP关联分析'] = True
    else:
        features['SNP关联分析'] = False
    
    m['analysis_features'] = features
    m['feature_count'] = sum(1 for v in features.values() if v)

# Save updated metadata
with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index_enhanced.json', 'w') as f:
    json.dump(meta, f, indent=2, ensure_ascii=False)

# Print summary
print("=== 功能覆盖统计 ===")
for feat in features_list:
    count = sum(1 for m in meta if m.get('analysis_features', {}).get(feat, False))
    print(f"  {feat}: {count} 个数据集 ({count/len(meta)*100:.1f}%)")

print()
print("=== 按类型统计 ===")
types = {}
for m in meta:
    t = m.get('dataset_type', '?')
    if t not in types:
        types[t] = {'total': 0, 'with_features': 0, 'total_features': 0}
    types[t]['total'] += 1
    fc = m.get('feature_count', 0)
    types[t]['total_features'] += fc
    if fc > 0:
        types[t]['with_features'] += 1

for t, s in types.items():
    print(f"  {t}: {s['total']}个数据集, {s['with_features']}个有分析功能, 共{s['total_features']}个功能点")
