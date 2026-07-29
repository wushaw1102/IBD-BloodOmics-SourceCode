import json
d = json.load(open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json'))
feat_names = ['DEG差异分析','Volcano火山图','Heatmap热图','PCA降维聚类','DiffMeth甲基化差异','CellClust单细胞聚类','VDJ克隆分析','SNP关联分析']
for fn in feat_names:
    count = sum(1 for m in d if m.get('analysis_features',{}).get(fn))
    print(f'{fn}: {count} ({count/len(d)*100:.1f}%)')
