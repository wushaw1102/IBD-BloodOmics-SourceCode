import sys, json
d = json.load(open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json'))
for m in d:
    if m.get('is_scrna'):
        af = m.get('analysis_features', {})
        cc = af.get('CellClust单细胞聚类', False)
        print(m['gse'], 'scRNA, CellClust:', cc)
