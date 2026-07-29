import json

with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index_enhanced.json') as f:
    meta = json.load(f)

# Update original metadata with enhanced features
with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json', 'w') as f:
    json.dump(meta, f, indent=2, ensure_ascii=False)

print("Updated metadata_index.json with analysis_features")
