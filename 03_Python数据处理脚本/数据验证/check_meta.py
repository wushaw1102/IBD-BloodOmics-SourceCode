import json
with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)
print(json.dumps(meta[0], indent=2))
types = {}
for m in meta:
    t = m.get('dataset_type', 'Unknown')
    types[t] = types.get(t, 0) + 1
print('Types:', types)
