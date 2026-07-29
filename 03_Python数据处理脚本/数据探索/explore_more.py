import pandas as pd, json

for gse in ['GSE86434', 'GSE94648', 'GSE214600']:
    f = rf'C:\7.22_GEO_IBD\{gse}\{gse}_sample_info.xlsx'
    try:
        df = pd.read_excel(f)
        cols = [c for c in df.columns if 'characteristics' in c or 'diagnosis' in c or 'disease' in c or 'tissue' in c or 'sex' in c.lower() or 'age' in c.lower() or 'treatment' in c.lower()]
        print(f'{gse}: {df.shape}, clinical cols: {cols}')
    except Exception as e:
        print(f'{gse}: Error - {e}')
