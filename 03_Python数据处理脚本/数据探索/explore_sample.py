import pandas as pd, sys

df = pd.read_excel(r'C:\7.22_GEO_IBD\GSE100833\GSE100833_sample_info.xlsx')
print('Shape:', df.shape)
for col in ['diagnosis.ch1', 'disease.ch1', 'Sex', 'treatment_group.ch1']:
    if col in df.columns:
        vals = df[col].dropna().unique()
        print(f'{col}: {len(vals)} unique')
        for v in list(vals)[:5]:
            print(f'  -> {v}')

# Also check characteristics
for col in ['characteristics_ch1', 'characteristics_ch1.1', 'characteristics_ch1.2']:
    if col in df.columns:
        vals = df[col].dropna().unique()
        print(f'{col}: {len(vals)} unique')
        for v in list(vals)[:5]:
            print(f'  -> {v}')
