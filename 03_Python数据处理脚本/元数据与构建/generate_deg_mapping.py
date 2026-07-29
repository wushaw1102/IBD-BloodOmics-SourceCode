import zipfile, re, os, json

base = r'C:\7.22_GEO_IBD'

def parse_deg_comparison_name(filename):
    """Extract human-readable comparison name from DEG file name"""
    # Remove GSE prefix and _DEG.xlsx suffix
    name = filename.replace('.xlsx', '').replace('.xls', '')
    name = re.sub(r'^GSE\d+_', '', name)
    
    # Clean up underscores and special chars
    name = name.replace('_', ' ')
    
    # Common patterns
    replacements = {
        'Crohn': 'CD (Crohn\'s disease)',
        'Ulcerative colitis': 'UC',
        'Ulcerative_colit': 'UC',
        'Healthy control': 'HC',
        'Healthy_control': 'HC',
        'IBS': 'IBS',
        'IBD_U': 'IBD_U',
        'Symptomatic control': 'SC',
        'Control': 'Control',
        'twin': 'Twin',
        'IBD': 'IBD',
        'Current': 'Current smoker',
        'Never': 'Never smoker',
        'Ex': 'Ex-smoker',
        'smoking_status': 'Smoking Status',
        'cell_type': 'Cell Type',
        'disease_state': 'Disease State',
        'samplesection': 'Sample Section',
        'scandate': 'Scan Date',
        'Sex': 'Sex/Gender',
        'sex': 'Sex/Gender',
        'F_vs_M': 'Female vs Male',
        'F vs M': 'Female vs Male',
    }
    
    for k, v in replacements.items():
        name = name.replace(k, v)
    
    return name.strip()

# Scan all DEG results and build a mapping
deg_mapping = {}

gse_dirs = sorted([d for d in os.listdir(base) if d.startswith('GSE')])

for gse in gse_dirs:
    gse_path = os.path.join(base, gse)
    deg_dir = os.path.join(gse_path, 'DEG_results')
    if not os.path.isdir(deg_dir):
        continue
    
    deg_files = [f for f in os.listdir(deg_dir) if f.endswith('.xlsx')]
    comparisons = []
    
    for df in sorted(deg_files):
        comp_name = parse_deg_comparison_name(df)
        file_size = os.path.getsize(os.path.join(deg_dir, df))
        comparisons.append({
            'file': df,
            'name': comp_name,
            'size': file_size
        })
    
    deg_mapping[gse] = comparisons

# Save mapping
output_path = os.path.join(base, 'deg_comparison_mapping.json')
with open(output_path, 'w', encoding='utf-8') as f:
    json.dump(deg_mapping, f, ensure_ascii=False, indent=2)

print(f"Saved DEG mapping to {output_path}")
print(f"Datasets with DEG: {len(deg_mapping)}")

# Print summary
for gse, comps in sorted(deg_mapping.items())[:5]:
    print(f"\n{gse}: {len(comps)} comparisons")
    for c in comps[:5]:
        print(f"  - {c['name']} ({c['file']})")
    if len(comps) > 5:
        print(f"  ... and {len(comps)-5} more")
