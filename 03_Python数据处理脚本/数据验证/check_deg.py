import zipfile, re, os

base = r'C:\7.22_GEO_IBD'

# Check DEG results structure from a dataset
deg_file = r'C:\7.22_GEO_IBD\GSE32148\DEG_results\GSE32148_IBD_vs_Control_DEG.xlsx'
z = zipfile.ZipFile(deg_file)
print("DEG file sheets:", z.namelist())

# Parse the DEG sheet
sheet_file = None
for name in z.namelist():
    if 'worksheets' in name and name.endswith('.xml'):
        sheet_file = name
        break

if sheet_file:
    raw = z.read(sheet_file)
    text = raw.decode('utf-8', 'replace')[:5000]
    print("\nDEG XML first 5000 chars:")
    print(text)
