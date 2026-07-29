import openpyxl
import json
import os
from collections import Counter

with open(r'C:\7.22_GEO_IBD\搭建在线平台\metadata_index.json') as f:
    meta = json.load(f)

# Scan sample files efficiently using openpyxl (faster than pandas for metadata)
disease_types = []
tissue_types = []
years = []

for m in meta[:10]:  # Sample first 10 datasets
    gse = m['gse']
    sam_file = m.get('sample_file', '')
    if sam_file:
        fp = os.path.join(r'C:\7.22_GEO_IBD', gse, sam_file)
        if os.path.exists(fp):
            try:
                wb = openpyxl.load_workbook(fp, read_only=True)
                ws = wb.active
                print(f"\n=== {gse} ({sam_file}) ===")
                print(f"Sheet: {ws.title}, Rows: {ws.max_row}, Cols: {ws.max_column}")
                
                # Read header row
                headers = [cell.value for cell in next(ws.iter_rows(min_row=1, max_row=1))]
                print(f"Headers: {headers[:15]}")
                
                # Read first 10 data rows
                for row_idx, row in enumerate(ws.iter_rows(min_row=2, max_row=min(11, ws.max_row), values_only=True)):
                    if row_idx < 3:
                        print(f"Row {row_idx+1}: {list(row)[:15]}")
                
                wb.close()
            except Exception as e:
                print(f"{gse}: Error - {e}")
