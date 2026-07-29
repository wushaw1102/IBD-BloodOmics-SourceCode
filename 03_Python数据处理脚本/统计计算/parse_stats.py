import json
from collections import Counter

# Load the generated stats
with open(r'C:\7.22_GEO_IBD\搭建在线平台\dashboard_stats.json') as f:
    stats = json.load(f)

# Count disease types
disease_counter = Counter(stats['disease_types'])
print("=== IBD疾病类型分布 ===")
for d, c in disease_counter.most_common():
    print(f"  {d}: {c}")

# Count tissue types (if available)
if stats.get('tissue_types'):
    tissue_counter = Counter(stats['tissue_types'])
    print("\n=== 样本来源分布 ===")
    for t, c in tissue_counter.most_common(10):
        print(f"  {t}: {c}")

# Sample size distribution
if stats.get('sample_sizes'):
    sizes = stats['sample_sizes']
    print(f"\n=== 样本数量统计 ===")
    print(f"  总样本数: {sum(sizes)}")
    print(f"  平均样本数: {sum(sizes)/len(sizes):.0f}")
    print(f"  最大样本数: {max(sizes)}")
    print(f"  最小样本数: {min(sizes)}")

# Year distribution
print("\n=== 发布年份分布 ===")
for year, count in sorted(stats['years'].items()):
    print(f"  {year}: {count}个数据集")
