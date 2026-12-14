# ============================================================
# plot_upset_4regions.py
# 功能：绘制 4 脑区 DEG 交集图（替代 UpSetR，兼容 ggplot2 3.4+）
# 输入：result/02a/deg_{H,OC,PFC,ST}_filtered.csv
# 输出：result/02b/deg_upset_4regions.pdf / .png
# ============================================================

import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from itertools import combinations

# ---- 参数 ----
regions = ['H', 'OC', 'PFC', 'ST']
input_dir = '/home/h2100/mygl/analysis/02_deg/result/02a'
output_dir = '/home/h2100/mygl/analysis/02_deg/result/02b'

# ---- 读取数据 ----
deg_sets = {}
for r in regions:
    df = pd.read_csv(f'{input_dir}/deg_{r}_filtered.csv')
    deg_sets[r] = set(df['gene'])
    print(f'{r}: {len(df)} genes')

# ---- 计算交集 ----
combos = {}
for k in range(1, 5):
    for combo in combinations(regions, k):
        shared = set.intersection(*[deg_sets[r] for r in combo])
        if shared:
            label = ' & '.join(combo)
            combos[label] = len(shared)

# ---- 排序 ----
sorted_combos = sorted(combos.items(), key=lambda x: x[1], reverse=True)
labels = [c[0] for c in sorted_combos]
counts = [c[1] for c in sorted_combos]

# ---- 画图 ----
fig, ax = plt.subplots(figsize=(10, 6))
bars = ax.barh(range(len(labels)), counts, color='#377EB8')
ax.set_yticks(range(len(labels)))
ax.set_yticklabels(labels, fontsize=9)
ax.set_xlabel('Number of genes', fontsize=11)
ax.set_title('Intersection of DEGs across 4 brain regions\n(p<0.05, |log2FC|>1)', fontsize=12)
ax.invert_yaxis()

# 标注数字
for bar, count in zip(bars, counts):
    ax.text(bar.get_width() + 5, bar.get_y() + bar.get_height()/2, str(count), 
            va='center', fontsize=9)

plt.tight_layout()
plt.savefig(f'{output_dir}/deg_upset_4regions.pdf', dpi=300)
plt.savefig(f'{output_dir}/deg_upset_4regions.png', dpi=300)
print(f'UpSet 图已生成')
print(f'PDF: {__import__("os").path.getsize(f"{output_dir}/deg_upset_4regions.pdf")} bytes')
print(f'PNG: {__import__("os").path.getsize(f"{output_dir}/deg_upset_4regions.png")} bytes')
