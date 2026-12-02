# -*- coding: utf-8 -*-
"""
Fig06 万乡河流域泥石流危险性等级面积及占比统计图
数据来源（脚本直接读取）：
  Fig05_泥石流危险性空间分布\\phase4_report.json → cls_px（权威五级像元数，
  经5个独立来源交叉验证；Fig06文件夹内过时CSV已按用户确认弃用）
口径：分母=泥石流有效评价面积698.50 km²（69850像元，1像元=0.01km²）
注意：低危险仅3个像元（0.03km²，0.004%），图中如实呈现，不夸大
输出：PNG(450dpi)/SVG/TIFF(300dpi)/PDF
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style_common import setup_style, save_all, despine, SINGLE_COL, HAZARD5
import matplotlib.pyplot as plt

setup_style()

SRC = (r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包"
       r"\Fig05_泥石流危险性空间分布\phase4_report.json")
with open(SRC, encoding="utf-8") as f:
    rep = json.load(f)["泥石流"]

px = [rep["cls_px"][str(i)] for i in range(1, 6)]
valid = rep["valid_px"]
assert valid == 69850 and sum(px) == valid, "泥石流像元数校验失败"
area = [p * 0.01 for p in px]
pct  = [a / 698.50 * 100 for a in area]
# 与任务书已知合并值对账
assert abs((area[3] + area[4]) - 465.50) < 0.01, "较高+高合并值校验失败"
assert px[0] == 3, "低危险像元数应为3"
print("泥石流五级像元:", px, "| 较高+高 =", round(area[3]+area[4], 2), "km²",
      round(pct[3]+pct[4], 2), "%")

levels = ["低危险", "较低危险", "中等危险", "较高危险", "高危险"]
x = range(5)

fig, ax = plt.subplots(figsize=(SINGLE_COL, 6.0 * SINGLE_COL / 8.5))
bars = ax.bar(x, area, color=HAZARD5, width=0.62, edgecolor="white",
              linewidth=0.5, zorder=3)
for b, a, p in zip(bars, area, pct):
    ax.text(b.get_x() + b.get_width() / 2, a + 4.5, f"{a:.2f}\n({p:.2f}%)",
            ha="center", va="bottom", fontsize=7.5)
# 低危险仅3像元：加箭头注记，防止误读为具有明显面积的区域
ax.annotate("低危险仅3个像元", xy=(0, 0.05), xytext=(0.62, 52),
            fontsize=7.5, color="0.35",
            arrowprops=dict(arrowstyle="-", linewidth=0.6, color="0.5"))
ax.set_xticks(list(x))
ax.set_xticklabels(levels)
ax.set_ylabel("面积（km²）")
ax.set_ylim(0, max(area) * 1.30)
despine(ax)
ax.grid(axis="y", linestyle=":", linewidth=0.5, color="0.8", zorder=0)
ax.set_axisbelow(True)
ax.tick_params(axis="x", length=0)

fig.tight_layout()
save_all(fig, "Fig06_泥石流危险性等级面积统计图")

note = """Fig06_泥石流危险性等级面积统计图 · 数据来源说明
================================================================
图名：万乡河流域泥石流危险性等级面积及占比统计图

数据来源（脚本直接读取）：
Fig05_泥石流危险性空间分布\\phase4_report.json → 泥石流.cls_px
（5个独立来源交叉验证一致；Fig06文件夹内过时CSV经用户确认弃用）

图中数值（像元数→面积，1像元=0.01km²）：
  低危险       3像元 →   0.03 km²（0.004%）
  较低危险  8098像元 →  80.98 km²（11.59%）
  中等危险 15199像元 → 151.99 km²（21.76%）
  较高危险 22752像元 → 227.52 km²（32.57%）
  高危险   23798像元 → 237.98 km²（34.07%）
  合计    69850像元 → 698.50 km²（100%）

统计口径：
1. 分母=泥石流有效评价面积698.50 km²（69850像元）；与洪涝有效评价面积
   697.26 km²相差124个像元=洪涝HAND未评价而泥石流已评价像元（泥石流
   较低41/中等56/较高27），已核验非错误；两套分母不得混用。
2. 低危险仅3个像元（0.03km²、0.004%），图中已加注记如实呈现。
3. 校验：较高+高=465.50 km²(66.64%)✓。
4. Jenks自然断点（phase4_report.json）：1.3814/2.2221/2.5865/2.9455/3.3356/4.4415。
"""
with open(os.path.join(r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图\02_统计数据整理",
                       "Fig06_泥石流危险性等级面积统计图_数据来源说明.txt"), "w", encoding="utf-8") as f:
    f.write(note)
print("数据来源说明已写入 02_统计数据整理")
