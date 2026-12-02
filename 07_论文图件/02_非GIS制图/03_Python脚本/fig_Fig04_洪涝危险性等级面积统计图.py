# -*- coding: utf-8 -*-
"""
Fig04 万乡河流域洪涝危险性等级面积及占比统计图
数据来源（脚本直接读取）：
  Fig03_洪涝危险性空间分布\\phase4_report.json → cls_px（权威五级像元数，经5个
  独立来源交叉验证；Fig04文件夹内过时CSV已按用户确认弃用）
口径：分母=洪涝有效评价面积697.26 km²（69726像元，1像元=0.01km²）
输出：PNG(450dpi)/SVG/TIFF(300dpi)/PDF
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style_common import setup_style, save_all, despine, SINGLE_COL, HAZARD5
import matplotlib.pyplot as plt

setup_style()

SRC = (r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包"
       r"\Fig03_洪涝危险性空间分布\phase4_report.json")
with open(SRC, encoding="utf-8") as f:
    rep = json.load(f)["洪涝"]

px = [rep["cls_px"][str(i)] for i in range(1, 6)]
valid = rep["valid_px"]
assert valid == 69726 and sum(px) == valid, "洪涝像元数校验失败"
area = [p * 0.01 for p in px]                 # km²
pct  = [a / 697.26 * 100 for a in area]       # 占比
# 与任务书已知合并值对账
assert abs((area[3] + area[4]) - 242.66) < 0.01 and abs((area[1] + area[2]) - 402.46) < 0.01, \
    "合并等级校验失败"
print("洪涝五级像元:", px, "| 较高+高 =", round(area[3]+area[4], 2), "km²",
      round(pct[3]+pct[4], 2), "%")

levels = ["低危险", "较低危险", "中等危险", "较高危险", "高危险"]
x = range(5)

fig, ax = plt.subplots(figsize=(SINGLE_COL, 6.0 * SINGLE_COL / 8.5))
bars = ax.bar(x, area, color=HAZARD5, width=0.62, edgecolor="white",
              linewidth=0.5, zorder=3)
for b, a, p in zip(bars, area, pct):
    ax.text(b.get_x() + b.get_width() / 2, a + 4, f"{a:.2f}\n({p:.2f}%)",
            ha="center", va="bottom", fontsize=7.5)
ax.set_xticks(list(x))
ax.set_xticklabels(levels)
ax.set_ylabel("面积（km²）")
ax.set_ylim(0, max(area) * 1.30)
despine(ax)
ax.grid(axis="y", linestyle=":", linewidth=0.5, color="0.8", zorder=0)
ax.set_axisbelow(True)
ax.tick_params(axis="x", length=0)

fig.tight_layout()
save_all(fig, "Fig04_洪涝危险性等级面积统计图")

note = """Fig04_洪涝危险性等级面积统计图 · 数据来源说明
================================================================
图名：万乡河流域洪涝危险性等级面积及占比统计图

数据来源（脚本直接读取）：
Fig03_洪涝危险性空间分布\\phase4_report.json → 洪涝.cls_px
该值经5个独立来源交叉验证一致：①phase4_report.json(Fig03/Fig05)；
②暴露性统计xlsx"Jenks断点与分区像元"sheet；③数据验收记录VAT；
④组合矩阵按洪涝分级汇总；⑤任务书合并等级值。
★Fig04文件夹内《洪涝与泥石流五级分区面积统计.csv》《分区质量核验.csv》
为过时错误值，经用户确认（2026-11-23）弃用。

图中数值（像元数→面积，1像元=0.01km²）：
  低危险   5214像元 →  52.14 km²（7.48%）
  较低危险 19746像元 → 197.46 km²（28.32%）
  中等危险 20500像元 → 205.00 km²（29.40%）
  较高危险 11694像元 → 116.94 km²（16.77%）
  高危险   12572像元 → 125.72 km²（18.03%）
  合计    69726像元 → 697.26 km²（100%）

统计口径：
1. 分母=洪涝有效评价面积697.26 km²（69726像元）；124个HAND未评价像元
   为NoData不参与统计，与缺失值/0严格区分。
2. 校验：较高+高=242.66 km²(34.80%)✓；较低+中=402.46 km²(57.72%)✓。
3. Jenks自然断点（phase4_report.json）：1.1247/1.7210/2.4405/3.2046/3.9904/4.8753。
"""
with open(os.path.join(r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图\02_统计数据整理",
                       "Fig04_洪涝危险性等级面积统计图_数据来源说明.txt"), "w", encoding="utf-8") as f:
    f.write(note)
print("数据来源说明已写入 02_统计数据整理")
