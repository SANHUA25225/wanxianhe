# -*- coding: utf-8 -*-
"""
Fig12 典型组合承灾体暴露对比图（组合13 / 11 / 17）
数据来源（脚本直接读取，保证可追溯）：
  Fig12_典型组合暴露对比\\Combine_Exposure_Matrix_formatted.csv
口径要点：
  人口=GHS-POP 100m分区求和；建筑=76要素Intersect实际相交面积（与建筑轮廓数
  质心口径为两个不同统计量，本图只用实际相交面积）；道路=Intersect相交拆分长度。
输出：PNG(450dpi)/SVG/TIFF(300dpi)/PDF
"""
import csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style_common import (setup_style, save_all, despine, DOUBLE_COL,
                          COMBO_COLORS)
import matplotlib.pyplot as plt

setup_style()

SRC = (r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包"
       r"\Fig12_典型组合暴露对比\Combine_Exposure_Matrix_formatted.csv")

# ---- 读取矩阵CSV，提取组合13/11/17 ----
recs = {}
with open(SRC, encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        code = row["组合编码"].strip()
        if code in ("13", "11", "17"):
            recs[code] = {
                "pop":  float(row["人口(人)"]),
                "bld":  float(row["建筑面积m²"]),
                "road": float(row["道路km"]),
            }
assert set(recs) == {"13", "11", "17"}, "组合13/11/17数据不完整"
print("读取核对:", recs)

# 与任务书已知值对账（不一致则报错中止，不绘图）
expect = {"13": (12363.5, 24804.4, 32.445),
          "11": (34562.0, 22629.8, 26.546),
          "17": (30211.1, 27981.1, 7.589)}
for k, (p, b, r) in expect.items():
    got = (recs[k]["pop"], recs[k]["bld"], recs[k]["road"])
    assert all(abs(a - b_) < 1e-6 for a, b_ in zip(got, (p, b, r))), f"组合{k}数值与任务书不符: {got}"

order = ["13", "11", "17"]
labels = [f"组合{c}" for c in order]
pop  = [recs[c]["pop"]  for c in order]
bld  = [recs[c]["bld"]  for c in order]
road = [recs[c]["road"] for c in order]

fig, axes = plt.subplots(1, 3, figsize=(DOUBLE_COL, 2.7))
panels = [
    (axes[0], pop,  "（a）人口暴露（人）",        "%.1f"),
    (axes[1], bld,  "（b）建筑实际相交面积（m²）", "%.1f"),
    (axes[2], road, "（c）道路实际相交长度（km）", "%.3f"),
]
for ax, vals, title, fmt in panels:
    colors = [COMBO_COLORS[c] for c in order]
    bars = ax.bar(labels, vals, color=colors, width=0.58,
                  edgecolor="white", linewidth=0.5, zorder=3)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v, fmt % v,
                ha="center", va="bottom", fontsize=8)
    ax.set_ylim(0, max(vals) * 1.18)
    ax.set_title(title, loc="left")
    despine(ax)
    ax.grid(axis="y", linestyle=":", linewidth=0.5, color="0.8", zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(axis="x", length=0)

fig.tight_layout(w_pad=1.6)
save_all(fig, "Fig12_典型组合承灾体暴露对比图")

# ---- 数据来源说明 ----
note = """Fig12_典型组合承灾体暴露对比图 · 数据来源说明
================================================================
图名：万乡河流域典型危险性组合承灾体暴露对比图

数据来源（脚本直接读取）：
Fig12_典型组合暴露对比\\Combine_Exposure_Matrix_formatted.csv
（同表另存于Fig08与05_综合统计成果，三处一致）

图中数值（经与任务书对账校验一致）：
  组合13（洪涝高×泥石流高）：人口12363.5人；建筑24804.4 m²；道路32.445 km
  组合11（洪涝高×泥石流较高）：人口34562.0人；建筑22629.8 m²；道路26.546 km
  组合17（洪涝高×泥石流中等）：人口30211.1人；建筑27981.1 m²；道路7.589 km
  双灾种组合有效区域总体：人口131518.6人；建筑88926.9 m²；道路129.908 km
  三组合合计：人口77136.6人；建筑75415.3 m²；道路66.580 km

统计口径：
1. 人口=GHS-POP 100m格网按组合分区求和（格网像元值即人数）。
2. 建筑=76个建筑要素与组合分区Intersect的实际相交面积（同一建筑可跨组合
   拆分）；组合13/11/17建筑轮廓数（质心唯一归属）分别为2/26/30个——轮廓数
   与实际相交面积是两个不同统计口径，本图仅采用实际相交面积。
3. 道路=道路要素与组合分区Intersect相交拆分长度。
4. 三个子图各自独立纵轴，不同量纲未合并到同一纵轴。
5. 组合面积（强度分母）：组合13=40.60 km²、11=42.61 km²、17=31.15 km²
   （1像元=0.01 km²，均来自同一矩阵表）。
"""
with open(os.path.join(r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图\02_统计数据整理",
                       "Fig12_典型组合承灾体暴露对比图_数据来源说明.txt"), "w", encoding="utf-8") as f:
    f.write(note)
print("数据来源说明已写入 02_统计数据整理")
