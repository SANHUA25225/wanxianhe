# -*- coding: utf-8 -*-
"""
A1 洪涝与泥石流危险性评价指标AHP权重对比图
数据来源：
  1) A1_AHP权重对比\\洪涝AHP最终权重表.xlsx（4位小数）
  2) A1_AHP权重对比\\泥石流AHP最终权重表.xlsx（4位小数）
  本图采用任务书核定的全精度权重值（与上述xlsx四舍五入后一致，权重合计=1）。
输出：PNG(450dpi)/SVG/TIFF(300dpi)/PDF → 02_非GIS制图\\04~07_图件目录
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style_common import setup_style, save_all, despine, DOUBLE_COL, C_BLUE, C_GREEN
import matplotlib.pyplot as plt

setup_style()

# ---- 洪涝评价体系（6因子，降序） ----
flood = [
    ("距河距离", 0.4156583718),
    ("河网密度", 0.1774533614),
    ("HAND",     0.1774533614),
    ("坡度",     0.1047084256),
    ("土地覆盖", 0.0623632399),
    ("降雨",     0.0623632399),
]
# ---- 泥石流评价体系（7因子，降序） ----
debris = [
    ("坡度",         0.2536662391),
    ("距潜在沟道距离", 0.2149944282),
    ("岩性",         0.1785483496),
    ("地形起伏度",   0.1324732357),
    ("距道路距离",   0.0965936329),
    ("土地覆盖",     0.0705980634),
    ("降雨",         0.0531260512),
]

fig, axes = plt.subplots(1, 2, figsize=(DOUBLE_COL, 3.1))

for ax, data, color, title, note in [
    (axes[0], flood,  C_BLUE,
     "（a）洪涝危险性评价指标",
     "$\\lambda_{\\max}$=6.0695, CI=0.0139, CR=0.0112<0.1"),
    (axes[1], debris, C_GREEN,
     "（b）泥石流危险性评价指标",
     "$\\lambda_{\\max}$=7.1148, CI=0.0191, CR=0.0145<0.1"),
]:
    names = [d[0] for d in data][::-1]
    vals  = [d[1] for d in data][::-1]
    bars = ax.barh(names, vals, color=color, edgecolor="white", linewidth=0.5, height=0.62)
    for b, v in zip(bars, vals):
        ax.text(v + 0.008, b.get_y() + b.get_height() / 2, f"{v:.4f}",
                va="center", ha="left", fontsize=8)
    ax.set_xlim(0, max(vals) * 1.22)
    ax.set_xlabel("AHP权重")
    ax.set_title(title, loc="left")
    # 一致性检验结果置于面板下方，避免与标题重叠
    ax.text(0.5, -0.24, note, transform=ax.transAxes,
            ha="center", va="top", fontsize=7.2, color="0.35")
    despine(ax)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", linestyle=":", linewidth=0.5, color="0.8", zorder=0)
    ax.set_axisbelow(True)

fig.tight_layout(w_pad=2.2)
save_all(fig, "A1_AHP权重对比图")

# ---- 数据来源说明 ----
note = """A1_AHP权重对比图 · 数据来源说明
================================================================
图名：洪涝与泥石流危险性评价指标AHP权重对比图

数据来源：
1. D:\\万乡河研究_最终验收版\\07_论文图件\\图件数据包\\A1_AHP权重对比\\洪涝AHP最终权重表.xlsx
2. 同目录\\泥石流AHP最终权重表.xlsx
3. 同目录\\AHP最终权重表_阶段4输入_20261108.xlsx（阶段4加权叠加输入版，三者一致）
说明：xlsx中权重为4位小数；图中数值采用任务书核定的全精度权重
（四舍五入后与xlsx一致），两套权重合计均=1。

图形内容：
(a) 洪涝评价体系6因子权重横向条形图（降序），图内右上注明一致性检验结果
    λmax=6.0695148051, CI=0.0139029610, CR=0.0112120653<0.1（RI=1.24, n=6）
(b) 泥石流评价体系7因子权重横向条形图（降序），一致性检验
    λmax=7.1147943772, CI=0.0191323962, CR=0.0144942396<0.1（RI=1.32, n=7）

统计口径：权重为AHP层次分析法计算结果，CR均<0.1，判断矩阵通过一致性检验；
两套评价体系相互独立，未混合。
"""
with open(os.path.join(r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图\02_统计数据整理",
                       "A1_AHP权重对比图_数据来源说明.txt"), "w", encoding="utf-8") as f:
    f.write(note)
print("数据来源说明已写入 02_统计数据整理")
