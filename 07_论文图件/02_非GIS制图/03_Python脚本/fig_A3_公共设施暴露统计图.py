# -*- coding: utf-8 -*-
"""
A3 公共设施及居民点空间要素统计图
数据来源（脚本直接读取逐点CSV，保证可追溯）：
  A3_公共设施暴露统计\\Bridge_Combine_SJ_formatted.csv      （DLG桥梁，8座）
  A3_公共设施暴露统计\\School_Combine_SJ_formatted.csv      （OSM学校要素，8个=7所）
  A3_公共设施暴露统计\\Settlement_Combine_SJ_formatted.csv  （DLG居民点，5处）
口径要点：
  1) 学校为OSM"空间要素"口径（全州二中含主校区与高中部2个要素），不得表述为8所独立学校；
  2) OSM另有26处居民点记录仅有计数、无逐点清单，独立标注来源，不得与DLG 5处相加。
输出：PNG(450dpi)/SVG/TIFF(300dpi)/PDF
"""
import csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style_common import setup_style, save_all, despine, DOUBLE_COL, C_BLUE, C_ORANGE, C_GREEN, C_GREY
import matplotlib.pyplot as plt

setup_style()
SRC = r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包\A3_公共设施暴露统计"
TYPICAL = {"13", "11", "17"}

def count_combo(fname):
    """统计各要素落入典型组合13/11/17及其他组合的数量"""
    n13 = n11 = n17 = other = 0
    with open(os.path.join(SRC, fname), encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            code = row["组合分区编码"].strip()
            if code == "13":   n13 += 1
            elif code == "11": n11 += 1
            elif code == "17": n17 += 1
            else:              other += 1
    return n13, n11, n17, other

bridge = count_combo("Bridge_Combine_SJ_formatted.csv")
school = count_combo("School_Combine_SJ_formatted.csv")
settle = count_combo("Settlement_Combine_SJ_formatted.csv")
for name, c, total in [("桥梁", bridge, 8), ("学校", school, 8), ("居民点", settle, 5)]:
    assert sum(c) == total, f"{name}计数不符: {c}"
print("桥梁(13/11/17/其他):", bridge, " 学校:", school, " 居民点:", settle)

fig, axes = plt.subplots(1, 2, figsize=(DOUBLE_COL, 3.0))

# ---- (a) 各类空间要素数量 ----
ax = axes[0]
cats   = ["桥梁\n(DLG)", "学校空间要素\n(OSM)", "居民点\n(DLG主表)", "居民点记录\n(OSM)"]
vals   = [8, 8, 5, 26]
colors = [C_BLUE, C_GREEN, C_ORANGE, C_GREY]
hatch  = ["", "", "", "///"]
bars = ax.bar(cats, vals, color=colors, width=0.56, edgecolor="white",
              linewidth=0.5, zorder=3)
for b, h in zip(bars, hatch):
    b.set_hatch(h)
    b.set_edgecolor("white")
labels_txt = ["8座", "8个\n(=7所)", "5处", "26处\n(独立数据源)"]
for b, t in zip(bars, labels_txt):
    ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.5, t,
            ha="center", va="bottom", fontsize=7.8)
ax.set_ylim(0, 30)
ax.set_ylabel("数量")
ax.set_title("（a）各类空间要素数量", loc="left")
despine(ax)
ax.grid(axis="y", linestyle=":", linewidth=0.5, color="0.8", zorder=0)
ax.set_axisbelow(True)
ax.tick_params(axis="x", length=0, labelsize=7.8)

# ---- (b) 典型组合归属（堆叠横向条形） ----
ax = axes[1]
rows  = ["桥梁\n(8座)", "学校空间要素\n(8个)", "DLG居民点\n(5处)"]
data  = [bridge, school, settle]
seg_labels = ["组合13", "组合11", "组合17", "其他组合"]
seg_colors = ["#C44E52", "#4C72B0", "#55A868", "#BFBFBF"]
left = [0, 0, 0]
for i in range(4):
    seg = [d[i] for d in data]
    ax.barh(rows, seg, left=left, color=seg_colors[i], height=0.52,
            edgecolor="white", linewidth=0.5, label=seg_labels[i], zorder=3)
    for y, (v, l) in enumerate(zip(seg, left)):
        if v > 0:
            ax.text(l + v / 2, y, str(v), ha="center", va="center",
                    fontsize=7.8, color="white" if i < 3 else "0.2")
    left = [l + v for l, v in zip(left, seg)]
ax.set_xlim(0, 8.6)
ax.set_xticks(range(0, 9, 2))
ax.set_xlabel("空间要素数量")
ax.set_title("（b）典型组合归属统计", loc="left")
ax.invert_yaxis()
despine(ax)
ax.grid(axis="x", linestyle=":", linewidth=0.5, color="0.8", zorder=0)
ax.set_axisbelow(True)
ax.tick_params(axis="y", length=0, labelsize=7.8)
ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.16),
          frameon=False, handlelength=1.2, columnspacing=1.0)

fig.tight_layout(w_pad=2.0)
save_all(fig, "A3_公共设施暴露统计图")

# ---- 数据来源说明 ----
note = """A3_公共设施暴露统计图 · 数据来源说明
================================================================
图名：万乡河流域公共设施及居民点空间要素统计图

数据来源（脚本直接读取逐点CSV并计数）：
1. Bridge_Combine_SJ_formatted.csv   → DLG桥梁8座
2. School_Combine_SJ_formatted.csv   → OSM学校空间要素8个
3. Settlement_Combine_SJ_formatted.csv → DLG主表居民点5处
4. OSM居民点26处：仅计数、无逐点清单（来源：项目验收记录与制图数据清单），
   图(a)中以斜线填充+灰色独立展示。

统计口径与表述要求：
1. 学校为OSM"空间要素"口径：全州二中含主校区与高中部2个要素，
   8个空间要素对应7所独立学校，图注/正文不得表述为"8所学校"。
2. OSM居民点26处为独立数据源、未纳入DLG主表统计，
   严禁与DLG 5处相加宣称为31处独立居民点。
3. 组合归属：点要素落入组合分区计数（Join_Count均=1，无边界遗漏）。
   典型组合归属核验值——桥梁：组合13×1、11×2、17×1、其他×4；
   学校：13×2、11×4、17×1、其他×1；DLG居民点：13×2、11×1、17×1、其他×1。
4. 图(a)展示空间要素数量，图(b)展示典型组合(13/11/17)归属分布。
"""
with open(os.path.join(r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图\02_统计数据整理",
                       "A3_公共设施暴露统计图_数据来源说明.txt"), "w", encoding="utf-8") as f:
    f.write(note)
print("数据来源说明已写入 02_统计数据整理")
