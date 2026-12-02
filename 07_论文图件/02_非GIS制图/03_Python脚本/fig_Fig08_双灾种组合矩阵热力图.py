# -*- coding: utf-8 -*-
"""
Fig08 万乡河流域洪涝—泥石流危险性组合矩阵热力图
数据来源（脚本直接读取，双重对账）：
  1) Fig08\\Hazard_Combine_attr.csv（官方组合编码映射 Value/Flood_Haza/Debris_Haz/Count）
  2) Fig08\\Combine_Exposure_Matrix_formatted.csv（矩阵表，交叉核对）
组合编号以官方映射为准（非按矩阵行列推算）。
统计单位：像元数（1像元=0.01 km²）；未出现组合显示为0。
输出：PNG(450dpi)/SVG/TIFF(300dpi)/PDF
"""
import csv, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style_common import setup_style, save_all, SINGLE_COL
import matplotlib.pyplot as plt

setup_style()
SRC = r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包\Fig08_组合矩阵热力图"

# ---- 1) 官方编码映射 ----
M = np.zeros((5, 5), dtype=int)          # 行=洪涝1..5，列=泥石流1..5
CODE = np.zeros((5, 5), dtype=int)       # 对应组合编码
with open(os.path.join(SRC, "Hazard_Combine_attr.csv"), encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["Value"].strip() == "合计":
            assert int(row["Count"]) == 69726, "attr合计校验失败"
            continue
        code = int(row["Value"]); fh = int(row["Flood_Haza"]); dh = int(row["Debris_Haz"])
        cnt = int(row["Count"])
        M[fh - 1, dh - 1] += cnt
        CODE[fh - 1, dh - 1] = code
assert M.sum() == 69726, "attr矩阵合计不等于69726"

# ---- 2) 矩阵表交叉核对 ----
with open(os.path.join(SRC, "Combine_Exposure_Matrix_formatted.csv"), encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        code = row["组合编码"].strip()
        if not code.isdigit():          # 跳过"合计"及尾部口径说明等非数据行
            continue
        code = int(code)
        lvmap = {"低危险": 1, "较低危险": 2, "中等危险": 3, "较高危险": 4, "高危险": 5}
        fh = lvmap[row["洪涝等级"].strip()]
        dh = lvmap[row["泥石流等级"].strip()]
        assert M[fh - 1, dh - 1] == int(row["像元数"]) and CODE[fh - 1, dh - 1] == code, \
            f"两来源不一致: 组合{code}"
print("两来源21种组合全部对账一致；矩阵合计 =", M.sum())

# ---- 重点组合校验 ----
assert CODE[4, 4] == 13 and M[4, 4] == 4060, "组合13(高×高)应为4060像元"
assert CODE[4, 3] == 11 and M[4, 3] == 4261, "组合11(高×较高)应为4261像元"
assert CODE[4, 2] == 17 and M[4, 2] == 3115, "组合17(高×中等)应为3115像元"

# ---- 绘图 ----
levels = ["低危险", "较低危险", "中等危险", "较高危险", "高危险"]
fig, ax = plt.subplots(figsize=(SINGLE_COL, 7.2 * SINGLE_COL / 8.5))

cmap = plt.get_cmap("YlOrRd").copy()
cmap.set_bad("#EFEFEF")
Mm = np.where(M == 0, np.nan, M)
im = ax.imshow(Mm, cmap=cmap, vmin=0, vmax=M.max())

for i in range(5):
    for j in range(5):
        v, c = M[i, j], CODE[i, j]
        if v == 0:
            ax.text(j, i, "0", ha="center", va="center", fontsize=8, color="0.55")
        else:
            dark = v > M.max() * 0.55
            ax.text(j, i - 0.16, str(v), ha="center", va="center",
                    fontsize=8.5, fontweight="bold",
                    color="white" if dark else "0.15")
            ax.text(j, i + 0.24, f"组合{c}", ha="center", va="center",
                    fontsize=6.5, color="white" if dark else "0.35")

# 重点组合加框（13高×高、11高×较高、17高×中）
for (r_, c_) in [(4, 4), (4, 3), (4, 2)]:
    ax.add_patch(plt.Rectangle((c_ - 0.5, r_ - 0.5), 1, 1, fill=False,
                               edgecolor="#1F4E79", linewidth=1.6, zorder=5))

ax.set_xticks(range(5))
ax.set_xticklabels(levels, fontsize=8, rotation=30, ha="right")
ax.set_yticks(range(5)); ax.set_yticklabels(levels, fontsize=8)
ax.set_xlabel("泥石流危险性等级")
ax.set_ylabel("洪涝危险性等级")
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)

cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
cb.set_label("像元数", fontsize=8.5)
cb.ax.tick_params(labelsize=7.5)
cb.outline.set_linewidth(0.6)

fig.text(0.01, -0.055,
         "注：统计单位为像元数（1像元=0.01 km²），共21种实际出现组合，未出现组合记0；"
         "蓝框标注典型组合13（高×高）、11（高×较高）、17（高×中等）。",
         fontsize=7, color="0.35", ha="left")

fig.tight_layout()
save_all(fig, "Fig08_双灾种组合矩阵热力图")

note = """Fig08_双灾种组合矩阵热力图 · 数据来源说明
================================================================
图名：万乡河流域洪涝—泥石流危险性组合矩阵热力图

数据来源（脚本双重读取对账）：
1. Fig08_组合矩阵热力图\\Hazard_Combine_attr.csv
   （官方组合编码映射：Value, Flood_Haza, Debris_Haz, Count；合计69726像元）
2. Fig08_组合矩阵热力图\\Combine_Exposure_Matrix_formatted.csv
   （矩阵表，21种组合逐行与来源1对账，全部一致）

统计口径：
1. 纵轴=洪涝危险性等级（低→高），横轴=泥石流危险性等级（低→高）。
2. 统计单位=像元数（1像元=0.01 km²），合计69726像元=697.26km²
   （洪涝有效评价面积；124个HAND未评价像元不参与）。
3. 5×5=25种理论组合中21种实际出现；未出现组合（泥石流低危险×洪涝
   低/较低/较高/高）显示为0。
4. 组合编号采用官方映射（Hazard_Combine_attr.csv），非按行列推算：
   1(中,中)4837 2(中,较高)6144 3(中,高)5712 4(较低,中)3911 5(较高,较高)3211
   6(较高,高)3485 7(较低,较低)972 8(较高,较低)2142 9(较高,中)2856
   10(较低,较高)7050 11(高,较高)4261 12(中,较低)3804 13(高,高)4060
   14(较低,高)7813 15(低,高)2728 16(低,较高)2059 17(高,中)3115
   18(高,较低)1136 19(低,中)424 20(中,低)3 21(低,较低)3
5. 重点组合：13(洪涝高×泥石流高)4060像元=40.60km²；11(高×较高)4261像元
   =42.61km²；17(高×中等)3115像元=31.15km²（图中蓝框标注）。
6. 泥石流低危险全流域仅3像元（组合20，落于洪涝中等），故首列大面积为0。
"""
with open(os.path.join(r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图\02_统计数据整理",
                       "Fig08_双灾种组合矩阵热力图_数据来源说明.txt"), "w", encoding="utf-8") as f:
    f.write(note)
print("数据来源说明已写入 02_统计数据整理")
