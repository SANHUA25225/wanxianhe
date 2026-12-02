# -*- coding: utf-8 -*-
"""
A2 万乡河流域危险性评价因子分级空间分布图
要求（制图数据清单）：13个入模因子cls_*.tif按洪涝f开头/泥石流d开头分列，
裁到流域掩膜范围；坡度/HAND/距河/岩性/植被/降雨等因子分级图阵列。
口径：
  1) 仅绘制入模的13个因子（洪涝6+泥石流7）；cls_f03_twi、cls_f05_elevation、
     cls_d03_channel_fraction为模型外因子，不入图，避免误读；
  2) 因子分级赋值统一为1—5（危险性由低到高），统一配色与Fig04/06五级一致；
  3) 降雨因子全流域同一分级（赋值3），如实显示并加注；
  4) 面板标题附AHP权重（任务书全精度值四舍五入）。
输出：成图\\04_PNG(300dpi) / 05_TIFF(300dpi) / 06_PDF / 07_SVG
"""
import os, sys
import numpy as np
import rasterio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图\03_Python脚本")
from style_common import setup_style, HAZARD5

setup_style()
plt.rcParams["font.family"] = ["Times New Roman", "SimSun"]

SRC = r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包\A2_评价因子空间分布"
OUT_DIR = r"D:\万乡河研究_最终验收版\07_论文图件\10_GIS制图教程\A2_评价因子空间分布\成图"
os.makedirs(OUT_DIR, exist_ok=True)
NAVY = "#1F4E79"

# 面板定义（按权重降序）：文件名 / 因子名 / AHP权重
FLOOD = [
    ("cls_f01_dist_river.tif",       "距河距离",   0.4157),
    ("cls_f02_drainage_density.tif", "河网密度",   0.1775),
    ("cls_f04_hand.tif",             "HAND",      0.1775),
    ("cls_f06_slope_flood.tif",      "坡度",       0.1047),
    ("cls_f07_landcover_flood.tif",  "土地覆盖",   0.0624),
    ("cls_f08_rainfall.tif",         "降雨",       0.0624),
]
DEBRIS = [
    ("cls_d04_slope_debris.tif",     "坡度",         0.2537),
    ("cls_d01_dist_channel.tif",     "距潜在沟道距离", 0.2150),
    ("cls_d06_lithology_debris.tif", "岩性",         0.1785),
    ("cls_d05_relief.tif",           "地形起伏度",   0.1325),
    ("cls_d02_dist_road.tif",        "距道路距离",   0.0966),
    ("cls_d07_landcover_debris.tif", "土地覆盖",     0.0706),
    ("cls_d08_rainfall.tif",         "降雨",         0.0531),
]

def read_factor(fname):
    with rasterio.open(os.path.join(SRC, fname)) as s:
        a = s.read(1).astype("int32")
        tf = s.transform
        left, bottom = tf.c, tf.f + tf.e * s.height
        right, top = tf.c + tf.a * s.width, tf.f
    rgba = np.zeros(a.shape + (4,), dtype="float32")
    for i, c in enumerate(HAZARD5):
        rgba[a == i + 1, :3] = matplotlib.colors.to_rgb(c)
    rgba[(a >= 1) & (a <= 5), 3] = 1.0
    rgba[a == 255, 3] = 0.0
    return rgba, (left, right, bottom, top), a

# 校验：全部栅格同网格（与100m模板一致）
ref = None
for f, _, _ in FLOOD + DEBRIS:
    with rasterio.open(os.path.join(SRC, f)) as s:
        b = tuple(round(v) for v in s.bounds)
    if ref is None:
        ref = b
    assert b == ref, f"{f} 网格范围不一致: {b}"
print("13个因子栅格网格一致:", ref)

EXTENT = (ref[0], ref[1], ref[2], ref[3])

# ---- 版面 ----
fig = plt.figure(figsize=(21/2.54, 29.7/2.54))
fig.suptitle("万乡河流域危险性评价因子分级空间分布图",
             fontsize=14, fontweight="bold", family="SimSun", color=NAVY, y=0.985)

gs = fig.add_gridspec(6, 1, left=0.05, right=0.98, top=0.93, bottom=0.075,
                      height_ratios=[0.045, 1, 1, 0.045, 1, 1], hspace=0.02)

def header(r, txt):
    axh = fig.add_subplot(gs[r]); axh.axis("off")
    axh.text(0.0, 0.55, txt, ha="left", va="center", fontsize=10,
             fontweight="bold", family="SimSun", color=NAVY)

def draw_row(r, items, ncols):
    gsr = gs[r].subgridspec(1, ncols, wspace=0.04)
    for j in range(ncols):
        axI = fig.add_subplot(gsr[0, j])
        axI.axis("off")
        for sp in axI.spines.values():
            sp.set_visible(True); sp.set_linewidth(0.6); sp.set_color("#262626")
        if j >= len(items):      # 泥石流7因子补空位
            if r == 5:
                axI.text(0.5, 0.52, "模型外因子未列入本图：\nTWI、高程、沟道流路占比\n"
                         "（见数据来源说明）", transform=axI.transAxes,
                         ha="center", va="center", fontsize=7.2, color="0.45",
                         linespacing=1.5)
            continue
        fname, name, w = items[j]
        rgba, ext, a = read_factor(fname)
        axI.imshow(rgba, interpolation="nearest", origin="upper", extent=ext,
                   aspect="equal", zorder=1)
        axI.set_title(f"{name}（{w:.4f}）", loc="left", fontsize=8.2,
                      family="SimSun", color="#262626", pad=2.5)
        valid = a[(a >= 1) & (a <= 5)]
        if valid.size and valid.min() == 3 and valid.max() == 3:  # 降雨：全流域同一分级
            axI.text(0.5, 0.08, "全流域同一分级（赋值3）", transform=axI.transAxes,
                     ha="center", va="center", fontsize=7.2, color="0.25",
                     bbox=dict(boxstyle="round,pad=0.25", fc="white",
                               ec="0.6", lw=0.5, alpha=0.9))

header(0, "（a）洪涝危险性评价指标（6项）")
draw_row(1, FLOOD[:3], 3)
draw_row(2, FLOOD[3:], 3)
header(3, "（b）泥石流危险性评价指标（7项）")
draw_row(4, DEBRIS[:4], 4)
draw_row(5, DEBRIS[4:], 4)

# ---- 底部统一图例 ----
axL = fig.add_axes([0.05, 0.012, 0.93, 0.05]); axL.axis("off")
axL.set_xlim(0, 1); axL.set_ylim(0, 1)
labels = ["1（低）", "2（较低）", "3（中）", "4（较高）", "5（高）"]
for i, c in enumerate(HAZARD5):
    x = 0.0 + i * 0.085
    axL.add_patch(plt.Rectangle((x, 0.62), 0.05, 0.34, facecolor=c,
                                edgecolor="0.4", lw=0.5))
    axL.text(x + 0.025, 0.42, labels[i], ha="center", va="center", fontsize=7.5)
axL.text(0.46, 0.72, "因子分级赋值（危险性由低到高）", ha="left", va="center",
         fontsize=8, family="SimSun")

name = "A2_评价因子空间分布图"
outs = []
for sub, ext, kw in [("04_PNG", ".png", {"dpi": 300}),
                     ("05_TIFF", ".tiff", {"dpi": 300}),
                     ("06_PDF", ".pdf", {}),
                     ("07_SVG", ".svg", {})]:
    d = os.path.join(OUT_DIR, sub); os.makedirs(d, exist_ok=True)
    p = os.path.join(d, name + ext)
    fig.savefig(p, **kw)
    outs.append(p)
print("已导出:\n  " + "\n  ".join(outs))

# ---- 数据来源说明 ----
note = """A2_评价因子空间分布图 · 数据来源说明
================================================================
图名：万乡河流域危险性评价因子分级空间分布图

数据来源（脚本直接读取）：
A2_评价因子空间分布\\cls_*.tif（100m分级栅格，EPSG:32649，
NoData=255，裁至流域掩膜范围；13个因子栅格网格一致性经脚本断言通过）

入图因子（13个，按AHP权重降序排列，权重标注于面板标题）：
（a）洪涝6项：距河距离0.4157、河网密度0.1775、HAND 0.1775、坡度0.1047、
     土地覆盖0.0624、降雨0.0624
（b）泥石流7项：坡度0.2537、距潜在沟道距离0.2150、岩性0.1785、
     地形起伏度0.1325、距道路距离0.0966、土地覆盖0.0706、降雨0.0531

不入图因子（模型外，避免误读）：
cls_f03_twi（TWI）、cls_f05_elevation（高程，已定稿不作为洪涝主因子，
与HAND相关性高ρ=0.813）、cls_d03_channel_fraction（沟道流路占比，
泥石流体系采用距潜在沟道距离）。

统计口径：
1. 因子分级赋值统一为1—5，赋值越高危险性越大；统一五级配色与Fig04/06
   危险性分区一致。
2. 各因子具体分级方案与阈值见"洪涝/泥石流AHP最终权重表.xlsx"（含分级方案）。
3. 降雨因子全流域为同一分级（赋值3），面板如实显示并加注——这不是数据缺失。
4. 空白=流域外NoData；HAND面板中另含124个HAND未评价像元（NoData）。
5. 权重为AHP计算结果，两套体系CR均<0.1（见A1图）。

输出：成图\\04_PNG(300dpi)、05_TIFF(300dpi)、06_PDF、07_SVG。
"""
with open(os.path.join(OUT_DIR, "A2_数据来源说明.txt"), "w", encoding="utf-8") as f:
    f.write(note)
print("数据来源说明已写入")
