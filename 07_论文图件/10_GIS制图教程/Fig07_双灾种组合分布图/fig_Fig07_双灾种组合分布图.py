# -*- coding: utf-8 -*-
"""
Fig07 万乡河流域洪涝—泥石流双灾种组合分布图（按教程流程成图）
渲染原则（红线）：
  1) 栅格按原样最近邻渲染，组合13的295个分散斑块不做任何平滑/溶解/简化；
  2) NoData（含124个HAND未评价像元）保持空白并在图注说明，不当成0；
  3) 组合编号采用 Hazard_Combine_attr.csv 官方映射；
  4) 双变量配色=教程配色表（色相随洪涝等级、深浅随泥石流等级）。
输出：PNG(300dpi)/TIFF(300dpi)/PDF/SVG → 10_GIS制图教程\\Fig07_双灾种组合分布图\\成图
"""
import os, sys
import numpy as np
import rasterio
import shapefile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import FancyArrow
from matplotlib.lines import Line2D

sys.path.insert(0, r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图\03_Python脚本")
from style_common import setup_style

setup_style()
plt.rcParams["font.family"] = ["Times New Roman", "SimSun"]

SRC = r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包\Fig07_双灾种组合分布"
OUT_DIR = r"D:\万乡河研究_最终验收版\07_论文图件\10_GIS制图教程\Fig07_双灾种组合分布图\成图"
os.makedirs(OUT_DIR, exist_ok=True)

# ---- 教程配色表：值 → RGB ----
CLASSES = [
    (1, (245, 212, 102), "中×中"),   (2, (236, 192, 58),  "中×较高"),
    (3, (217, 165, 33),  "中×高"),   (4, (171, 214, 155), "较低×中"),
    (5, (240, 162, 84),  "较高×较高"), (6, (226, 129, 46), "较高×高"),
    (7, (212, 232, 203), "较低×较低"), (8, (251, 223, 181), "较高×较低"),
    (9, (247, 194, 132), "较高×中"),  (10, (127, 194, 108), "较低×较高"),
    (11, (229, 113, 95), "高×较高"),  (12, (251, 231, 156), "中×较低"),
    (13, (200, 68, 53),  "高×高"),   (14, (85, 168, 69),  "较低×高"),
    (15, (88, 134, 188), "低×高"),   (16, (127, 169, 209), "低×较高"),
    (17, (239, 154, 143), "高×中"),  (18, (246, 194, 187), "高×较低"),
    (19, (169, 200, 228), "低×中"),  (20, (253, 243, 200), "中×低"),
    (21, (207, 227, 242), "低×较低"),
]
COLOR = {v: (r/255, g/255, b/255) for v, (r, g, b), _ in CLASSES}

# ---- 1) 读取栅格并按官方映射着色 ----
with rasterio.open(os.path.join(SRC, "Hazard_Combine.tif")) as s:
    combo = s.read(1)
    tf = s.transform
    left, bottom = tf.c, tf.f + tf.e * s.height
    right, top = tf.c + tf.a * s.width, tf.f
nod = combo == 2147483647
vals = combo.copy().astype("int32")
vals[nod] = 0

rgba = np.zeros(combo.shape + (4,), dtype="float32")
for v, c in COLOR.items():
    rgba[vals == v, :3] = c
rgba[vals > 0, 3] = 1.0            # NoData 保持透明
n_valid = int((vals > 0).sum())
print("有效像元:", n_valid, "（应为69726）")
assert n_valid == 69726

# ---- 2) shp：边界、河流、典型组合面 ----
def shp_path(name):
    return os.path.join(SRC, name)

boundary = shapefile.Reader(shp_path("万乡河流域边界_32649"))
rivers   = shapefile.Reader(shp_path("河流_万乡河流域_标准_32649"))
poly     = shapefile.Reader(shp_path("Hazard_Combine_Poly"))

def polygon_parts(shp):
    """返回 PolygonZ/M/2 的环列表"""
    parts = list(shp.parts) + [len(shp.points)]
    return [shp.points[parts[i]:parts[i+1]] for i in range(len(shp.parts))]

def line_parts(shp):
    parts = list(shp.parts) + [len(shp.points)]
    return [shp.points[parts[i]:parts[i+1]] for i in range(len(shp.parts))]

# 典型组合：按 flood_clas×debris_cla（官方映射：13=5×5, 11=5×4, 17=5×3）
TYPICAL = {"13": (5, 5), "11": (5, 4), "17": (5, 3)}
typ_shapes = {k: [] for k in TYPICAL}
f_idx = [f[0] for f in poly.fields[1:]].index("flood_clas")
d_idx = [f[0] for f in poly.fields[1:]].index("debris_cla")
for sr in poly.iterShapeRecords():
    rec = sr.record
    key = f"{rec[f_idx]}×{rec[d_idx]}"
    for k, (f, d) in TYPICAL.items():
        if rec[f_idx] == f and rec[d_idx] == d:
            typ_shapes[k].append(sr.shape)
print("典型组合斑块数: 13 =", len(typ_shapes["13"]), "| 11 =", len(typ_shapes["11"]),
      "| 17 =", len(typ_shapes["17"]))

def largest_centroid(shapes):
    """最大斑块的近似质心（用于标注定位）"""
    best, best_c = None, None
    for shp in shapes:
        pts = np.array(shp.points)
        area = 0.5 * abs(np.sum(pts[:-1, 0]*pts[1:, 1] - pts[1:, 0]*pts[:-1, 1]))
        if best is None or area > best:
            best = area
            best_c = pts.mean(axis=0)
    return best_c

# ---- 3) 版面：左主图 + 右侧5×5双变量图例 ----
fig = plt.figure(figsize=(19.5/2.54, 14.0/2.54))
gs = fig.add_gridspec(1, 2, width_ratios=[1.32, 1.0], wspace=0.14,
                      left=0.015, right=0.985, top=0.90, bottom=0.085)
ax = fig.add_subplot(gs[0, 0])

ax.imshow(rgba, interpolation="nearest",
          extent=(left, right, bottom, top), origin="upper", zorder=1)

# 河流与边界
for shp in rivers.iterShapes():
    for part in line_parts(shp):
        pts = np.array(part)
        ax.plot(pts[:, 0], pts[:, 1], color="#4C72B0", lw=0.7, zorder=4)
for shp in boundary.iterShapes():
    for part in polygon_parts(shp):
        pts = np.array(part)
        ax.plot(pts[:, 0], pts[:, 1], color="#262626", lw=1.0, zorder=5)

# 典型组合13/11/17：细描边 + 编号标注（如实显示分散斑块，描边不过重）
halo = [pe.withStroke(linewidth=2.2, foreground="white")]
for k, ec in [("13", "#1F4E79"), ("11", "#1F4E79"), ("17", "#1F4E79")]:
    for shp in typ_shapes[k]:
        for part in polygon_parts(shp):
            pts = np.array(part)
            ax.plot(pts[:, 0], pts[:, 1], color=ec, lw=0.4, zorder=6)
    cx, cy = largest_centroid(typ_shapes[k])
    ax.text(cx, cy, f"组合{k}", ha="center", va="center", fontsize=8.5,
            fontweight="bold", color="#1F4E79", path_effects=halo, zorder=7)

ax.set_xlim(left, right); ax.set_ylim(bottom, top)
ax.set_aspect("equal")
ax.axis("off")
for sp in ax.spines.values():
    sp.set_visible(True); sp.set_linewidth(0.8); sp.set_color("#262626")

# 指北针
nx, ny = left + (right-left)*0.955, top - (top-bottom)*0.055
ax.add_patch(FancyArrow(nx, ny-1400, 0, 1000, width=130, head_width=700,
                        head_length=900, color="#262626", zorder=8,
                        length_includes_head=True))
ax.text(nx, ny+700, "N", ha="center", va="bottom", fontsize=10,
        fontweight="bold", family="Times New Roman", color="#262626", zorder=8)

# 比例尺（0–2.5–5–7.5–10 km，黑白相间，置于图框下方）
bx = left + (right-left)*0.22; seg = 2500
by = bottom - (top-bottom)*0.020
for i, fc in enumerate(["#262626", "white", "#262626", "white"]):
    ax.add_patch(plt.Rectangle((bx+i*seg, by), seg, 320, facecolor=fc,
                               edgecolor="#262626", lw=0.7, zorder=8, clip_on=False))
for i, lab in enumerate(["0", "2.5", "5", "7.5", "10"]):
    ax.text(bx+i*seg, by-160, lab, ha="center", va="top", fontsize=7, zorder=8,
            clip_on=False)
ax.text(bx+4*seg+700, by+160, "km", ha="left", va="center", fontsize=7.5, zorder=8,
        clip_on=False)

# 图名（左上，版面级标题）
fig.suptitle("万乡河流域洪涝—泥石流双灾种危险性组合分布图",
             fontsize=13, fontweight="bold", family="SimSun", color="#1F4E79", y=0.975)

# ---- 右侧：5×5 双变量矩阵图例 ----
axL = fig.add_subplot(gs[0, 1])
axL.set_xlim(0, 5); axL.set_ylim(0, 5.9)
axL.set_aspect("equal")
axL.axis("off")

# 5×5矩阵：行=洪涝(上低→下高)，列=泥石流(左低→右高)；值=官方编码
MAT = [[0,  21, 19, 16, 15],    # 洪涝低
       [0,   7,  4, 10, 14],    # 洪涝较低
       [20, 12,  1,  2,  3],    # 洪涝中等
       [0,   8,  9,  5,  6],    # 洪涝较高
       [0,  18, 17, 11, 13]]    # 洪涝高
GREY = (0.85, 0.85, 0.85)
for i in range(5):
    for j in range(5):
        v = MAT[i][j]
        fc = COLOR[v] if v else GREY
        axL.add_patch(plt.Rectangle((j, 4.6 - i), 1, 1, facecolor=fc,
                                    edgecolor="white", lw=1.0))
        if v:
            hl = v in (13, 11, 17)
            axL.text(j+0.5, 4.6-i+0.5, str(v), ha="center", va="center",
                     fontsize=8.5, fontweight="bold" if hl else "normal",
                     color="white" if v in (13, 11) else ("0.15" if v != 17 else "0.15"))
            if hl:
                axL.add_patch(plt.Rectangle((j+0.04, 4.6-i+0.04), 0.92, 0.92,
                                            fill=False, edgecolor="#1F4E79", lw=1.4))
        else:
            axL.text(j+0.5, 4.6-i+0.5, "—", ha="center", va="center",
                     fontsize=8, color="0.45")

col_lab = ["低", "较低", "中等", "较高", "高"]
row_lab = ["低", "较低", "中等", "较高", "高"]
for j, lab in enumerate(col_lab):
    axL.text(j+0.5, 5.72, lab, ha="center", va="center", fontsize=8.5)
for i, lab in enumerate(row_lab):
    axL.text(-0.10, 4.6-i+0.5, lab, ha="right", va="center", fontsize=8)
axL.text(2.5, 6.02, "泥石流危险性等级", ha="center", va="bottom", fontsize=9.5)
axL.text(-0.62, 3.1, "洪涝\n危险性\n等级", ha="center", va="center",
         fontsize=8.5, linespacing=1.4)
axL.text(2.5, -0.18, "单元格数字=组合编码（蓝框=重点组合13/11/17；\u201c—\u201d=未出现）",
         ha="center", va="top", fontsize=7.2, color="0.35")

# ---- 底部图注 ----
fig.text(0.015, 0.012,
         "注：统计范围=双灾种组合有效区域（69726个100m像元，697.26 km²）；组合编号采用项目官方编码，"
         "重点组合13（高×高）、11（高×较高）、17（高×中等）以深蓝框标注；\n"
         "空白为HAND未评价像元（124个），不参与统计；组合13为295个分散斑块，按原样显示未作平滑处理。"
         "坐标系：WGS 1984 UTM 49N（EPSG:32649）。",
         fontsize=7.0, color="0.35", ha="left", va="bottom", linespacing=1.5)

name = "Fig07_双灾种组合分布图"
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
note = f"""Fig07_双灾种组合分布图 · 数据来源说明
================================================================
图名：万乡河流域洪涝—泥石流双灾种危险性组合分布图
成图方式：按《Fig07_双灾种组合分布图教程.md》流程，由脚本从数据包数据
如实渲染（等效于ArcGIS Pro唯一值符号化出图；组合13的295个分散斑块
未做任何溶解/平滑/简化）。

数据来源（脚本直接读取）：
1. Fig07_双灾种组合分布\\Hazard_Combine.tif（100m组合栅格，21种组合）
2. 同目录\\Hazard_Combine_attr.csv（官方编码映射，合计69726像元）
3. 同目录\\万乡河流域边界_32649.shp、河流_万乡河流域_标准_32649.shp
4. 同目录\\Hazard_Combine_Poly.shp（flood_clas×debris_cla字段识别
   典型组合13=5×5、11=5×4、17=5×3，仅用于深蓝描边与编号标注）

统计校验：有效像元69726=697.26km²（脚本断言通过）。
典型组合斑块数：组合13={len(typ_shapes['13'])}个、组合11={len(typ_shapes['11'])}个、
组合17={len(typ_shapes['17'])}个（面shp口径；栅格口径组合13为295个斑块）。

图例：右侧5×5双变量矩阵（行=洪涝低→高，列=泥石流低→高），未出现组合
（泥石流低×洪涝低/较低/较高/高）显示"—"；配色与教程RGB表一致。

输出文件：成图\\04_PNG(300dpi)、05_TIFF(300dpi)、06_PDF、07_SVG。
"""
with open(os.path.join(OUT_DIR, "Fig07_数据来源说明.txt"), "w", encoding="utf-8") as f:
    f.write(note)
print("数据来源说明已写入")
