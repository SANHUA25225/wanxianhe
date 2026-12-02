# -*- coding: utf-8 -*-
"""
Fig09 万乡河流域典型组合空间分布与局部放大图（按制图数据清单要求成图）
要求：组合13/11/17位置+局部放大窗；DEM晕渲底图+河流道路；
      ★组合13质心偏西≠连续中西部河谷分布，按面片实际散布绘制（零平滑/溶解）。
布局：左侧主图（21组合淡化+DEM晕渲），右侧三个局部放大窗（组合13/11/17），
      左下为图例。
输出：成图\\04_PNG(300dpi) / 05_TIFF(300dpi) / 06_PDF / 07_SVG
"""
import os, sys
import numpy as np
import rasterio
from rasterio.windows import Window
import shapefile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import FancyArrow, Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import LightSource

sys.path.insert(0, r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图\03_Python脚本")
from style_common import setup_style

setup_style()
plt.rcParams["font.family"] = ["Times New Roman", "SimSun"]

SRC = r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包\Fig09_典型组合分布与放大"
OUT_DIR = r"D:\万乡河研究_最终验收版\07_论文图件\10_GIS制图教程\Fig09_典型组合分布与放大\成图"
os.makedirs(OUT_DIR, exist_ok=True)

# ---- 教程配色表（与Fig07一致）：值 → RGB ----
CLASSES = [
    (1, (245, 212, 102)), (2, (236, 192, 58)),  (3, (217, 165, 33)),
    (4, (171, 214, 155)), (5, (240, 162, 84)),  (6, (226, 129, 46)),
    (7, (212, 232, 203)), (8, (251, 223, 181)), (9, (247, 194, 132)),
    (10, (127, 194, 108)), (11, (229, 113, 95)), (12, (251, 231, 156)),
    (13, (200, 68, 53)),  (14, (85, 168, 69)),  (15, (88, 134, 188)),
    (16, (127, 169, 209)), (17, (239, 154, 143)), (18, (246, 194, 187)),
    (19, (169, 200, 228)), (20, (253, 243, 200)), (21, (207, 227, 242)),
]
COLOR = {v: (r/255, g/255, b/255) for v, (r, g, b) in CLASSES}
NAVY = "#1F4E79"
TYPICAL = {"13": (5, 5), "11": (5, 4), "17": (5, 3)}   # flood_clas×debris_cla

def blend(c, w):
    """向白色混合w比例（去饱和）"""
    return tuple(x*(1-w) + w for x in c)

# ---- 1) 组合栅格 ----
with rasterio.open(os.path.join(SRC, "Hazard_Combine.tif")) as s:
    combo = s.read(1)
    tf = s.transform
    H, W = s.height, s.width
    left, bottom = tf.c, tf.f + tf.e * H
    right, top = tf.c + tf.a * W, tf.f
nod = combo == 2147483647
vals = combo.astype("int32"); vals[nod] = 0
assert (vals > 0).sum() == 69726, "有效像元应=69726"

def combo_rgba(weight=0.0, sat_map=None):
    """生成RGBA：weight=向白混合比例；sat_map={value:weight}单值覆盖"""
    rgba = np.ones(combo.shape + (4,), dtype="float32")
    for v, c in COLOR.items():
        w = sat_map.get(v, weight) if sat_map else weight
        rgba[vals == v, :3] = blend(c, w)
    rgba[vals > 0, 3] = 1.0
    rgba[nod, 3] = 0.0
    return rgba

# ---- 2) DEM裁剪至流域bbox并计算晕渲 ----
with rasterio.open(os.path.join(SRC, "working_dem_utm49n.tif")) as s:
    col0 = max(0, int((left - s.bounds.left) / 30) - 2)
    col1 = min(s.width, int((right - s.bounds.left) / 30) + 3)
    row0 = max(0, int((s.bounds.top - top) / 30) - 2)
    row1 = min(s.height, int((s.bounds.top - bottom) / 30) + 3)
    win = Window(col0, row0, col1-col0, row1-row0)
    dem = s.read(1, window=win).astype("float64")
    dem_tf = s.window_transform(win)
dem[dem < -100] = np.nan
ls = LightSource(azdeg=315, altdeg=45)
hs = ls.hillshade(dem, vert_exag=1.2, dx=30, dy=30)
hs_left, hs_bottom = dem_tf.c, dem_tf.f + dem_tf.e * dem.shape[0]
hs_right, hs_top = dem_tf.c + dem_tf.a * dem.shape[1], dem_tf.f
print("DEM裁剪:", dem.shape, "| 晕渲范围", round(hs_left), round(hs_bottom),
      round(hs_right), round(hs_top))

# ---- 3) shp ----
boundary = shapefile.Reader(  # Fig09文件夹未含边界shp，从同数据包Fig07读取同一份
    r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包\Fig07_双灾种组合分布\万乡河流域边界_32649")
rivers   = shapefile.Reader(os.path.join(SRC, "河流_万乡河流域_标准_32649"))
roads    = shapefile.Reader(os.path.join(SRC, "道路_万乡河流域_标准_32649"))
poly     = shapefile.Reader(os.path.join(SRC, "Hazard_Combine_Poly"))

def polygon_parts(shp):
    parts = list(shp.parts) + [len(shp.points)]
    return [shp.points[parts[i]:parts[i+1]] for i in range(len(shp.parts))]

def line_parts(shp):
    parts = list(shp.parts) + [len(shp.points)]
    return [shp.points[parts[i]:parts[i+1]] for i in range(len(shp.parts))]

# 流域边界外接多边形（用于晕渲掩膜）
bnd_pts = np.array(max((np.array(s.points) for s in boundary.iterShapes()),
                       key=lambda p: len(p)))
from matplotlib.path import Path as MplPath
bnd_path = MplPath(bnd_pts)
gx, gy = np.meshgrid(np.linspace(hs_left, hs_right, hs.shape[1]),
                     np.linspace(hs_top, hs_bottom, hs.shape[0]))
inside = bnd_path.contains_points(np.column_stack([gx.ravel(), gy.ravel()])).reshape(hs.shape)
hs_masked = np.where(inside, hs, np.nan)

# 典型组合面（按官方映射 13=5×5、11=5×4、17=5×3）
f_idx = [f[0] for f in poly.fields[1:]].index("flood_clas")
d_idx = [f[0] for f in poly.fields[1:]].index("debris_cla")
typ_shapes = {k: [] for k in TYPICAL}
for sr in poly.iterShapeRecords():
    rec = sr.record
    for k, (f, d) in TYPICAL.items():
        if rec[f_idx] == f and rec[d_idx] == d:
            typ_shapes[k].append(sr.shape)
print("典型组合斑块数: 13 =", len(typ_shapes["13"]), "| 11 =",
      len(typ_shapes["11"]), "| 17 =", len(typ_shapes["17"]))

def patch_stats(shapes):
    """最大斑块的质心(cx, cy)与外接框"""
    best = None
    for shp in shapes:
        pts = np.array(shp.points)
        area = 0.5 * abs(np.sum(pts[:-1,0]*pts[1:,1] - pts[1:,0]*pts[:-1,1]))
        if best is None or area > best[0]:
            c = pts.mean(axis=0)
            best = (area, float(c[0]), float(c[1]),
                    pts[:,0].min(), pts[:,0].max(), pts[:,1].min(), pts[:,1].max())
    return best

stat = {k: patch_stats(v) for k, v in typ_shapes.items()}

# 放大窗：以最大斑块为中心，6.0×3.6 km，钳制在流域bbox内
WW, WH = 6000.0, 3600.0
wins = {}
for k in TYPICAL:
    cx, cy = stat[k][1], stat[k][2]
    x0 = max(left, min(right-WW, cx-WW/2)); y0 = max(bottom, min(top-WH, cy-WH/2))
    wins[k] = (x0, x0+WW, y0, y0+WH)
    print(f"组合{k} 放大窗: x {x0:.0f}-{x0+WW:.0f}, y {y0:.0f}-{y0+WH:.0f}")# ---- 4) 版面 ----
fig = plt.figure(figsize=(19.5/2.54, 16.0/2.54))
fig.suptitle("万乡河流域典型危险性组合空间分布与局部放大图",
             fontsize=13, fontweight="bold", family="SimSun", color=NAVY, y=0.995)

ax = fig.add_axes([0.02, 0.235, 0.60, 0.70])
ax.imshow(hs_masked, cmap="gray", vmin=0.25, vmax=1.05, zorder=0,
          extent=(hs_left, hs_right, hs_bottom, hs_top), origin="upper")
ax.imshow(combo_rgba(weight=0.40), interpolation="nearest", zorder=1,
          extent=(left, right, bottom, top), origin="upper")

halo = [pe.withStroke(linewidth=2.4, foreground="white")]
for shp in rivers.iterShapes():
    for part in line_parts(shp):
        pts = np.array(part)
        ax.plot(pts[:,0], pts[:,1], color="#4C72B0", lw=0.7, zorder=3)
for shp in roads.iterShapes():
    for part in line_parts(shp):
        pts = np.array(part)
        ax.plot(pts[:,0], pts[:,1], color="#6E6E6E", lw=0.5, linestyle=(0,(3,1.6)), zorder=3)
for shp in boundary.iterShapes():
    for part in polygon_parts(shp):
        pts = np.array(part)
        ax.plot(pts[:,0], pts[:,1], color="#262626", lw=1.0, zorder=4)

# 放大窗框（深蓝虚线）+ 典型组合标注
pos_lab = {"13": (0.66, 0.80), "11": (0.66, 0.44), "17": (0.66, 0.10)}  # 预留，实际标注在图内
for k, (x0, x1, y0, y1) in wins.items():
    ax.add_patch(Rectangle((x0, y0), WW, WH, fill=False, edgecolor=NAVY,
                           lw=1.0, linestyle=(0,(4,2)), zorder=6))
    cx, cy = stat[k][1], stat[k][2]
    ax.text(cx, cy, f"组合{k}", ha="center", va="center", fontsize=9,
            fontweight="bold", color=NAVY, path_effects=halo, zorder=7)

ax.set_xlim(left, right); ax.set_ylim(bottom, top)
ax.set_aspect("equal"); ax.axis("off")
for sp in ax.spines.values():
    sp.set_visible(True); sp.set_linewidth(0.8); sp.set_color("#262626")

# 指北针
nx, ny = left + (right-left)*0.955, top - (top-bottom)*0.05
ax.add_patch(FancyArrow(nx, ny-1400, 0, 1000, width=130, head_width=700,
                        head_length=900, color="#262626", zorder=8,
                        length_includes_head=True))
ax.text(nx, ny+700, "N", ha="center", va="bottom", fontsize=10,
        fontweight="bold", family="Times New Roman", color="#262626", zorder=8)

# 比例尺（图框下方）
bx = left + (right-left)*0.20; seg = 2500
by = bottom - (top-bottom)*0.018
for i, fc in enumerate(["#262626", "white", "#262626", "white"]):
    ax.add_patch(Rectangle((bx+i*seg, by), seg, 320, facecolor=fc,
                           edgecolor="#262626", lw=0.7, zorder=8, clip_on=False))
for i, lab in enumerate(["0", "2.5", "5", "7.5", "10"]):
    ax.text(bx+i*seg, by-160, lab, ha="center", va="top", fontsize=7, zorder=8,
            clip_on=False)
ax.text(bx+4*seg+700, by+160, "km", ha="left", va="center", fontsize=7.5,
        zorder=8, clip_on=False)

# ---- 5) 三个局部放大窗 ----
def draw_inset(axI, key, title):
    x0, x1, y0, y1 = wins[key]
    # DEM晕渲子窗
    c0 = int((x0 - hs_left) / 30); c1 = int((x1 - hs_left) / 30) + 1
    r0 = int((hs_top - y1) / 30);  r1 = int((hs_top - y0) / 30) + 1
    sub = hs[r0:r1, c0:c1].copy()
    gx_, gy_ = np.meshgrid(np.linspace(x0, x1, sub.shape[1]),
                           np.linspace(y1, y0, sub.shape[0]))
    ins = bnd_path.contains_points(np.column_stack([gx_.ravel(), gy_.ravel()])).reshape(sub.shape)
    sub = np.where(ins, sub, np.nan)
    axI.imshow(sub, cmap="gray", vmin=0.25, vmax=1.05, zorder=0,
               extent=(x0, x1, y0, y1), origin="upper")
    # 组合层：目标组合原色，其余典型组合轻度去饱和，其他组合强去饱和
    sat = {v: 0.72 for v in COLOR}
    for k2 in TYPICAL:
        if k2 != key:
            sat[int(k2)] = 0.30
    sat[int(key)] = 0.0
    axI.imshow(combo_rgba(0.0, sat), interpolation="nearest", zorder=1,
               extent=(left, right, bottom, top), origin="upper")
    for shp in rivers.iterShapes():
        for part in line_parts(shp):
            pts = np.array(part)
            axI.plot(pts[:,0], pts[:,1], color="#4C72B0", lw=0.8, zorder=3)
    for shp in roads.iterShapes():
        for part in line_parts(shp):
            pts = np.array(part)
            axI.plot(pts[:,0], pts[:,1], color="#6E6E6E", lw=0.55,
                     linestyle=(0,(3,1.6)), zorder=3)
    for shp in boundary.iterShapes():
        for part in polygon_parts(shp):
            pts = np.array(part)
            axI.plot(pts[:,0], pts[:,1], color="#262626", lw=0.9, zorder=4)
    # 目标组合斑块描边（窗内数量有限，可逐斑描边）
    n_draw = 0
    for shp in typ_shapes[key]:
        p = np.array(shp.points)
        if p[:,0].max() < x0 or p[:,0].min() > x1 or p[:,1].max() < y0 or p[:,1].min() > y1:
            continue
        for part in polygon_parts(shp):
            pts = np.array(part)
            axI.plot(pts[:,0], pts[:,1], color=NAVY, lw=0.7, zorder=5)
            n_draw += 1
    axI.set_xlim(x0, x1); axI.set_ylim(y0, y1)
    axI.set_aspect("equal"); axI.axis("off")
    for sp in axI.spines.values():
        sp.set_visible(True); sp.set_linewidth(0.8); sp.set_color(NAVY)
    axI.set_title(title, loc="left", fontsize=8.8, family="SimSun", color=NAVY, pad=3)

axA = fig.add_axes([0.655, 0.650, 0.325, 0.235])
axB = fig.add_axes([0.655, 0.350, 0.325, 0.235])
axC = fig.add_axes([0.655, 0.050, 0.325, 0.235])
draw_inset(axA, "13", "（a）组合13（洪涝高×泥石流高）放大")
draw_inset(axB, "11", "（b）组合11（洪涝高×泥石流较高）放大")
draw_inset(axC, "17", "（c）组合17（洪涝高×泥石流中等）放大")

# ---- 6) 图例（主图下方） ----
axL = fig.add_axes([0.02, 0.02, 0.60, 0.155]); axL.axis("off")
axL.set_xlim(0, 1); axL.set_ylim(0, 1)
items = [
    ("patch", COLOR[13], NAVY, "组合13（洪涝高×泥石流高）"),
    ("patch", COLOR[11], NAVY, "组合11（洪涝高×泥石流较高）"),
    ("patch", COLOR[17], NAVY, "组合17（洪涝高×泥石流中等）"),
]
y0 = 0.86
for i, (t, c, ec, lab) in enumerate(items):
    yy = y0 - i*0.235
    axL.add_patch(Rectangle((0.01, yy-0.055), 0.045, 0.10, facecolor=c,
                            edgecolor=NAVY, lw=0.7))
    axL.text(0.065, yy, lab, ha="left", va="center", fontsize=7.8)
line_items = [
    ("#4C72B0", "-",  "河流"),
    ("#6E6E6E", (0,(3,1.6)), "道路"),
    ("#262626", "-",  "流域边界"),
]
for i, (c, ls, lab) in enumerate(line_items):
    yy = y0 - i*0.235
    axL.add_line(Line2D([0.42, 0.475], [yy, yy], color=c, lw=1.2, linestyle=ls))
    axL.text(0.49, yy, lab, ha="left", va="center", fontsize=7.8)
axL.add_patch(Rectangle((0.615, y0-0.065), 0.05, 0.115, facecolor="0.55",
                        edgecolor="0.2", lw=0.5))
axL.text(0.675, y0, "DEM晕渲底图\n（30m，组合色淡化显示）", ha="left", va="center",
         fontsize=7.4, linespacing=1.4)

# ---- 底注 ----
fig.text(0.02, 0.002,
         "注：主图以21种实际组合淡化显示为背景（配色同图7），深蓝虚线框为局部放大窗位置；"
         "组合编号采用项目官方编码；组合13为295个分散斑块，\n"
         "按面片实际散布绘制，未作平滑或合并处理；放大窗内深蓝描边为该组合斑块，其余组合淡化。"
         "坐标系：WGS 1984 UTM 49N（EPSG:32649）。",
         fontsize=7.0, color="0.35", ha="left", va="bottom", linespacing=1.5)

name = "Fig09_典型组合分布与放大图"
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
note = f"""Fig09_典型组合分布与放大图 · 数据来源说明
================================================================
图名：万乡河流域典型危险性组合空间分布与局部放大图

数据来源（脚本直接读取，位于Fig09_典型组合分布与放大\\）：
1. Hazard_Combine.tif（100m组合栅格，21种组合，有效69726像元，脚本断言通过）
2. working_dem_utm49n.tif（30m DEM，裁剪至流域bbox后计算山体阴影：
   LightSource方位角315°、太阳高度角45°、垂直夸张1.2）
3. Hazard_Combine_Poly.shp（flood_clas×debris_cla识别典型组合：
   13=5×5、11=5×4、17=5×3）
4. 万乡河流域边界_32649.shp、河流_万乡河流域_标准_32649.shp、
   道路_万乡河流域_标准_32649.shp

典型组合斑块数（面shp口径）：组合13={len(typ_shapes['13'])}个（栅格口径295个
分散斑块）、组合11={len(typ_shapes['11'])}个、组合17={len(typ_shapes['17'])}个。
★组合13质心偏西≠连续中西部河谷分布，主图与放大窗均按面片实际散布绘制，
未作平滑、溶解或合并。

放大窗：以各组合最大斑块质心为中心，6.0×3.6 km窗口（钳制于流域范围），
窗内目标组合原色+深蓝描边，其余21种组合淡化（其余典型组合轻度去饱和）。

配色：21种组合配色与图7一致（色相随洪涝等级、深浅随泥石流等级）。

输出：成图\\04_PNG(300dpi)、05_TIFF(300dpi)、06_PDF、07_SVG。
"""
with open(os.path.join(OUT_DIR, "Fig09_数据来源说明.txt"), "w", encoding="utf-8") as f:
    f.write(note)
print("数据来源说明已写入")
