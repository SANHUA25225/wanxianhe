# -*- coding: utf-8 -*-
"""
Fig10 万乡河流域典型危险性组合地形指标对比图
数据来源（脚本直接读取栅格逐像元提取，经用户2026-11-23批准）：
  Fig10_典型组合地形指标对比\\Hazard_Combine.tif（100m组合分区）
  Fig10_典型组合地形指标对比\\HAND.tif（100m，与组合栅格同网格直接掩膜）
  Fig10_典型组合地形指标对比\\slope.tif（30m，组合掩膜最近邻重投影至30m后提取）
  Fig10_典型组合地形指标对比\\working_dem_utm49n.tif（30m，同上）
对账基准：典型组合地形指标实测汇总.csv（均值/范围）
外围300m环带：仅有均值汇总（8.6/1.9/3.1°），无逐像元数据，
  故(d)面板采用均值柱状图并明确注明，不伪装成箱线图。
输出：PNG(450dpi)/SVG/TIFF(300dpi)/PDF
"""
import csv, os, sys
import numpy as np
import rasterio
from rasterio.warp import reproject, Resampling
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style_common import setup_style, save_all, despine, DOUBLE_COL, COMBO_COLORS
import matplotlib.pyplot as plt

setup_style()
SRC = r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包\Fig10_典型组合地形指标对比"
COMBOS = ["13", "11", "17"]

def read(path):
    with rasterio.open(path) as s:
        return s.read(1).astype("float64"), s.profile, s.transform, s.crs, s.nodata

combo, _, tf_c, crs_c, nd_c = read(os.path.join(SRC, "Hazard_Combine.tif"))
hand,  _, tf_h, _,   nd_h = read(os.path.join(SRC, "HAND.tif"))
slope, _, tf_s, crs_s, _  = read(os.path.join(SRC, "slope.tif"))
dem,   _, tf_d, _,   _    = read(os.path.join(SRC, "working_dem_utm49n.tif"))

combo[combo == nd_c] = np.nan          # 2147483647 = NoData/流域外
hand[hand == nd_h] = np.nan            # -9999

# 30m组合掩膜（最近邻重投影，保持分区边界不插值）
def combo_at_30m(dst_shape, dst_tf):
    dst = np.full(dst_shape, np.nan)
    reproject(combo, dst, src_transform=tf_c, src_crs=crs_c,
              dst_transform=dst_tf, dst_crs=crs_s,
              resampling=Resampling.nearest, dst_nodata=np.nan)
    return dst

m_s = combo_at_30m(slope.shape, tf_s)
m_d = combo_at_30m(dem.shape, tf_d)

# ---- 逐像元提取（30m: 高程/坡度；100m: HAND） ----
val = {}
for c in COMBOS:
    cc = combo == float(c)
    val.setdefault("HAND", {})[c] = hand[cc]
    val.setdefault("坡度", {})[c] = slope[(m_s == float(c)) & (slope != -9999)]
    val.setdefault("高程", {})[c] = dem[m_d == float(c)]

# ---- 与已发表均值/范围对账（典型组合地形指标实测汇总.csv） ----
PUB = {"13": (514.8, 17.5, 32.3), "11": (269.0, 5.3, 10.7), "17": (226.6, 3.9, 8.7)}
print("对账（提取均值 vs 汇总表均值）:")
for c in COMBOS:
    e, s_, h = val["高程"][c], val["坡度"][c], val["HAND"][c]
    print(f"  组合{c}: n_30m={e.size}  高程 {e.mean():.1f}/{PUB[c][0]}  "
          f"坡度 {s_.mean():.1f}/{PUB[c][1]}  HAND {h.mean():.1f}/{PUB[c][2]}")

# ---- 绘图 2×2 ----
fig, axes = plt.subplots(2, 2, figsize=(DOUBLE_COL, 11.0 * DOUBLE_COL / 17.0))
panels = [("（a）高程（m）", "高程", "{:.0f}"),
          ("（b）HAND（m）", "HAND", "{:.0f}"),
          ("（c）坡度（°）", "坡度", "{:.1f}")]
for ax, (title, key, _) in zip([axes[0, 0], axes[0, 1], axes[1, 0]], panels):
    data = [val[key][c] for c in COMBOS]
    bp = ax.boxplot(data, widths=0.5, patch_artist=True, showfliers=False,
                    medianprops=dict(color="black", linewidth=1.1),
                    boxprops=dict(linewidth=0.7),
                    whiskerprops=dict(linewidth=0.7),
                    capprops=dict(linewidth=0.7),
                    flierprops=dict(markersize=2))
    for patch, c in zip(bp["boxes"], COMBOS):
        patch.set_facecolor(COMBO_COLORS[c]); patch.set_alpha(0.55)
        patch.set_edgecolor("0.3")
    nlab = [f"组合{c}\n(n={val[key][c].size:,})" for c in COMBOS]
    ax.set_xticklabels(nlab, fontsize=8)
    ax.set_title(title, loc="left")
    ax.grid(axis="y", linestyle=":", linewidth=0.5, color="0.8", zorder=0)
    ax.set_axisbelow(True)
    despine(ax)
    ax.tick_params(axis="x", length=0)

# (d) 外围300m环带坡度均值柱状（仅有均值汇总，无逐像元分布）
ax = axes[1, 1]
ring = [8.6, 1.9, 3.1]
bars = ax.bar([f"组合{c}" for c in COMBOS], ring,
              color=[COMBO_COLORS[c] for c in COMBOS],
              width=0.5, edgecolor="white", linewidth=0.5, zorder=3)
for b, v in zip(bars, ring):
    ax.text(b.get_x() + b.get_width() / 2, v + 0.15, f"{v:.1f}°",
            ha="center", va="bottom", fontsize=8)
ax.set_ylim(0, 10.5)
ax.set_ylabel("外围300 m环带坡度均值（°）")
ax.set_title("（d）外围300 m环带坡度均值", loc="left")
ax.text(0.5, 0.92, "（环带仅有均值汇总数据，无逐像元分布）",
        transform=ax.transAxes, ha="center", fontsize=7.2, color="0.35")
despine(ax)
ax.grid(axis="y", linestyle=":", linewidth=0.5, color="0.8", zorder=0)
ax.set_axisbelow(True)
ax.tick_params(axis="x", length=0)

fig.tight_layout(h_pad=1.8, w_pad=2.0)
save_all(fig, "Fig10_典型组合地形指标对比图")

# ---- 数据来源说明（含对账结果） ----
lines = []
for c in COMBOS:
    e, s_, h = val["高程"][c], val["坡度"][c], val["HAND"][c]
    lines.append(f"  组合{c}: n_30m={e.size}  高程均值 {e.mean():.2f} m "
                 f"(汇总表 {PUB[c][0]})  坡度均值 {s_.mean():.2f}° (汇总表 {PUB[c][1]}°)  "
                 f"HAND均值 {h.mean():.2f} m (汇总表 {PUB[c][2]})")
note = """Fig10_典型组合地形指标对比图 · 数据来源说明
================================================================
图名：万乡河流域典型危险性组合地形指标对比图

数据来源与提取方法（逐像元提取，经用户批准，属数据提取非新GIS分析）：
1. 组合分区：Fig10\\Hazard_Combine.tif（100m，EPSG:32649，NoData=2147483647）
2. 高程/坡度：30m栅格（working_dem_utm49n.tif / slope.tif），将组合分区
   最近邻重投影至30m网格后逐像元提取（最近邻保持分区边界，不做插值）
3. HAND：Fig10\\HAND.tif（100m，与组合分区同网格，直接掩膜提取）
4. 提取范围=组合13/11/17分区全部有效像元

提取结果与《典型组合地形指标实测汇总.csv》均值对账：
""" + "\n".join(lines) + """

图件内容：
(a)高程箱线图 (b)HAND箱线图 (c)坡度箱线图——箱体=四分位距，横线=中位数，
须=1.5倍四分位距，离群点未显示，n=提取像元数；(d)外围300m环带坡度均值
柱状图（环带数据仅有均值汇总8.6/1.9/3.1°与陡坡占比17.9/0.0/0.0%，
无逐像元分布，故不制作环带箱线图；组合11/17近河道陡坡占比原表为
"-"=未统计，未当作0使用）。

统计口径：
1. 坡度/HAND统计基于30m DEM与HAND栅格；汇总表注明其坡度/HAND基于30m
   DEM与30m HAND统计，HAND栅格包内版本为100m重采样版，均值差异见上表。
2. 外围300m环带定义：组合分区边界向外缓冲300m所成环带（组合区外、
   缓冲区内），原统计为汇总口径，本图沿用其均值。
"""
with open(os.path.join(r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图\02_统计数据整理",
                       "Fig10_典型组合地形指标对比图_数据来源说明.txt"), "w", encoding="utf-8") as f:
    f.write(note)
print("数据来源说明已写入 02_统计数据整理")
