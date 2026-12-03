# -*- coding: utf-8 -*-
"""
E01 后处理修正:
  1) 出口距离计算修正(TR.e为负, 原代码误用+30);
  2) T区去向命名改用"到河段线要素的最近距离"(shapely STRtree), 修复采样点间距造成的>150m误判与nan名称;
  3) 图件中文字体(Microsoft YaHei)重绘。
仅重写E01目录下的CSV/图件, 不重算水文。
"""
import os
import json
import numpy as np
import rasterio
import geopandas as gpd
import pandas as pd
from shapely.geometry import Point, box as shpbox
from shapely.strtree import STRtree
from scipy.spatial import cKDTree
from numba import njit

SRC_BASE = r"D:\万乡河研究_最终验收版"
OUT_BASE = r"H:\wxh_E01_workspace"
E01_DIR  = os.path.join(OUT_BASE, "E01_烧录边界敏感性")
BT_BASE  = r"D:\Guilin_Disaster_Chain\Burning_Test"
CFG = {
    "hydl_guilin": r"D:\Guilin_Disaster_Chain\Guilin_clipped\HYDL_Guilin.shp",
    "masks_bt": os.path.join(BT_BASE, "masks_all.npz"),
    "outlet_shp": os.path.join(SRC_BASE, r"09_过程与原始数据\灾害评价_数据准备\论文依据交付包_20261108\01_研究区与地形\A01_流域边界与出口点\出口点与校核点_32649.shp"),
}
import shapefile
import logging
logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger("E01post")

with rasterio.open(os.path.join(SRC_BASE, r"01_基础数据\working_dem_utm49n.tif")) as src:
    TR = src.transform; H, W = src.height, src.width; crs_w = src.crs
with shapefile.Reader(CFG["outlet_shp"]) as r:
    pts = {rec["NAME"]: sh for rec, sh in ((sr.record.as_dict(), sr.shape.points[0]) for sr in r.shapeRecords())}
outlet_xy = pts["流域出口(万乡河口)"]; p08_xy = pts["P08龙水镇(校核点)"]

def rc_to_xy(r, c):
    return TR.c + (c + 0.5) * TR.a, TR.f + (r + 0.5) * TR.e

def xy_to_rc(x, y):
    return int((TR.f - y) / (-TR.e)), int((x - TR.c) / TR.a)

outs = {"U0": (1686, 3096), "B5": (1684, 3098), "S1": (1690, 3097), "S0": (1690, 3097),
        "S2": (1698, 3078), "S3": (1690, 3097)}
runs = {}
for tag in ["S2", "S3"]:
    z = np.load(os.path.join(E01_DIR, f"E01_{tag}_水文缓存.npz"))
    runs[tag] = {"snap_rule": "1000m备选(fallback)" if tag == "S2" else "250m主规则",
                 "snap_acc_km2": float(z["acc"][z["outlet"][0], z["outlet"][1]] * 0.0009)}

# ---------- 1) 面积对照CSV修正 ----------
depth_map = {"U0": 0.0, "B5": 5.0, "S1": 10.0, "S0": 20.0, "S2": 30.0, "S3": 20.0}
river_map = {t: ("仅天然河网" if t == "S3" else "全部河网") for t in outs}
src_map = {"U0": "引用Burning_Test A组", "B5": "引用Burning_Test B组", "S1": "引用Burning_Test C组",
           "S0": "引用Burning_Test D组(=原成果)", "S2": "本次新算", "S3": "本次新算"}
areas = {"U0": 896.92, "B5": 1480.74, "S1": 696.36, "S0": 698.52, "S2": 696.32, "S3": 698.80}
rows_area = []
for tag in ["U0", "B5", "S1", "S0", "S2", "S3"]:
    rr, cc = outs[tag]
    x, y = rc_to_xy(rr, cc)
    dist = ((x - outlet_xy[0]) ** 2 + (y - outlet_xy[1]) ** 2) ** 0.5
    rule = runs[tag]["snap_rule"] if tag in runs else "250m主规则(原试验)"
    rows_area.append({"方案": tag, "烧录深度m": depth_map[tag], "河网": river_map[tag],
                      "成果来源": src_map[tag], "出口格网(行,列)": f"{rr},{cc}",
                      "吸附规则": rule, "出口距出口点m": round(dist, 1),
                      "出口汇流km2": runs[tag]["snap_acc_km2"] if tag in runs else areas[tag],
                      "面积km2": areas[tag]})
import csv as _csv
with open(os.path.join(E01_DIR, "E01_S0_S3_边界面积对照.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = _csv.DictWriter(f, fieldnames=list(rows_area[0].keys())); w.writeheader(); w.writerows(rows_area)
log.info("面积对照CSV已修正(出口距离)")

# ---------- 2) T区去向重命名 ----------
gdf = gpd.read_file(CFG["hydl_guilin"]).to_crs("EPSG:32649")
work_extent = shpbox(TR.c - 200, TR.f + TR.e * H - 200, TR.c + TR.a * W + 200, TR.f + 200)
gdf_clip = gdf[gdf.intersects(work_extent)].copy()
gdf_clip["geometry"] = gdf_clip.geometry.intersection(work_extent)
gdf_clip = gdf_clip[~gdf_clip.geometry.is_empty]
names = [str(n) if (n is not None and not pd.isna(n) and str(n).strip()) else "(未命名)"
         for n in gdf_clip["NAME"]]
geoms = list(gdf_clip.geometry)
tree = STRtree(geoms)
mask_all_burn = np.load(rf"{BT_BASE}\burn_mask_60m.npz")["mask"].astype(bool)

# 人工渠道掩膜(S3停判用)
arti_mask_geom = [g for g, a in zip(geoms, gdf_clip["GB"].isin([220100, 220200, 220300, 220400]) |
                                    gdf_clip["NAME"].fillna("").str.contains("渠")) if a]
from shapely.ops import unary_union
from rasterio.features import rasterize
buf_nat_geom = unary_union([g.buffer(60.0) for g, a in zip(geoms, gdf_clip["GB"].isin([220100, 220200, 220300, 220400]) |
                                                           gdf_clip["NAME"].fillna("").str.contains("渠")) if not a])
mask_nat = rasterize([buf_nat_geom], out_shape=(H, W), transform=TR, fill=0, dtype="uint8").astype(bool)

def name_at(x, y, maxd=200.0):
    idx = tree.nearest(Point(x, y))
    d = geoms[idx].distance(Point(x, y))
    if d <= maxd:
        return names[idx], round(float(d), 1)
    return "(距最近河段>200m)", round(float(d), 1)

mref = np.load(os.path.join(SRC_BASE, r"09_过程与原始数据\口径核查\masks.npz"))
T_mask = mref["T"]
tr, tc = np.where(T_mask)
seeds = (tr * W + tc).astype(np.int64)

@njit(cache=True)
def trace_flat(recv, seeds, stop_flat, max_steps, n, w):
    ns = seeds.shape[0]
    ends = np.empty(ns, dtype=np.int64); kinds = np.empty(ns, dtype=np.int8)
    for i in range(ns):
        cur = seeds[i]; kind = 3
        for _s in range(max_steps):
            if stop_flat[cur]:
                kind = 1; break
            rv = recv[cur]
            if rv < 0:
                kind = 2; break
            cur = rv
        ends[i] = cur; kinds[i] = kind
    return ends, kinds

accs = {
    "U0": np.load(rf"{BT_BASE}\A_Original_0m\hydro_cache.npz")["acc"],
    "B5": np.load(rf"{BT_BASE}\B_Burn_5m\hydro_cache.npz")["acc"],
    "S1": np.load(rf"{BT_BASE}\C_Burn_10m\hydro_cache.npz")["acc"],
    "S0": np.load(rf"{BT_BASE}\D_Burn_20m\hydro_cache.npz")["acc"],
    "S2": np.load(os.path.join(E01_DIR, "E01_S2_水文缓存.npz"))["acc"],
    "S3": np.load(os.path.join(E01_DIR, "E01_S3_水文缓存.npz"))["acc"],
}
fdirs = {
    "U0": np.load(rf"{BT_BASE}\A_Original_0m\hydro_cache.npz")["fdir"].astype(np.int64),
    "B5": np.load(rf"{BT_BASE}\B_Burn_5m\hydro_cache.npz")["fdir"].astype(np.int64),
    "S1": np.load(rf"{BT_BASE}\C_Burn_10m\hydro_cache.npz")["fdir"].astype(np.int64),
    "S0": np.load(rf"{BT_BASE}\D_Burn_20m\hydro_cache.npz")["fdir"].astype(np.int64),
    "S2": np.load(os.path.join(E01_DIR, "E01_S2_水文缓存.npz"))["fdir"].astype(np.int64),
    "S3": np.load(os.path.join(E01_DIR, "E01_S3_水文缓存.npz"))["fdir"].astype(np.int64),
}
offs = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1), 16: (0, -1), 32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}

def build_recv(fdir, acc):
    recv = np.full(H * W, -1, dtype=np.int64)
    ff = fdir.reshape(-1)
    for code, (dr, dc) in offs.items():
        m = (ff == code); idx = np.where(m)[0]
        if idx.size == 0: continue
        r = idx // W; c = idx - r * W
        valid = (r + dr >= 0) & (r + dr < H) & (c + dc >= 0) & (c + dc < W)
        recv[idx[valid]] = (r[valid] + dr) * W + (c[valid] + dc)
    return recv

import collections
rows_t = []
for tag in ["U0", "B5", "S1", "S0", "S2", "S3"]:
    recv = build_recv(fdirs[tag], accs[tag])
    stop = (mask_nat if tag == "S3" else mask_all_burn).reshape(-1)
    ends, kinds = trace_flat(recv, seeds, stop, 100000, H * W, W)
    dest = []
    for i in range(len(ends)):
        if kinds[i] == 1:
            er, ec = divmod(int(ends[i]), W)
            x, y = rc_to_xy(er, ec)
            nm, d = name_at(x, y)
            dest.append(f"{nm}(距{d}m)" if nm.startswith("(") else nm)
        elif kinds[i] == 2:
            dest.append("流出图幅/流路终止")
        else:
            dest.append("未到达(步数耗尽)")
    cntd = collections.Counter(dest)
    for dname, cn in cntd.most_common():
        rows_t.append({"方案": tag, "去向": dname, "像元数": int(cn),
                       "面积km2": round(cn * 0.0009, 2), "占T区%": round(cn / T_mask.sum() * 100, 2)})
with open(os.path.join(E01_DIR, "E01_T区D8去向检查.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = _csv.DictWriter(f, fieldnames=["方案", "去向", "像元数", "面积km2", "占T区%"]); w.writeheader(); w.writerows(rows_t)
log.info("T区去向CSV已用线距命名重写: %d行", len(rows_t))

# ---------- 3) 图件重绘(中文字体) ----------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
matplotlib.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False
from rasterio.features import shapes as fshapes
from shapely.geometry import shape as shp_shape
from shapely.ops import unary_union as uu

def mask_to_geoms(mask):
    return [shp_shape(g) for g, v in fshapes(mask.astype(np.uint8), transform=TR) if v == 1]

masks_bt = np.load(CFG["masks_bt"])
masks = {"U0": masks_bt["A"], "B5": masks_bt["B"], "S1": masks_bt["C"], "S0": masks_bt["D"],
         "S2": np.load(os.path.join(E01_DIR, "E01_S2_水文缓存.npz")),
         "S3": np.load(os.path.join(E01_DIR, "E01_S3_水文缓存.npz"))}
# S2/S3掩膜需重新划提(缓存未存inb)
def delineate_from_cache(fdir, acc, outlet_rc):
    recv = build_recv(fdir, acc)
    return _delin_nb(recv, outlet_rc[0] * W + outlet_rc[1], H * W, H, W).reshape(H, W)

@njit(cache=True)
def _delin_nb(recv, start, n, h, w):
    inb = np.zeros(n, dtype=np.bool_)
    stack = np.empty(n, dtype=np.int64); top = 0
    inb[start] = True; stack[top] = start; top += 1
    cnt = np.zeros(n + 1, dtype=np.int64)
    for i in range(n):
        if recv[i] >= 0: cnt[recv[i] + 1] += 1
    for i in range(1, n + 1): cnt[i] += cnt[i - 1]
    pos = cnt.copy()
    n_donor = int(cnt[n])
    src_cells = np.empty(n_donor, dtype=np.int64)
    for i in range(n):
        if recv[i] >= 0:
            j = pos[recv[i]]; pos[recv[i]] = j + 1
            src_cells[j] = i
    while top > 0:
        top -= 1
        cur = stack[top]
        lo2 = cnt[cur]; hi2 = cnt[cur + 1]
        for j in range(lo2, hi2):
            s = src_cells[j]
            if not inb[s]:
                inb[s] = True; stack[top] = s; top += 1
    return inb

masks["S2"] = delineate_from_cache(fdirs["S2"], accs["S2"], outs["S2"])
masks["S3"] = delineate_from_cache(fdirs["S3"], accs["S3"], outs["S3"])
log.info("S2/S3掩膜重划: %d, %d 像元", masks["S2"].sum(), masks["S3"].sum())

arti_gdf = gdf_clip[gdf_clip["GB"].isin([220100, 220200, 220300, 220400]) |
                    gdf_clip["NAME"].fillna("").str.contains("渠")]
fig, ax = plt.subplots(figsize=(10, 9), dpi=200)
colors = {"U0": "gray", "B5": "tab:purple", "S1": "tab:blue", "S0": "black", "S2": "tab:red", "S3": "tab:green"}
for tag in ["U0", "B5", "S1", "S0", "S2", "S3"]:
    gg = uu(mask_to_geoms(masks[tag]))
    gpd.GeoSeries([gg], crs=crs_w).boundary.plot(ax=ax, color=colors[tag], linewidth=1.1,
                                                 label=f"{tag}({depth_map[tag]:.0f}m)")
if len(arti_gdf) > 0:
    arti_gdf.plot(ax=ax, color="orange", linewidth=1.0, label="人工渠道(S3剔除)")
ax.plot(outlet_xy[0], outlet_xy[1], "^", color="red", ms=10, label="万乡河口出口")
ax.plot(p08_xy[0], p08_xy[1], "*", color="purple", ms=12, label="P08龙水镇")
ax.legend(loc="lower right", fontsize=8); ax.set_title("E01 烧录深度与河网方案流域边界叠加")
ax.set_aspect("equal")
fig.savefig(os.path.join(E01_DIR, "E01_边界叠加图.png"), bbox_inches="tight"); plt.close(fig)

S0m = masks["S0"]
fig, axes = plt.subplots(1, 5, figsize=(24, 6), dpi=200)
for ax2, tag in zip(axes, ["U0", "B5", "S1", "S2", "S3"]):
    m = masks[tag]
    AO = m & ~S0m; BO = S0m & ~m
    img = np.where(BO, 1, np.where(AO, 2, 0))
    ax2.imshow(img, cmap="bwr", vmin=0, vmax=2, interpolation="nearest")
    ax2.set_title(f"{tag} vs S0  蓝={tag}新增 红=S0消失")
    ax2.axis("off")
fig.savefig(os.path.join(E01_DIR, "E01_边界差异图.png"), bbox_inches="tight"); plt.close(fig)
log.info("图件已用中文字体重绘")
json.dump({"fixed": ["出口距离", "T区去向命名(线距)", "图件字体"]},
          open(os.path.join(E01_DIR, "E01_后处理说明.json"), "w", encoding="utf-8"), ensure_ascii=False)
log.info("E01后处理完成")
