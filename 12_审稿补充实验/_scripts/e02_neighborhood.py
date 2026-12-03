# -*- coding: utf-8 -*-
"""
E02 历史灾害危险性指数邻域提取
================================
目标: 从最终洪涝危险性指数Hf、泥石流危险性指数Hd及五级分区中, 提取历史灾害位置
     周边多尺度窗口统计值, 作为模型空间对照的技术性证据。

事件与位置(历史灾害GPKG, 3条记录仅2个独立位置):
  LOC-1 龙水站: WX-01(2017洪涝) 与 WX-04(2019洪涝) 同一坐标, B级精度±0.1~1km
      窗口: 3×3 / 5×5 / 11×11 / 21×21 (100m像元)
  LOC-2 井门前: WX-05(2019泥石流), B级精度约±0.5km(村级)
      窗口: 11×11 / 21×21

统计内容: Hf/Hd均值/最大/最小、五级分级频数与比例、有效像元数、NoData比例、
         组合栅格(Hazard_Combine)取值构成。
坐标扰动: 以点位为圆心的同心圆邻域(覆盖±扰动范围的全部像元)
         龙水站半径: 100/250/500/1000 m; 井门前半径: 250/500 m。

重要边界(执行原则):
  - 邻域命中情况仅作为空间对照证据, 不得解释为模型预测准确率;
  - 不计算AUC/ROC, 不做精度评价;
  - 不修改任何原始栅格与GPKG。
输出: E02_历史灾害邻域统计.csv/.xlsx, E02_坐标扰动统计.csv,
     历史灾害点与危险性分区叠加图, 邻域窗口图层(GPKG), E02_运行汇总.json
"""
import os
import sys
import csv
import json
import time
import logging
import collections

import numpy as np
import rasterio
import geopandas as gpd
import pandas as pd
from rasterio.features import shapes as fshapes
from shapely.geometry import Point

SRC_BASE = r"D:\万乡河研究_最终验收版"
OUT_BASE = r"H:\wxh_E01_workspace"
E02_DIR  = os.path.join(OUT_BASE, "E02_历史灾害邻域")
LOG_DIR  = os.path.join(OUT_BASE, "_logs")
os.makedirs(E02_DIR, exist_ok=True); os.makedirs(LOG_DIR, exist_ok=True)

CFG = {
    "hf": os.path.join(SRC_BASE, r"02_危险性评价\Flood_Hazard_Index.tif"),
    "hd": os.path.join(SRC_BASE, r"02_危险性评价\Debris_Hazard_Index.tif"),
    "hf_cls": os.path.join(SRC_BASE, r"02_危险性评价\Flood_Hazard_Class_Jenks5.tif"),
    "hd_cls": os.path.join(SRC_BASE, r"02_危险性评价\Debris_Hazard_Class_Jenks5.tif"),
    "combine": os.path.join(SRC_BASE, r"03_组合危险性\Hazard_Combine.tif"),
    "gpkg": os.path.join(SRC_BASE, r"09_过程与原始数据\历史灾害数据库\Wanxiang_Historical_Disaster_Points.gpkg"),
    "windows_loc1": [3, 5, 11, 21],
    "windows_loc2": [11, 21],
    "radii_loc1": [100, 250, 500, 1000],
    "radii_loc2": [250, 500],
}

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s",
                    handlers=[logging.FileHandler(os.path.join(LOG_DIR, "e02_run.log"), mode="w", encoding="utf-8"),
                              logging.StreamHandler(sys.stdout)])
log = logging.getLogger("E02")
t_start = time.time()

# ---------- 读栅格 ----------
data = {}
meta = {}
for key in ["hf", "hd", "hf_cls", "hd_cls", "combine"]:
    with rasterio.open(CFG[key]) as s:
        data[key] = s.read(1)
        meta[key] = {"crs": str(s.crs), "transform": list(s.transform)[:6],
                     "shape": (s.height, s.width), "nodata": s.nodata, "dtype": str(s.dtypes[0])}
        log.info("%s: %s %s nodata=%s", key, s.crs, (s.width, s.height), s.nodata)
TR = rasterio.open(CFG["hf"]).transform
H, W = data["hf"].shape
assert data["hd"].shape == data["hf_cls"].shape == data["hd_cls"].shape == data["combine"].shape == (H, W)

def rc_to_xy(r, c):
    return TR.c + (c + 0.5) * TR.a, TR.f + (r + 0.5) * TR.e

def xy_to_rc(x, y):
    return int((TR.f - y) / (-TR.e)), int((x - TR.c) / TR.a)

# ---------- 读历史灾害点 ----------
gdf = gpd.read_file(CFG["gpkg"])
log.info("GPKG要素: %d, CRS=%s", len(gdf), gdf.crs)
gdf_utm = gdf.to_crs("EPSG:32649")
ev = {}
for _, rrow in gdf_utm.iterrows():
    ev[rrow["event_id"]] = {"geom": rrow.geometry, "location": rrow["location"],
                            "accuracy": rrow["coordinate_accuracy"], "type": rrow["disaster_type"]}
# 两个独立位置
loc1_ids = ["WX-01", "WX-04"]
loc2_ids = ["WX-05"]
assert all(np.allclose(np.array(ev[i]["geom"].coords[0]), np.array(ev[loc1_ids[0]]["geom"].coords[0])) for i in loc1_ids), \
    "WX-01与WX-04坐标应一致"
loc1_xy = np.array(ev["WX-01"]["geom"].coords[0])
loc2_xy = np.array(ev["WX-05"]["geom"].coords[0])
loc1_rc = xy_to_rc(*loc1_xy); loc2_rc = xy_to_rc(*loc2_xy)
log.info("LOC-1龙水站 xy=%s rc=%s (WX-01/WX-04)", loc1_xy.round(1), loc1_rc)
log.info("LOC-2井门前 xy=%s rc=%s (WX-05)", loc2_xy.round(1), loc2_rc)

# ---------- 邻域统计 ----------
def window_stats(rc, win, tag, event_ids, loc_label):
    r0 = rc[0] - win // 2; c0 = rc[1] - win // 2
    sl = (slice(max(0, r0), min(H, r0 + win)), slice(max(0, c0), min(W, c0 + win)))
    rows = []
    for hazard, cls_key in [("Hf", "hf_cls"), ("Hd", "hd_cls")]:
        dkey = hazard.lower()
        idx = data[dkey][sl]; cls = data[cls_key][sl]
        valid = idx != -9999
        n_valid = int(valid.sum()); n_total = idx.size
        freq = collections.Counter(cls[valid].tolist())
        row = {"事件": "+".join(event_ids), "位置": loc_label, "窗口": f"{win}x{win}",
               "指标": hazard, "均值": round(float(idx[valid].mean()), 4) if n_valid else None,
               "最大": round(float(idx[valid].max()), 4) if n_valid else None,
               "最小": round(float(idx[valid].min()), 4) if n_valid else None,
               "有效像元数": n_valid, "NoData比例": round(1 - n_valid / n_total, 4)}
        for lv in range(1, 6):
            row[f"{lv}级像元数"] = int(freq.get(lv, 0))
            row[f"{lv}级比例%"] = round(freq.get(lv, 0) / n_valid * 100, 2) if n_valid else None
        rows.append(row)
    # 组合栅格
    comb = data["combine"][sl]
    vcomb = comb[comb != 2147483647]
    freqc = collections.Counter(vcomb.tolist())
    row = {"事件": "+".join(event_ids), "位置": loc_label, "窗口": f"{win}x{win}",
           "指标": "组合Hazard_Combine",
           "均值": "", "最大": "", "最小": "",
           "有效像元数": int(vcomb.size),
           "NoData比例": round(1 - vcomb.size / comb.size, 4)}
    top = freqc.most_common(5)
    row["组合构成Top5"] = "; ".join(f"组合{k}={v}({v / vcomb.size * 100:.1f}%)" for k, v in top) if vcomb.size else ""
    rows.append(row)
    return rows, sl

all_rows = []
footprints = []
for ids, rc, wins, label in [(loc1_ids, loc1_rc, CFG["windows_loc1"], "LOC-1龙水站"),
                             (loc2_ids, loc2_rc, CFG["windows_loc2"], "LOC-2井门前")]:
    for win in wins:
        rows, sl = window_stats(rc, win, None, ids, label)
        all_rows.extend(rows)
        # 窗口足迹(多边形, 记录图层)
        r0 = sl[0].start; c0 = sl[1].start
        corners_xy = [rc_to_xy(r0, c0), rc_to_xy(r0, c0 + win - 1),
                      rc_to_xy(r0 + win - 1, c0 + win - 1), rc_to_xy(r0 + win - 1, c0)]
        from shapely.geometry import Polygon
        footprints.append({"位置": label, "窗口": f"{win}x{win}",
                           "事件": "+".join(ids),
                           "geometry": Polygon(corners_xy)})

pd.DataFrame(all_rows).to_csv(os.path.join(E02_DIR, "E02_历史灾害邻域统计.csv"),
                              index=False, encoding="utf-8-sig")
with pd.ExcelWriter(os.path.join(E02_DIR, "E02_历史灾害邻域统计.xlsx"), engine="openpyxl") as xw:
    pd.DataFrame(all_rows).to_excel(xw, sheet_name="邻域统计", index=False)
    pd.DataFrame(meta).to_excel(xw, sheet_name="栅格元数据")
    gdf_utm.drop(columns="geometry").to_excel(xw, sheet_name="事件记录", index=False)

# ---------- 坐标扰动(同心圆) ----------
def circle_stats(rc, radius_m, loc_label, event_ids):
    r0c = rc
    rad_cells = int(np.ceil(radius_m / 100.0))
    r0, r1 = max(0, r0c[0] - rad_cells), min(H, r0c[0] + rad_cells + 1)
    c0, c1 = max(0, r0c[1] - rad_cells), min(W, r0c[1] + rad_cells + 1)
    yy, xx = np.mgrid[r0:r1, c0:c1]
    xs = TR.c + (xx + 0.5) * TR.a
    ys = TR.f + (yy + 0.5) * TR.e
    cx, cy = rc_to_xy(*r0c)
    dmask = (xs - cx) ** 2 + (ys - cy) ** 2 <= radius_m ** 2
    rows = []
    for hazard, cls_key in [("Hf", "hf_cls"), ("Hd", "hd_cls")]:
        dkey = hazard.lower()
        idx = data[dkey][r0:r1, c0:c1]; cls = data[cls_key][r0:r1, c0:c1]
        valid = (idx != -9999) & dmask
        n = int(valid.sum())
        freq = collections.Counter(cls[valid].tolist())
        row = {"事件": "+".join(event_ids), "位置": loc_label, "扰动半径m": radius_m,
               "指标": hazard,
               "均值": round(float(idx[valid].mean()), 4) if n else None,
               "最大": round(float(idx[valid].max()), 4) if n else None,
               "最小": round(float(idx[valid].min()), 4) if n else None,
               "有效像元数": n}
        for lv in range(1, 6):
            row[f"{lv}级像元数"] = int(freq.get(lv, 0))
            row[f"{lv}级比例%"] = round(freq.get(lv, 0) / n * 100, 2) if n else None
        rows.append(row)
    return rows

pert_rows = []
for ids, rc, radii, label in [(loc1_ids, loc1_rc, CFG["radii_loc1"], "LOC-1龙水站(±0.1~1km)"),
                              (loc2_ids, loc2_rc, CFG["radii_loc2"], "LOC-2井门前(±0.5km)")]:
    for rad in radii:
        pert_rows.extend(circle_stats(rc, rad, label, ids))
pd.DataFrame(pert_rows).to_csv(os.path.join(E02_DIR, "E02_坐标扰动统计.csv"),
                               index=False, encoding="utf-8-sig")

# ---------- 窗口足迹GPKG + 叠加图 ----------
fp = gpd.GeoDataFrame(footprints, geometry="geometry", crs="EPSG:32649")
pts_gdf = gpd.GeoDataFrame(
    [{"事件": k, "位置": v["location"], "坐标精度": v["accuracy"], "类型": v["type"],
      "geometry": v["geom"]} for k, v in ev.items()],
    geometry="geometry", crs="EPSG:32649")
fp.to_file(os.path.join(E02_DIR, "E02_邻域窗口图层.gpkg"), layer="windows", driver="GPKG")
pts_gdf.to_file(os.path.join(E02_DIR, "E02_邻域窗口图层.gpkg"), layer="disaster_points", driver="GPKG")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
matplotlib.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False
fig, axes = plt.subplots(1, 2, figsize=(18, 8), dpi=200)
ext = [TR.c / 1000, (TR.c + TR.a * W) / 1000, (TR.f + TR.e * H) / 1000, TR.f / 1000]
for ax, key, title in [(axes[0], "hf_cls", "Hf五级分区"), (axes[1], "hd_cls", "Hd五级分区")]:
    a = data[key].astype(float); a[a == 255] = np.nan
    im = ax.imshow(a, cmap="YlOrRd", extent=ext, interpolation="nearest")
    plt.colorbar(im, ax=ax, shrink=0.7, label="危险性等级1-5")
    fp.boundary.plot(ax=ax, color="blue", linewidth=1.0)
    pts_gdf[pts_gdf["事件"].isin(["WX-01", "WX-04", "WX-05"])].plot(ax=ax, color="black", marker="*", markersize=120)
    for _, rrow in pts_gdf.iterrows():
        if rrow["事件"] in ("WX-01", "WX-04", "WX-05"):
            ax.annotate(rrow["事件"], (rrow.geometry.x / 1000, rrow.geometry.y / 1000), fontsize=9)
    ax.set_title(f"E02 历史灾害点与{title}叠加")
    ax.set_aspect("equal")
fig.savefig(os.path.join(E02_DIR, "E02_历史灾害点叠加图.png"), bbox_inches="tight"); plt.close(fig)

json.dump({"loc1_xy": loc1_xy.tolist(), "loc2_xy": loc2_xy.tolist(),
           "loc1_rc": loc1_rc, "loc2_rc": loc2_rc,
           "meta": meta, "runtime_s": round(time.time() - t_start, 1)},
          open(os.path.join(E02_DIR, "E02_运行汇总.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=2)
log.info("E02完成, 总用时%.0fs", time.time() - t_start)
