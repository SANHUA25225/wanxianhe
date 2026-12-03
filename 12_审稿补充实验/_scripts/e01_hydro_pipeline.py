# -*- coding: utf-8 -*-
"""
E01 河网烧录边界敏感性试验 —— 核心水文管线
================================================
实验编号: E01
目标: 检查S0流域边界是否受河网烧录深度(10/20/30m)与人工渠道选择(剔除/保留)的显著影响。

方案定义:
  U0 = 不烧录(未烧录DEM直接划流域) [管线验证用]
  S0 = 烧录深度20m, 缓冲60m, 全部河网(含人工渠道)  [既有基准, 独立重算验证]
  S1 = 烧录深度10m, 缓冲60m, 全部河网
  S2 = 烧录深度30m, 缓冲60m, 全部河网
  S3 = 烧录深度20m, 缓冲60m, 仅天然河网(剔除人工渠道)

处理流程(每方案一致):
  DEM工作副本(压低) → 优先级淹没+epsilon填洼 → D8流向(ESRI编码) → 汇流累积
  → 出口吸附(250m) → 上游汇水区提取 → 与S0对比(面积/IoU/AO/BO/T区/P08)

自动化核验(验收门槛):
  V1 烧录掩膜重建: S0缓冲栅格 vs DEM差值掩膜(=20m) IoU>=0.99
  V2 未烧录复算流域 vs masks.npz 'A'   IoU>=0.99
  V3 S0复算流域       vs masks.npz 'B'   IoU>=0.99
  V4 各方案IoU(Sx,S0)∈[0,1]; 面积=像元数*900m2/1e6 一致性
异常处理原则: 全部结果只写入新目录, 不修改任何原始数据。

运行环境: Python 3.11 + numba + rasterio + numpy + pyshp/geopandas + scipy
作者: 数据处理专项(E01)  日期: 2026-12-03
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
from rasterio.features import rasterize, shapes as fshapes
import shapefile
import geopandas as gpd
from shapely.geometry import shape, Point, box as shpbox
from shapely.ops import unary_union
from scipy.spatial import cKDTree
from numba import njit

# ---------------- CONFIG(全部路径可配置) ----------------
SRC_BASE = r"D:\万乡河研究_最终验收版"
OUT_BASE = r"H:\wxh_E01_workspace"
E01_DIR  = os.path.join(OUT_BASE, "E01_烧录边界敏感性")
LOG_DIR  = os.path.join(OUT_BASE, "_logs")
os.makedirs(E01_DIR, exist_ok=True); os.makedirs(LOG_DIR, exist_ok=True)

CFG = {
    "dem_unburned":   os.path.join(SRC_BASE, r"01_基础数据\working_dem_utm49n.tif"),
    "dem_burned_S0":  os.path.join(SRC_BASE, r"09_过程与原始数据\working_dem_burned.tif"),
    "masks_npz":      os.path.join(SRC_BASE, r"09_过程与原始数据\口径核查\masks.npz"),
    "hydl_guilin":    r"D:\Guilin_Disaster_Chain\Guilin_clipped\HYDL_Guilin.shp",
    "outlet_shp":     os.path.join(SRC_BASE, r"09_过程与原始数据\灾害评价_数据准备\论文依据交付包_20261108\01_研究区与地形\A01_流域边界与出口点\出口点与校核点_32649.shp"),
    "crs_work":       "EPSG:32649",
    "buffer_m":       60.0,
    "burn_depths":    {"U0": 0.0, "S1": 10.0, "S0": 20.0, "S2": 30.0, "S3": 20.0},
    "snap_m":         250.0,
    "eps_fill":       0.001,
    "outlet_name":    "流域出口(万乡河口)",
    "p08_name":       "P08龙水镇(校核点)",
    "artificial_gbs": [220100, 220200, 220300, 220400],
    "artificial_kw":  ["干渠", "支渠", "渠道", "灌渠"],
}

SCENARIOS = ["U0", "S1", "S0", "S2", "S3"]

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[logging.FileHandler(os.path.join(LOG_DIR, "e01_run.log"), mode="w", encoding="utf-8"),
              logging.StreamHandler(sys.stdout)])
log = logging.getLogger("E01")

t_start = time.time()
RESULTS = {"validations": {}, "scenarios": {}, "params": {k: v for k, v in CFG.items()},
           "software": {"python": sys.version.split()[0], "numpy": np.__version__,
                        "rasterio": rasterio.__version__, "numba": __import__("numba").__version__}}
log.info("E01 启动; 输出目录=%s", E01_DIR)

# ---------------- 读取DEM与格网参数 ----------------
with rasterio.open(CFG["dem_unburned"]) as src:
    dem0 = src.read(1).astype(np.float64)
    TR = src.transform          # 注意: TR为仿射变换, 避免与T区掩膜混淆
    H, W = src.height, src.width
    crs_w = src.crs
log.info("DEM网格: %d x %d, 分辨率30m, CRS=%s", H, W, crs_w)
nodata_mask = ~np.isfinite(dem0) | (dem0 <= -10000)
log.info("NoData像元: %d", int(nodata_mask.sum()))

with shapefile.Reader(CFG["outlet_shp"]) as r:
    pts = {rec["NAME"]: sh for rec, sh in ((sr.record.as_dict(), sr.shape.points[0]) for sr in r.shapeRecords())}
outlet_xy = pts[CFG["outlet_name"]]
p08_xy = pts[CFG["p08_name"]]
log.info("出口点=%s P08=%s", outlet_xy, p08_xy)

def xy_to_rc(x, y):
    col = int((x - TR.c) / TR.a); row = int((TR.f - y) / (-TR.e))
    return row, col

def rc_to_xy(r, c):
    return TR.c + (c + 0.5) * TR.a, TR.f + (r + 0.5) * TR.e

# ---------------- 河网矢量处理与烧录掩膜核验(V1) ----------------
log.info("读取全城HYDL: %s", CFG["hydl_guilin"])
gdf = gpd.read_file(CFG["hydl_guilin"])
log.info("HYDL要素数=%d, CRS=%s", len(gdf), gdf.crs)
if gdf.crs is None or gdf.crs.to_epsg() != 32649:
    gdf = gdf.to_crs(CFG["crs_work"])
work_extent = shpbox(TR.c - 200, TR.f + TR.e * H - 200, TR.c + TR.a * W + 200, TR.f + 200)
gdf_clip = gdf[gdf.intersects(work_extent)].copy()
gdf_clip["geometry"] = gdf_clip.geometry.intersection(work_extent)
gdf_clip = gdf_clip[~gdf_clip.geometry.is_empty]
log.info("裁剪到DEM范围后河段数=%d (用于核验'431条'口径)", len(gdf_clip))

def is_artificial(name, gb):
    if int(gb) in CFG["artificial_gbs"]:
        return True
    if name and any(k in str(name) for k in CFG["artificial_kw"]):
        return True
    return False

gdf_clip["IS_ARTI"] = [is_artificial(n, g) for n, g in zip(gdf_clip["NAME"], gdf_clip["GB"])]
arti = gdf_clip[gdf_clip["IS_ARTI"]]
arti_names = collections.Counter(str(n) if n else "(未命名)" for n in arti["NAME"])
log.info("人工渠道段数=%d, 名称构成=%s", len(arti), dict(arti_names))

# 核实四条干渠属性(E01任务2)
channel_check = []
for name in ["东干渠", "五福水库东干渠", "五福水库北干渠", "五福水库南干渠"]:
    sub = gdf_clip[gdf_clip["NAME"] == name]
    if len(sub) == 0:
        channel_check.append({"名称": name, "GB": "", "HYDC": "", "河段数": 0,
                              "总长km": 0.0, "人工属性判定": "DEM范围内未检出"})
        continue
    for _, rrow in sub.iterrows():
        channel_check.append({"名称": name, "GB": int(rrow["GB"]), "HYDC": str(rrow.get("HYDC", "")),
                              "河段数": len(sub), "总长km": round(rrow.geometry.length / 1000, 3),
                              "人工属性判定": is_artificial(name, int(rrow["GB"]))})
import pandas as pd
pd.DataFrame(channel_check).to_csv(os.path.join(E01_DIR, "E01_人工渠道属性核实.csv"),
                                   index=False, encoding="utf-8-sig")

# 缓冲60m并栅格化
buf_geom_all = unary_union([g.buffer(CFG["buffer_m"]) for g in gdf_clip.geometry])
buf_geom_nat = unary_union([g.buffer(CFG["buffer_m"]) for g in gdf_clip[~gdf_clip["IS_ARTI"]].geometry])
rast_opts = dict(out_shape=(H, W), transform=TR, fill=0, dtype="uint8", all_touched=False)
mask_all = rasterize([buf_geom_all], **rast_opts).astype(bool)
mask_nat = rasterize([buf_geom_nat], **rast_opts).astype(bool)
log.info("缓冲栅格: 全部=%d像元, 仅天然=%d像元", mask_all.sum(), mask_nat.sum())

# V1: 与S0烧录掩膜(DEM差值==20)对比
with rasterio.open(CFG["dem_burned_S0"]) as src:
    dem_s0file = src.read(1).astype(np.float64)
diff = dem0 - dem_s0file
burn_v, burn_c = np.unique(diff[(diff != 0) & ~nodata_mask], return_counts=True)
top = sorted(zip(burn_v.tolist(), burn_c.tolist()), key=lambda t: -t[1])[:5]
log.info("S0文件差值分布(前5): %s", top)
burn_mask = np.abs(diff - 20.0) < 1e-3
inter = (burn_mask & mask_all).sum(); union = (burn_mask | mask_all).sum()
iou_v1 = inter / union if union else 0.0
RESULTS["validations"]["V1_烧录掩膜IoU"] = round(float(iou_v1), 6)
RESULTS["validations"]["V1_烧录像元数_文件"] = int(burn_mask.sum())
RESULTS["validations"]["V1_烧录像元数_重建"] = int(mask_all.sum())
log.info("V1 烧录掩膜IoU=%.4f (文件烧录=%d, 缓冲重建=%d)", iou_v1, burn_mask.sum(), mask_all.sum())

# ---------------- numba核心算法 ----------------
NB_R = np.array([0, 1, 1, 1, 0, -1, -1, -1], dtype=np.int64)
NB_C = np.array([1, 1, 0, -1, -1, -1, 0, 1], dtype=np.int64)
NB_K = np.array([1, 2, 4, 8, 16, 32, 64, 128], dtype=np.int64)
NB_D = np.array([1.0, 2.0**0.5, 1.0, 2.0**0.5, 1.0, 2.0**0.5, 1.0, 2.0**0.5])

@njit(cache=True)
def _heap_push(hz, hc, size, z, c):
    i = size; size += 1
    while i > 0:
        p = (i - 1) >> 1
        if hz[p] <= z: break
        hz[i] = hz[p]; hc[i] = hc[p]; i = p
    hz[i] = z; hc[i] = c
    return size

@njit(cache=True)
def _heap_pop(hz, hc, size):
    z = hz[0]; c = hc[0]; size -= 1
    if size > 0:
        lz = hz[size]; lc = hc[size]; i = 0
        while True:
            l = 2 * i + 1
            if l >= size: break
            if l + 1 < size and hz[l + 1] < hz[l]: l += 1
            if hz[l] >= lz: break
            hz[i] = hz[l]; hc[i] = hc[l]; i = l
        hz[i] = lz; hc[i] = lc
    return z, c, size

@njit(cache=True)
def fill_priority_flood(dem, nodata, eps):
    h = dem.shape[0]; w = dem.shape[1]
    filled = dem.copy()
    pushed = np.zeros((h, w), dtype=np.bool_)
    cap = h * w + 16
    hz = np.empty(cap, dtype=np.float64); hc = np.empty(cap, dtype=np.int64)
    size = 0
    for r in range(h):
        for c in range(w):
            if nodata[r, c]:
                pushed[r, c] = True; filled[r, c] = np.nan
            elif r == 0 or r == h - 1 or c == 0 or c == w - 1:
                filled[r, c] = dem[r, c]; pushed[r, c] = True
                size = _heap_push(hz, hc, size, dem[r, c], r * w + c)
    while size > 0:
        z, cell, size = _heap_pop(hz, hc, size)
        r = cell // w; c = cell - r * w
        for k in range(8):
            rr = r + NB_R[k]; cc = c + NB_C[k]
            if rr >= 0 and rr < h and cc >= 0 and cc < w and not pushed[rr, cc]:
                zn = dem[rr, cc]
                if zn < z + eps:
                    zn = z + eps
                filled[rr, cc] = zn
                pushed[rr, cc] = True
                size = _heap_push(hz, hc, size, zn, rr * w + cc)
    return filled

@njit(cache=True)
def d8_flow(filled, nodata):
    h = filled.shape[0]; w = filled.shape[1]
    fdir = np.zeros((h, w), dtype=np.int16)
    for r in range(h):
        for c in range(w):
            if nodata[r, c]:
                fdir[r, c] = 0; continue
            z = filled[r, c]; best = 0.0; bk = 0
            for k in range(8):
                rr = r + NB_R[k]; cc = c + NB_C[k]
                if rr < 0 or rr >= h or cc < 0 or cc >= w or nodata[rr, cc]:
                    continue
                dz = (z - filled[rr, cc]) / NB_D[k]
                if dz > best:
                    best = dz; bk = NB_K[k]
            if bk > 0:
                fdir[r, c] = bk
            elif r == 0 or r == h - 1 or c == 0 or c == w - 1:
                fdir[r, c] = -1
            else:
                fdir[r, c] = -2
    return fdir

@njit(cache=True)
def delineate(fdir, outlet_r, outlet_c, nodata):
    h = fdir.shape[0]; w = fdir.shape[1]
    n = h * w
    recv = np.full(n, -1, dtype=np.int64)
    for r in range(h):
        for c in range(w):
            f = fdir[r, c]
            if f > 0:
                k = -1
                for i in range(8):
                    if NB_K[i] == f: k = i; break
                recv[r * w + c] = (r + NB_R[k]) * w + (c + NB_C[k])
    cnt = np.zeros(n + 1, dtype=np.int64)
    for i in range(n):
        if recv[i] >= 0: cnt[recv[i] + 1] += 1
    for i in range(1, n + 1): cnt[i] += cnt[i - 1]
    n_donor = int(cnt[n])
    pos = cnt.copy()
    src_cells = np.empty(n_donor, dtype=np.int64)
    for i in range(n):
        if recv[i] >= 0:
            j = pos[recv[i]]; pos[recv[i]] = j + 1
            src_cells[j] = i
    start_idx = cnt
    inbasin = np.zeros(n, dtype=np.bool_)
    stack = np.empty(n, dtype=np.int64); top = 0
    start = outlet_r * w + outlet_c
    inbasin[start] = True; stack[top] = start; top += 1
    while top > 0:
        top -= 1
        cur = stack[top]
        lo = start_idx[cur]; hi = start_idx[cur + 1]
        for j in range(lo, hi):
            s = src_cells[j]
            if not inbasin[s]:
                inbasin[s] = True
                stack[top] = s; top += 1
    return inbasin.reshape(h, w)

@njit(cache=True)
def trace_down(fdir, seeds_r, seeds_c, stop_mask, max_steps):
    n = seeds_r.shape[0]; h = fdir.shape[0]; w = fdir.shape[1]
    ends_r = np.empty(n, dtype=np.int64); ends_c = np.empty(n, dtype=np.int64)
    ends_kind = np.empty(n, dtype=np.int8)  # 1=进入河网缓冲 2=流出图幅/终止 3=步数耗尽
    for i in range(n):
        r = seeds_r[i]; c = seeds_c[i]; kind = 3
        for _s in range(max_steps):
            if stop_mask[r, c]:
                kind = 1; break
            f = fdir[r, c]
            if f <= 0:
                kind = 2; break
            k = -1
            for j in range(8):
                if NB_K[j] == f: k = j; break
            r += NB_R[k]; c += NB_C[k]
            if r < 0 or r >= h or c < 0 or c >= w:
                kind = 2; break
        ends_r[i] = r; ends_c[i] = c; ends_kind[i] = kind
    return ends_r, ends_c, ends_kind

log.info("numba编译中(fill/d8/delineate/trace)...")
_t0 = time.time()
dummy = np.zeros((4, 4), dtype=np.float64); dn = np.zeros((4, 4), dtype=np.bool_)
fill_priority_flood(dummy, dn, 0.001)
d8_flow(dummy, dn)
delineate(np.full((4, 4), -1, dtype=np.int16), 1, 1, dn)
trace_down(np.full((4, 4), -1, dtype=np.int16),
           np.zeros(1, dtype=np.int64), np.zeros(1, dtype=np.int64),
           np.zeros((4, 4), dtype=np.bool_), 5)
log.info("numba编译完成, 用时%.1fs", time.time() - _t0)

def compute_acc(fdir, filled, nodata):
    """按填洼后高程降序处理(严格拓扑序, epsilon填洼保证无平地)。接收方索引预先向量化。"""
    z = filled.copy(); z[nodata] = -np.inf
    order = np.argsort(z, axis=None)[::-1].astype(np.int64)
    acc = np.zeros(H * W, dtype=np.int64)
    acc[(~nodata).reshape(-1)] = 1
    r_idx, c_idx = np.indices((H, W))
    recv = np.full(H * W, -1, dtype=np.int64)
    for k in range(8):
        m = (fdir == NB_K[k])
        if not m.any(): continue
        rr = r_idx[m] + NB_R[k]; cc = c_idx[m] + NB_C[k]
        recv[np.where(m.reshape(-1))[0]] = rr * W + cc
    acc_f = acc
    for idx in order:
        rv = recv[idx]
        if rv >= 0:
            acc_f[rv] += acc_f[idx]
    return acc_f.reshape(H, W)

# ---------------- 各方案运行 ----------------
def run_scenario(name, depth, river_mask):
    log.info("==== 方案 %s (烧录%.0fm) ====", name, depth)
    t0 = time.time()
    dem_w = dem0.copy()
    if depth > 0:
        dem_w[river_mask & ~nodata_mask] -= depth
    filled = fill_priority_flood(dem_w, nodata_mask, CFG["eps_fill"])
    fdir = d8_flow(filled, nodata_mask)
    acc = compute_acc(fdir, filled, nodata_mask)
    orow, ocol = xy_to_rc(*outlet_xy)
    rad = int(np.ceil(CFG["snap_m"] / 30.0))
    r0, r1 = max(0, orow - rad), min(H, orow + rad + 1)
    c0, c1 = max(0, ocol - rad), min(W, ocol + rad + 1)
    sub = acc[r0:r1, c0:c1]
    best = np.unravel_index(np.argmax(sub), sub.shape)
    sr, sc = r0 + int(best[0]), c0 + int(best[1])
    inb = delineate(fdir, sr, sc, nodata_mask)
    area_km2 = inb.sum() * 0.0009
    log.info("%s: 出口吸附(行%d,列%d) acc=%d, 面积=%.2f km², 用时%.0fs",
             name, sr, sc, acc[sr, sc], area_km2, time.time() - t0)
    np.savez_compressed(os.path.join(E01_DIR, f"E01_{name}_水文缓存.npz"),
                        fdir=fdir, acc=acc, filled=filled,
                        outlet=np.array([sr, sc]), area_km2=np.float64(area_km2))
    return {"fdir": fdir, "acc": acc, "inb": inb, "snap": (sr, sc), "area": area_km2}

runs = {}
for name in SCENARIOS:
    if name == "U0":
        runs[name] = run_scenario(name, 0.0, mask_all)
    elif name == "S3":
        runs[name] = run_scenario(name, CFG["burn_depths"][name], mask_nat)
    else:
        runs[name] = run_scenario(name, CFG["burn_depths"][name], mask_all)

masks_ref = np.load(CFG["masks_npz"])
A_ref, B_ref, T_mask = masks_ref["A"], masks_ref["B"], masks_ref["T"]
S0m = runs["S0"]["inb"]

def iou(a, b):
    u = (a | b).sum(); return float((a & b).sum() / u) if u else 0.0
for tag, mine, ref, key in [("V2_未烧录复算vs_A", runs["U0"]["inb"], A_ref, "V2"),
                            ("V3_S0复算vs_B", runs["S0"]["inb"], B_ref, "V3")]:
    v = iou(mine, ref)
    RESULTS["validations"][key] = round(v, 6)
    log.info("%s IoU=%.4f (复算=%d, 参照=%d)", tag, v, mine.sum(), ref.sum())

# ---------------- 对比统计与CSV ----------------
rows_area, rows_iou, rows_p08 = [], [], []
diff_codes = {}
for name in ["S0", "S1", "S2", "S3"]:
    m = runs[name]["inb"]
    rows_area.append({"方案": name, "烧录深度m": CFG["burn_depths"][name],
                      "河网": "仅天然河网" if name == "S3" else "全部河网",
                      "出口格网(行,列)": f"{runs[name]['snap'][0]},{runs[name]['snap'][1]}",
                      "面积km2": round(m.sum() * 0.0009, 2)})
    if name != "S0":
        AO = m & ~S0m; BO = S0m & ~m
        rows_iou.append({"方案": name, "IoU_vs_S0": round(iou(m, S0m), 6),
                         "AO新增km2": round(AO.sum() * 0.0009, 2), "BO消失km2": round(BO.sum() * 0.0009, 2),
                         "AO占S0%": round(AO.sum() / S0m.sum() * 100, 2),
                         "BO占S0%": round(BO.sum() / S0m.sum() * 100, 2)})
        diff_codes[name] = (AO, BO)
    prow, pcol = xy_to_rc(*p08_xy)
    rows_p08.append({"方案": name, "P08格网(行,列)": f"{prow},{pcol}",
                     "P08在流域内": bool(m[prow, pcol])})

def write_csv(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)

write_csv(os.path.join(E01_DIR, "E01_S0_S3_边界面积对照.csv"), rows_area,
          ["方案", "烧录深度m", "河网", "出口格网(行,列)", "面积km2"])
write_csv(os.path.join(E01_DIR, "E01_IoU_AO_BO统计.csv"), rows_iou,
          ["方案", "IoU_vs_S0", "AO新增km2", "BO消失km2", "AO占S0%", "BO占S0%"])
write_csv(os.path.join(E01_DIR, "E01_P08位置检查.csv"), rows_p08,
          ["方案", "P08格网(行,列)", "P08在流域内"])
log.info("面积/IoU/P08 CSV已写出")

# ---------------- T区D8去向检查 ----------------
name_pts, name_ids, names_list = [], [], []
for i, (_, rrow) in enumerate(gdf_clip.iterrows()):
    nm = str(rrow["NAME"]) if rrow["NAME"] else "(未命名)"
    names_list.append(nm)
    geom = rrow.geometry
    n = max(2, int(geom.length / 150))
    for t in np.linspace(0, 1, n):
        p = geom.interpolate(t)
        name_pts.append((p.x, p.y)); name_ids.append(i)
tree = cKDTree(np.array(name_pts))
rows_t = []
for name in ["S1", "S2", "S3"]:
    tr, tc = np.where(T_mask)
    stop = mask_nat if name == "S3" else mask_all
    er, ec, ek = trace_down(runs[name]["fdir"], tr.astype(np.int64), tc.astype(np.int64),
                            stop, 60000)
    dest = []
    for i in range(len(er)):
        if ek[i] == 1:
            x, y = rc_to_xy(int(er[i]), int(ec[i]))
            d, j = tree.query([x, y])
            dest.append(names_list[name_ids[j]] if d <= 150 else "(河网附近>150m)")
        elif ek[i] == 2:
            dest.append("流出图幅/流路终止")
        else:
            dest.append("未到达(步数耗尽)")
    cntd = collections.Counter(dest)
    for dname, cn in cntd.most_common():
        rows_t.append({"方案": name, "去向": dname, "像元数": int(cn),
                       "面积km2": round(cn * 0.0009, 2),
                       "占T区%": round(cn / T_mask.sum() * 100, 2)})
write_csv(os.path.join(E01_DIR, "E01_T区D8去向检查.csv"), rows_t,
          ["方案", "去向", "像元数", "面积km2", "占T区%"])
log.info("T区去向检查完成: %d行", len(rows_t))

# ---------------- 边界GPKG / 差异GeoTIFF / 图件 ----------------
def mask_to_geoms(mask):
    return [shape(g) for g, v in fshapes(mask.astype(np.uint8), transform=TR) if v == 1]

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

g0 = unary_union(mask_to_geoms(S0m))
layers = {}
for name in ["S0", "S1", "S2", "S3"]:
    gg = unary_union(mask_to_geoms(runs[name]["inb"]))
    layers[name] = gpd.GeoDataFrame({"方案": [name],
                                     "面积km2": [round(runs[name]['inb'].sum() * 0.0009, 2)]},
                                    geometry=[gg], crs=CFG["crs_work"])
out_gdf = pd.concat(layers.values(), ignore_index=True)
out_gdf.to_file(os.path.join(E01_DIR, "E01_S0_S3_流域边界.gpkg"), layer="basins", driver="GPKG")

fig, ax = plt.subplots(figsize=(10, 9), dpi=200)
colors = {"S0": "black", "S1": "tab:blue", "S2": "tab:red", "S3": "tab:green"}
for name in ["S0", "S1", "S2", "S3"]:
    layers[name].boundary.plot(ax=ax, color=colors[name], linewidth=1.2, label=name)
if len(arti) > 0:
    arti.plot(ax=ax, color="orange", linewidth=1.0, label="人工渠道(S3剔除)")
ax.plot(outlet_xy[0], outlet_xy[1], "^", color="red", ms=10, label="万乡河口出口")
ax.plot(p08_xy[0], p08_xy[1], "*", color="purple", ms=12, label="P08龙水镇")
ax.legend(loc="lower right", fontsize=8); ax.set_title("E01 S0–S3流域边界叠加")
ax.set_aspect("equal")
fig.savefig(os.path.join(E01_DIR, "E01_边界叠加图.png"), bbox_inches="tight"); plt.close(fig)

fig, axes = plt.subplots(1, 3, figsize=(16, 6), dpi=200)
ext = [TR.c / 1000, (TR.c + TR.a * W) / 1000, (TR.f + TR.e * H) / 1000, TR.f / 1000]
for ax2, name in zip(axes, ["S1", "S2", "S3"]):
    AO, BO = diff_codes[name]
    img = np.where(BO, 1, np.where(AO, 2, 0))
    ax2.imshow(img, cmap="bwr", vmin=0, vmax=2, extent=ext, interpolation="nearest")
    ax2.set_title(f"{name} vs S0  红=S0消失 蓝={name}新增")
    ax2.set_aspect("equal")
fig.savefig(os.path.join(E01_DIR, "E01_边界差异图.png"), bbox_inches="tight"); plt.close(fig)

for name in ["S1", "S2", "S3"]:
    AO, BO = diff_codes[name]
    code = np.zeros((H, W), dtype=np.uint8)
    code[S0m] = 1; code[AO] = 2; code[BO] = 3
    with rasterio.open(os.path.join(E01_DIR, f"E01_{name}_vs_S0_差异.tif"), "w",
                       driver="GTiff", height=H, width=W, count=1, dtype="uint8",
                       crs=crs_w, transform=TR, compress="deflate", nodata=0) as dst:
        dst.write(code, 1)
log.info("GPKG/差异GeoTIFF/图件已写出")

RESULTS["scenarios"] = {r["方案"]: r for r in rows_area}
RESULTS["iou"] = rows_iou
RESULTS["p08"] = rows_p08
RESULTS["t_zone_head"] = rows_t[:24]
RESULTS["channel_check"] = channel_check
RESULTS["hydl_clip_count"] = int(len(gdf_clip))
RESULTS["runtime_s"] = round(time.time() - t_start, 1)
with open(os.path.join(E01_DIR, "E01_运行汇总.json"), "w", encoding="utf-8") as f:
    json.dump(RESULTS, f, ensure_ascii=False, indent=2)
log.info("E01管线全部完成, 总用时%.0fs", time.time() - t_start)
