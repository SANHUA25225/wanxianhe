# -*- coding: utf-8 -*-
"""
E01 河网烧录边界敏感性试验 —— 扩展计算(S2=30m, S3=剔除人工渠道)与六方案统一对比
================================================================================
关键依据(数据考古结论, 详见E01_技术验收报告):
  D:\\Guilin_Disaster_Chain\\Burning_Test (2026-11-05) 为原始研究团队完成的烧录深度
  对照试验, 管线 = pysheds fill_pits→fill_depressions→resolve_flats→D8→accumulation,
  其A组(0m)/D组(20m)流向与汇流与 09_过程与原始数据\\hydro_cache*.npz 逐位一致。
  本脚本: ①验证当前pysheds环境可逐位复现D组; ②按同一管线补算 S2(烧录30m)与
  S3(20m, 剔除人工渠道); ③统一输出六方案(U0/B5/S1/S0/S2/S3)面积/IoU/AO/BO/
  T区去向/P08检查/边界GPKG/差异GeoTIFF/图件。

方案对照表:
  U0 = 0m  全部河网   (引用Burning_Test A组, 已验证与原hydro_cache.npz一致)
  B5 = 5m  全部河网   (引用Burning_Test B组)
  S1 = 10m 全部河网   (引用Burning_Test C组)
  S0 = 20m 全部河网   (引用Burning_Test D组, 与09_过程与原始数据原成果一致)
  S2 = 30m 全部河网   (本次新算)
  S3 = 20m 仅天然河网 (本次新算, 剔除GB220100-220400或名称含"渠"的河段)

出口吸附规则(沿用原试验): 出口点250m范围内, 汇流面积∈[90,1500]km²的格网取最大值。
自动化核验:
  VA pysheds复现D组: fdir/acc与hydro_cache_burned.npz逐位一致
  VB 吸附规则复现: A组→(1686,3096), D组→(1690,3097)
  VC S2/S3汇流一致性: 流域像元数 == 出口acc
  VD 烧录掩膜: 缓冲60m重建 == Burning_Test burn_mask_60m (IoU=1)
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
import pandas as pd
from shapely.geometry import shape, Point, box as shpbox
from shapely.ops import unary_union
from scipy.spatial import cKDTree
from numba import njit
from pysheds.grid import Grid

# numpy 2.x兼容: pysheds内部使用的np.in1d已在numpy 2.0移除
if not hasattr(np, "in1d"):
    def _in1d(x, y, **kw):
        return np.isin(np.ravel(x), np.ravel(y))
    np.in1d = _in1d

SRC_BASE = r"D:\万乡河研究_最终验收版"
OUT_BASE = r"H:\wxh_E01_workspace"
E01_DIR  = os.path.join(OUT_BASE, "E01_烧录边界敏感性")
LOG_DIR  = os.path.join(OUT_BASE, "_logs")
BT_BASE  = r"D:\Guilin_Disaster_Chain\Burning_Test"
os.makedirs(E01_DIR, exist_ok=True); os.makedirs(LOG_DIR, exist_ok=True)

CFG = {
    "dem_unburned":  os.path.join(SRC_BASE, r"01_基础数据\working_dem_utm49n.tif"),
    "dem_burned_S0": os.path.join(SRC_BASE, r"09_过程与原始数据\working_dem_burned.tif"),
    "cache_burned":  os.path.join(SRC_BASE, r"09_过程与原始数据\hydro_cache_burned.npz"),
    "cache_unburned": os.path.join(SRC_BASE, r"09_过程与原始数据\hydro_cache.npz"),
    "masks_ref":     os.path.join(SRC_BASE, r"09_过程与原始数据\口径核查\masks.npz"),
    "masks_bt":      os.path.join(BT_BASE, "masks_all.npz"),
    "burn_mask_bt":  os.path.join(BT_BASE, "burn_mask_60m.npz"),
    "dem_bt_D20":    os.path.join(BT_BASE, r"D_Burn_20m\dem_burn20m.tif"),
    "hydl_guilin":   r"D:\Guilin_Disaster_Chain\Guilin_clipped\HYDL_Guilin.shp",
    "outlet_shp":    os.path.join(SRC_BASE, r"09_过程与原始数据\灾害评价_数据准备\论文依据交付包_20261108\01_研究区与地形\A01_流域边界与出口点\出口点与校核点_32649.shp"),
    "crs_work":      "EPSG:32649",
    "buffer_m":      60.0,
    "snap_m":        250.0,
    "snap_acc_km2":  (90.0, 1500.0),
    "outlet_name":   "流域出口(万乡河口)",
    "p08_name":      "P08龙水镇(校核点)",
    "artificial_gbs": [220100, 220200, 220300, 220400],
    "artificial_kw":  ["干渠", "支渠", "渠道", "灌渠"],
    "new_scenarios": {"S2": {"depth": 30.0, "rivers": "all"},
                      "S3": {"depth": 20.0, "rivers": "natural"}},
}

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s",
                    handlers=[logging.FileHandler(os.path.join(LOG_DIR, "e01_extend.log"), mode="w", encoding="utf-8"),
                              logging.StreamHandler(sys.stdout)])
log = logging.getLogger("E01ext")
t_start = time.time()
RES = {"validations": {}, "scenarios": {}}
log.info("E01扩展计算启动")

with rasterio.open(CFG["dem_unburned"]) as src:
    dem0 = src.read(1).astype(np.float64); TR = src.transform
    H, W = src.height, src.width; crs_w = src.crs
with shapefile.Reader(CFG["outlet_shp"]) as r:
    pts = {rec["NAME"]: sh for rec, sh in ((sr.record.as_dict(), sr.shape.points[0]) for sr in r.shapeRecords())}
outlet_xy = pts[CFG["outlet_name"]]; p08_xy = pts[CFG["p08_name"]]

def xy_to_rc(x, y):
    return int((TR.f - y) / (-TR.e)), int((x - TR.c) / TR.a)

def rc_to_xy(r, c):
    return TR.c + (c + 0.5) * TR.a, TR.f + (r + 0.5) * TR.e

# ---------- 河网与烧录掩膜 ----------
gdf = gpd.read_file(CFG["hydl_guilin"]).to_crs(CFG["crs_work"])
work_extent = shpbox(TR.c - 200, TR.f + TR.e * H - 200, TR.c + TR.a * W + 200, TR.f + 200)
gdf_clip = gdf[gdf.intersects(work_extent)].copy()
gdf_clip["geometry"] = gdf_clip.geometry.intersection(work_extent)
gdf_clip = gdf_clip[~gdf_clip.geometry.is_empty]
log.info("裁剪后河段数=%d (原试验日志口径: 窗口内431条)", len(gdf_clip))

def is_artificial(name, gb):
    return int(gb) in CFG["artificial_gbs"] or bool(name and any(k in str(name) for k in CFG["artificial_kw"]))
gdf_clip["IS_ARTI"] = [is_artificial(n, g) for n, g in zip(gdf_clip["NAME"], gdf_clip["GB"])]
arti = gdf_clip[gdf_clip["IS_ARTI"]]
log.info("人工渠道段数=%d", len(arti))

rast_opts = dict(out_shape=(H, W), transform=TR, fill=0, dtype="uint8", all_touched=False)
mask_all = rasterize([unary_union([g.buffer(CFG["buffer_m"]) for g in gdf_clip.geometry])], **rast_opts).astype(bool)
mask_nat = rasterize([unary_union([g.buffer(CFG["buffer_m"]) for g in gdf_clip[~gdf_clip["IS_ARTI"]].geometry])], **rast_opts).astype(bool)

bt_burn = np.load(CFG["burn_mask_bt"])["mask"].astype(bool)
inter, union = (mask_all & bt_burn).sum(), (mask_all | bt_burn).sum()
RES["validations"]["VD_烧录掩膜IoU_vs_BT"] = round(float(inter / union), 6)
log.info("VD 烧录掩膜IoU=%.4f (重建=%d, BT=%d)", inter / union, mask_all.sum(), bt_burn.sum())

# ---------- VA: pysheds复现D组(20m) ----------
def pysheds_pipeline(dem_path, tag):
    grid = Grid.from_raster(dem_path, data_name="dem")
    dem = grid.read_raster(dem_path)
    log.info("[%s] fill_pits...", tag); pit = grid.fill_pits(dem)
    log.info("[%s] fill_depressions...", tag); dep = grid.fill_depressions(pit)
    log.info("[%s] resolve_flats...", tag); res = grid.resolve_flats(dep)
    log.info("[%s] flowdir...", tag); fdir = grid.flowdir(res)
    log.info("[%s] accumulation...", tag); acc = grid.accumulation(fdir)
    return grid, fdir, acc

log.info("VA: pysheds复现D组(20m烧录DEM)")
_, fd_D, ac_D = pysheds_pipeline(CFG["dem_bt_D20"], "VA-D20")
ref = np.load(CFG["cache_burned"])
fd_D = fd_D.astype(np.int64); ac_D = np.asarray(ac_D, dtype=np.float64)
same_fdir = bool(np.array_equal(fd_D, ref["fdir"].astype(np.int64)))
same_acc = bool(np.allclose(ac_D, ref["acc"], rtol=0, atol=0.5))
RES["validations"]["VA_pysheds复现D组_fdir一致"] = same_fdir
RES["validations"]["VA_pysheds复现D组_acc一致"] = same_acc
log.info("VA fdir一致=%s acc一致=%s", same_fdir, same_acc)
if not (same_fdir and same_acc):
    log.warning("VA未逐位一致! 后续S2/S3结果将标注管线版本差异, 需人工复核")
    RES["validations"]["VA_警告"] = "pysheds环境与原试验结果存在差异"

# ---------- VB: 吸附规则验证 ----------
def snap_outlet(acc, acc_km2=None):
    """吸附规则(沿用原试验): 250m内汇流∈[90,1500]km²取最大。
    备选规则(S2新增): 若250m内无候选, 扩展至1000m并在结果中标注fallback。"""
    acc_km2 = acc * 0.0009 if acc_km2 is None else acc_km2
    orow, ocol = xy_to_rc(*outlet_xy)
    lo, hi = CFG["snap_acc_km2"]
    for rad_m, tag_rule in [(CFG["snap_m"], "250m主规则"), (1000.0, "1000m备选(fallback)")]:
        rad = int(np.ceil(rad_m / 30.0)) + 1
        r0, r1 = max(0, orow - rad), min(H, orow + rad + 1)
        c0, c1 = max(0, ocol - rad), min(W, ocol + rad + 1)
        sub = acc_km2[r0:r1, c0:c1]
        cand = np.argwhere((sub >= lo) & (sub <= hi))
        if len(cand) > 0:
            vals = sub[cand[:, 0], cand[:, 1]]
            j = int(np.argmax(vals))
            rr, cc = r0 + int(cand[j, 0]), c0 + int(cand[j, 1])
            dist = ((TR.c + (cc + 0.5) * 30 - outlet_xy[0]) ** 2 +
                    (TR.f + (rr + 0.5) * 30 - outlet_xy[1]) ** 2) ** 0.5
            return (rr, cc), float(vals[j]), tag_rule, round(float(dist), 1)
    return None, 0.0, "无候选", None

for tag, cache, expect in [("A组(0m)", np.load(rf"{BT_BASE}\A_Original_0m\hydro_cache.npz"), (1686, 3096)),
                           ("D组(20m)", np.load(rf"{BT_BASE}\D_Burn_20m\hydro_cache.npz"), (1690, 3097))]:
    got, ak, rule, dist = snap_outlet(cache["acc"])
    ok = got == expect
    RES["validations"][f"VB_吸附规则_{tag}"] = {"得到": list(got), "期望": list(expect), "一致": bool(ok)}
    log.info("VB %s 吸附=%s (期望%s) %s", tag, got, expect, "OK" if ok else "MISMATCH")

# ---------- 接收方映射自动标定(pysheds fdir编码 → 偏移) ----------
def calibrate_receivers(fdir, acc):
    codes = [1, 2, 4, 8, 16, 32, 64, 128]
    offs = [(0, 1), (1, 1), (1, 0), (1, -1), (0, -1), (-1, -1), (-1, 0), (-1, 1)]
    mapping = {}
    for code in codes:
        rr, cc = np.where(fdir == code)
        if len(rr) == 0:
            continue
        step = max(1, len(rr) // 3000)
        rr, cc = rr[::step], cc[::step]
        best, bfrac = None, -1.0
        for dr, dc in offs:
            vr = rr + dr; vc = cc + dc
            okmask = (vr >= 0) & (vr < H) & (vc >= 0) & (vc < W)
            if okmask.sum() == 0: continue
            frac = float((acc[vr[okmask], vc[okmask]] > acc[rr[okmask], cc[okmask]]).mean())
            if frac > bfrac:
                bfrac, best = frac, (dr, dc)
        mapping[code] = best
        if bfrac < 0.95:
            log.warning("fdir码%d接收方置信度仅%.2f", code, bfrac)
    return mapping

@njit(cache=True)
def _delin_nb(recv, start, n, h, w):
    inb = np.zeros(n, dtype=np.bool_)
    stack = np.empty(n, dtype=np.int64); top = 0
    inb[start] = True; stack[top] = start; top += 1
    # 反向donor通过逐层扩散实现(recv数组给出每像元接收方, 需要反向索引)
    # 构建donor表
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

def delineate_from_fdir(fdir, acc, outlet_rc):
    h2, w2 = fdir.shape
    mapping = calibrate_receivers(fdir, acc)
    recv = np.full(h2 * w2, -1, dtype=np.int64)
    ff = fdir.reshape(-1)
    for code, (dr, dc) in mapping.items():
        m = (ff == code)
        idx = np.where(m)[0]
        r = idx // w2; c = idx - r * w2
        rr = np.clip(r + dr, 0, h2 - 1); cc = np.clip(c + dc, 0, w2 - 1)
        valid = (r + dr >= 0) & (r + dr < h2) & (c + dc >= 0) & (c + dc < w2)
        recv[idx[valid]] = (rr[valid] * w2 + cc[valid])
    sr, sc = outlet_rc
    inb = _delin_nb(recv, sr * w2 + sc, h2 * w2, h2, w2).reshape(h2, w2)
    return inb, mapping

# ---------- T区去向追踪 ----------
from numba import njit as _nj  # 已有numba

@_nj(cache=True)
def trace_down(recv, seeds, stop_flat, max_steps, n, w):
    ns = seeds.shape[0]
    ends = np.empty(ns, dtype=np.int64)
    kinds = np.empty(ns, dtype=np.int8)  # 1=入河网缓冲 2=流路终止 3=耗尽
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

# ---------- 既有四组掩膜(引用) ----------
bt_masks = np.load(CFG["masks_bt"])
ref_masks = np.load(CFG["masks_ref"])
masks = {
    "U0": bt_masks["A"], "B5": bt_masks["B"], "S1": bt_masks["C"], "S0": bt_masks["D"],
}
accs = {
    "U0": np.load(rf"{BT_BASE}\A_Original_0m\hydro_cache.npz")["acc"],
    "B5": np.load(rf"{BT_BASE}\B_Burn_5m\hydro_cache.npz")["acc"],
    "S1": np.load(rf"{BT_BASE}\C_Burn_10m\hydro_cache.npz")["acc"],
    "S0": np.load(rf"{BT_BASE}\D_Burn_20m\hydro_cache.npz")["acc"],
}
fdirs = {
    "U0": np.load(rf"{BT_BASE}\A_Original_0m\hydro_cache.npz")["fdir"].astype(np.int64),
    "B5": np.load(rf"{BT_BASE}\B_Burn_5m\hydro_cache.npz")["fdir"].astype(np.int64),
    "S1": np.load(rf"{BT_BASE}\C_Burn_10m\hydro_cache.npz")["fdir"].astype(np.int64),
    "S0": fd_D if same_fdir else np.load(rf"{BT_BASE}\D_Burn_20m\hydro_cache.npz")["fdir"].astype(np.int64),
}
outs = {"U0": (1686, 3096), "B5": (1684, 3098), "S1": (1690, 3097), "S0": (1690, 3097)}

# ---------- 新算S2/S3 ----------
def run_new(tag, depth, river_mask):
    dem_path = os.path.join(E01_DIR, f"E01_{tag}_DEM工作副本.tif")
    dem_w = dem0.copy()
    dem_w[river_mask] -= depth
    with rasterio.open(dem_path, "w", driver="GTiff", height=H, width=W, count=1,
                       dtype="float32", crs=crs_w, transform=TR, compress="deflate") as dst:
        dst.write(dem_w.astype(np.float32), 1)
    grid, fdir, acc = pysheds_pipeline(dem_path, tag)
    fdir = fdir.astype(np.int64); acc = np.asarray(acc, dtype=np.float64)
    snapped, ak, rule, dist = snap_outlet(acc)
    log.info("[%s] 吸附=%s acc=%.1f km² 规则=%s 距出口点%sm", tag, snapped, ak, rule, dist)
    if snapped is None:
        raise RuntimeError(f"[{tag}] 1000m内仍无吸附候选, 需人工核查")
    inb, mapping = delineate_from_fdir(fdir, acc, snapped)
    cons = int(inb.sum()) == int(acc[snapped[0], snapped[1]])
    log.info("[%s] 汇流一致性: 流域=%d acc=%d 一致=%s", tag, inb.sum(), acc[snapped[0], snapped[1]], cons)
    if not cons:
        log.warning("[%s] 汇流一致性断言失败!", tag)
    np.savez_compressed(os.path.join(E01_DIR, f"E01_{tag}_水文缓存.npz"),
                        fdir=fdir.astype(np.int32), acc=acc, outlet=np.array(snapped),
                        area_km2=np.float64(inb.sum() * 0.0009))
    return {"fdir": fdir, "acc": acc, "inb": inb, "snap": snapped, "cons": cons,
            "snap_rule": rule, "snap_dist_m": dist, "snap_acc_km2": ak}

runs = {}
for tag, spec in CFG["new_scenarios"].items():
    rm = mask_nat if spec["rivers"] == "natural" else mask_all
    runs[tag] = run_new(tag, spec["depth"], rm)
    masks[tag] = runs[tag]["inb"]; accs[tag] = runs[tag]["acc"]; fdirs[tag] = runs[tag]["fdir"]
    outs[tag] = runs[tag]["snap"]

# 接收方映射(全部6组)
RECV, MAP = {}, {}
for tag in masks:
    h2, w2 = fdirs[tag].shape
    mapping = calibrate_receivers(fdirs[tag], accs[tag])
    recv = np.full(h2 * w2, -1, dtype=np.int64)
    ff = fdirs[tag].reshape(-1)
    for code, (dr, dc) in mapping.items():
        m = (ff == code); idx = np.where(m)[0]
        r = idx // w2; c = idx - r * w2
        valid = (r + dr >= 0) & (r + dr < h2) & (c + dc >= 0) & (c + dc < w2)
        rr = np.clip(r + dr, 0, h2 - 1); cc = np.clip(c + dc, 0, w2 - 1)
        recv[idx[valid]] = rr[valid] * w2 + cc[valid]
    RECV[tag] = recv; MAP[tag] = mapping

# ---------- 统一对比统计 ----------
rows_area, rows_iou, rows_p08 = [], [], []
S0m = masks["S0"]
depth_map = {"U0": 0.0, "B5": 5.0, "S1": 10.0, "S0": 20.0, "S2": 30.0, "S3": 20.0}
river_map = {t: ("仅天然河网" if t == "S3" else "全部河网") for t in masks}
src_map = {"U0": "引用Burning_Test A组", "B5": "引用Burning_Test B组", "S1": "引用Burning_Test C组",
           "S0": "引用Burning_Test D组(=原成果)", "S2": "本次新算", "S3": "本次新算"}
prow, pcol = xy_to_rc(*p08_xy)
diff_codes = {}
for tag in ["U0", "B5", "S1", "S0", "S2", "S3"]:
    m = masks[tag]
    rule_col = runs[tag]["snap_rule"] if tag in runs else "250m主规则(原试验)"
    dist_col = runs[tag]["snap_dist_m"] if tag in runs else 0.0
    rows_area.append({"方案": tag, "烧录深度m": depth_map[tag], "河网": river_map[tag],
                      "成果来源": src_map[tag], "出口格网(行,列)": f"{outs[tag][0]},{outs[tag][1]}",
                      "吸附规则": rule_col, "出口距出口点m": dist_col,
                      "面积km2": round(m.sum() * 0.0009, 2)})
    if tag != "S0":
        AO = m & ~S0m; BO = S0m & ~m
        i = (m & S0m).sum() / (m | S0m).sum()
        rows_iou.append({"方案": tag, "IoU_vs_S0": round(float(i), 6),
                         "AO新增km2": round(AO.sum() * 0.0009, 2), "BO消失km2": round(BO.sum() * 0.0009, 2),
                         "AO占S0%": round(AO.sum() / S0m.sum() * 100, 2),
                         "BO占S0%": round(BO.sum() / S0m.sum() * 100, 2)})
        diff_codes[tag] = (AO, BO)
    rows_p08.append({"方案": tag, "P08格网(行,列)": f"{prow},{pcol}", "P08在流域内": bool(m[prow, pcol])})

def write_csv(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)

write_csv(os.path.join(E01_DIR, "E01_S0_S3_边界面积对照.csv"), rows_area,
          ["方案", "烧录深度m", "河网", "成果来源", "出口格网(行,列)", "吸附规则", "出口距出口点m", "面积km2"])
write_csv(os.path.join(E01_DIR, "E01_IoU_AO_BO统计.csv"), rows_iou,
          ["方案", "IoU_vs_S0", "AO新增km2", "BO消失km2", "AO占S0%", "BO占S0%"])
write_csv(os.path.join(E01_DIR, "E01_P08位置检查.csv"), rows_p08,
          ["方案", "P08格网(行,列)", "P08在流域内"])

# ---------- T区去向(六方案) ----------
name_pts, name_ids, names_list = [], [], []
for i, (_, rrow) in enumerate(gdf_clip.iterrows()):
    nm = str(rrow["NAME"]) if rrow["NAME"] else "(未命名)"
    names_list.append(nm)
    geom = rrow.geometry
    for t in np.linspace(0, 1, max(2, int(geom.length / 150))):
        p = geom.interpolate(t)
        name_pts.append((p.x, p.y)); name_ids.append(i)
tree = cKDTree(np.array(name_pts))
T_mask = ref_masks["T"]
tr, tc = np.where(T_mask); seeds = (tr * W + tc).astype(np.int64)
rows_t = []
stop_all = mask_all; stop_nat = mask_nat
for tag in ["U0", "B5", "S1", "S0", "S2", "S3"]:
    stop = stop_nat if tag == "S3" else stop_all
    ends, kinds = trace_down(RECV[tag], seeds, stop.reshape(-1), 100000, H * W, W)
    dest = []
    for i in range(len(ends)):
        if kinds[i] == 1:
            er, ec = divmod(int(ends[i]), W)
            x, y = rc_to_xy(er, ec)
            d, j = tree.query([x, y])
            dest.append(names_list[name_ids[j]] if d <= 150 else "(河网附近>150m)")
        elif kinds[i] == 2:
            dest.append("流出图幅/流路终止")
        else:
            dest.append("未到达(步数耗尽)")
    cntd = collections.Counter(dest)
    for dname, cn in cntd.most_common():
        rows_t.append({"方案": tag, "去向": dname, "像元数": int(cn),
                       "面积km2": round(cn * 0.0009, 2), "占T区%": round(cn / T_mask.sum() * 100, 2)})
write_csv(os.path.join(E01_DIR, "E01_T区D8去向检查.csv"), rows_t,
          ["方案", "去向", "像元数", "面积km2", "占T区%"])
log.info("T区去向检查完成: %d行", len(rows_t))

# ---------- 边界GPKG/差异GeoTIFF/图件 ----------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def mask_to_geoms(mask):
    return [shape(g) for g, v in fshapes(mask.astype(np.uint8), transform=TR) if v == 1]

layers = {}
for tag in ["U0", "B5", "S1", "S0", "S2", "S3"]:
    gg = unary_union(mask_to_geoms(masks[tag]))
    layers[tag] = gpd.GeoDataFrame({"方案": [tag], "烧录深度m": [depth_map[tag]],
                                    "河网": [river_map[tag]], "成果来源": [src_map[tag]],
                                    "面积km2": [round(masks[tag].sum() * 0.0009, 2)]},
                                   geometry=[gg], crs=CFG["crs_work"])
pd.concat(layers.values(), ignore_index=True).to_file(
    os.path.join(E01_DIR, "E01_S0_S3_流域边界.gpkg"), layer="basins", driver="GPKG")

fig, ax = plt.subplots(figsize=(10, 9), dpi=200)
colors = {"U0": "gray", "B5": "tab:purple", "S1": "tab:blue", "S0": "black", "S2": "tab:red", "S3": "tab:green"}
for tag in ["U0", "B5", "S1", "S0", "S2", "S3"]:
    layers[tag].boundary.plot(ax=ax, color=colors[tag], linewidth=1.1, label=f"{tag}({depth_map[tag]:.0f}m)")
if len(arti) > 0:
    arti.plot(ax=ax, color="orange", linewidth=1.0, label="人工渠道(S3剔除)")
ax.plot(outlet_xy[0], outlet_xy[1], "^", color="red", ms=10, label="万乡河口出口")
ax.plot(p08_xy[0], p08_xy[1], "*", color="purple", ms=12, label="P08龙水镇")
ax.legend(loc="lower right", fontsize=8); ax.set_title("E01 烧录深度与河网方案流域边界叠加")
ax.set_aspect("equal")
fig.savefig(os.path.join(E01_DIR, "E01_边界叠加图.png"), bbox_inches="tight"); plt.close(fig)

fig, axes = plt.subplots(1, 5, figsize=(24, 6), dpi=200)
for ax2, tag in zip(axes, ["U0", "B5", "S1", "S2", "S3"]):
    AO, BO = diff_codes[tag]
    img = np.where(BO, 1, np.where(AO, 2, 0))
    ax2.imshow(img, cmap="bwr", vmin=0, vmax=2, interpolation="nearest")
    ax2.set_title(f"{tag} vs S0")
    ax2.axis("off")
fig.savefig(os.path.join(E01_DIR, "E01_边界差异图.png"), bbox_inches="tight"); plt.close(fig)

for tag in ["U0", "B5", "S1", "S2", "S3"]:
    AO, BO = diff_codes[tag]
    code = np.zeros((H, W), dtype=np.uint8)
    code[S0m] = 1; code[AO] = 2; code[BO] = 3
    with rasterio.open(os.path.join(E01_DIR, f"E01_{tag}_vs_S0_差异.tif"), "w",
                       driver="GTiff", height=H, width=W, count=1, dtype="uint8",
                       crs=crs_w, transform=TR, compress="deflate", nodata=0) as dst:
        dst.write(code, 1)

# 人工渠道属性表
chan = []
for name in ["东干渠", "五福水库东干渠", "五福水库北干渠", "五福水库南干渠"]:
    sub = gdf_clip[gdf_clip["NAME"] == name]
    if len(sub):
        chan.append({"名称": name, "GB": sorted({int(g) for g in sub['GB']}),
                     "HYDC": sorted({str(h) for h in sub['HYDC'].fillna('')}),
                     "河段数": len(sub), "总长km": round(sub.geometry.length.sum() / 1000, 3),
                     "判定人工": True})
pd.DataFrame(chan).to_csv(os.path.join(E01_DIR, "E01_人工渠道属性核实.csv"),
                          index=False, encoding="utf-8-sig")

RES["scenarios"] = {r["方案"]: r for r in rows_area}
RES["iou"] = rows_iou
RES["p08"] = rows_p08
RES["t_zone"] = rows_t
RES["fdir_maps"] = {t: {str(k): list(v) for k, v in MAP[t].items()} for t in MAP}
RES["runtime_s"] = round(time.time() - t_start, 1)
with open(os.path.join(E01_DIR, "E01_运行汇总.json"), "w", encoding="utf-8") as f:
    json.dump(RES, f, ensure_ascii=False, indent=2, default=str)
log.info("E01扩展计算完成, 总用时%.0fs", time.time() - t_start)
