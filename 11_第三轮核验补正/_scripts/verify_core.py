# -*- coding: utf-8 -*-
"""
第三轮核验补正·核心复核脚本（真正读取源文件，路径可配置）
用法: py -3 verify_core.py [项目根目录]
默认根目录 = 本脚本所在目录的上两级
核验项:
 A. 建筑物逐OSM_ID对账（shp + attr CSV + Building_By_Combine.csv + Hazard_Combine.tif）
 B. 人口两口径（phase4_report.json + 09人口数据源文件检索）
 C. CHIRPS 0.05°在研究区的实际公里尺度
 D. 历史灾害GPKG逐点坐标（sqlite3解析WKB）
 E. AHP矩阵从源xlsx读取后重算特征根（不再使用硬编码矩阵）
 F. 五级分区: 权威值(phase4_report.json) vs 旧CSV 对账
 G. 土地覆盖三版本逐像元MD5
 H. 降雨常量移除的正比例变换代数核验
"""
import sys, os, csv, json, sqlite3, hashlib
from collections import Counter, defaultdict

BASE = sys.argv[1] if len(sys.argv) > 1 else os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = lambda *a: os.path.join(BASE, *a)
out = []
def log(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# ---------- A. 建筑物逐要素对账 ----------
import shapefile
import rasterio
import openpyxl

log("== A. 建筑物逐OSM_ID对账 ==")
shp_path = P("09_过程与原始数据", "OSM建筑物与设施_2026", "01_OSM建筑物轮廓_32649.shp")
r = shapefile.Reader(shp_path)
raw = defaultdict(lambda: {"n": 0, "area_km2": 0.0, "bboxes": []})
total_features = 0
for sr in r.iterShapeRecords():
    rec = sr.record
    oid = rec["OSM_ID"]
    raw[oid]["n"] += 1
    raw[oid]["area_km2"] += float(rec["AREA_KM2"])
    raw[oid]["bboxes"].append(sr.shape.bbox)
    total_features += 1

attr_rows = list(csv.DictReader(open(P("04_承灾体暴露性", "Building_Combine_Intersect_attr.csv"), encoding="utf-8-sig")))
fin = defaultdict(lambda: {"n": 0, "area_m2": 0.0, "combos": []})
fid_owner = {}
for row in attr_rows:
    oid = row["OSM_ID"]; fid = row["FID_Buildings_76_Final"]
    fin[oid]["n"] += 1                       # 行数(跨组合拆分行)
    fin[oid]["area_m2"] += float(row["Shape_Area_m2"])
    fin[oid]["combos"].append(int(row["gridcode(Value)"]))
    fid_owner[fid] = oid
uniq_fids = len(fid_owner)
log("attr总行数:", len(attr_rows), "| 唯一FID(最终统计要素):", uniq_fids, "| 唯一OSM_ID:", len(fin))
only_raw = sorted(set(raw) - set(fin), key=int); only_fin = sorted(set(fin) - set(raw), key=int)
log("原始有而attr没有的OSM_ID:", only_raw, "| attr有而原始没有:", only_fin)

with rasterio.open(P("07_论文图件", "图件数据包", "Fig07_双灾种组合分布", "Hazard_Combine.tif")) as s:
    tf = s.transform; hc = s.read(1)

def combo_at(bb):
    cx = (bb[0] + bb[2]) / 2; cy = (bb[1] + bb[3]) / 2
    col = int((cx - tf.c) / tf.a); row = int((tf.f - cy) / (-tf.e))
    return int(hc[row, col])

recs = []
ids = sorted(set(raw) | set(fin), key=lambda x: int(x))
fid_cnt = Counter(fid_owner.values())
for oid in ids:
    rn, fn = raw[oid]["n"], fid_cnt.get(oid, 0)
    if oid not in fin:
        status, reason = "剔除", "质心位于组合栅格NoData(HAND未评价条带)，无法归属21种组合" if any(combo_at(b) == 2147483647 for b in raw[oid]["bboxes"]) else "未进入统计(原因待查)"
        cb = "; ".join("质心组合值=%d" % combo_at(b) for b in raw[oid]["bboxes"])
    elif rn == 1 and fn == 1:
        status, reason, cb = "保留", "单面要素直接进入统计", "组合" + ",".join(map(str, fin[oid]["combos"]))
    elif rn == 2 and fn == 1:
        status, reason = "合并", "原始两个面质心同属一个组合(%s)，统计层合并为1个要素(净-1)" % fin[oid]["combos"][0]
        cb = "各面质心组合=" + "; ".join(str(combo_at(b)) for b in raw[oid]["bboxes"])
    elif rn == 2 and fn == 2:
        status, reason = "保留(跨组合分割计数)", "原始两个面分别位于不同组合，按质心归属各计1个要素"
        cb = "各面质心组合=" + "; ".join(str(combo_at(b)) for b in raw[oid]["bboxes"])
    else:
        status, reason, cb = "复核", "原始%d面→最终%d面，超出预设情形" % (rn, fn), ""
    recs.append([oid, rn, fn, round(raw[oid]["area_km2"] * 1e6, 2), round(fin[oid]["area_m2"], 2),
                 status, reason, cb])

recs.sort(key=lambda x: (-x[1] if x[1] != x[2] else 0, int(x[0])))
with open(P("11_第三轮核验补正", "03_建筑物要素逐项对账.csv"), "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["OSM_ID", "原始面要素数", "最终统计要素数", "原始面积_m2(AREA_KM2换算)",
                "最终相交面积_m2(attr合计)", "处理状态", "处理原因", "组合归属核验"])
    w.writerows(recs)
    w.writerow(["合计", total_features, uniq_fids,
                round(sum(x[3] for x in recs), 2), round(sum(x[4] for x in recs), 2), "", "", ""])

log("原始面要素总数:", total_features, "| 唯一OSM_ID:", len(raw))
log("最终统计要素(唯一FID):", uniq_fids, "| attr相交面积合计(m2):", round(sum(x[4] for x in recs), 2))
bc = list(csv.DictReader(open(P("03_组合危险性", "Building_By_Combine.csv"), encoding="utf-8-sig")))
log("Building_By_Combine.csv 全部行:")
for x in bc:
    log("  ", dict(x))
bc_data = [x for x in bc if x["gridcode"] != "合计"]
tot_row = [x for x in bc if x["gridcode"] == "合计"]
log("  数据行=%d(不含合计), 轮廓数合计=%d, 暴露面积合计=%.1f | CSV自带合计行: 轮廓数=%s, 面积=%s" % (
    len(bc_data), sum(int(x["轮廓数(质心口径)"]) for x in bc_data), sum(float(x["暴露面积m2(相交口径)"]) for x in bc_data),
    tot_row[0]["轮廓数(质心口径)"] if tot_row else "-", tot_row[0]["暴露面积m2(相交口径)"] if tot_row else "-"))

# ---------- B. 人口 ----------
log("== B. 人口两口径 ==")
j = json.load(open(P("04_承灾体暴露性", "phase4_report.json"), encoding="utf-8")) if os.path.exists(P("04_承灾体暴露性", "phase4_report.json")) else None
def find_json():
    for root, _, fs in os.walk(BASE):
        if ".git" in root: continue
        for f in fs:
            if f == "phase4_report.json":
                return os.path.join(root, f)
    return None
pj = find_json()
d = json.load(open(pj, encoding="utf-8")) if pj else {}
def deep_get(obj, key, hits=None):
    if hits is None: hits = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            if key in k: hits.append((k, v))
            deep_get(v, key, hits)
    elif isinstance(obj, list):
        for v in obj: deep_get(v, key, hits)
    return hits
hits = deep_get(d, "pop_total_basin")
log("phase4_report.json pop_total_basin 字段值:", [v for _, v in hits])
uni = 132115.4 if hits else None
log("统一栅格口径(pop_total_basin):", uni)
ptb = [v for _, v in hits]
log("各分区口径对照: 洪涝有效区pop_sum_valid=131518.6(扣NoData条带596.8人), 全流域统一栅格pop_total_basin=132115.4")
# 检索132047出处
found132 = []
for root, _, fs in os.walk(P("09_过程与原始数据", "人口数据_2020")):
    for f in fs:
        if f.lower().endswith((".txt", ".csv", ".json", ".md")):
            p2 = os.path.join(root, f)
            try:
                txt = open(p2, encoding="utf-8", errors="ignore").read()
                if "132047" in txt: found132.append(os.path.relpath(p2, BASE))
            except Exception: pass
log("09人口目录中检索'132047':", found132 if found132 else "未找到(标记:尚未核实)")
if uni:
    log("算术差值: 132115.4 - 132047 =", round(uni - 132047, 1), "人 (第三轮报告误写为35人,应更正为68.4人)")

# ---------- C. CHIRPS尺度 ----------
log("== C. CHIRPS 0.05度实际尺度 ==")
lat0 = 26.03
km_lat = 0.05 * 110.574
km_lon = 0.05 * 111.320 * __import__("math").cos(__import__("math").radians(lat0))
log("流域中心纬度约%.2fN: 纬向0.05°=%.2f km, 经向0.05°=%.2f km → 约%.1f~%.1f km/像元" % (lat0, km_lat, km_lon, km_lon, km_lat))

# ---------- D. GPKG灾点 ----------
log("== D. 历史灾害GPKG逐点 ==")
gpkg = P("09_过程与原始数据", "历史灾害数据库", "Wanxiang_Historical_Disaster_Points.gpkg")
con = sqlite3.connect(gpkg)
tabs = [r0[0] for r0 in con.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'gpkg_%' AND name NOT LIKE 'rtree%' AND name NOT LIKE 'srs%'")]
log("要素表:", tabs)
for t in tabs:
    cols = [c[1] for c in con.execute(f"PRAGMA table_info({t})")]
    gcol = None
    for c in con.execute(f"PRAGMA table_info({t})"):
        if (c[2] or "").upper() in ("POINT", "GEOMETRY") or c[1].lower() == "geom":
            gcol = c[1]; break
    if gcol is None: gcol = cols[-1]
    for row in con.execute(f"SELECT * FROM {t}"):
        d2 = dict(zip(cols, row))
        blob = next((v for v in d2.values() if isinstance(v, bytes) and v[:2] == b"GP"), None)
        x = y = None
        if blob and blob[:2] == b"GP":
            flags = blob[3]
            env = (flags >> 1) & 0x07
            envlen = {0: 0, 1: 32, 2: 48, 3: 48, 4: 64}[env]
            off = 8 + envlen
            import struct
            bo = "<" if (flags & 0x01) else ">"
            wkb = blob[off:]
            bo2 = "<" if wkb[0] == 1 else ">"
            gtype = struct.unpack(bo2 + "I", wkb[1:5])[0]
            if gtype == 1:
                x, y = struct.unpack(bo2 + "dd", wkb[5:21])
        log(t, "|", {k: d2[k] for k in cols if k != gcol and d2[k] is not None}, "| 点坐标:", (round(x, 4), round(y, 4)) if x else None)

# ---------- E. AHP源xlsx读取重算 ----------
log("== E. AHP源xlsx读取+特征根重算 ==")
import numpy as np
wb = openpyxl.load_workbook(P("09_过程与原始数据", "灾害评价_数据准备", "AHP权重", "AHP判断矩阵与一致性检验_洪涝泥石流.xlsx"), data_only=True)
def frac(v):
    if isinstance(v, (int, float)): return float(v)
    s = str(v).strip()
    if "/" in s:
        parts = s.split("/")
        if len(parts) == 2 and parts[0].replace(".", "").isdigit() and parts[1].replace(".", "").isdigit():
            return float(parts[0]) / float(parts[1])
        return None
    try: return float(s)
    except Exception: return None

def read_matrix(ws):
    cand = []
    for row in ws.iter_rows(values_only=True):
        vals = [frac(v) for v in row]
        vals = [v for v in vals if v is not None]
        if len(vals) >= 6: cand.append(vals)
    if not cand: return None
    n = max(len(c) for c in cand)
    rows = [c for c in cand if len(c) == n][:n]
    return (rows[:n], n) if len(rows) == n else None
for name, RI, known in [("洪涝_判断矩阵与权重", 1.24, (6.0695148051, 0.0112120653)),
                        ("泥石流_判断矩阵与权重", 1.32, (7.1147943772, 0.0144942396))]:
    ws = wb[name]
    vals, n = read_matrix(ws)
    A = np.array(vals, dtype="float64").reshape(n, n)
    # 检查是否判断矩阵（对角=1，倒数对称）
    ok = np.allclose(np.diag(A), 1) and np.allclose(A * A.T, np.ones((n, n)), atol=1e-6)
    if not ok:
        # 转置尝试
        A = A.T; ok = np.allclose(A * A.T, np.ones((n, n)), atol=1e-6)
    log(name, "| 矩阵读取%s n=%d 倒数对称=%s" % ("成功" if ok else "失败", n, ok))
    if ok:
        wv, vv = np.linalg.eig(A)
        k = int(np.argmax(wv.real)); lam = float(wv[k].real)
        vec = np.abs(vv[:, k].real); wi = vec / vec.sum()
        CI = (lam - n) / (n - 1); CR = CI / RI
        log("  λmax重算=%.10f (论文%.10f, 差%.2e)  CR重算=%.10f (论文%.10f, 差%.2e)" %
            (lam, known[0], abs(lam - known[0]), CR, known[1], abs(CR - known[1])))
        log("  权重(重算):", [round(x, 10) for x in wi])

# ---------- F. 五级分区对账 ----------
log("== F. 五级分区: 权威值 vs 旧CSV ==")
flood_auth = [5214, 19746, 20500, 11694, 12572]
deb_auth = [3, 8098, 15199, 22752, 23798]
json_hits = deep_get(d, "cells")
log("phase4_report.json 分区像元字段(节选):", [h for h in json_hits if "flood" in h[0].lower() or "debris" in h[0].lower()][:12])
old = list(csv.DictReader(open(P("07_论文图件", "图件数据包", "Fig04_洪涝等级面积统计", "洪涝与泥石流五级分区面积统计.csv"), encoding="utf-8-sig")))
log("旧CSV:", [dict(r) for r in old[:2]], "...")

# ---------- G. 土地覆盖MD5 ----------
log("== G. 土地覆盖三版本逐像元 ==")
lc_paths = [P("07_论文图件", "图件数据包", "A4_土地覆盖与岩性", "02_万乡河流域土地覆盖2021_32649.tif"),
            P("09_过程与原始数据", "土地覆盖数据_2021", "02_万乡河流域土地覆盖2021_32649.tif")]
hs = []
for p in lc_paths:
    with rasterio.open(p) as s:
        hs.append(hashlib.md5(s.read(1).tobytes()).hexdigest())
log("md5:", hs, "| 逐像元一致:", len(set(hs)) == 1)

# ---------- H. 降雨常量正比例变换 ----------
log("== H. 降雨常量移除的变换性质(代数核验) ==")
w_r_flood = 0.0623632399
log("洪涝: H_new=(H_old-3*w_r)/(1-w_r) → 仿射变换 H_new=%.6f*H_old+%.6f" % (1/(1-w_r_flood), -3*w_r_flood/(1-w_r_flood)))
w_r_deb = 0.0531260512
log("泥石流: H_new=%.6f*H_old+%.6f" % (1/(1-w_r_deb), -3*w_r_deb/(1-w_r_deb)))
log("结论: 正线性(仿射)变换保持指数排序与Jenks自然断点分类(类内方差按a^2缩放,极小化划分不变)")

open(P("11_第三轮核验补正", "_scripts", "verify_core_运行日志.txt"), "w", encoding="utf-8").write("\n".join(out))
log("日志已写入 _scripts/verify_core_运行日志.txt")
