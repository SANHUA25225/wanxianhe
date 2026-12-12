# -*- coding: utf-8 -*-
"""
E09：危险性分级方法敏感性分析
============================
基准 = 已核验的标准Jenks五级（必须与正式分级栅格逐像元一致），不重算AHP指数。
方案（每种灾害分别）：标准Jenks5 / Jenks4 / 分位数5 / 等间距5。
- 分位数断点重复（指数值并列）时不拆分相同值，实际等级数如实记录；
- 保留各自正式有效区（洪涝69726 / 泥石流69850），NoData=255；
- A区/B区仅在标准Jenks5口径沿用原定义；其他方案输出明确标注的"上部等级交叠"
  （top1×top1、top2×top2），不与A/B混称；
- 跨方法共同尺度 = 连续指数排名：洪涝Top20%、泥石流Top20%、双Top40%交叠（同一原始指数与共同有效区）。
一致性指标（对象=像元级分类一致性，非预测准确率）：转移矩阵、变化像元/比例、Cohen's Kappa、ARI。
暴露：人口（栅格和）、建筑76要素（质心计数+几何相交面积）、道路（线-面相交长度）、
桥梁/学校/居民点（点采样方案组合栅格）。
"""
import json
import time
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import geopandas as gpd
import shapely.geometry as sg
import rasterio.features as rfeatures
from scipy.stats import pearsonr
from numba import njit

SRC = Path(r'D:\万乡河研究_最终验收版')
BASE = SRC / '12_审稿补充实验'
OUT = BASE / 'E09_分级方法敏感性'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = OUT / '_logs'
LOGD.mkdir(parents=True, exist_ok=True)

CFG = {
    'hf': str(SRC / '02_危险性评价' / 'Flood_Hazard_Index.tif'),
    'hd': str(SRC / '02_危险性评价' / 'Debris_Hazard_Index.tif'),
    'hf_cls': str(SRC / '02_危险性评价' / 'Flood_Hazard_Class_Jenks5.tif'),
    'hd_cls': str(SRC / '02_危险性评价' / 'Debris_Hazard_Class_Jenks5.tif'),
    'pop': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'pop_exposure_100m.tif'),
    'roads': str(SRC / '01_基础数据' / '道路_万乡河流域_标准_32649.shp'),
    'osm_shp': str(SRC / '09_过程与原始数据' / 'OSM建筑物与设施_2026' / '01_OSM建筑物轮廓_32649.shp'),
    'bridges': str(SRC / '01_基础数据' / '承灾体矢量' / '桥梁.shp'),
    'schools': str(SRC / '01_基础数据' / '承灾体矢量' / '学校.shp'),
    'settle': str(SRC / '01_基础数据' / '承灾体矢量' / '居民点.shp'),
    'excluded_osm_id': 1471888155, 'merged_osm_id': 1573329132,
    'A_CODES': [19, 20, 24, 25], 'B_CODES': [25],
    'pixel_area': 0.01,
}

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'e09_run.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('E09')
T0t = time.time()
log.info('E09 开始。配置: %s', json.dumps(CFG, ensure_ascii=False))

# ==================== 数据读入与核验 ====================
def read_tif(p):
    with rasterio.open(p) as ds:
        return ds.read(1), ds.transform, ds.nodata, str(ds.crs)

HF, tr, nd, _ = read_tif(CFG['hf']); VF = HF != nd
HD, tr2, nd2, _ = read_tif(CFG['hd']); VD = HD != nd2
HFf = HF.astype(np.float64); HDf = HD.astype(np.float64)
assert tr == tr2
CLS_F0, _, _, _ = read_tif(CFG['hf_cls']); CLS_D0, _, _, _ = read_tif(CFG['hd_cls'])
assert bool(((CLS_F0 != 255) == VF).all()) and bool(((CLS_D0 != 255) == VD).all())
VALID = VF & VD
n_valid = int(VALID.sum())
log.info('洪涝有效=%d, 泥石流有效=%d, 共同有效=%d', int(VF.sum()), int(VD.sum()), n_valid)
assert int(VF.sum()) == 69726 and int(VD.sum()) == 69850 and n_valid == 69726

@njit(cache=True)
def _fj(v, c, k):
    m = v.shape[0]
    N = np.cumsum(c.astype(np.float64)); S1 = np.cumsum(v * c.astype(np.float64))
    S2 = np.cumsum(v * v * c.astype(np.float64))
    D = np.full((k, m), np.inf); Bk = np.full((k, m), -1, dtype=np.int64)
    for j in range(m):
        D[0, j] = S2[j] - (S1[j] * S1[j]) / N[j]
    for kk in range(1, k):
        for j in range(kk, m):
            best = np.inf; bp = -1
            for p in range(kk - 1, j):
                n_ = N[j] - N[p]
                cost = D[kk - 1, p] + (S2[j] - S2[p]) - (S1[j] - S1[p]) ** 2 / n_
                if cost < best:
                    best = cost; bp = p
            D[kk, j] = best; Bk[kk, j] = bp
    pos = np.zeros(k - 1, dtype=np.int64); j = m - 1
    for kk in range(k - 1, 0, -1):
        pos[kk - 1] = Bk[kk, j]; j = Bk[kk, j]
    return pos

def jenks_breaks(hv, k):
    u, cnt = np.unique(hv, return_counts=True)
    pos = _fj(u, cnt.astype(np.int64), k)
    br = np.empty(k + 1); br[0] = u[0]; br[1:k] = u[pos]; br[k] = u[-1]
    return br

def classify(hv, method, k=5):
    """返回 (cls数组1..k, 断点列表, 实际级数, 备注)。hv为有效区1维值。"""
    note = ''
    if method == 'jenks':
        br = jenks_breaks(hv, k)
        cls = np.digitize(hv, br[1:k], right=True) + 1
        return cls, br, len(np.unique(cls)), note
    if method == 'quantile':
        qs = np.percentile(hv, np.linspace(0, 100, k + 1)[1:-1])
        ub = np.unique(qs)                      # 重复断点不拆分相同指数值
        if len(ub) < k - 1:
            note = f'分位数断点重复：{k-1}个目标断点合并为{len(ub)}个（指数值并列，不强行拆分）'
        br = np.concatenate([[hv.min()], ub, [hv.max()]])
        cls = np.digitize(hv, ub, right=True) + 1
        return cls, br, len(np.unique(cls)), note
    if method == 'equal':
        br = np.linspace(hv.min(), hv.max(), k + 1)
        cls = np.digitize(hv, br[1:-1], right=True) + 1
        n_empty = k - len(np.unique(cls))
        if n_empty:
            note = f'等间距有{n_empty}级无像元（指数分布偏态，如实记录）'
        return cls, br, len(np.unique(cls)), note
    raise ValueError(method)

def kappa_ari(a, b):
    """Cohen's Kappa与ARI（像元级分类一致性，非预测准确率）"""
    lab = np.unique(np.concatenate([np.unique(a), np.unique(b)]))
    lab = {v: i for i, v in enumerate(lab)}
    n = len(a)
    M = np.zeros((len(lab), len(lab)), dtype=np.int64)
    for x_, y_ in zip(a, b):
        M[lab[x_], lab[y_]] += 1
    po = np.trace(M) / n
    pe = float((M.sum(axis=1) * M.sum(axis=0)).sum()) / n / n
    kappa = (po - pe) / (1 - pe) if pe < 1 else np.nan
    sum_comb = 0.0
    from math import comb
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            sum_comb += comb(M[i, j], 2)
    ri = sum_comb
    ea = sum(comb(x_, 2) for x_ in M.sum(axis=1))
    eb = sum(comb(y_, 2) for y_ in M.sum(axis=0))
    max_ri = (ea + eb) / 2
    exp_ri = ea * eb / (n * (n - 1) / 2) if n > 1 else np.nan
    ari = (ri - exp_ri) / (max_ri - exp_ri) if max_ri > exp_ri else np.nan
    return kappa, ari

# ==================== 1. 各灾害四种方案分类 ====================
hf_v = HFf[VF]; hd_v = HDf[VD]
CLS_F0_v = CLS_F0[VF]; CLS_D0_v = CLS_D0[VD]
methods = [('Jenks5', 'jenks', 5), ('Jenks4', 'jenks', 4), ('Quantile5', 'quantile', 5), ('Equal5', 'equal', 5)]

brk_rows, area_rows, consist_rows = [], [], []
cls_store = {}
for hz, hv, base_v, vmask in [('洪涝', hf_v, CLS_F0_v, VF), ('泥石流', hd_v, CLS_D0_v, VD)]:
    for mname, mm, k in methods:
        cls, br, ncls, note = classify(hv, mm, k)
        cls_store[(hz, mname)] = (cls, ncls)
        for i in range(len(br) - 1):
            px = int((cls == i + 1).sum())
            brk_rows.append({'灾种': hz, '方案': mname, '等级': i + 1,
                             '断点下界': float(br[i]), '断点上界': float(br[i + 1]),
                             '像元数': px, '面积km2': round(px * CFG['pixel_area'], 2),
                             '占比%': round(px / len(hv) * 100, 3), '备注': note})
        area_rows.append({'灾种': hz, '方案': mname, '实际等级数': ncls,
                          **{f'{i}级px': int((cls == i).sum()) for i in range(1, 6)}})
        # 一致性 vs 基线(Jenks5)
        kap, ari = kappa_ari(base_v.astype(int), cls.astype(int))
        changed = int((base_v != cls).sum())
        # 逐等级空间重合（基准等级∩方案等级 / 并集均值口径：取总体Jaccard均值）
        ov = []
        for c_ in np.unique(base_v):
            b_ = base_v == c_
            best = 0.0
            for c2 in np.unique(cls):
                s_ = cls == c2
                u_ = b_ | s_
                best = max(best, (b_ & s_).sum() / u_.sum())
            ov.append(best)
        consist_rows.append({'灾种': hz, '方案': mname, '变化像元': changed,
                             '变化比例%': round(changed / len(hv) * 100, 3),
                             "Cohen's Kappa": round(float(kap), 4),
                             'Adjusted Rand Index': round(float(ari), 4),
                             '逐等级最佳空间重合率均值': round(float(np.mean(ov)), 4)})
        if mname == 'Jenks5':
            agree = float((cls == base_v).mean())
            assert agree == 1.0, f'{hz} Jenks5与正式栅格不一致'
            log.info('%s 标准Jenks5与正式分级栅格逐像元一致 ✓', hz)
        tm = np.zeros((5, 5), dtype=np.int64)
        for a_, b_ in zip(base_v.astype(int), cls.astype(int)):
            tm[a_ - 1, min(b_, 5) - 1] += 1
        pd.DataFrame(tm, index=[f'基准{i}级' for i in range(1, 6)],
                     columns=[f'{mname}{i}级' for i in range(1, 6)]).to_csv(
            OUT / f'E09_转移矩阵_{hz}_{mname}.csv', encoding='utf-8-sig')
        log.info('%s %s: 实际级数=%d %s Kappa=%.4f ARI=%.4f 变化=%.2f%%',
                 hz, mname, ncls, note, kap, ari, changed / len(hv) * 100)
pd.DataFrame(brk_rows).to_csv(OUT / 'E09_分类断点表.csv', index=False, encoding='utf-8-sig')
pd.DataFrame(area_rows).to_csv(OUT / 'E09_各分类方法等级面积表.csv', index=False, encoding='utf-8-sig')
pd.DataFrame(consist_rows).to_csv(OUT / 'E09_分类一致性统计.csv', index=False, encoding='utf-8-sig')

# ==================== 2. 双灾种组合（4方案） ====================
POP, _, ndp, _ = read_tif(CFG['pop']); POPv = POP != ndp
comb_grids = {}
comb_stats = []
for sname, _, _ in methods:
    k_f = cls_store[('洪涝', sname)][1]
    k_d = cls_store[('泥石流', sname)][1]
    k = min(k_f, k_d)
    CF = np.full(HF.shape, 255, dtype=np.int32); CF[VF] = cls_store[('洪涝', sname)][0]
    CD = np.full(HD.shape, 255, dtype=np.int32); CD[VD] = cls_store[('泥石流', sname)][0]
    comb = np.where(VALID, (CF - 1) * k_d + CD, 255).astype(np.int32)
    comb_grids[sname] = (comb, k_f, k_d)
    codes, cnts = np.unique(comb[VALID], return_counts=True)
    df_m = pd.DataFrame({'组合编号': codes, '像元数': cnts,
                         '面积km2': np.round(cnts * CFG['pixel_area'], 2),
                         '占比%': np.round(cnts / n_valid * 100, 4)})
    df_m.to_csv(OUT / f'E09_组合统计_{sname}.csv', index=False, encoding='utf-8-sig')
    # 组合矩阵（F×D频数）
    mat = np.zeros((k_f, k_d), dtype=np.int64)
    cfv = CF[VALID]; cdv = CD[VALID]
    for a_, b_ in zip(cfv, cdv):
        mat[a_ - 1, b_ - 1] += 1
    pd.DataFrame(mat, index=[f'F{i}' for i in range(1, k_f + 1)],
                 columns=[f'D{i}' for i in range(1, k_d + 1)]).to_csv(
        OUT / f'E09_组合矩阵_{sname}.csv', encoding='utf-8-sig')
    top5 = df_m.sort_values('像元数', ascending=False).head(5)
    comb_stats.append({'方案': sname, '实际组合类别数': int(len(codes)),
                       '理论组合数': k_f * k_d,
                       'Top5组合': '; '.join(f'{int(r.组合编号)}({int(r.像元数)}px)' for r in top5.itertuples())})
    log.info('%s 组合: 实际%d类/%d理论, Top5=%s', sname, len(codes), k_f * k_d,
             top5[['组合编号', '像元数']].to_dict('records'))
pd.DataFrame(comb_stats).to_csv(OUT / 'E09_各方案组合类别统计.csv', index=False, encoding='utf-8-sig')

# ==================== 3. 关键区域：A/B、上部交叠、连续排名尺度 ====================
def region_mask(sname, kind):
    comb, k_f, k_d = comb_grids[sname]
    if sname == 'Jenks5' and kind == 'A区':
        return np.isin(comb, CFG['A_CODES']) & VALID
    if sname == 'Jenks5' and kind == 'B区':
        return (comb == 25) & VALID
    if kind == 'top1×top1':
        return (comb == ((k_f - 1) * k_d + k_d)) & VALID
    if kind == 'top2×top2':
        m = np.zeros(HF.shape, dtype=bool)
        for f_ in range(max(1, k_f - 1), k_f + 1):
            for d_ in range(max(1, k_d - 1), k_d + 1):
                m |= (comb == (f_ - 1) * k_d + d_)
        return m & VALID
    raise ValueError(kind)

# 连续排名尺度（同一原始指数、共同有效区）
hf_flat = HFf[VALID]; hd_flat = HDf[VALID]
t20f = np.percentile(hf_flat, 80); t20d = np.percentile(hd_flat, 80)
t40f = np.percentile(hf_flat, 60); t40d = np.percentile(hd_flat, 60)
R20 = ((HFf >= t20f) & (HDf >= t20d) & VALID)
R40 = ((HFf >= t40f) & (HDf >= t40d) & VALID)
F20 = (HFf >= t20f) & VALID; D20 = (HDf >= t20d) & VALID
F40 = (HFf >= t40f) & VALID; D40 = (HDf >= t40d) & VALID
log.info('排名尺度: F-Top20=%dpx D-Top20=%dpx 双Top20交=%dpx 双Top40交=%dpx',
         int(F20.sum()), int(D20.sum()), int(R20.sum()), int(R40.sum()))

regions = [('标准Jenks5_A区(F4-5×D4-5)', region_mask('Jenks5', 'A区')),
           ('标准Jenks5_B区(F5×D5)', region_mask('Jenks5', 'B区')),
           ('Jenks4_上部等级交叠(top1×top1)', region_mask('Jenks4', 'top1×top1')),
           ('Jenks4_上部两级交叠(top2×top2)', region_mask('Jenks4', 'top2×top2')),
           ('分位数5_上部等级交叠(top1×top1)', region_mask('Quantile5', 'top1×top1')),
           ('分位数5_上部两级交叠(top2×top2)', region_mask('Quantile5', 'top2×top2')),
           ('等间距5_上部等级交叠(top1×top1)', region_mask('Equal5', 'top1×top1')),
           ('等间距5_上部两级交叠(top2×top2)', region_mask('Equal5', 'top2×top2')),
           ('连续指数_洪涝Top20', F20), ('连续指数_泥石流Top20', D20),
           ('连续指数_双Top20交叠', R20), ('连续指数_双Top40交叠', R40)]

def jacc(m1, m2):
    u_ = (m1 | m2).sum()
    return float((m1 & m2).sum() / u_) if u_ else np.nan

cmp_rows = []
for name, m_ in regions:
    row = {'区域': name, '像元数': int(m_.sum()), '面积km2': round(int(m_.sum()) * CFG['pixel_area'], 2),
           '占共同有效区%': round(int(m_.sum()) / n_valid * 100, 3),
           '与F-Top20 Jaccard': round(jacc(m_, F20), 4),
           '与D-Top20 Jaccard': round(jacc(m_, D20), 4),
           '与双Top20交叠 Jaccard': round(jacc(m_, R20), 4),
           '与双Top40交叠 Jaccard': round(jacc(m_, R40), 4)}
    cmp_rows.append(row)
df_cmp = pd.DataFrame(cmp_rows)
df_cmp.to_csv(OUT / 'E09_AB区与连续指数排名尺度比较.csv', index=False, encoding='utf-8-sig')
log.info('区域比较:\n%s', df_cmp.to_string())

# ==================== 4. 暴露统计（人口/建筑/道路/设施） ====================
def buildings_76():
    from shapely import make_valid
    from shapely.ops import unary_union
    g = gpd.read_file(CFG['osm_shp']); g['OSM_ID'] = g['OSM_ID'].astype('int64')
    excl = g.index[g['OSM_ID'] == CFG['excluded_osm_id']].tolist()
    mrg = g.index[g['OSM_ID'] == CFG['merged_osm_id']].tolist()
    mg = make_valid(unary_union(g.loc[mrg].geometry.values))
    keep = g.drop(index=excl + mrg[1:])
    rows = []
    for _, r in keep.iterrows():
        rows.append({'geometry': mg if r['OSM_ID'] == CFG['merged_osm_id'] else make_valid(r.geometry)})
    return gpd.GeoDataFrame(rows, crs=g.crs), g

g76, g_all = buildings_76()
roads = gpd.read_file(CFG['roads'])
fac = {}
for nm, p in [('桥梁', CFG['bridges']), ('学校', CFG['schools']), ('居民点', CFG['settle'])]:
    g_ = gpd.read_file(p).to_crs(g_all.crs)
    fac[nm] = g_

def region_exposure(name, m_):
    px = int(m_.sum())
    pop_s = float(POP[m_ & POPv].sum())
    # 建筑质心归属
    bcnt = 0
    pts = g76.geometry.centroid
    for pt in pts:
        col = int((pt.x - tr.c) // 100.0); row = int((tr.f - pt.y) // 100.0)
        if 0 <= row < m_.shape[0] and 0 <= col < m_.shape[1] and m_[row, col]:
            bcnt += 1
    # 建筑相交面积与道路长度：多边形化区域
    shapes = list(rfeatures.shapes(m_.astype(np.uint8), mask=m_, transform=tr, connectivity=4))
    gpoly = gpd.GeoDataFrame(geometry=[sg.shape(g_) for g_, _ in shapes], crs=g_all.crs)
    sidx = gpoly.sindex
    barea = 0.0
    for geom in g76.geometry:
        hits = gpoly.iloc[list(sidx.query(geom, predicate='intersects'))]
        for gm2 in hits.geometry:
            barea += geom.intersection(gm2).area
    rl = 0.0
    for geom in roads.geometry:
        hits = gpoly.iloc[list(sidx.query(geom, predicate='intersects'))]
        for gm2 in hits.geometry:
            rl += geom.intersection(gm2).length
    fcnt = {}
    for nm, g_ in fac.items():
        c = 0
        for pt in g_.geometry.centroid:
            col = int((pt.x - tr.c) // 100.0); row = int((tr.f - pt.y) // 100.0)
            if 0 <= row < m_.shape[0] and 0 <= col < m_.shape[1] and m_[row, col]:
                c += 1
        fcnt[nm] = c
    return {'区域': name, '像元数': px, '面积km2': round(px * CFG['pixel_area'], 2),
            '人口': round(pop_s, 1), '建筑数_质心': bcnt, '建筑相交面积m2': round(barea, 1),
            '道路长度km': round(rl / 1000, 3), '桥梁数': fcnt['桥梁'],
            '学校数': fcnt['学校'], '居民点数': fcnt['居民点']}

expo_rows = [region_exposure(name, m_) for name, m_ in regions]
df_expo = pd.DataFrame(expo_rows)
df_expo.to_csv(OUT / 'E09_暴露变化表.csv', index=False, encoding='utf-8-sig')
log.info('暴露统计:\n%s', df_expo.to_string())

# ==================== 5. 数据质量核验 ====================
checks = {
    '洪涝有效像元': int(VF.sum()), '泥石流有效像元': int(VD.sum()), '共同有效像元': n_valid,
    '标准Jenks5与正式栅格逐像元一致': '洪涝/泥石流均一致',
    '正式栅格与指数未被修改': True,
    '分位数断点说明': {f"{b['灾种']}_{b['方案']}": b['备注']
                  for b in brk_rows if b.get('备注')},
    '耗时秒': round(time.time() - T0t, 1),
}
(OUT / 'E09_数据质量核验.json').write_text(json.dumps(checks, ensure_ascii=False, indent=2, default=str),
                                           encoding='utf-8')
log.info('E09 完成 %.1fs', time.time() - T0t)
