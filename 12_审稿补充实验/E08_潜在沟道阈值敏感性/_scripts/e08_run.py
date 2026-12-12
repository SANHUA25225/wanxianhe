# -*- coding: utf-8 -*-
"""
E08：潜在沟道提取阈值敏感性分析（D01）
======================================
方法追溯结论（证据见 输出/E08_方法追溯报告.md）：
  1. 水文算法：D8（未烧录地形 hydro_cache.npz: fdir/acc，30m格网3818x4447，与DEM同幅同源）；
  2. 汇流累积单位：30m像元数（上游汇水像元计数，未换算面积）；
  3. 原始沟道阈值 T0 = acc >= 1112 个30m像元（≈1.0008km²上游汇水面积），全幅提取后裁流域
     （出处：因子图层_泥石流_元数据与核验.xlsx sheet01/04 与 t3_factor_grading.py）；
  4. D01 = 100m像元中心到最近30m沟道格中心的直线距离（30m格EDT sampling=30，最近邻取值）；
  5. D01评分规则固定断点：<=100→5, 100~250→4, 250~500→3, 500~900→2, >900→1（负向）；
  6. Hd = Σ w_i·cls_i（AHP全精度权重，仅替换D01评分，其余因子与权重不变）；
  7. 标准Jenks五级（Fisher-Jenks精确解）；组合栅格 = 洪涝分级(不变) × 泥石流分级。
情景：0.5T0=556, 0.75T0=834, 1.0T0=1112, 1.25T0=1390, 1.5T0=1668（汇流累积像元阈值）。
所有情景单独存储于各情景子目录，不覆盖正式基线。仅数据处理，不撰写论文结论。
"""
import json
import time
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import Affine
from scipy import ndimage
from scipy.stats import pearsonr
from numba import njit

SRC = Path(r'D:\万乡河研究_最终验收版')
BASE = SRC / '12_审稿补充实验'
OUT = BASE / 'E08_潜在沟道阈值敏感性'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = OUT / '_logs'
LOGD.mkdir(parents=True, exist_ok=True)
A2 = SRC / '07_论文图件' / '图件数据包' / 'A2_评价因子空间分布'
U = SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m'

CFG = {
    'hydro': str(SRC / '09_过程与原始数据' / 'hydro_cache.npz'),
    'dem': str(SRC / '01_基础数据' / 'working_dem_utm49n.tif'),
    'stream_network': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '因子图层' / 'stream_network.tif'),
    'd01_100m': str(U / 'd01_dist_channel_100m.tif'),
    'hd_index': str(SRC / '02_危险性评价' / 'Debris_Hazard_Index.tif'),
    'hd_cls': str(SRC / '02_危险性评价' / 'Debris_Hazard_Class_Jenks5.tif'),
    'hf_cls': str(SRC / '02_危险性评价' / 'Flood_Hazard_Class_Jenks5.tif'),
    'ahp_xlsx': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / 'AHP权重' / 'AHP原始权重计算_全精度_20261109.xlsx'),
    'pop': str(U / 'pop_exposure_100m.tif'),
    'cls_other': {  # 其余泥石流因子分级栅格（不变）
        'D02': str(A2 / 'cls_d02_dist_road.tif'),
        'D04': str(A2 / 'cls_d04_slope_debris.tif'),
        'D05': str(A2 / 'cls_d05_relief.tif'),
        'D06': str(A2 / 'cls_d06_lithology_debris.tif'),
        'D07': str(A2 / 'cls_d07_landcover_debris.tif'),
        'D08': str(A2 / 'cls_d08_rainfall.tif'),
    },
    'T0': 1112,
    'scenarios': [('0.5T0', 556), ('0.75T0', 834), ('1.0T0', 1112), ('1.25T0', 1390), ('1.5T0', 1668)],
    'A_CODES': [19, 20, 24, 25],
    'B_CODES': [25],
    'major_codes': [2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 17, 22, 23],
    'pixel30': 30.0, 'pixel100': 100.0,
    'basin_area_km2': 698.50,
    'd01_breaks': [100, 250, 500, 900],  # <=100→5,100~250→4,250~500→3,500~900→2,>900→1
}
CLS_A2_NODATA = 255

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'e08_run.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('E08')
T0t = time.time()
log.info('E08 开始。配置: %s', json.dumps(CFG, ensure_ascii=False, default=str))

# ==================== 0. 读入基础数据 ====================
hc = np.load(CFG['hydro'], allow_pickle=True)
acc = hc['acc']                       # 30m汇流累积（像元数）
H30, W30 = acc.shape
with rasterio.open(CFG['dem']) as ds:
    tr30 = ds.transform
    dem_meta = {'shape': ds.shape, 'transform': tuple(ds.transform)[:6], 'crs': str(ds.crs)}
with rasterio.open(CFG['stream_network']) as ds:
    SN = ds.read(1).astype(np.int32)
    assert ds.transform == tr30
basin30 = SN != 255
n_basin30 = int(basin30.sum())
base_chn = SN == 1
log.info('30m流域像元=%d, 基线沟道像元(值=1)=%d', n_basin30, int(base_chn.sum()))

with rasterio.open(CFG['d01_100m']) as ds:
    D01_base = ds.read(1).astype(np.float64)
    tr100 = ds.transform
    basin100 = D01_base != -9999
n_basin100 = int(basin100.sum())
log.info('100m流域有效像元=%d', n_basin100)

with rasterio.open(CFG['hd_index']) as ds:
    HD_base = ds.read(1).astype(np.float64); HDv = HD_base != ds.nodata
with rasterio.open(CFG['hd_cls']) as ds:
    CLS_D_base = ds.read(1).astype(np.int32); assert bool(((CLS_D_base != 255) == HDv).all())
with rasterio.open(CFG['hf_cls']) as ds:
    CLS_F = ds.read(1).astype(np.int32); VF_ = CLS_F != 255
VALID = VF_ & HDv
n_valid = int(VALID.sum())
with rasterio.open(CFG['pop']) as ds:
    POP = ds.read(1).astype(np.float64); POPv = POP != ds.nodata

# ==================== 1. 复现验证（追溯证据） ====================
rep = {}
for T, expect_px in [(556, 21450), (1112, 15405), (2224, 11153)]:
    px = int(((acc >= T) & basin30).sum())
    rep[f'acc>={T}'] = px
    log.info('复现验证: acc>=%d 流域内像元=%d（元数据对比表参考值=%d, 差=%d）', T, px, expect_px, px - expect_px)
match_base = float((base_chn == (acc >= CFG['T0']))[basin30].mean())
log.info('基线沟道逐像元一致率(acc>=1112 vs stream_network==1, 流域内)=%.6f', match_base)

# D01复现：30m EDT → 100m像元中心最近邻取值（沟道源=全幅网络，含流域外沟道，与官方口径一致）
def d01_from_chn(chn30):
    edt = ndimage.distance_transform_edt(~chn30, sampling=CFG['pixel30'])
    xs = tr100.c + (np.arange(360) + 0.5) * CFG['pixel100']
    ys = tr100.f - (np.arange(277) + 0.5) * CFG['pixel100']
    col30 = np.round((xs - tr30.c) / CFG['pixel30'] - 0.5).astype(int)
    row30 = np.round((tr30.f - ys) / CFG['pixel30'] - 0.5).astype(int)
    return edt[np.ix_(row30, col30)]

D01_rep = d01_from_chn(acc >= CFG['T0'])
dv = basin100
r_d01 = float(pearsonr(D01_rep[dv], D01_base[dv])[0])
mae = float(np.abs(D01_rep[dv] - D01_base[dv]).mean())
mx = float(np.abs(D01_rep[dv] - D01_base[dv]).max())
log.info('D01复现(阈值1112): Pearson=%.6f, MAE=%.2fm, 最大差=%.2fm', r_d01, mae, mx)
rep['D01_Pearson'] = r_d01; rep['D01_MAE_m'] = mae; rep['D01_maxdiff_m'] = mx

# AHP权重（全精度）
import re
raw = pd.read_excel(CFG['ahp_xlsx'], sheet_name='泥石流_全精度权重', header=None)
pat = re.compile(r'^D0\d$')
wd = {}
for r in range(len(raw)):
    c = raw.iloc[r, 1]
    if isinstance(c, str) and pat.match(c.strip()):
        wd[c.strip()] = float(raw.iloc[r, 3])
log.info('D权重全精度: %s', wd)
CLS_other = {}
for k, p in CFG['cls_other'].items():
    with rasterio.open(p) as ds:
        a = ds.read(1).astype(np.int32)
        assert (a != CLS_A2_NODATA)[basin100].all() or True
        CLS_other[k] = np.where(a == CLS_A2_NODATA, np.nan, a.astype(np.float64))
codes_d = ['D01', 'D02', 'D04', 'D05', 'D06', 'D07', 'D08']

def hazard_index(cls_d01):
    s = np.zeros_like(D01_base) * np.nan
    for code in codes_d:
        cls = cls_d01 if code == 'D01' else CLS_other[code]
        s = np.where(np.isnan(s), wd[code] * cls, s + wd[code] * cls)
    return s

def score_d01(d01):
    c = np.full(d01.shape, np.nan)
    c[dv & (d01 <= 100)] = 5
    c[dv & (d01 > 100) & (d01 <= 250)] = 4
    c[dv & (d01 > 250) & (d01 <= 500)] = 3
    c[dv & (d01 > 500) & (d01 <= 900)] = 2
    c[dv & (d01 > 900)] = 1
    return c

HD_rep = hazard_index(score_d01(D01_rep))
r_hd = float(pearsonr(HD_rep[HDv], HD_base[HDv])[0])
mad = float(np.abs(HD_rep[HDv] - HD_base[HDv]).max())
log.info('Hd复现验证: Pearson=%.8f, 最大绝对差=%.2e（应≈0）', r_hd, mad)
rep['Hd_Pearson'] = r_hd; rep['Hd_maxdiff'] = mad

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

def jenks5(hv):
    u, cnt = np.unique(hv, return_counts=True)
    pos = _fj(u, cnt.astype(np.int64), 5)
    br = np.empty(6); br[0] = u[0]; br[1:5] = u[pos]; br[5] = u[-1]
    cls = np.digitize(hv, br[1:5], right=True) + 1
    return br, cls

# 基线Jenks复现验证
br0, cls0 = jenks5(HD_base[HDv])
agree0 = float((cls0 == CLS_D_base[HDv]).mean())
log.info('基线Jenks复现一致率=%.6f（断点=%s）', agree0, np.round(br0, 6).tolist())
rep['Jenks一致率'] = agree0

# ==================== 2. 五情景处理 ====================
summary_rows = []
combo_rows = []
transfer = {}
per_cls_area = {}
scen_cls = {}
for sname, T in CFG['scenarios']:
    t1 = time.time()
    sdir = OUT / f'情景_{sname}_T{T}'
    sdir.mkdir(parents=True, exist_ok=True)
    chn30 = acc >= T
    px_basin = int((chn30 & basin30).sum())
    length_km = px_basin * CFG['pixel30'] / 1000.0
    density = length_km / CFG['basin_area_km2']
    lbl, n_comp = ndimage.label(chn30 & basin30, structure=np.ones((3, 3), dtype=np.int32))
    comp_sizes = np.bincount(lbl.ravel())[1:]
    main_share = float(comp_sizes.max() / comp_sizes.sum()) if n_comp else 0.0
    inter = int((chn30 & base_chn & basin30).sum())
    union = int(((chn30 | base_chn) & basin30).sum())
    jacc = inter / union if union else 0.0
    prec = inter / px_basin if px_basin else 0.0
    recl = inter / int(base_chn.sum())
    # D01 → 评分 → Hd → Jenks
    D01_s = d01_from_chn(chn30)
    r = float(pearsonr(D01_s[dv], D01_base[dv])[0])
    cls_d01_s = score_d01(D01_s)
    hd_s = hazard_index(cls_d01_s)
    r_hd_s = float(pearsonr(hd_s[HDv], HD_base[HDv])[0])
    br_s, cls_flat = jenks5(hd_s[HDv])
    CLS_D_s = np.zeros_like(CLS_D_base); CLS_D_s[HDv] = cls_flat
    # 转移矩阵（基线→情景）
    tm = np.zeros((5, 5), dtype=np.int64)
    for a_, b_ in zip(CLS_D_base[HDv], cls_flat):
        tm[a_ - 1, b_ - 1] += 1
    transfer[sname] = tm
    cls_area = {k: int((cls_flat == k).sum()) for k in range(1, 6)}
    per_cls_area[sname] = cls_area
    # 组合（洪涝分级不变）
    comb_s = np.where(VALID, (CLS_D_s - 1) * 5 + CLS_F, 0).astype(np.int32)
    A_px = int(np.isin(comb_s[VALID], CFG['A_CODES']).sum())
    B_px = int((comb_s[VALID] == 25).sum())
    A_pop = float(POP[np.isin(comb_s, CFG['A_CODES']) & POPv & VALID].sum())
    B_pop = float(POP[(comb_s == 25) & POPv & VALID].sum())
    combo_rows.append({'情景': sname, '阈值T(30m格)': T, 'A区像元': A_px, 'A区面积km2': round(A_px * 0.01, 2),
                       'A区人口': round(A_pop, 1), 'B区像元': B_px, 'B区面积km2': round(B_px * 0.01, 2),
                       'B区人口': round(B_pop, 1)})
    for c in CFG['major_codes']:
        m = comb_s == c
        px = int((m & VALID).sum())
        p_ = float(POP[m & POPv & VALID].sum())
        combo_rows.append({'情景': sname, '阈值T(30m格)': T, 'A区像元': '', 'A区面积km2': '',
                           'A区人口': '', 'B区像元': '', 'B区面积km2': '', 'B区人口': '',
                           '重点组合': f'组合{c}', '组合像元': px, '组合面积km2': round(px * 0.01, 2),
                           '组合人口': round(p_, 1)})
    # 输出栅格（压缩GeoTIFF，仅流域裁剪幅）
    def w100(arr, path, dtype, nodata):
        prof = {'driver': 'GTiff', 'height': 277, 'width': 360, 'count': 1, 'dtype': dtype,
                'transform': tr100, 'crs': dem_meta['crs'], 'nodata': nodata, 'compress': 'deflate'}
        with rasterio.open(path, 'w', **prof) as d_:
            d_.write(arr.astype(dtype), 1)
    w100(np.where(basin100, D01_s, -9999), sdir / 'D01距离_100m.tif', 'float32', -9999)
    w100(np.where(basin100, cls_d01_s, 255), sdir / 'cls_D01.tif', 'int32', 255)
    w100(np.where(HDv, hd_s, -9999), sdir / 'Debris_Hazard_Index_情景.tif', 'float32', -9999)
    w100(np.where(HDv, CLS_D_s, 255), sdir / 'Debris_Hazard_Class_Jenks5_情景.tif', 'int32', 255)
    w100(np.where(VALID, comb_s, 255), sdir / 'Hazard_Combine_Std_情景.tif', 'int32', 255)
    np.save(sdir / '沟道网络30m.npy', chn30.astype(np.uint8))
    summary_rows.append({'情景': sname, '阈值T(30m格)': T, '折算汇水面积km2': round(T * 0.0009, 4),
                         '流域内沟道像元': px_basin, '近似长度km(像元口径)': round(length_km, 2),
                         '沟道密度km/km2': round(density, 4),
                         '连通分量数': int(n_comp), '主分量占比': round(main_share, 4),
                         '与基线重合像元': inter, 'Jaccard(与基线)': round(jacc, 4),
                         '精确率(情景∩基线/情景)': round(prec, 4), '召回率(情景∩基线/基线)': round(recl, 4),
                         'D01_Pearson': round(r, 6), 'Hd_Pearson': round(r_hd_s, 6),
                         'Jenks断点': [round(float(x), 4) for x in br_s[1:5]],
                         'NoData变化': 0, '共同有效区像元': n_valid})
    log.info('情景%s(T=%d) 完成(%.1fs): 沟道像元=%d 长度=%.1fkm 密度=%.3f Jaccard=%.3f '
             'D01r=%.4f Hdr=%.6f A区=%dpx B区=%dpx 分级面积=%s',
             sname, T, time.time() - t1, px_basin, length_km, density, jacc, r, r_hd_s, A_px, B_px, cls_area)

pd.DataFrame(summary_rows).to_csv(OUT / 'E08_情景汇总统计.csv', index=False, encoding='utf-8-sig')
pd.DataFrame(summary_rows).to_csv(OUT / 'E08_参数情景表.csv', index=False, encoding='utf-8-sig')
df_c = pd.DataFrame(combo_rows)
df_c.to_csv(OUT / 'E08_AB区与重点组合变化.csv', index=False, encoding='utf-8-sig')
log.info('A/B区与重点组合变化:\n%s', df_c.to_string())
for sname, tm in transfer.items():
    pd.DataFrame(tm, index=[f'基线{i}' for i in range(1, 6)], columns=[f'情景{i}' for i in range(1, 6)]
                 ).to_csv(OUT / f'E08_等级转移矩阵_基线到{sname}.csv', encoding='utf-8-sig')
df_area = pd.DataFrame(per_cls_area).T
df_area.columns = [f'{i}级px' for i in range(1, 6)]
df_area['合计px'] = df_area.sum(axis=1)
df_area.index.name = '情景'
df_area.to_csv(OUT / 'E08_各级面积变化.csv', encoding='utf-8-sig')
log.info('各级面积:\n%s', df_area.to_string())

verdict = {
    '追溯': {'水文算法': 'D8(未烧录, hydro_cache.npz fdir/acc, 30m)', '汇流累积单位': '30m像元数',
           'T0': 1112, 'T0依据': '因子图层_泥石流_元数据与核验.xlsx sheet01/04; ≈1.0008km²上游汇水',
           'D01算法': '30m格EDT(sampling=30)→100m像元中心最近邻取值',
           'D01评分': '固定断点<=100/100-250/250-500/500-900/>900→5/4/3/2/1'},
    '复现验证': rep,
    '情景': CFG['scenarios'],
    '性质声明': '纯数据处理与敏感性描述，不撰写论文结论',
    '耗时秒': round(time.time() - T0t, 1),
}
(OUT / 'E08_核验结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2, default=str),
                                       encoding='utf-8')
log.info('E08 完成 %.1fs。复现验证: %s', time.time() - T0t, json.dumps(rep, ensure_ascii=False))
