# -*- coding: utf-8 -*-
"""
第二轮-05：E03 人口/建筑零值统计更新（标准Jenks组合口径）
========================================================
保留（与组合分类无关、第一轮已核验的结论，本轮仅复核引用）：
  - 人口栅格网格对齐核验（组合/人口/土地覆盖/高程 100m 同网格）；
  - GHS-POP 原生格网总体核验（流域人口 132047，原生 Mollweide 口径）；
  - 统一栅格 pop_exposure 与 01_基础数据 人口栅格逐像元一致；
  - NoData 核验（人口/土地覆盖/高程 nodata=-9999）。
重新生成（随新组合栅格）：
  - 各组合人口零值统计（总量/均值/最大/零值比例/NoData）；
  - 各组合土地覆盖统计（f07 100m 类别构成 + WorldCover 10m 建成区交叉核验）；
  - 各组合高程统计；
  - 各组合道路距离统计（100m 格网 EDT）；
  - 建筑核验表（新组合相交拆分面积与 76 要素归属，衔接 R2-03）。
异常仅记录，不修改任何正式数据。
"""
import json
import time
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
import zipfile
from scipy import ndimage

SRC = Path(r'D:\万乡河研究_最终验收版')
BASE = SRC / '12_审稿补充实验' / '00_标准Jenks口径统一与下游重算'
OUT = BASE / '05_E03人口建筑统计更新'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = BASE / '_logs'
COMBO_TIF = BASE / '02_双灾种组合重算' / 'Hazard_Combine_Std.tif'

CFG = {
    'combo_tif': str(COMBO_TIF),
    'pop_100m': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'pop_exposure_100m.tif'),
    'lc_100m': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'f07_landcover_100m.tif'),
    'dem_100m': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'f05_elevation_100m.tif'),
    'ghs_zip': str(SRC / '09_过程与原始数据' / '人口数据_2020' / '源数据' / 'GHS_POP_E2020_GLOBE_R2023A_54009_100_V1_0_R6_C29.zip'),
    'pop_01': str(SRC / '01_基础数据' / '万乡河流域_人口栅格_2020_100m_32649.tif'),
    'basin_shp': str(SRC / '01_基础数据' / '万乡河流域边界_32649.shp'),
    'road_shp': str(SRC / '01_基础数据' / '道路_万乡河流域_标准_32649.shp'),
    'wc10m': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '论文依据交付包_20261108' / '02_岩性与土地覆盖' / 'A05_土地覆盖' / '万乡河流域土地覆盖2021_10m_32649.tif'),
    'bldg_inter_detail': str(BASE / '03_承灾体暴露重算' / 'R2_建筑与新组合相交明细.csv'),
    'bldg_76': str(BASE / '03_承灾体暴露重算' / 'R2_76建筑要素新组合归属.csv'),
    'old_pop_csv': str(SRC / '03_组合危险性' / 'Population_By_Combine.csv'),
    'WC_BUILT_CLASS': 50,
    'PIX_AREA_KM2': 0.01,
}

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r2_05_e03_update.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('R2-05')
T0 = time.time()
log.info('R2-05 开始')

def read_tif(p):
    with rasterio.open(p) as ds:
        a = ds.read(1)
        meta = {'crs': str(ds.crs), 'transform': tuple(ds.transform)[:6],
                'shape': (ds.height, ds.width), 'nodata': ds.nodata}
    return a, meta

combo, m_comb = read_tif(CFG['combo_tif'])
pop, m_pop = read_tif(CFG['pop_100m'])
lc, m_lc = read_tif(CFG['lc_100m'])
dem, m_dem = read_tif(CFG['dem_100m'])
pop01, m_pop01 = read_tif(CFG['pop_01'])

# ---- 保留项复核1：网格对齐 ----
align = {'Hazard_Combine_Std': m_comb, 'pop_exposure_100m': m_pop,
         'f07_landcover_100m': m_lc, 'f05_elevation_100m': m_dem, '01_人口栅格': m_pop01}
ref = m_comb
align_ok = all(m['crs'] == ref['crs'] and m['shape'] == ref['shape']
               and m['transform'] == ref['transform'] for m in align.values())
log.info('网格对齐复核(5张100m栅格): %s', align_ok)
assert align_ok
combo_v = combo.astype(np.int32)
comb_mask = combo != 255

# ---- 保留项复核2：GHS-POP 原生格网总体核验 ----
with zipfile.ZipFile(CFG['ghs_zip']) as zf:
    inner = [n for n in zf.namelist() if n.lower().endswith('.tif')][0]
vsi = f"zip://{Path(CFG['ghs_zip']).as_posix()}!{inner}"
basin_gdf = gpd.read_file(CFG['basin_shp'])
MOLL = '+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs'
with rasterio.open(vsi) as ds:
    from rasterio.windows import from_bounds
    b54009 = basin_gdf.to_crs(MOLL).total_bounds
    win = from_bounds(*b54009, transform=ds.transform).round_offsets().round_lengths()
    raw = ds.read(1, window=win)
    wtr = ds.window_transform(win)
    raw_nd = ds.nodata
g54009 = basin_gdf.to_crs(MOLL)
gm = g54009.union_all() if hasattr(g54009, 'union_all') else g54009.unary_union
from rasterio.features import rasterize
msk = rasterize([(gm, 1)], out_shape=raw.shape, transform=wtr, fill=0, all_touched=False).astype(bool)
rv = raw.astype('float64')
if raw_nd is not None:
    rv[raw == raw_nd] = np.nan
ghs_native_sum = float(np.nansum(rv[msk]))
log.info('GHS-POP 原生格网流域人口合计=%.1f（权威引用值 132047，第一轮一致口径复核）', ghs_native_sum)

# ---- 保留项复核3：统一栅格与01版人口栅格一致性 ----
same_pop01 = (pop01.shape == pop.shape) and np.allclose(
    np.where(pop01 == -9999, -9999, pop01), np.where(pop == -9999, -9999, pop),
    rtol=0, atol=1e-4, equal_nan=False)
log.info('统一栅格 pop_exposure 与 01_基础数据 人口栅格逐像元一致: %s', same_pop01)

pop_valid = pop != -9999
pop_total_100 = float(pop[comb_mask & pop_valid].sum())
log.info('组合区内人口总量=%.1f（与 R2-03 一致）', pop_total_100)

# ---- 重新生成：各组合统计 ----
road_gdf = gpd.read_file(CFG['road_shp'])
road_ras = rasterize([(g, 1) for g in road_gdf.geometry], out_shape=m_comb['shape'],
                     transform=m_comb['transform'], fill=0, all_touched=True).astype(bool)
dist_m = ndimage.distance_transform_edt(~road_ras) * 100.0

old_pop = pd.read_csv(CFG['old_pop_csv'])
old_pop = old_pop[old_pop['Value'].astype(str) != '合计']
old_pop_total = float(old_pop['人口SUM'].sum())

rows_pop, rows_lc, rows_dem, rows_road = [], [], [], []
for c in range(1, 26):
    m = combo_v == c
    n_px = int(m.sum())
    mv = m & pop_valid
    vals = pop[mv]
    zero = int((vals == 0).sum())
    rows_pop.append({'组合编号': c, '洪涝等级': (c - 1) // 5 + 1, '泥石流等级': (c - 1) % 5 + 1,
                     '像元数': n_px, '面积km2': round(n_px * CFG['PIX_AREA_KM2'], 2),
                     '有效人口像元': int(mv.sum()), 'NoData像元': int(m.sum() - mv.sum()),
                     '零值像元数': zero, '零值比例': round(zero / max(int(mv.sum()), 1), 4),
                     '人口合计': round(float(vals.sum()), 1),
                     '人口均值': round(float(vals.mean()), 4) if mv.sum() else None,
                     '人口最大值': round(float(vals.max()), 2) if mv.sum() else None})
    lvals = lc[m & (lc != -9999)].astype(int)
    lc_counts = {int(k): int(v) for k, v in zip(*np.unique(lvals, return_counts=True))}
    built100 = lc_counts.get(50, 0)
    row_lc = {'组合编号': c, '有效像元': int(lvals.size),
              '建成区50_像元': built100, '建成区50_比例': round(built100 / max(lvals.size, 1), 4)}
    for k in [10, 30, 40, 60, 80]:
        row_lc[f'类别{k}'] = lc_counts.get(k, 0)
    rows_lc.append(row_lc)
    dvals = dem[m & (dem != -9999)].astype('float64')
    rows_dem.append({'组合编号': c, '有效像元': int(dvals.size),
                     '高程均值m': round(float(dvals.mean()), 1),
                     '高程最小m': round(float(dvals.min()), 1),
                     '高程最大m': round(float(dvals.max()), 1)})
    dv = dist_m[m]
    rows_road.append({'组合编号': c, '像元数': n_px,
                      '距路均值m': round(float(dv.mean()), 1),
                      '距路中位数m': round(float(np.median(dv)), 1),
                      '距路最大m': round(float(dv.max()), 1),
                      '距路<=300m像元': int((dv <= 300).sum())})

df_pop = pd.DataFrame(rows_pop)
df_lc = pd.DataFrame(rows_lc)
df_dem = pd.DataFrame(rows_dem)
df_road = pd.DataFrame(rows_road)

# WorldCover 10m 建成区交叉核验
with rasterio.open(CFG['wc10m']) as ds:
    wc = ds.read(1).astype(np.int32)
    wc_tr = ds.transform
valid_wc = wc != 255
rows_g, colsw = np.indices(wc.shape)
xs = wc_tr.c + wc_tr.a * (colsw + 0.5)
ys = wc_tr.f + wc_tr.e * (rows_g + 0.5)
cc = np.floor((xs - m_comb['transform'][2]) / 100).astype(np.int64)
rr = np.floor((m_comb['transform'][5] - ys) / 100).astype(np.int64)
in_grid = (cc >= 0) & (cc < 360) & (rr >= 0) & (rr < 277)
comb_at_wc = np.zeros(wc.shape, dtype=np.int32)
comb_at_wc[in_grid] = combo_v[rr[in_grid], cc[in_grid]]
comb_at_wc[comb_at_wc == 0] = 0
rows_wc = []
for c in range(1, 26):
    sel = comb_at_wc == c
    ntot = int((sel & valid_wc).sum())
    nbuilt = int((sel & valid_wc & (wc == CFG['WC_BUILT_CLASS'])).sum())
    rows_wc.append({'组合编号': c, 'WC10m有效像元': ntot, 'WC10m建成区像元': nbuilt,
                    'WC10m建成区比例': round(nbuilt / max(ntot, 1), 4)})
df_lc = df_lc.merge(pd.DataFrame(rows_wc), on='组合编号')

df_pop.to_csv(OUT / 'R2_E03_各组合人口零值统计.csv', index=False, encoding='utf-8-sig')
df_lc.to_csv(OUT / 'R2_E03_各组合土地覆盖统计.csv', index=False, encoding='utf-8-sig')
df_dem.to_csv(OUT / 'R2_E03_各组合高程统计.csv', index=False, encoding='utf-8-sig')
df_road.to_csv(OUT / 'R2_E03_各组合道路距离统计.csv', index=False, encoding='utf-8-sig')
log.info('四张逐组合统计 CSV 已写出')

# ---- 建筑核验表（衔接 R2-03 相交明细与 76 要素归属） ----
inter = pd.read_csv(CFG['bldg_inter_detail'])
b76 = pd.read_csv(CFG['bldg_76'])
per_combo = inter.groupby('组合编号').agg(相交要素数=('OSM_ID', 'nunique'),
                                     相交面积m2=('相交面积m2', 'sum')).reset_index()
own = b76.groupby('组合_质心').size().reset_index(name='质心归属要素数')
old_pop_map = {int(r['Value']): float(r['人口SUM']) for _, r in old_pop.iterrows()}
rows_b = []
for c in range(1, 26):
    pc = per_combo[per_combo['组合编号'] == c]
    oc = own[own['组合_质心'] == c]
    rows_b.append({'组合编号': c,
                   '相交要素数': int(pc['相交要素数'].iloc[0]) if len(pc) else 0,
                   '相交面积m2': round(float(pc['相交面积m2'].iloc[0]), 1) if len(pc) else 0.0,
                   '质心归属要素数': int(oc['质心归属要素数'].iloc[0]) if len(oc) else 0})
df_b = pd.DataFrame(rows_b)
df_b.to_csv(OUT / 'R2_E03_建筑核验表_标准口径.csv', index=False, encoding='utf-8-sig')
log.info('建筑核验表:\n%s', df_b.to_string())

# ---- 自动核验表 ----
checks = []
def add_check(name, got, ref_, tol):
    ok = abs(got - ref_) <= tol
    checks.append({'核验项': name, '计算值': got, '参考值': ref_, '绝对差': round(abs(got - ref_), 4),
                   '容差': tol, '通过': ok})
    log.info('核验 %-42s 计算=%s 参考=%s 通过=%s', name, got, ref_, ok)

add_check('组合区内人口合计', pop_total_100, old_pop_total, 0.5)
add_check('GHS原生格网流域人口(引用132047)', round(ghs_native_sum, 0), 132047, 1.0)
add_check('各组合人口合计之和', float(df_pop['人口合计'].sum()), pop_total_100, 0.5)
px_map = dict(zip(df_pop['组合编号'], df_pop['像元数']))
for c, refkm in [(25, 1.57), (23, 26.45), (13, 32.11), (3, 91.09)]:
    add_check(f'组合{c}面积km2', px_map[c] * 0.01, refkm, 0.01)
add_check('建成区但零人口像元(记录)',
          float((comb_mask & pop_valid & (pop == 0) & (lc == 50)).sum()), 0.0, 0.0)  # 仅记录
df_chk = pd.DataFrame(checks)
df_chk.to_csv(OUT / 'R2_E03_自动核验表.csv', index=False, encoding='utf-8-sig')

verdict = {
    '保留项复核': {'网格对齐(5张100m栅格)': bool(align_ok),
               '统一栅格与01版人口栅格逐像元一致': bool(same_pop01),
               'GHS原生格网流域人口': ghs_native_sum,
               'GHS权威引用值': 132047},
    '组合区内人口总量': pop_total_100,
    '旧口径合计': old_pop_total,
    '零值口径': '人口像元=0 计为零值；NoData 单列不计入零值比例分母',
    '建筑核验口径': '相交面积=相交拆分；归属要素数=质心代表点（每要素1次），与 R2-03 衔接',
    '耗时秒': round(time.time() - T0, 1),
}
(OUT / 'R2_E03_更新结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2),
                                          encoding='utf-8')
log.info('R2-05 完成，总耗时 %.1fs。%s', time.time() - T0, json.dumps(verdict, ensure_ascii=False))
