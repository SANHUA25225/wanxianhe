# -*- coding: utf-8 -*-
"""
E03 低暴露组合人口和建筑零值核验
================================
目标：
  1. 核验 GHS-POP 原始栅格与处理后栅格的一致性；
  2. 核查统一因子栅格（人口/土地覆盖/高程）与组合危险性栅格的坐标系、像元、原点、对齐；
  3. 逐组合统计人口零值比例、均值、最大值、有效像元数；
  4. 逐组合统计 WorldCover 建成区比例（100m 统一栅格 + 10m 原生交叉核验）；
  5. 逐组合统计平均高程与土地覆盖构成；
  6. 计算距道路距离（100m 格网 EDT）；
  7. 核验组合14（≈32.5人）、组合15/16（人口0）、洪涝1级区（2.1人）、组合4/7/10（建筑0）；
  8. 检查低人口/低建筑是否存在数据错位或漏绘，异常仅记录、不改动正式数据。

输入（全部只读）：
  - 03_组合危险性/Hazard_Combine.tif, Hazard_Combine_attr.csv,
    Population_By_Combine.csv, Building_By_Combine.csv
  - 09_过程与原始数据/灾害评价_数据准备/统一因子栅格_100m/{pop_exposure,f07_landcover,f05_elevation}_100m.tif
  - 09_过程与原始数据/人口数据_2020/源数据/GHS_POP_...R6_C29.zip（原生 Mollweide 54009）
  - 01_基础数据/{万乡河流域边界_32649.shp, 万乡河流域_人口栅格_2020_100m_32649.tif,
    道路_万乡河流域_标准_32649.shp}
  - 09_.../论文依据交付包_20261108/02_岩性与土地覆盖/A05_土地覆盖/万乡河流域土地覆盖2021_10m_32649.tif
  - 04_承灾体暴露性/Building_Combine_Intersect_attr.csv
  - 02_危险性评价/phase4_report.json

输出（H:\\wxh_E01_workspace\\E03_低暴露零值核验）：
  - E03_各组合人口零值统计.csv
  - E03_各组合土地覆盖统计.csv
  - E03_各组合高程统计.csv
  - E03_各组合道路距离统计.csv
  - E03_核验图层.gpkg
  - E03_核验图.png
  - E03_实验记录.md / E03_人口建筑异常核验报告.md
"""
import json
import logging
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio.features import rasterize
from scipy import ndimage

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.sans-serif'] = ['Microsoft YaHei']
plt.rcParams['axes.unicode_minus'] = False

# ------------------------- 配置 -------------------------
SRC = Path(r'D:\万乡河研究_最终验收版')
OUT = Path(r'H:\wxh_E01_workspace\E03_低暴露零值核验')
LOG = Path(r'H:\wxh_E01_workspace\_logs')
OUT.mkdir(parents=True, exist_ok=True)
LOG.mkdir(parents=True, exist_ok=True)

CFG = {
    'combine_tif': SRC / '03_组合危险性' / 'Hazard_Combine.tif',
    'combine_attr': SRC / '03_组合危险性' / 'Hazard_Combine_attr.csv',
    'pop_by_combine': SRC / '03_组合危险性' / 'Population_By_Combine.csv',
    'bldg_by_combine': SRC / '03_组合危险性' / 'Building_By_Combine.csv',
    'pop_100m': SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'pop_exposure_100m.tif',
    'lc_100m': SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'f07_landcover_100m.tif',
    'dem_100m': SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'f05_elevation_100m.tif',
    'ghs_zip': SRC / '09_过程与原始数据' / '人口数据_2020' / '源数据' / 'GHS_POP_E2020_GLOBE_R2023A_54009_100_V1_0_R6_C29.zip',
    'pop_01': SRC / '01_基础数据' / '万乡河流域_人口栅格_2020_100m_32649.tif',
    'basin_shp': SRC / '01_基础数据' / '万乡河流域边界_32649.shp',
    'road_shp': SRC / '01_基础数据' / '道路_万乡河流域_标准_32649.shp',
    'wc10m': SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '论文依据交付包_20261108' / '02_岩性与土地覆盖' / 'A05_土地覆盖' / '万乡河流域土地覆盖2021_10m_32649.tif',
    'bldg_attr': SRC / '04_承灾体暴露性' / 'Building_Combine_Intersect_attr.csv',
    'phase4': SRC / '02_危险性评价' / 'phase4_report.json',
    'WC_BUILT_CLASS': 50,
    'PIX_AREA_KM2': 0.01,
}

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    handlers=[logging.FileHandler(LOG / 'e03_run.log', mode='w', encoding='utf-8'),
              logging.StreamHandler()])
log = logging.getLogger('E03')
T0 = time.time()


def elapsed():
    return f'{time.time()-T0:6.1f}s'


log.info('E03 开始。SRC=%s OUT=%s', SRC, OUT)

# ------------------------- 1. 读栅格与对齐核验 -------------------------
def read_tif(p):
    with rasterio.open(p) as ds:
        a = ds.read(1)
        meta = {'crs': str(ds.crs), 'transform': tuple(ds.transform)[:6],
                'shape': (ds.height, ds.width), 'nodata': ds.nodata,
                'bounds': tuple(ds.bounds), 'dtype': ds.dtypes[0]}
    return a, meta


combine, m_comb = read_tif(CFG['combine_tif'])
pop, m_pop = read_tif(CFG['pop_100m'])
lc, m_lc = read_tif(CFG['lc_100m'])
dem, m_dem = read_tif(CFG['dem_100m'])
pop01, m_pop01 = read_tif(CFG['pop_01'])

align_report = {}
for name, m in [('Hazard_Combine', m_comb), ('pop_exposure_100m', m_pop),
                ('f07_landcover_100m', m_lc), ('f05_elevation_100m', m_dem),
                ('01_人口栅格', m_pop01)]:
    align_report[name] = m
    log.info('栅格 %-18s crs=%s shape=%s origin=(%.1f,%.1f) px=100 nodata=%s',
             name, m['crs'], m['shape'], m['transform'][2], m['transform'][5], m['nodata'])

ref = m_comb
align_ok = all(m['crs'] == ref['crs'] and m['shape'] == ref['shape']
               and m['transform'] == ref['transform'] for m in align_report.values())
log.info('五张 100m 栅格网格完全一致: %s', align_ok)

nodata_comb = 2147483647
comb_mask = combine != nodata_comb          # 评价区内（有效组合）
comb = np.where(comb_mask, combine, 0)

# 组合 -> (洪涝级, 泥石流级) 映射
attr_df = pd.read_csv(CFG['combine_attr'])
comb_map = {int(r['Value']): (int(r['Flood_Haza']), int(r['Debris_Haz']))
            for _, r in attr_df.iterrows() if str(r['Value']).strip() != '合计'}
log.info('组合映射（共 %d 类）: %s', len(comb_map), comb_map)

# 流域边界栅格化（与组合格网一致）
basin_gdf = gpd.read_file(CFG['basin_shp'])
basin_geom = basin_gdf.union_all() if hasattr(basin_gdf, 'union_all') else basin_gdf.unary_union
basin_mask = rasterize([(basin_geom, 1)], out_shape=m_comb['shape'],
                       transform=m_comb['transform'], fill=0, all_touched=False).astype(bool)
log.info('流域掩膜像元=%d；组合有效像元=%d；流域内无组合像元=%d',
         basin_mask.sum(), comb_mask.sum(), (basin_mask & ~comb_mask).sum())

# ------------------------- 2. GHS-POP 原始 vs 处理后 -------------------------
log.info('开始 GHS-POP 原生格网核验 ...')
ghs_native = {}
try:
    with zipfile.ZipFile(CFG['ghs_zip']) as zf:
        inner = [n for n in zf.namelist() if n.lower().endswith('.tif')][0]
    vsi = f'zip://{CFG["ghs_zip"].as_posix()}!{inner}'
    with rasterio.open(vsi) as ds:
        MOLL = '+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs'
        b54009 = basin_gdf.to_crs(MOLL).total_bounds
        from rasterio.windows import from_bounds
        win = from_bounds(*b54009, transform=ds.transform).round_offsets().round_lengths()
        raw = ds.read(1, window=win)
        wtr = ds.window_transform(win)
        raw_nodata = ds.nodata
    g54009 = basin_gdf.to_crs(MOLL)
    gm = g54009.union_all() if hasattr(g54009, 'union_all') else g54009.unary_union
    msk = rasterize([(gm, 1)], out_shape=raw.shape, transform=wtr, fill=0,
                    all_touched=False).astype(bool)
    rv = raw.astype('float64')
    if raw_nodata is not None:
        rv[raw == raw_nodata] = np.nan
    ghs_native = {
        'inner_tif': inner,
        'native_crs': 'EPSG:54009 (Mollweide)',
        'native_px_m': 100,
        'basin_window_shape': list(raw.shape),
        'basin_mask_px': int(msk.sum()),
        'native_basin_pop_sum': float(np.nansum(rv[msk])),
        'native_basin_zero_px': int(np.sum(msk & (rv == 0))),
        'note': '原生 Mollweide 格网按流域边界(像元中心归属)求和',
    }
    log.info('原生格网流域内人口合计=%.1f 人（文档参考值 132047）',
             ghs_native['native_basin_pop_sum'])
except Exception as e:
    ghs_native = {'error': str(e)}
    log.warning('原生 GHS-POP 读取失败：%s', e)

# 处理后栅格：统一因子栅格 vs 01_基础数据 版本一致性
same_pop01 = (pop01.shape == pop.shape) and np.allclose(
    np.where(pop01 == -9999, -9999, pop01), np.where(pop == -9999, -9999, pop),
    rtol=0, atol=1e-4, equal_nan=False)
log.info('统一栅格 pop_exposure 与 01_基础数据 人口栅格逐像元一致: %s', same_pop01)

pop_valid_100 = pop != -9999
pop_total_100 = float(pop[comb_mask & pop_valid_100].sum())
phase4 = json.loads(CFG['phase4'].read_text(encoding='utf-8'))
log.info('统一栅格流域内人口合计=%.4f 人；phase4 参考总人口=%.1f',
         pop_total_100, phase4['泥石流']['pop_total_basin'])

# ------------------------- 3. 逐组合统计 -------------------------
combos = sorted(comb_map.keys())
rows_pop, rows_lc, rows_dem, rows_road = [], [], [], []
pop_by_ref = pd.read_csv(CFG['pop_by_combine'])
pop_by_ref['Value'] = pop_by_ref['Value'].astype(int)
ref_pop = dict(zip(pop_by_ref['Value'], pop_by_ref['人口SUM']))

flag_built_zeropop = np.zeros_like(comb_mask)   # 建成区但人口=0
flag_comb14_pop = np.zeros_like(comb_mask)      # 组合14 中人口>0 的像元

# 道路距离：道路栅格化 + EDT（像元=100m）
road_gdf = gpd.read_file(CFG['road_shp'])
log.info('道路要素=%d, crs=%s', len(road_gdf), road_gdf.crs)
road_ras = rasterize([(g, 1) for g in road_gdf.geometry], out_shape=m_comb['shape'],
                     transform=m_comb['transform'], fill=0, all_touched=True).astype(bool)
dist_cells = ndimage.distance_transform_edt(~road_ras)
dist_m = dist_cells * 100.0     # 近似：格网中心到最近道路像元

for c in combos:
    m = combine == c
    n_px = int(m.sum())
    pv = m & pop_valid_100
    pvals = pop[pv].astype('float64')
    zero = int((pvals == 0).sum())
    rows_pop.append({
        'gridcode': c, '洪涝级': comb_map[c][0], '泥石流级': comb_map[c][1],
        '像元数': n_px, '面积km2': round(n_px * CFG['PIX_AREA_KM2'], 2),
        '有效人口像元': int(pv.sum()), 'NoData像元': int(m.sum() - pv.sum()),
        '零值像元数': zero, '零值比例': round(zero / max(pv.sum(), 1), 4),
        '人口合计': round(float(pvals.sum()), 1),
        '人口均值': round(float(pvals.mean()), 4) if pv.sum() else None,
        '人口最大值': round(float(pvals.max()), 2) if pv.sum() else None,
        '参考Population_By_Combine': ref_pop.get(c),
        '差值(算-参考)': round(float(pvals.sum()) - float(ref_pop.get(c, 0)), 1),
    })
    if c == 14:
        flag_comb14_pop = m & pop_valid_100 & (pop > 0)

    # 土地覆盖构成（f07_100m = WorldCover 10m 类别值的 100m 栅格）
    lvals = lc[m & (lc != -9999)]
    lvals = lvals.astype(int)
    lc_counts = {int(k): int(v) for k, v in zip(*np.unique(lvals, return_counts=True))}
    built100 = lc_counts.get(50, 0)
    row_lc = {'gridcode': c, '洪涝级': comb_map[c][0], '泥石流级': comb_map[c][1],
              '有效像元': int(lvals.size),
              '建成区50_像元': built100,
              '建成区50_比例': round(built100 / max(lvals.size, 1), 4)}
    for k in [10, 30, 40, 60, 80]:
        row_lc[f'类别{k}'] = lc_counts.get(k, 0)
    rows_lc.append(row_lc)

    # 高程
    dvals = dem[m & (dem != -9999)].astype('float64')
    rows_dem.append({'gridcode': c, '洪涝级': comb_map[c][0], '泥石流级': comb_map[c][1],
                     '有效像元': int(dvals.size),
                     '高程均值m': round(float(dvals.mean()), 1),
                     '高程最小m': round(float(dvals.min()), 1),
                     '高程最大m': round(float(dvals.max()), 1)})

    # 距道路距离（组合区内有效格网）
    dv = dist_m[m]
    rows_road.append({'gridcode': c, '洪涝级': comb_map[c][0], '泥石流级': comb_map[c][1],
                      '像元数': n_px,
                      '距路均值m': round(float(dv.mean()), 1),
                      '距路中位数m': round(float(np.median(dv)), 1),
                      '距路最大m': round(float(dv.max()), 1),
                      '距路<=300m像元': int((dv <= 300).sum())})

    if built100 > 0 and zero == pv.sum() and pv.sum() > 0:
        flag_built_zeropop |= (m & pop_valid_100 & (pop == 0))

df_pop = pd.DataFrame(rows_pop)
df_lc = pd.DataFrame(rows_lc)
df_dem = pd.DataFrame(rows_dem)
df_road = pd.DataFrame(rows_road)
df_pop.to_csv(OUT / 'E03_各组合人口零值统计.csv', index=False, encoding='utf-8-sig')
df_lc.to_csv(OUT / 'E03_各组合土地覆盖统计.csv', index=False, encoding='utf-8-sig')
df_dem.to_csv(OUT / 'E03_各组合高程统计.csv', index=False, encoding='utf-8-sig')
df_road.to_csv(OUT / 'E03_各组合道路距离统计.csv', index=False, encoding='utf-8-sig')
log.info('四张逐组合 CSV 已写出。%s', elapsed())

# ------------------------- 4. WorldCover 10m 交叉核验 -------------------------
with rasterio.open(CFG['wc10m']) as ds:
    wc = ds.read(1)
    wc_tr = ds.transform
wc = wc.astype(np.int32)
valid_wc = wc != 255
rows, colsw = np.indices(wc.shape)
xs = wc_tr.c + wc_tr.a * (colsw + 0.5)
ys = wc_tr.f + wc_tr.e * (rows + 0.5)
cc = np.floor((xs - m_comb['transform'][2]) / 100).astype(np.int64)
rr = np.floor((m_comb['transform'][5] - ys) / 100).astype(np.int64)
in_grid = (cc >= 0) & (cc < 360) & (rr >= 0) & (rr < 277)
comb_at_wc = np.full(wc.shape, 0, dtype=np.int32)
comb_at_wc[in_grid] = combine[rr[in_grid], cc[in_grid]]
comb_at_wc[comb_at_wc == nodata_comb] = 0
rows_wc = []
for c in combos:
    sel = comb_at_wc == c
    ntot = int((sel & valid_wc).sum())
    nbuilt = int((sel & valid_wc & (wc == CFG['WC_BUILT_CLASS'])).sum())
    rows_wc.append({'gridcode': c, 'WC10m有效像元': ntot,
                    'WC10m建成区像元': nbuilt,
                    'WC10m建成区比例': round(nbuilt / max(ntot, 1), 4)})
df_wc = pd.DataFrame(rows_wc)
df_lc = df_lc.merge(df_wc, on='gridcode')
df_lc.to_csv(OUT / 'E03_各组合土地覆盖统计.csv', index=False, encoding='utf-8-sig')
log.info('WorldCover 10m 交叉核验完成。%s', elapsed())

# ------------------------- 5. 建筑物逐组合核验 -------------------------
ba = pd.read_csv(CFG['bldg_attr'])
ba = ba.rename(columns={'gridcode(Value)': 'gridcode'})
log.info('建筑属性CSV行数=%d, 列=%s', len(ba), list(ba.columns))
gcol = 'gridcode'
bldg = ba.groupby(gcol).agg(要素数=(gcol, 'size'), 相交面积m2=('Shape_Area_m2', 'sum') if 'Shape_Area_m2' in ba.columns else (gcol, 'size')).reset_index()
bb = pd.read_csv(CFG['bldg_by_combine'])
bb = bb[bb['gridcode'] != '合计']
bb['gridcode'] = bb['gridcode'].astype(int)
merged = bb.merge(bldg, on='gridcode', how='outer').fillna(0)
rows_b = []
for _, r in merged.iterrows():
    c = int(r['gridcode'])
    rows_b.append({'gridcode': c, '洪涝级': comb_map.get(c, ('-',))[0], '泥石流级': comb_map.get(c, ('-', '-'))[1],
                   'Building_By_Combine轮廓数': int(r.get('轮廓数(质心口径)', 0)),
                   'attrCSV要素数': int(r.get('要素数', 0)),
                   'Building_By_Combine面积m2': round(float(r.get('暴露面积m2(相交口径)', 0)), 1),
                   'attrCSV面积合计m2': round(float(r.get('相交面积m2', 0)), 1)})
df_b = pd.DataFrame(rows_b).sort_values('gridcode')
df_b.to_csv(OUT / 'E03_各组合建筑核验.csv', index=False, encoding='utf-8-sig')
for c in (4, 7, 10):
    n = int((ba[gcol] == c).sum()) if len(ba) else 0
    log.info('组合 %d 建筑要素数=%d（应为0）', c, n)

# ------------------------- 6. 关键核验与异常标记 -------------------------
checks = []
def add_check(name, got, ref_, tol, ok):
    checks.append({'核验项': name, '计算值': got, '参考值': ref_,
                   '绝对差': round(abs(got - ref_), 4), '容差': tol, '通过': ok})
    log.info('核验 %-46s 计算=%s 参考=%s 通过=%s', name, got, ref_, ok)

px = dict(zip(df_pop['gridcode'], df_pop['像元数']))
for c, refkm in [(13, 40.60), (14, 78.13), (11, 42.61), (17, 31.15)]:
    got = px[c] * 0.01
    add_check(f'组合{c}面积km2', got, refkm, 0.01, abs(got - refkm) <= 0.01)
add_check('组合区内人口合计', pop_total_100, phase4['洪涝']['pop_sum_valid'], 0.5,
          abs(pop_total_100 - phase4['洪涝']['pop_sum_valid']) <= 0.5)
add_check('组合区内+未评价像元人口=总人口',
          pop_total_100 + phase4['洪涝']['uneval_pop'], phase4['泥石流']['pop_total_basin'], 0.2,
          abs(pop_total_100 + phase4['洪涝']['uneval_pop'] - phase4['泥石流']['pop_total_basin']) <= 0.2)
sum_comb_pop = float(df_pop['人口合计'].sum())
add_check('各组合人口合计之和', sum_comb_pop, pop_total_100, 0.5,
          abs(sum_comb_pop - pop_total_100) <= 0.5)
p14 = df_pop.loc[df_pop['gridcode'] == 14, '人口合计'].iloc[0]
add_check('组合14人口(≈32.5)', p14, 32.5, 0.5, abs(p14 - 32.5) <= 0.5)
p15 = df_pop.loc[df_pop['gridcode'] == 15, '人口合计'].iloc[0]
add_check('组合15人口=0', p15, 0.0, 0.0, p15 == 0.0)
p16 = df_pop.loc[df_pop['gridcode'] == 16, '人口合计'].iloc[0]
add_check('组合16人口=0', p16, 0.0, 0.0, p16 == 0.0)
p19 = df_pop.loc[df_pop['gridcode'] == 19, '人口合计'].iloc[0]
add_check('洪涝1级泥石流3级组合19人口(2.1)', p19, 2.1, 0.1, abs(p19 - 2.1) <= 0.1)
f1_pop = float(pop[(comb_mask) & (np.isin(combine, [15, 16, 19, 21])) & pop_valid_100].sum())
add_check('洪涝1级全部组合人口合计', f1_pop, phase4['洪涝']['cls_pop']['1'], 0.2,
          abs(f1_pop - phase4['洪涝']['cls_pop']['1']) <= 0.2)
df_chk = pd.DataFrame(checks)
df_chk.to_csv(OUT / 'E03_自动核验表.csv', index=False, encoding='utf-8-sig')

# 洪涝1级像元集合（组合15,16,19,21）
flood1_mask = comb_mask & np.isin(combine, [15, 16, 19, 21])
f1_zero = int((flood1_mask & pop_valid_100 & (pop == 0)).sum())
f1_valid = int((flood1_mask & pop_valid_100).sum())
log.info('洪涝1级：有效像元=%d，零值像元=%d（占比 %.3f）', f1_valid, f1_zero, f1_zero / max(f1_valid, 1))

built_zeropop_n = int(flag_built_zeropop.sum())
log.info('建成区(f07=50)但人口=0 的像元数=%d', built_zeropop_n)
c14_pop_px = int(flag_comb14_pop.sum())
log.info('组合14 内人口>0 的像元数=%d', c14_pop_px)

# ------------------------- 7. 核验图层输出 -------------------------
import shapely.geometry as sg
def mask_to_polygons(mask, value=1):
    polys = []
    rr, cc = np.where(mask)
    for r, c_ in zip(rr, cc):
        x0 = m_comb['transform'][2] + c_ * 100
        y0 = m_comb['transform'][5] - r * 100
        polys.append(sg.box(x0, y0 - 100, x0 + 100, y0))
    gdf = gpd.GeoDataFrame({'value': [value] * len(polys)}, geometry=polys, crs='EPSG:32649')
    return gdf

gpkg = OUT / 'E03_核验图层.gpkg'
if c14_pop_px:
    g14 = mask_to_polygons(flag_comb14_pop, 1)
    g14['组合'] = 14
    g14['人口'] = pop[flag_comb14_pop]
    g14.to_file(gpkg, layer='组合14_人口大于0像元', driver='GPKG')
if built_zeropop_n:
    gb = mask_to_polygons(flag_built_zeropop, 1)
    gb['异常类型'] = '建成区但人口0'
    gb.to_file(gpkg, layer='建成区零人口像元', driver='GPKG')
# 洪涝1级零人口像元（核验 2.1 人来源）
gf1 = mask_to_polygons(flood1_mask & pop_valid_100 & (pop > 0), 1)
gf1['人口'] = pop[flood1_mask & pop_valid_100 & (pop > 0)]
gf1.to_file(gpkg, layer='洪涝1级_人口大于0像元', driver='GPKG')
log.info('核验图层 GPKG 已写出。%s', elapsed())

# ------------------------- 8. 核验图 -------------------------
fig, axes = plt.subplots(1, 3, figsize=(19, 6.2))
ax = axes[0]
x = np.arange(len(combos))
ax.bar(x - 0.2, df_pop['零值比例'], width=0.4, label='人口零值比例')
ax2 = ax.twinx()
ax2.bar(x + 0.2, df_pop['人口合计'], width=0.4, color='tab:red', alpha=0.6, label='人口合计')
ax.set_xticks(x); ax.set_xticklabels(combos, fontsize=8)
ax.set_xlabel('组合编号'); ax.set_ylabel('零值比例'); ax2.set_ylabel('人口(人)')
ax.set_title('各组合人口零值比例与人口合计'); ax.legend(loc='upper left'); ax2.legend(loc='upper right')

ax = axes[1]
img = np.ma.masked_where(~comb_mask, combine)
ax.imshow(img, cmap='tab20', vmin=1, vmax=21)
by, bx = np.where(flag_built_zeropop)
ax.scatter(bx, by, s=6, c='k', marker='x', label=f'建成区但人口0({built_zeropop_n})')
by2, bx2 = np.where(flag_comb14_pop)
ax.scatter(bx2, by2, s=14, c='red', marker='o', facecolors='none',
           label=f'组合14人口>0({c14_pop_px})')
ax.set_title('组合分区与异常像元空间核验'); ax.legend(fontsize=8, loc='lower right')
ax.set_xticks([]); ax.set_yticks([])

ax = axes[2]
sel = df_pop[df_pop['gridcode'].isin([13, 14, 15, 16, 19])]
labels = [f"{int(r['gridcode'])}\n(F{r['洪涝级']}D{r['泥石流级']})" for _, r in sel.iterrows()]
bars = ax.bar(labels, sel['人口合计'], color=['tab:purple', 'tab:orange', 'tab:green', 'tab:green', 'tab:brown'])
for b, v in zip(bars, sel['人口合计']):
    ax.text(b.get_x() + b.get_width()/2, v, f'{v:g}', ha='center', va='bottom', fontsize=9)
ax.set_ylabel('人口(人)'); ax.set_title('重点核验组合人口(13/14/15/16/19)')
fig.tight_layout()
fig.savefig(OUT / 'E03_核验图.png', dpi=150)
plt.close(fig)
log.info('核验图已写出。%s', elapsed())

# ------------------------- 9. 实验记录 -------------------------
rec = {
    '实验编号': 'E03',
    '实验名称': '低暴露组合人口和建筑零值核验',
    '运行时间': time.strftime('%Y-%m-%d %H:%M:%S'),
    'Python版本': __import__('sys').version,
    '输入数据': {k: str(v) for k, v in CFG.items() if isinstance(v, Path)},
    '坐标系': 'EPSG:32649 (UTM 49N)；GHS-POP 原生 EPSG:54009 (Mollweide)',
    '分辨率': '100m（组合/人口/土地覆盖/高程/道路距离）；WorldCover 10m 交叉核验',
    '参数设置': CFG,
    '对齐核验': {k: {'crs': v['crs'], 'shape': v['shape'],
                    'origin': [v['transform'][2], v['transform'][5]]} for k, v in align_report.items()},
    '网格一致': bool(align_ok),
    'GHS原生核验': ghs_native,
    '统一栅格与01版人口栅格一致': bool(same_pop01),
    '重采样说明': '人口：GHS-POP 原生 100m Mollweide 最近邻重投影至 32649 后双重掩膜（人口提取说明.md 第29行）；'
                 '土地覆盖：WorldCover 10m 重采样为 100m 类别栅格 f07（统计以类别计数为主，避免插值）',
    'NoData处理': '组合 nodata=2147483647；人口/土地覆盖/高程 nodata=-9999；WorldCover nodata=255',
    '输出文件': ['E03_各组合人口零值统计.csv', 'E03_各组合土地覆盖统计.csv',
               'E03_各组合高程统计.csv', 'E03_各组合道路距离统计.csv',
               'E03_各组合建筑核验.csv', 'E03_自动核验表.csv',
               'E03_核验图层.gpkg', 'E03_核验图.png', 'E03_人口建筑异常核验报告.md'],
    '是否需要重算下游统计': '否（本轮只读核验；若后续发现需修正项，另行生成修正方案并经确认后实施）',
}
(OUT / 'E03_实验记录.md').write_text(
    '# E03 实验记录\n\n```json\n' + json.dumps(rec, ensure_ascii=False, indent=2, default=str) + '\n```\n',
    encoding='utf-8')

# 摘要 JSON 供报告使用
summary = {
    'align_ok': bool(align_ok),
    'ghs_native': ghs_native,
    'pop_total_100': pop_total_100,
    'same_pop01': bool(same_pop01),
    'built_zeropop_px': built_zeropop_n,
    'comb14_pop_px': c14_pop_px,
    'flood1_valid_px': f1_valid, 'flood1_zero_px': f1_zero,
    'flood1_pop': f1_pop,
    'bldg_by_combo': rows_b,
    'checks': checks,
    'df_pop': rows_pop,
    'df_lc': rows_lc,
    'df_dem': rows_dem,
    'df_road': rows_road,
}
(OUT / '_e03_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=1, default=str), encoding='utf-8')
log.info('E03 主流程完成，总耗时 %.1fs', time.time() - T0)
