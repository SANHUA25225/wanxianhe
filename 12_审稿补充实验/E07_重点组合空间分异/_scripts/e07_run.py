# -*- coding: utf-8 -*-
"""
E07：重点组合空间分异分析（地形/距河/距潜在沟道/土地覆盖）
==========================================================
性质：描述性空间统计。LQ仅为相对空间富集，不代表因果作用或统计显著性；
不做像元卡方"显著性"推断（空间自相关极强，像元非独立样本）。
分区定义（不得混称）：
  A区 = 标准组合19/20/24/25（洪涝4—5级且泥石流4—5级，即第三轮"较高及高等级交叠区"，40.60km²）
  B区 = 标准组合25（洪涝5级且泥石流5级，"最高等级交叠区"，1.57km²）
  主要组合 = 按第二轮面积与暴露结果数据驱动选定（面积>=20km² 或 人口>=10000 的非A/B组合，不预设）
分组规则（预先确定，不为结果调节）：高程/距河/距沟道均按共同有效区五分位分组。
"""
import json
import time
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import rasterio.features as rfeatures
import geopandas as gpd
import shapely.geometry as sg

SRC = Path(r'D:\万乡河研究_最终验收版')
BASE = SRC / '12_审稿补充实验'
OUT = BASE / 'E07_重点组合空间分异'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = OUT / '_logs'
LOGD.mkdir(parents=True, exist_ok=True)
R2 = BASE / '00_标准Jenks口径统一与下游重算'
U = SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m'

CFG = {
    'combo': str(R2 / '02_双灾种组合重算' / 'Hazard_Combine_Std.tif'),
    'dem': str(U / 'f05_elevation_100m.tif'),
    'dist_river': str(U / 'f01_dist_river_100m.tif'),
    'dist_channel': str(U / 'd01_dist_channel_100m.tif'),
    'landcover': str(U / 'f07_landcover_100m.tif'),
    'pop': str(U / 'pop_exposure_100m.tif'),
    'osm_shp': str(SRC / '09_过程与原始数据' / 'OSM建筑物与设施_2026' / '01_OSM建筑物轮廓_32649.shp'),
    'excluded_osm_id': 1471888155, 'merged_osm_id': 1573329132,
    'r2_pop': str(R2 / '03_承灾体暴露重算' / 'R2_各组合人口统计.csv'),
    'A_CODES': [19, 20, 24, 25],
    'B_CODES': [25],
    'major_rule': '非A/B组合中 面积>=20km2 或 人口>=10000',
    'n_quantiles': 5,
    'pixel_area_km2': 0.01,
}

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'e07_run.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('E07')
T0 = time.time()
log.info('E07 开始。配置: %s', json.dumps(CFG, ensure_ascii=False))

def read_tif(p):
    with rasterio.open(p) as ds:
        a = ds.read(1)
        m = {'shape': ds.shape, 'crs': str(ds.crs), 'transform': tuple(ds.transform)[:6],
             'res': ds.res, 'nodata': ds.nodata}
    return a, m

combo, m_comb = read_tif(CFG['combo'])
dem, m_dem = read_tif(CFG['dem'])
riv, m_riv = read_tif(CFG['dist_river'])
chn, m_chn = read_tif(CFG['dist_channel'])
lc, m_lc = read_tif(CFG['landcover'])
pop, m_pop = read_tif(CFG['pop'])

# ---------- 输入核验 ----------
ref = m_comb
align_ok = all(m['shape'] == ref['shape'] and m['transform'] == ref['transform']
               and m['crs'] == ref['crs'] for m in [m_dem, m_riv, m_chn, m_lc, m_pop])
log.info('六张栅格100m网格对齐: %s', align_ok)
assert align_ok
VALID = combo != 255
n_valid = int(VALID.sum())
assert n_valid == 69726
# NoData约定核验与单位核验
aud = {}
for name, a, m in [('f05_elevation', dem, m_dem), ('f01_dist_river', riv, m_riv),
                   ('d01_dist_channel', chn, m_chn), ('f07_landcover', lc, m_lc),
                   ('pop', pop, m_pop)]:
    v = a[m['nodata'] is not None and (a != m['nodata'])] if m['nodata'] is not None else a.ravel()
    aud[name] = {'nodata': m['nodata'], '有效像元': int(v.size),
                 '最小': float(np.min(v)), '最大': float(np.max(v))}
log.info('输入审计: %s', json.dumps(aud, ensure_ascii=False, default=str))
# F01与D01源差异核验（是否同一网络）
both_valid = VALID & (riv != m_riv['nodata']) & (chn != m_chn['nodata'])
diff_net = float(np.corrcoef(riv[both_valid], chn[both_valid])[0, 1])
log.info('F01距河与D01距沟道相关系数(共同有效区)=%.4f（低于1说明两网络不同源，须区分河流与潜在沟道）', diff_net)
riv_in_basin = bool((riv[VALID] != m_riv['nodata']).all())
log.info('共同有效区内 f01/f01 无NoData: %s', riv_in_basin)
assert (riv[VALID] != m_riv['nodata']).all() and (chn[VALID] != m_chn['nodata']).all()
assert (dem[VALID] != m_dem['nodata']).all() and (lc[VALID] != m_lc['nodata']).all()

comb_v = combo.astype(np.int32)
# ---------- 分区与主要组合（数据驱动） ----------
A = CFG['A_CODES']; B = CFG['B_CODES']
r2pop = pd.read_csv(CFG['r2_pop'])
r2pop['面积km2'] = r2pop['像元数'] * CFG['pixel_area_km2']
major_codes = [int(c) for c, a_, p_ in zip(r2pop['组合编号'], r2pop['面积km2'], r2pop['人口总量'])
               if int(c) not in A and (a_ >= 20 or p_ >= 10000)]
log.info('主要组合(规则:%s) = %s', CFG['major_rule'], major_codes)

regions = {'A区(F4-5×D4-5)': A, 'B区(F5×D5)': B}
for c in major_codes:
    regions[f'组合{c}(F{(c-1)//5+1}D{(c-1)%5+1})'] = [c]
region_masks = {k: np.isin(comb_v, v) & VALID for k, v in regions.items()}

# 通用：分组表+LQ
def quintiles(values_valid):
    qs = np.percentile(values_valid, [20, 40, 60, 80])
    return qs

def group_table(name, var, qs, unit):
    g = np.searchsorted(qs, var, side='right')  # 0..4
    gmask = np.full(var.shape, -1, dtype=np.int64)
    gmask[VALID] = g[VALID]
    tot_px = np.bincount(gmask[VALID], minlength=5)
    rows = []
    for k in range(5):
        lo = 0.0 if k == 0 else qs[k - 1]
        hi = qs[k] if k < 4 else float(var[VALID].max())
        gm = (gmask == k)
        row = {'环境分组': f'{name}Q{k+1}', '分组下界': round(float(lo), 2), '分组上界': round(float(hi), 2),
               '单位': unit, '全流域像元': int(tot_px[k]), '全流域面积km2': round(int(tot_px[k]) * 0.01, 2),
               '全流域占比%': round(tot_px[k] / n_valid * 100, 3)}
        for rk, rm in region_masks.items():
            px = int((rm & gm).sum())
            reg_px = int(rm.sum())
            share = px / reg_px * 100 if reg_px else 0.0
            lq = (px / reg_px) / (tot_px[k] / n_valid) if tot_px[k] and reg_px else np.nan
            row[f'{rk}_像元'] = px
            row[f'{rk}_面积km2'] = round(px * 0.01, 2)
            row[f'{rk}_区内占比%'] = round(share, 3)
            row[f'{rk}_LQ'] = round(lq, 3)
        rows.append(row)
    return pd.DataFrame(rows), gmask

# ---------- 1. 高程分异 ----------
ev = dem[VALID]
qs_e = quintiles(ev)
stats_rows = []
for rk, rm in region_masks.items():
    x = dem[rm]
    stats_rows.append({'分区': rk, '像元数': int(rm.sum()), '面积km2': round(int(rm.sum()) * 0.01, 2),
                       '均值': round(float(x.mean()), 1), '中位数': round(float(np.median(x)), 1),
                       '标准差': round(float(x.std()), 1), '最小': round(float(x.min()), 1),
                       '最大': round(float(x.max()), 1),
                       'P25': round(float(np.percentile(x, 25)), 1),
                       'P75': round(float(np.percentile(x, 75)), 1)})
x = dem[VALID]
stats_rows.insert(0, {'分区': '全流域(共同有效区)', '像元数': n_valid, '面积km2': 697.26,
                      '均值': round(float(x.mean()), 1), '中位数': round(float(np.median(x)), 1),
                      '标准差': round(float(x.std()), 1), '最小': round(float(x.min()), 1),
                      '最大': round(float(x.max()), 1),
                      'P25': round(float(np.percentile(x, 25)), 1),
                      'P75': round(float(np.percentile(x, 75)), 1)})
pd.DataFrame(stats_rows).to_csv(OUT / 'E07_高程分异统计表.csv', index=False, encoding='utf-8-sig')
df_elev, gm_e = group_table('高程Q', dem, qs_e, 'm')
df_elev.to_csv(OUT / 'E07_高程五分位分组表.csv', index=False, encoding='utf-8-sig')
log.info('高程五分位断点(m): %s', np.round(qs_e, 1).tolist())
log.info('高程统计:\n%s', pd.DataFrame(stats_rows).to_string())

# ---------- 2. 距河距离分异 ----------
rv = riv[VALID]
qs_r = quintiles(rv)
df_riv, gm_r = group_table('距河Q', riv, qs_r, 'm')
df_riv.to_csv(OUT / 'E07_距河距离五分位分组表.csv', index=False, encoding='utf-8-sig')
log.info('距河五分位断点(m): %s', np.round(qs_r, 1).tolist())

# ---------- 3. 距潜在沟道分异 ----------
cv = chn[VALID]
qs_c = quintiles(cv)
df_chn, gm_c = group_table('距沟道Q', chn, qs_c, 'm')
df_chn.to_csv(OUT / 'E07_距沟道距离五分位分组表.csv', index=False, encoding='utf-8-sig')
log.info('距沟道五分位断点(m): %s', np.round(qs_c, 1).tolist())

# ---------- 4. 土地覆盖分异 ----------
classes = sorted(set(lc[VALID].tolist()))
lc_names = {10: '林地(10)', 30: '草地(30)', 40: '耕地(40)', 50: '建成区(50)',
            60: '裸地(60)', 80: '水体(80)', 90: '灌木(90)', 95: '湿地(95)', 100: '苔藓(100)'}
pop_valid = pop != m_pop['nodata']
# 建筑要素重建（沿用已核验链路）
g78 = gpd.read_file(CFG['osm_shp'])
g78['OSM_ID'] = g78['OSM_ID'].astype('int64')
from shapely.ops import unary_union
from shapely import make_valid
excl = g78.index[g78['OSM_ID'] == CFG['excluded_osm_id']].tolist()
mrg = g78.index[g78['OSM_ID'] == CFG['merged_osm_id']].tolist()
merged_geom = make_valid(unary_union(g78.loc[mrg].geometry.values))
keep = g78.drop(index=excl + mrg[1:])
rows = []
for _, r in keep.iterrows():
    rows.append({'OSM_ID': int(r['OSM_ID']),
                 'geometry': merged_geom if r['OSM_ID'] == CFG['merged_osm_id'] else make_valid(r.geometry)})
g76 = gpd.GeoDataFrame(rows, crs=g78.crs)
tr = ref['transform']
from affine import Affine as _Aff
tr = _Aff(*tr[:6])
def sample_grid(x, y, grid, nodata):
    col = int((x - tr.c) // tr.a); row = int((tr.f - y) // (-tr.e))
    if 0 <= row < grid.shape[0] and 0 <= col < grid.shape[1]:
        v = int(grid[row, col])
        return None if v == nodata else v
    return None
b_recs = []
for _, r in g76.iterrows():
    p = r.geometry.centroid
    b_recs.append({'OSM_ID': int(r['OSM_ID']), '质心x': p.x, '质心y': p.y,
                   '新组合_质心': sample_grid(p.x, p.y, combo, 255),
                   '土地覆盖_质心': sample_grid(p.x, p.y, lc, m_lc['nodata'])})
df76b = pd.DataFrame(b_recs)
df76b.to_csv(OUT / 'E07_76建筑要素土地覆盖与组合归属.csv', index=False, encoding='utf-8-sig')

# 建筑相交面积：按lc类别多边形化（仅在lc有效区）
lc_shapes = list(rfeatures.shapes(lc.astype(np.int32), mask=lc != m_lc['nodata'],
                                  transform=tr, connectivity=4))
lc_polys = gpd.GeoDataFrame({'lc': [int(v) for g_, v in lc_shapes]},
                            geometry=[sg.shape(g_) for g_, v in lc_shapes], crs=ref['crs'])
lc_sidx = lc_polys.sindex
inter_rows = []
for _, r in g76.iterrows():
    hits = lc_polys.iloc[list(lc_sidx.query(r.geometry, predicate='intersects'))]
    for cv_, gm_ in zip(hits['lc'], hits.geometry):
        a = r.geometry.intersection(gm_).area
        if a > 1e-6:
            inter_rows.append({'OSM_ID': int(r['OSM_ID']), 'lc': int(cv_), '相交面积m2': round(a, 2)})
df_inter = pd.DataFrame(inter_rows)
df_inter.to_csv(OUT / 'E07_建筑与土地覆盖相交明细.csv', index=False, encoding='utf-8-sig')
inter_sum = df_inter.groupby('lc')['相交面积m2'].sum()

lc_rows = []
for cv_ in classes:
    lmask = (lc == cv_)
    tot_px = int((lmask & VALID).sum())
    nm = lc_names.get(cv_, f'类别{cv_}')
    for rk, rm in region_masks.items():
        px = int((rm & lmask & VALID).sum())
        reg_px = int(rm.sum())
        pv = rm & lmask & pop_valid
        p_ = float(pop[pv].sum())
        bcnt = int(((df76b['土地覆盖_质心'] == cv_) & df76b['新组合_质心'].isin(regions[rk])).sum())
        lq = (px / reg_px) / (tot_px / n_valid) if tot_px and reg_px else np.nan
        lc_rows.append({'土地覆盖': nm, 'lc值': cv_, '分区': rk,
                        '像元数': px, '面积km2': round(px * 0.01, 2),
                        '区内占比%': round(px / reg_px * 100, 3) if reg_px else 0,
                        '全流域占比%': round(tot_px / n_valid * 100, 3),
                        'LQ': round(lq, 3),
                        '人口(区内该类)': round(p_, 1),
                        '建筑数_质心': bcnt})
df_lc = pd.DataFrame(lc_rows)
# 建筑相交面积：建筑几何 ∩ (分区∩土地覆盖类别) 面，逐建筑几何计算
def region_class_buildings(reg_codes):
    m = np.isin(comb_v, reg_codes)
    area_by_class = {}
    for cv_ in classes:
        sel = m & (lc == cv_)
        if not sel.any():
            area_by_class[cv_] = 0.0
            continue
        shapes_c = rfeatures.shapes(sel.astype(np.int32), mask=sel, transform=tr, connectivity=4)
        gdf_c = gpd.GeoDataFrame(geometry=[sg.shape(g_) for g_, _ in shapes_c], crs=ref['crs'])
        sidx_c = gdf_c.sindex
        a = 0.0
        for _, r in g76.iterrows():
            hits = gdf_c.iloc[list(sidx_c.query(r.geometry, predicate='intersects'))]
            for gm2 in hits.geometry:
                a += r.geometry.intersection(gm2).area
        area_by_class[cv_] = round(a, 1)
    return area_by_class
areaA = region_class_buildings(A)
areaB = region_class_buildings(B)
df_lc['建筑相交面积m2_区内该类'] = df_lc.apply(
    lambda r_: areaA.get(r_['lc值'], '') if r_['分区'].startswith('A')
    else (areaB.get(r_['lc值'], '') if r_['分区'].startswith('B') else ''), axis=1)
df_lc.to_csv(OUT / 'E07_土地覆盖分异统计表.csv', index=False, encoding='utf-8-sig')
log.info('土地覆盖类别=%s（类别数=%d）', [lc_names.get(c, c) for c in classes], len(classes))

# ---------- 5. A/B区环境分异汇总 ----------
summary_rows = []
for rk in ['A区(F4-5×D4-5)', 'B区(F5×D5)']:
    rm = region_masks[rk]
    x = dem[rm]
    summary_rows.append({'分区': rk, '像元数': int(rm.sum()), '面积km2': round(int(rm.sum()) * 0.01, 2),
                         '高程均值m': round(float(x.mean()), 1),
                         '高程中位m': round(float(np.median(x)), 1),
                         '距河中位m': round(float(np.median(riv[rm])), 1),
                         '距沟道中位m': round(float(np.median(chn[rm])), 1),
                         '建成区面积km2': round(int((rm & (lc == 50) & VALID).sum()) * 0.01, 2),
                         '耕地面积km2': round(int((rm & (lc == 40) & VALID).sum()) * 0.01, 2),
                         '人口': round(float(pop[rm & pop_valid].sum()), 1)})
df_sum = pd.DataFrame(summary_rows)
df_sum.to_csv(OUT / 'E07_AB区环境分异汇总表.csv', index=False, encoding='utf-8-sig')
log.info('A/B区汇总:\n%s', df_sum.to_string())

# ---------- LQ汇总表 ----------
lq_rows = []
for tbl, dim in [(df_elev, '高程五分位'), (df_riv, '距河五分位'), (df_chn, '距沟道五分位')]:
    for _, r_ in tbl.iterrows():
        for rk in regions:
            lq_rows.append({'维度': dim, '分组': r_['环境分组'],
                            '分组范围': f"{r_['分组下界']}—{r_['分组上界']}{r_['单位']}",
                            '分区': rk, 'LQ': r_[f'{rk}_LQ']})
for cv_ in classes:
    for rk in regions:
        sub = df_lc[(df_lc['lc值'] == cv_) & (df_lc['分区'] == rk)]
        if len(sub):
            lq_rows.append({'维度': '土地覆盖', '分组': lc_names.get(cv_, cv_),
                            '分组范围': '-', '分区': rk, 'LQ': float(sub['LQ'].iloc[0])})
pd.DataFrame(lq_rows).to_csv(OUT / 'E07_主要组合与AB区LQ统计表.csv', index=False, encoding='utf-8-sig')

# ---------- 输入清单与结论 ----------
inputs = [
    {'文件': CFG['combo'], '角色': '标准组合栅格(25类,nodata=255)', '核验': '与R2一致'},
    {'文件': CFG['dem'], '角色': '高程(m)', 'nodata': m_dem['nodata']},
    {'文件': CFG['dist_river'], '角色': 'F01距河距离(m,欧氏距离至洪涝评价河网)', 'nodata': m_riv['nodata']},
    {'文件': CFG['dist_channel'], '角色': 'D01距潜在沟道距离(m,欧氏距离至泥石流潜在沟道网络,与F01河网不同源)',
     'nodata': m_chn['nodata'], '与F01相关系数': round(diff_net, 4)},
    {'文件': CFG['landcover'], '角色': '土地覆盖(WorldCover类别,100m重采样)', 'nodata': m_lc['nodata']},
    {'文件': CFG['pop'], '角色': 'GHS-POP人口(人/像元)', 'nodata': m_pop['nodata']},
    {'文件': CFG['osm_shp'], '角色': 'OSM建筑78面(→76统计要素)'},
]
pd.DataFrame(inputs).to_csv(OUT / 'E07_输入数据清单.csv', index=False, encoding='utf-8-sig')

verdict = {
    '共同有效区px': n_valid, 'A_CODES': A, 'B_CODES': B, '主要组合': major_codes,
    'F01与D01相关系数': round(diff_net, 4),
    '高程五分位断点m': np.round(qs_e, 1).tolist(),
    '距河五分位断点m': np.round(qs_r, 1).tolist(),
    '距沟道五分位断点m': np.round(qs_c, 1).tolist(),
    '土地覆盖类别': {int(c): lc_names.get(c, str(c)) for c in classes},
    '性质声明': '全部结果为描述性空间统计；LQ仅为相对富集；未做像元级显著性推断',
    '耗时秒': round(time.time() - T0, 1),
}
(OUT / 'E07_核验结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2, default=str),
                                       encoding='utf-8')
log.info('E07 完成 %.1fs。%s', time.time() - T0, json.dumps(verdict, ensure_ascii=False, default=str))
