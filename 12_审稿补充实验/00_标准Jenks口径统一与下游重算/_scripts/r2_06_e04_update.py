# -*- coding: utf-8 -*-
"""
第二轮-06：E04 建筑归属更新（标准Jenks组合口径）
================================================
保留（第一轮已核验，本轮复核）：
  - 76 个建筑要素重建链：78面 − 剔除1471888155(HAND NoData) − 合并1573329132两面 = 76要素(75个OSM_ID)；
  - 三种空间归属方式：外接矩形中心 / 质心 / INSIDE(representative_point)。
根据新组合栅格重新计算：
  - 每个建筑要素所属组合（三种方式对照）；
  - 跨组合要素清单（与新组合面相交组合数>1）；
  - 各组合相交面积（相交拆分口径）。
保留记录（不得修改或隐藏）：
  - FID37 官方 attr 合计 421.74 m² vs 独立复算 429.34 m²，差 7.6 m²（几何级差异，与组合口径无关），
    本轮以"逐要素相交面积总和"再次复测并保留原记录。
"""
import json
import time
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
import rasterio.features as rfeatures
import shapely.geometry as sg
from shapely.ops import unary_union

SRC = Path(r'D:\万乡河研究_最终验收版')
BASE = SRC / '12_审稿补充实验' / '00_标准Jenks口径统一与下游重算'
OUT = BASE / '06_E04建筑归属更新'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = BASE / '_logs'
COMBO_TIF = BASE / '02_双灾种组合重算' / 'Hazard_Combine_Std.tif'

CFG = {
    'combo_tif': str(COMBO_TIF),
    'osm_shp': str(SRC / '09_过程与原始数据' / 'OSM建筑物与设施_2026' / '01_OSM建筑物轮廓_32649.shp'),
    'bldg_attr': str(SRC / '04_承灾体暴露性' / 'Building_Combine_Intersect_attr.csv'),
    'excluded_osm_id': 1471888155,
    'merged_osm_id': 1573329132,
    'split_osm_id': 1450022520,
    '第一轮脚本': '12_审稿补充实验/_scripts/e04_run.py（重建链与三归属实现沿用）',
}

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r2_06_e04_update.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('R2-06')
T0 = time.time()
log.info('R2-06 开始')

# ---------- 新组合栅格与多边形化 ----------
with rasterio.open(COMBO_TIF) as ds:
    combo = ds.read(1)
    tr = ds.transform
    crs = ds.crs
combo_v = combo.astype(np.int32)
valid = combo != 255
shapes = list(rfeatures.shapes(combo_v, mask=valid, transform=tr, connectivity=4))
poly = gpd.GeoDataFrame({'gridcode': [int(v) for g, v in shapes]},
                        geometry=[sg.shape(g) for g, v in shapes], crs=crs)
sidx = poly.sindex
log.info('新组合面 %d 个', len(poly))

def sample_combo(x, y):
    col = int((x - tr.c) // tr.a)
    row = int((tr.f - y) // (-tr.e))
    if 0 <= row < combo.shape[0] and 0 <= col < combo.shape[1]:
        v = int(combo[row, col])
        return None if v == 255 else v
    return None

# ---------- 76要素重建（沿用第一轮链路） ----------
g78 = gpd.read_file(CFG['osm_shp'])
assert len(g78) == 78
g78['OSM_ID'] = g78['OSM_ID'].astype('int64')
g78['AREA_M2'] = g78.geometry.area
excl_rows = g78.index[g78['OSM_ID'] == CFG['excluded_osm_id']].tolist()
assert len(excl_rows) == 1
merge_rows = g78.index[g78['OSM_ID'] == CFG['merged_osm_id']].tolist()
assert len(merge_rows) == 2
merged_geom = unary_union(g78.loc[merge_rows].geometry.values)
keep = g78.drop(index=excl_rows + merge_rows[1:])
rows = []
for _, r in keep.iterrows():
    geom = merged_geom if r['OSM_ID'] == CFG['merged_osm_id'] else r.geometry
    rows.append({'OSM_ID': int(r['OSM_ID']), 'geometry': geom})
g76 = gpd.GeoDataFrame(rows, crs=g78.crs)
assert len(g76) == 76
g76['AREA_M2'] = g76.geometry.area
log.info('76要素重建复核: %d 要素(75个OSM_ID), 几何总面积=%.1f m²', len(g76), g76['AREA_M2'].sum())

# FID映射（与第一轮一致：唯一OSM_ID直接映射；1450022520两面按attr行面积匹配）
attr = pd.read_csv(CFG['bldg_attr']).rename(columns={'FID_Buildings_76_Final': 'FID',
                                                     'gridcode(Value)': 'gridcode'})
fid_map = attr.drop_duplicates('OSM_ID').set_index('OSM_ID')['FID'].to_dict()
split_attr = attr[attr['OSM_ID'] == CFG['split_osm_id']]      # FID17(旧组合9,35.34m2) / FID18(旧组合5,40.71m2)
split_faces = g76.index[g76['OSM_ID'] == CFG['split_osm_id']].tolist()
assert len(split_faces) == 2 and len(split_attr) == 2
g76['FID'] = g76.apply(lambda r: fid_map.get(r['OSM_ID']), axis=1)
# 1450022520 两面：复刻第一轮匹配规则——与旧组合面(Hazard_Combine_Poly.shp)相交面积
# 最接近 attr 行 Shape_Area_m2 的分配（FID17↔旧组合9，FID18↔旧组合5）
old_poly = gpd.read_file(SRC / '03_组合危险性' / 'Hazard_Combine_Poly.shp')[
    ['gridcode', 'geometry']]
fid_split = {}
for fidx in split_faces:
    gf = g76.loc[fidx, 'geometry']
    hits = old_poly.iloc[list(old_poly.sindex.query(gf, predicate='intersects'))]
    face_inter = {int(gc): gf.intersection(gm).area for gc, gm in zip(hits['gridcode'], hits.geometry)
                  if gf.intersection(gm).area > 1e-6}
    best_fid, best_err = None, None
    for _, ar in split_attr.iterrows():
        err = abs(face_inter.get(int(ar['gridcode']), 0.0) - float(ar['Shape_Area_m2']))
        if best_err is None or err < best_err:
            best_err, best_fid = err, int(ar['FID'])
    fid_split[fidx] = best_fid
    log.info('1450022520 面%s 与旧组合相交=%s -> FID %d (匹配误差 %.2f m²)',
             fidx, {k: round(v, 2) for k, v in face_inter.items()}, best_fid, best_err)
for fidx, fid in fid_split.items():
    g76.loc[fidx, 'FID'] = fid
miss = g76[g76['FID'].isna()]
log.info('复刻第一轮匹配后未匹配要素=%d', len(miss))
assert g76['FID'].notna().all() and sorted(g76['FID'].astype(int)) == list(range(1, 77))
g76['FID'] = g76['FID'].astype(int)

# ---------- 三归属方式 → 新组合 ----------
recs = []
for _, r in g76.iterrows():
    env = r.geometry.bounds
    pe = sg.Point((env[0] + env[2]) / 2, (env[1] + env[3]) / 2)
    pc = r.geometry.centroid
    pi = r.geometry.representative_point()
    recs.append({'FID': int(r['FID']), 'OSM_ID': int(r['OSM_ID']),
                 '面面积m2': round(r['AREA_M2'], 2),
                 '组合_外接矩形中心': sample_combo(pe.x, pe.y),
                 '组合_质心': sample_combo(pc.x, pc.y),
                 '组合_INSIDE点': sample_combo(pi.x, pi.y)})
df76 = pd.DataFrame(recs)
n_agree = int(((df76['组合_外接矩形中心'] == df76['组合_质心']) &
               (df76['组合_质心'] == df76['组合_INSIDE点'])).sum())
log.info('三归属方式逐要素一致: %d/76（第一轮结论保持复核）', n_agree)
df76.to_csv(OUT / 'R2_E04_76建筑要素新组合三方式归属.csv', index=False, encoding='utf-8-sig')

# ---------- 独立复算相交面积（新组合拆分口径） ----------
inter_rows = []
for _, r in g76.iterrows():
    hits = poly.iloc[list(sidx.query(r.geometry, predicate='intersects'))]
    for gc, gm in zip(hits['gridcode'], hits.geometry):
        a = r.geometry.intersection(gm).area
        if a > 1e-6:
            inter_rows.append({'FID': int(r['FID']), 'OSM_ID': int(r['OSM_ID']),
                               '组合编号': int(gc), '相交面积m2': round(a, 2)})
df_inter = pd.DataFrame(inter_rows)
df_inter.to_csv(OUT / 'R2_E04_建筑与新组合相交明细.csv', index=False, encoding='utf-8-sig')
log.info('建筑×新组合相交对 %d 行', len(df_inter))

# ---------- 逐要素复算合计 vs 官方attr合计（几何级对账，含7.6m²记录） ----------
per_fid = attr.groupby(['FID', 'OSM_ID']).agg(官方相交合计m2=('Shape_Area_m2', 'sum'),
                                          官方相交组合数=('gridcode', 'size')).reset_index()
new_sum = df_inter.groupby('FID').agg(新口径相交合计m2=('相交面积m2', 'sum'),
                                  新相交组合数=('组合编号', 'nunique')).reset_index()
per_fid = per_fid.merge(new_sum, on='FID', how='outer')
per_fid = per_fid.merge(df76[['FID', '面面积m2', '组合_外接矩形中心', '组合_质心', '组合_INSIDE点']],
                        on='FID', how='left')
per_fid['几何级差m2'] = per_fid['新口径相交合计m2'] - per_fid['官方相交合计m2']
bad = per_fid[per_fid['几何级差m2'].abs() > 0.5]
per_fid.to_csv(OUT / 'R2_E04_逐要素几何级对账.csv', index=False, encoding='utf-8-sig')
log.info('几何级对账: |差|>0.5m² 的要素数=%d:\n%s', len(bad), bad.to_string())

# 7.6 m² 记录复核（FID37）
r37 = per_fid[per_fid['FID'] == 37]
if len(r37):
    log.info('FID37 复核: 官方=%.2f m², 复算=%.2f m², 差=%.2f m²（第一轮记录7.6m²，保留不改）',
             r37['官方相交合计m2'].iloc[0], r37['新口径相交合计m2'].iloc[0],
             r37['几何级差m2'].iloc[0])

# ---------- 跨组合要素清单（新口径） ----------
cross = per_fid[per_fid['新相交组合数'] > 1].copy()
cross.to_csv(OUT / 'R2_E04_跨组合要素清单_新口径.csv', index=False, encoding='utf-8-sig')
log.info('跨组合要素(相交>1个新组合)共 %d 个', len(cross))

# ---------- 各组合相交面积汇总 ----------
by_combo = df_inter.groupby('组合编号').agg(相交要素数=('FID', 'nunique'),
                                        相交面积m2=('相交面积m2', 'sum')).reset_index()
rows_c = []
for c in range(1, 26):
    row = by_combo[by_combo['组合编号'] == c]
    rows_c.append({'组合编号': c, '洪涝等级': (c - 1) // 5 + 1, '泥石流等级': (c - 1) % 5 + 1,
                   '相交要素数': int(row['相交要素数'].iloc[0]) if len(row) else 0,
                   '相交面积m2': round(float(row['相交面积m2'].iloc[0]), 1) if len(row) else 0.0,
                   '质心归属要素数': int((df76['组合_质心'] == c).sum()),
                   'INSIDE归属要素数': int((df76['组合_INSIDE点'] == c).sum())})
df_c = pd.DataFrame(rows_c)
df_c.to_csv(OUT / 'R2_E04_各组合建筑归属与相交面积.csv', index=False, encoding='utf-8-sig')
log.info('各组合建筑归属:\n%s', df_c.to_string())

verdict = {
    '76要素重建': '78面 − 剔除1471888155 − 合并1573329132 = 76要素，复核通过',
    '三归属一致性': f'{n_agree}/76 逐要素一致（新组合口径）',
    '几何级对账异常要素': bad[['FID', 'OSM_ID', '官方相交合计m2', '新口径相交合计m2',
                           '几何级差m2']].to_dict('records'),
    '7.6m²记录': 'FID37 官方421.74 vs 复算429.34（差7.6m²）为第一轮已记录的几何级差异，'
             '与组合口径无关，本轮保留原记录、不作修改',
    '跨组合要素数(新口径)': int(len(cross)),
    '耗时秒': round(time.time() - T0, 1),
}
(OUT / 'R2_E04_更新结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2),
                                          encoding='utf-8')
log.info('R2-06 完成，总耗时 %.1fs', time.time() - T0)
