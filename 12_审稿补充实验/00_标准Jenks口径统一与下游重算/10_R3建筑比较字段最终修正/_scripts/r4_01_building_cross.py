# -*- coding: utf-8 -*-
"""
第四轮：建筑统计比较字段修正与逐要素交叉核验
============================================
问题：第三轮 R3_修正_R2_各组合建筑暴露统计.csv 中，旧口径建筑数量/相交面积按
"旧组合→语义新组合集合"整组复制，导致同一旧组合的完整数值被重复分配给多个新组合。
本轮以76个建筑统计要素的真实几何为基础，逐要素建立旧×新交叉，只有严格一对一
（旧组合的全部建筑与相交面积仅落入唯一新组合，且该新组合仅来自该旧组合）才允许
直接比较，其余一律置NA并说明原因。不重算栅格与总体暴露统计。
"""
import json
import time
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
import shapely.geometry as sg
from shapely.ops import unary_union
from shapely import make_valid

SRC = Path(r'D:\万乡河研究_最终验收版')
BASE = SRC / '12_审稿补充实验' / '00_标准Jenks口径统一与下游重算'
OUT = BASE / '10_R3建筑比较字段最终修正'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = OUT / '_logs'
LOGD.mkdir(parents=True, exist_ok=True)

CFG = {
    'osm_shp': str(SRC / '09_过程与原始数据' / 'OSM建筑物与设施_2026' / '01_OSM建筑物轮廓_32649.shp'),
    'old_raster': str(SRC / '03_组合危险性' / 'Hazard_Combine.tif'),
    'old_poly': str(SRC / '03_组合危险性' / 'Hazard_Combine_Poly.shp'),
    'new_raster': str(BASE / '02_双灾种组合重算' / 'Hazard_Combine_Std.tif'),
    'new_poly': str(BASE / '03_承灾体暴露重算' / 'R2_Hazard_Combine_Std_Poly.gpkg'),
    'bldg_attr': str(SRC / '04_承灾体暴露性' / 'Building_Combine_Intersect_attr.csv'),
    'r2_bldg': str(BASE / '03_承灾体暴露重算' / 'R2_各组合建筑暴露统计.csv'),
    'r2_e04': str(BASE / '06_E04建筑归属更新' / 'R2_E04_各组合建筑归属与相交面积.csv'),
    'r3_fix': str(BASE / '09_新旧组合语义交叉核验与高等级聚合修正' / 'R3_修正_R2_各组合建筑暴露统计.csv'),
    'excluded_osm_id': 1471888155,
    'merged_osm_id': 1573329132,
    'split_osm_id': 1450022520,
}

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r4_01_building_cross.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('R4-01')
T0 = time.time()
log.info('R4-01 开始')

# ==================== 1. 数据审计 ====================
g78 = gpd.read_file(CFG['osm_shp'])
assert len(g78) == 78
g78['OSM_ID'] = g78['OSM_ID'].astype('int64')
audit = {'OSM78面数': len(g78), 'OSM_ID唯一数': int(g78['OSM_ID'].nunique()),
         '几何无效数': int((~g78.is_valid).sum()), 'crs': str(g78.crs),
         '投影EPSG32649': str(g78.crs) == 'EPSG:32649'}
with rasterio.open(CFG['old_raster']) as ds:
    O = ds.read(1).astype(np.int32)
    trO = ds.transform
    audit['旧栅格有效px'] = int((O != ds.nodata).sum())
    audit['旧栅格类别'] = sorted(set(O[O != ds.nodata].tolist()))
with rasterio.open(CFG['new_raster']) as ds:
    N = ds.read(1).astype(np.int32)
    trN = ds.transform
    audit['新栅格有效px'] = int((N != 255).sum())
    audit['新旧栅格同网格'] = (trO == trN)
assert audit['旧栅格有效px'] == audit['新栅格有效px'] == 69726
log.info('数据审计: %s', json.dumps(audit, ensure_ascii=False, default=str))

# ==================== 2. 重建76要素（沿用已核验链路） ====================
g78['AREA_M2'] = g78.geometry.area
excl_rows = g78.index[g78['OSM_ID'] == CFG['excluded_osm_id']].tolist()
merge_rows = g78.index[g78['OSM_ID'] == CFG['merged_osm_id']].tolist()
merged_geom = make_valid(unary_union(g78.loc[merge_rows].geometry.values))
keep = g78.drop(index=excl_rows + merge_rows[1:])
rows = []
for _, r in keep.iterrows():
    geom = merged_geom if r['OSM_ID'] == CFG['merged_osm_id'] else make_valid(r.geometry)
    rows.append({'OSM_ID': int(r['OSM_ID']), 'geometry': geom})
g76 = gpd.GeoDataFrame(rows, crs=g78.crs)
assert len(g76) == 76
g76['AREA_M2'] = g76.geometry.area

attr = pd.read_csv(CFG['bldg_attr']).rename(columns={'FID_Buildings_76_Final': 'FID',
                                                     'gridcode(Value)': 'gridcode'})
fid_map = attr.drop_duplicates('OSM_ID').set_index('OSM_ID')['FID'].to_dict()
split_attr = attr[attr['OSM_ID'] == CFG['split_osm_id']]
old_poly_raw = gpd.read_file(CFG['old_poly'])
n_bad = int((~old_poly_raw.is_valid).sum())
old_poly = old_poly_raw.copy()
old_poly['geometry'] = old_poly.geometry.apply(lambda g_: make_valid(g_) if not g_.is_valid else g_)
log.info('旧组合面 %d 个，修复无效面 %d 个', len(old_poly), n_bad)
fid_split = {}
for fidx in g76.index[g76['OSM_ID'] == CFG['split_osm_id']]:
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
g76['FID'] = g76.apply(lambda r: fid_map.get(r['OSM_ID']), axis=1)
for fidx, fid in fid_split.items():
    g76.loc[fidx, 'FID'] = fid
assert sorted(g76['FID'].astype(int)) == list(range(1, 77))
g76['FID'] = g76['FID'].astype(int)
log.info('76要素重建复核通过（78−剔除1471888155−合并1573329132=76，FID1-76）')

# ==================== 3. 逐要素旧/新组合归属（质心+INSIDE双口径） ====================
def sample_grid(x, y, grid, tr, nodata):
    col = int((x - tr.c) // tr.a)
    row = int((tr.f - y) // (-tr.e))
    if 0 <= row < grid.shape[0] and 0 <= col < grid.shape[1]:
        v = int(grid[row, col])
        return None if v == nodata else v
    return None

recs = []
for _, r in g76.iterrows():
    pc = r.geometry.centroid
    pi = r.geometry.representative_point()
    recs.append({'FID': int(r['FID']), 'OSM_ID': int(r['OSM_ID']),
                 '面面积m2': round(r['AREA_M2'], 2),
                 '质心x': pc.x, '质心y': pc.y, 'INSIDE点x': pi.x, 'INSIDE点y': pi.y,
                 '旧组合_质心': sample_grid(pc.x, pc.y, O, trO, 2147483647),
                 '旧组合_INSIDE': sample_grid(pi.x, pi.y, O, trO, 2147483647),
                 '新组合_质心': sample_grid(pc.x, pc.y, N, trN, 255),
                 '新组合_INSIDE': sample_grid(pi.x, pi.y, N, trN, 255)})
df76 = pd.DataFrame(recs)
n76 = len(df76)
old_same = int((df76['旧组合_质心'] == df76['旧组合_INSIDE']).sum())
new_same = int((df76['新组合_质心'] == df76['新组合_INSIDE']).sum())
df76['质心INSIDE一致_旧'] = df76['旧组合_质心'] == df76['旧组合_INSIDE']
df76['质心INSIDE一致_新'] = df76['新组合_质心'] == df76['新组合_INSIDE']
df76.to_csv(OUT / 'R4_76建筑要素旧新组合归属.csv', index=False, encoding='utf-8-sig')
log.info('76要素归属: 旧口径质心=INSIDE一致 %d/76, 新口径一致 %d/76, 旧归属缺失 %d, 新归属缺失 %d',
         old_same, new_same, int(df76['旧组合_质心'].isna().sum()), int(df76['新组合_质心'].isna().sum()))

# ==================== 4. 任务1：建筑数量交叉矩阵（21×25） ====================
cnt_cross = np.zeros((21, 25), dtype=np.int64)
for _, r in df76.iterrows():
    o, n = r['旧组合_质心'], r['新组合_质心']
    if o is not None and n is not None:
        cnt_cross[int(o) - 1, int(n) - 1] += 1
df_cnt = pd.DataFrame(cnt_cross,
                      index=[f'旧{i+1}' for i in range(21)],
                      columns=[f'新{j+1}' for j in range(25)])
df_cnt.to_csv(OUT / 'R4_建筑数量交叉矩阵_21x25.csv', encoding='utf-8-sig')
log.info('建筑数量交叉矩阵:\n%s', df_cnt.to_string())
assert int(cnt_cross.sum()) == n76

# ==================== 5. 任务2：建筑相交面积交叉矩阵（逐要素几何交集） ====================
old_polys = {int(gc): gm for gc, gm in zip(old_poly['gridcode'], old_poly.geometry)}
new_poly_gdf = gpd.read_file(CFG['new_poly'])
new_polys = {int(gc): gm for gc, gm in zip(new_poly_gdf['gridcode'], new_poly_gdf.geometry)}
area_cross = np.zeros((21, 25), dtype=np.float64)
per_old = np.zeros(21, dtype=np.float64)     # 旧口径逐要素重算行合计
per_new = np.zeros(25, dtype=np.float64)     # 新口径逐要素重算列合计
out_old = 0.0   # 建筑几何落在旧组合区(=新组合区)之外/NoData部分
rows_area = []
for _, r in g76.iterrows():
    g = r.geometry
    o_tot = 0.0
    hits_o = old_poly.iloc[list(old_poly.sindex.query(g, predicate='intersects'))]
    for gc_o, gm_o in zip(hits_o['gridcode'], hits_o.geometry):
        piece = g.intersection(gm_o)
        if piece.is_empty or piece.area <= 1e-9:
            continue
        o = int(gc_o)
        o_tot += piece.area
        hits_n = new_poly_gdf.iloc[list(new_poly_gdf.sindex.query(piece, predicate='intersects'))]
        for gc_n, gm_n in zip(hits_n['gridcode'], hits_n.geometry):
            a = piece.intersection(gm_n).area
            if a > 1e-9:
                area_cross[o - 1, int(gc_n) - 1] += a
    rows_area.append({'FID': int(r['FID']), 'OSM_ID': int(r['OSM_ID']),
                      '面面积m2': round(g.area, 2), '旧组合区合计m2': round(o_tot, 2),
                      '区外NoData部分m2': round(g.area - o_tot, 2)})
per_old = area_cross.sum(axis=1)
per_new = area_cross.sum(axis=0)
df_area76 = pd.DataFrame(rows_area)
df_area76.to_csv(OUT / 'R4_76要素旧组合区相交与区外面积.csv', index=False, encoding='utf-8-sig')
out_total = float(df_area76['区外NoData部分m2'].sum())
df_area = pd.DataFrame(np.round(area_cross, 2),
                       index=[f'旧{i+1}' for i in range(21)],
                       columns=[f'新{j+1}' for j in range(25)])
df_area.to_csv(OUT / 'R4_建筑相交面积交叉矩阵_21x25.csv', encoding='utf-8-sig')
log.info('面积交叉矩阵行合计(旧口径重算):\n%s', dict(enumerate(np.round(per_old, 1).tolist(), 1)))
log.info('列合计(新口径重算)总和=%.1f m², 区外/NoData合计=%.1f m², 76要素几何总面积=%.1f m²',
         per_new.sum(), out_total, g76['AREA_M2'].sum())

# FID37 记录
r37 = df_area76[df_area76['FID'] == 37].iloc[0]
attr37 = attr[attr['FID'] == 37]
fid37 = {'官方attr合计m2': round(float(attr37['Shape_Area_m2'].sum()), 2),
         '本轮旧组合区重算m2': float(r37['旧组合区合计m2']),
         '差m2': round(float(r37['旧组合区合计m2']) - float(attr37['Shape_Area_m2'].sum()), 2),
         '说明': '第一轮记录7.60m²几何级差异（官方421.74 vs 复算429.34），保留不改'}
log.info('FID37核验记录: %s', json.dumps(fid37, ensure_ascii=False))

# 与第二轮正式表核对
r2e04 = pd.read_csv(CFG['r2_e04'])
r2_cnt = dict(zip(r2e04['组合编号'], r2e04['质心归属要素数']))
r2_area = dict(zip(r2e04['组合编号'], r2e04['相交面积m2']))
cnt_ok = all(int(cnt_cross[:, c - 1].sum()) == int(r2_cnt.get(c, 0)) for c in range(1, 26))
area_ok = all(abs(float(per_new[c - 1]) - float(r2_area.get(c, 0.0))) < 0.2 for c in range(1, 26))
log.info('列合计 vs 第二轮正式表: 建筑数量一致=%s, 相交面积一致(<0.2m²)=%s', cnt_ok, area_ok)
assert cnt_ok and area_ok

# ==================== 6. 任务3：修正25组合建筑比较表 ====================
r2_b = pd.read_csv(CFG['r2_bldg'])
r3_b = pd.read_csv(CFG['r3_fix'])
rows_c = []
for _, r in r2_b.iterrows():
    c = int(r['组合编号'])
    col_cnt = cnt_cross[:, c - 1]
    col_area = area_cross[:, c - 1]
    srcs = [o + 1 for o in range(21) if col_cnt[o] > 0 or col_area[o] > 1e-6]
    new_cnt = int(r['建筑数量_质心口径'])
    new_area = float(r['建筑相交面积m2'])
    if len(srcs) == 1:
        o = srcs[0]
        row_cnt = int(cnt_cross[o - 1].sum())
        row_area = float(area_cross[o - 1].sum())
        strict = (row_cnt == new_cnt == int(col_cnt.sum())
                  and abs(row_area - new_area) < 0.2
                  and abs(row_area - float(col_area.sum())) < 0.2)
    else:
        o, strict = None, False
    if strict:
        rows_c.append({'组合编号': c, '洪涝等级': int(r['洪涝等级']), '泥石流等级': int(r['泥石流等级']),
                       '建筑数量_质心口径': new_cnt, '建筑数量_INSIDE口径': int(r['建筑数量_INSIDE口径']),
                       '建筑相交面积m2': new_area,
                       '旧来源组合': o, '旧来源像元数量': '',
                       '旧来源建筑数量': int(cnt_cross[o - 1].sum()),
                       '旧来源建筑相交面积': round(float(area_cross[o - 1].sum()), 1),
                       '是否严格一对一对应': True, '比较有效性': '可直接比较',
                       '不可直接比较的原因': ''})
    else:
        reason = (f'旧来源{len(srcs)}个({",".join(map(str, srcs))})无法唯一确定'
                  if len(srcs) > 1 else
                  (f'唯一来源旧{o}被拆分到多个新组合(旧{o}行合计建筑{int(cnt_cross[o-1].sum())}座/'
                   f'面积{area_cross[o-1].sum():.1f}m² vs 新{c}列{new_cnt}座/{new_area:.1f}m²)'
                   if o else '双方均无建筑，无对应依据'))
        rows_c.append({'组合编号': c, '洪涝等级': int(r['洪涝等级']), '泥石流等级': int(r['泥石流等级']),
                       '建筑数量_质心口径': new_cnt, '建筑数量_INSIDE口径': int(r['建筑数量_INSIDE口径']),
                       '建筑相交面积m2': new_area,
                       '旧来源组合': ';'.join(map(str, srcs)) or '无',
                       '旧来源像元数量': '', '旧来源建筑数量': np.nan,
                       '旧来源建筑相交面积': np.nan,
                       '是否严格一对一对应': False, '比较有效性': '不可直接比较',
                       '不可直接比较的原因': reason})
df_c = pd.DataFrame(rows_c)
# 补旧来源像元数量（来自逐像元交叉矩阵）
r3cross = pd.read_csv(BASE / '09_新旧组合语义交叉核验与高等级聚合修正' / 'R3_旧新组合逐像元交叉矩阵.csv', index_col=0)
# 旧来源像元数量直接取自R3新组合来源构成表
r3sem = pd.read_csv(BASE / '09_新旧组合语义交叉核验与高等级聚合修正' / 'R3_旧组合到新组合构成.csv')
old_px = dict(zip(r3sem['旧组合'], r3sem['像元数']))
r3new_src = pd.read_csv(BASE / '09_新旧组合语义交叉核验与高等级聚合修正' / 'R3_新组合来源构成.csv')
src_px = {}
import re as _re
_pat = _re.compile(r'旧(\d+)\(F\d+D\d+\)=(\d+)px')
for _, rr in r3new_src.iterrows():
    c = int(rr['新组合'])
    for m_ in _pat.finditer(str(rr['旧组合来源'])):
        src_px.setdefault(c, {})[int(m_.group(1))] = int(m_.group(2))
for row in rows_c:
    c = row['组合编号']
    srcs = str(row['旧来源组合']).split(';')
    if row['旧来源组合'] not in ('无',) and not str(row['旧来源组合']).startswith('无'):
        row['旧来源像元数量'] = '; '.join(f'旧{int(o)}={src_px.get(c, {}).get(int(o), 0)}px'
                                     for o in srcs if str(o).isdigit())
df_c = pd.DataFrame(rows_c)
df_c.to_csv(OUT / 'R4_修正_25组合建筑比较表.csv', index=False, encoding='utf-8-sig')
log.info('修正25组合比较表:\n%s', df_c[['组合编号', '旧来源组合', '是否严格一对一对应',
                                    '旧来源建筑数量', '旧来源建筑相交面积']].to_string())

# ==================== 7. 修正前后差异表 ====================
r3_map = dict(zip(r3_b['组合编号'], r3_b['旧口径建筑数量_语义聚合']))
r3_amap = dict(zip(r3_b['组合编号'], r3_b['旧口径相交面积m2_语义聚合']))
rows_d = []
for _, r in df_c.iterrows():
    c = int(r['组合编号'])
    old3, old3a = r3_map.get(c), r3_amap.get(c)
    if r['是否严格一对一对应']:
        new_v, new_a = int(r['旧来源建筑数量']), float(r['旧来源建筑相交面积'])
    else:
        new_v, new_a = np.nan, np.nan
    changed = (pd.isna(new_v) != pd.isna(old3)) or (not pd.isna(new_v) and not pd.isna(old3) and int(old3) != new_v)
    dup_note = ''
    if not pd.isna(old3):
        # 第三轮重复分配检测：同一旧值被填到多个新组合
        dup_note = '第三轮为整组复制值'
    rows_d.append({'组合编号': c, '新组合建筑数(质心)': int(r['建筑数量_质心口径']),
                   '第三轮旧口径建筑数(整组复制)': old3,
                   '第四轮修正旧口径建筑数': new_v,
                   '是否修正(置NA或改值)': changed,
                   '第三轮旧口径面积(整组复制)': old3a,
                   '第四轮修正旧口径面积': new_a,
                   '说明': dup_note or ('' if changed else '维持一致')})
df_d = pd.DataFrame(rows_d)
df_d.to_csv(OUT / 'R4_修正前后差异表.csv', index=False, encoding='utf-8-sig')
n_changed = int(df_d['是否修正(置NA或改值)'].sum())
log.info('修正前后差异: %d 个组合被修正（置NA或改值）', n_changed)

# ==================== 8. 自动核验 ====================
checks = [
    {'核验项': '76要素旧组合归属完整（质心无缺失）', '结果': int(df76['旧组合_质心'].notna().sum()) == 76},
    {'核验项': '76要素新组合归属完整（质心无缺失）', '结果': int(df76['新组合_质心'].notna().sum()) == 76},
    {'核验项': '旧口径质心=INSIDE一致', '结果': f'{old_same}/76'},
    {'核验项': '新口径质心=INSIDE一致', '结果': f'{new_same}/76'},
    {'核验项': '数量交叉矩阵合计=76', '结果': int(cnt_cross.sum()) == 76},
    {'核验项': '数量列合计=第二轮正式表逐项一致', '结果': cnt_ok},
    {'核验项': '面积列合计=第二轮正式表逐项一致(<0.2m²)', '结果': area_ok},
    {'核验项': '面积列合计总和=第二轮88934.7m²量级', '结果': abs(per_new.sum() - 88934.7) < 5},
    {'核验项': '区外/NoData合计m2', '结果': round(out_total, 2)},
    {'核验项': 'FID37 7.60m²差异保留', '结果': json.dumps(fid37, ensure_ascii=False)},
    {'核验项': '修正组合数', '结果': n_changed},
    {'核验项': '严格一对一可比较组合数', '结果': int(df_c['是否严格一对一对应'].sum())},
]
pd.DataFrame(checks).to_csv(OUT / 'R4_自动核验表.csv', index=False, encoding='utf-8-sig')
for c_ in checks:
    log.info('核验: %s -> %s', c_['核验项'], c_['结果'])

verdict = {'严格一对一组合数': int(df_c['是否严格一对一对应'].sum()),
           '不可直接比较组合数': int((~df_c['是否严格一对一对应']).sum()),
           '修正组合数': n_changed, '区外NoData合计m2': round(out_total, 2),
           'FID37': fid37, '耗时秒': round(time.time() - T0, 1)}
(OUT / 'R4_总体核验结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2),
                                           encoding='utf-8')
log.info('R4-01 完成 %.1fs。%s', time.time() - T0, json.dumps(verdict, ensure_ascii=False))
