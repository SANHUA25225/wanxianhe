# -*- coding: utf-8 -*-
"""
第二轮-03：承灾体暴露统计重算（标准Jenks组合口径）
==================================================
以 02_双灾种组合重算/Hazard_Combine_Std.tif（编号=(洪涝-1)*5+泥石流, 1..25）为分区输入：
  1. 各组合人口总量/均值/零值比例（pop_exposure_100m.tif，GHS-POP）；
  2. 各组合建筑数量（质心、INSIDE 两种代表点口径，76 统计要素每要素只计1次）；
  3. 各组合建筑相交面积（建筑面与组合面 Intersect 后按组合拆分统计）；
  4. 各组合道路长度（道路线与组合面 Intersect 分段后按组合合计 km）；
  5. 桥梁、学校、居民点数量（点归属新组合）；
  6. 原有重点组合的暴露变化（旧口径 gridcode → (f,d) → 新编号 对比）。
总体指标（人口总量、建筑几何总量、道路总长度）与旧版本核对并说明差异。
严格区分口径：建筑数量=代表点归属（每要素1次）；建筑相交面积=相交拆分。
"""
import json
import logging
import time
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
OUT = BASE / '03_承灾体暴露重算'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = BASE / '_logs'
COMBO_TIF = BASE / '02_双灾种组合重算' / 'Hazard_Combine_Std.tif'

CFG = {
    'combo_tif': str(COMBO_TIF),
    'pop_100m': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'pop_exposure_100m.tif'),
    'osm_bldg': str(SRC / '09_过程与原始数据' / 'OSM建筑物与设施_2026' / '01_OSM建筑物轮廓_32649.shp'),
    'osm_facility': str(SRC / '09_过程与原始数据' / 'OSM建筑物与设施_2026' / '02_OSM设施点位_32649.shp'),
    'road_shp': str(SRC / '01_基础数据' / '道路_万乡河流域_标准_32649.shp'),
    'bridge_shp': str(SRC / '01_基础数据' / '承灾体矢量' / '桥梁.shp'),
    'settle_shp': str(SRC / '01_基础数据' / '承灾体矢量' / '居民点.shp'),
    'bldg_attr': str(SRC / '04_承灾体暴露性' / 'Building_Combine_Intersect_attr.csv'),
    'old_pop_csv': str(SRC / '03_组合危险性' / 'Population_By_Combine.csv'),
    'old_bldg_csv': str(SRC / '03_组合危险性' / 'Building_By_Combine.csv'),
    'old_road_csv': str(SRC / '03_组合危险性' / 'Road_By_Combine.csv'),
    'old_attr': str(SRC / '03_组合危险性' / 'Hazard_Combine_attr.csv'),
    'old_bridge_csv': str(SRC / '04_承灾体暴露性' / 'Bridge_Combine_SJ_attr.csv'),
    'old_school_csv': str(SRC / '04_承灾体暴露性' / 'School_Combine_SJ_formatted.csv'),
    'old_settle_csv': str(SRC / '04_承灾体暴露性' / 'Settlement_Combine_SJ_formatted.csv'),
    'phase4': str(SRC / '02_危险性评价' / 'phase4_report.json'),
    'excluded_osm_id': 1471888155,
    'merged_osm_id': 1573329132,
    'split_osm_id': 1450022520,
}

logging.basicConfig(level=logging.INFO,
                    format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r2_03_exposure.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('R2-03')
T0 = time.time()
log.info('R2-03 开始。配置: %s', json.dumps(CFG, ensure_ascii=False))

# ---------------- 1. 新组合栅格与多边形化（NO_SIMPLIFY 等价） ----------------
with rasterio.open(COMBO_TIF) as ds:
    combo = ds.read(1)
    tr = ds.transform
    crs = ds.crs
combo_v = combo.astype(np.int32)
valid = combo != 255
n_valid = int(valid.sum())
log.info('新组合栅格: 有效=%d px, crs=%s', n_valid, crs)

shapes = list(rfeatures.shapes(combo_v, mask=valid, transform=tr, connectivity=4))
comb_polys = gpd.GeoDataFrame(
    {'gridcode': [int(v) for g, v in shapes]},
    geometry=[sg.shape(g) for g, v in shapes], crs=crs)
log.info('组合多边形化（无简化）: %d 个面', len(comb_polys))
comb_sidx = comb_polys.sindex

# ---------------- 2. 各组合人口统计 ----------------
with rasterio.open(CFG['pop_100m']) as ds:
    pop = ds.read(1).astype(np.float64)
    pop_nodata = ds.nodata
pop_valid = pop != pop_nodata
pv = pop.copy()
pv[~pop_valid] = np.nan

rows = []
for c in range(1, 26):
    m = combo_v == c
    n_px = int(m.sum())
    mv = m & pop_valid
    vals = pop[mv]
    zero = int((vals == 0).sum())
    rows.append({'组合编号': c, '洪涝等级': (c - 1) // 5 + 1, '泥石流等级': (c - 1) % 5 + 1,
                 '像元数': n_px, '面积km2': round(n_px * 0.01, 2),
                 '有效人口像元': int(mv.sum()), '人口NoData像元': int(m.sum() - mv.sum()),
                 '零值像元数': zero, '零值比例': round(zero / max(int(mv.sum()), 1), 4),
                 '人口总量': round(float(vals.sum()), 1),
                 '人口均值': round(float(vals.mean()), 4) if mv.sum() else None,
                 '人口最大值': round(float(vals.max()), 2) if mv.sum() else None})
df_pop = pd.DataFrame(rows)
pop_total_new = float(df_pop['人口总量'].sum())
log.info('新口径组合区内人口总量=%.1f（%d 组合合计）', pop_total_new, len(df_pop))

# 旧版本对照
old_pop = pd.read_csv(CFG['old_pop_csv'])
old_pop = old_pop[old_pop['Value'].astype(str) != '合计']
old_attr = pd.read_csv(CFG['old_attr'])
old_attr = old_attr[old_attr['Value'].astype(str) != '合计']
old_attr['Value'] = old_attr['Value'].astype(int)
old2fd = {int(r['Value']): (int(r['Flood_Haza']), int(r['Debris_Haz'])) for _, r in old_attr.iterrows()}
fd2new = {}
for v, (f_, d_) in old2fd.items():
    fd2new[(f_, d_)] = (f_ - 1) * 5 + d_
old_pop_total = float(old_pop['人口SUM'].sum())
log.info('旧口径 Population_By_Combine 合计=%.1f（%d 行）', old_pop_total, len(old_pop))
pop_chk = {
    '新口径组合区人口总量': pop_total_new,
    '旧口径Population_By_Combine合计': old_pop_total,
    '差值': round(pop_total_new - old_pop_total, 2),
}
log.info('人口总量核对: %s', json.dumps(pop_chk, ensure_ascii=False))
df_pop.to_csv(OUT / 'R2_各组合人口统计.csv', index=False, encoding='utf-8-sig')

# ---------------- 3. 建筑：76统计要素重建 + 两种代表点归属 + 相交面积 ----------------
g78 = gpd.read_file(CFG['osm_bldg'])
assert len(g78) == 78
g78['OSM_ID'] = g78['OSM_ID'].astype('int64')
g78['AREA_M2'] = g78.geometry.area
excl_rows = g78.index[g78['OSM_ID'] == CFG['excluded_osm_id']].tolist()
merge_rows = g78.index[g78['OSM_ID'] == CFG['merged_osm_id']].tolist()
merged_geom = unary_union(g78.loc[merge_rows].geometry.values)
keep = g78.drop(index=excl_rows + merge_rows[1:])
rows = []
for _, r in keep.iterrows():
    geom = merged_geom if r['OSM_ID'] == CFG['merged_osm_id'] else r.geometry
    rows.append({'OSM_ID': int(r['OSM_ID']), 'geometry': geom})
g76 = gpd.GeoDataFrame(rows, crs=g78.crs)
assert len(g76) == 76
g76['AREA_M2'] = g76.geometry.area
bldg_area_total = float(g76['AREA_M2'].sum())
log.info('重建76统计要素（78面−剔除1−合并1），几何总面积=%.1f m²', bldg_area_total)

def sample_combo(x, y):
    col = int((x - tr.c) // tr.a)
    row = int((tr.f - y) // (-tr.e))
    if 0 <= row < combo.shape[0] and 0 <= col < combo.shape[1]:
        v = int(combo[row, col])
        return None if v == 255 else v
    return None

recs = []
for _, r in g76.iterrows():
    pc = r.geometry.centroid
    pi = r.geometry.representative_point()
    recs.append({'OSM_ID': int(r['OSM_ID']), '面面积m2': round(r['AREA_M2'], 2),
                 '质心x': pc.x, '质心y': pc.y, 'INSIDE点x': pi.x, 'INSIDE点y': pi.y,
                 '组合_质心': sample_combo(pc.x, pc.y), '组合_INSIDE': sample_combo(pi.x, pi.y)})
df76 = pd.DataFrame(recs)
df76.to_csv(OUT / 'R2_76建筑要素新组合归属.csv', index=False, encoding='utf-8-sig')
n_cent = int(df76['组合_质心'].notna().sum())
n_ins = int(df76['组合_INSIDE'].notna().sum())
log.info('76要素归属到有效组合: 质心=%d, INSIDE=%d（其余为NoData/区外）', n_cent, n_ins)
same_attr = int((df76['组合_质心'] == df76['组合_INSIDE']).sum())
log.info('质心与INSIDE归属一致要素数=%d/76', same_attr)

# 相交面积（组合面拆分口径）
inter_rows = []
for _, r in g76.iterrows():
    hits = comb_polys.iloc[list(comb_sidx.query(r.geometry, predicate='intersects'))]
    for gc, gm in zip(hits['gridcode'], hits.geometry):
        a = r.geometry.intersection(gm).area
        if a > 1e-6:
            inter_rows.append({'OSM_ID': int(r['OSM_ID']), '组合编号': int(gc),
                               '相交面积m2': round(a, 2)})
df_inter = pd.DataFrame(inter_rows)
log.info('建筑×新组合相交对 %d 行', len(df_inter))
df_inter.to_csv(OUT / 'R2_建筑与新组合相交明细.csv', index=False, encoding='utf-8-sig')
inter_sum = df_inter.groupby('组合编号')['相交面积m2'].sum()

# 逐组合建筑表
old_bldg = pd.read_csv(CFG['old_bldg_csv'])
old_bldg = old_bldg[old_bldg['gridcode'].astype(str) != '合计']
old_bldg['gridcode'] = old_bldg['gridcode'].astype(int)
old_bldg_cnt = {}
old_bldg_area = {}
for _, r in old_bldg.iterrows():
    nk = fd2new.get((int(r['flood_class']), int(r['debris_class'])))
    if nk is not None:
        old_bldg_cnt[nk] = old_bldg_cnt.get(nk, 0) + int(r['轮廓数(质心口径)'])
        old_bldg_area[nk] = old_bldg_area.get(nk, 0.0) + float(r['暴露面积m2(相交口径)'])

rows_b = []
for c in range(1, 26):
    rows_b.append({'组合编号': c, '洪涝等级': (c - 1) // 5 + 1, '泥石流等级': (c - 1) % 5 + 1,
                   '建筑数量_质心口径': int((df76['组合_质心'] == c).sum()),
                   '建筑数量_INSIDE口径': int((df76['组合_INSIDE'] == c).sum()),
                   '建筑相交面积m2': round(float(inter_sum.get(c, 0.0)), 1),
                   '旧口径建筑数量': old_bldg_cnt.get(c, 0),
                   '旧口径相交面积m2': round(old_bldg_area.get(c, 0.0), 1)})
df_b = pd.DataFrame(rows_b)
df_b.to_csv(OUT / 'R2_各组合建筑暴露统计.csv', index=False, encoding='utf-8-sig')
bldg_inter_total = float(df_b['建筑相交面积m2'].sum())
old_bldg_inter_total = float(old_bldg['暴露面积m2(相交口径)'].sum())
log.info('建筑: 相交面积合计(新)=%.1f m², 旧合计=%.1f m²; 76要素几何总面积=%.1f m²',
         bldg_inter_total, old_bldg_inter_total, bldg_area_total)

# ---------------- 4. 道路长度 ----------------
road = gpd.read_file(CFG['road_shp'])
log.info('道路要素=%d, 总长度=%.3f km, crs=%s', len(road), road.length.sum() / 1000, road.crs)
road_total_full = float(road.length.sum()) / 1000.0
road_seg = gpd.overlay(road[['geometry']], comb_polys[['gridcode', 'geometry']],
                       how='intersection', keep_geom_type=True)
road_seg['len_km'] = road_seg.geometry.length / 1000.0
road_by = road_seg.groupby('gridcode')['len_km'].sum()
log.info('道路∩组合区分段=%d 段, 落入组合区总长=%.3f km', len(road_seg), road_seg['len_km'].sum())

old_road = pd.read_csv(CFG['old_road_csv'])
old_road = old_road[old_road['gridcode'].astype(str) != '合计']
old_road['gridcode'] = old_road['gridcode'].astype(int)
old_road_by = {}
for _, r in old_road.iterrows():
    nk = fd2new.get((int(r['flood_class']), int(r['debris_class'])))
    if nk is not None:
        old_road_by[nk] = old_road_by.get(nk, 0.0) + float(r['道路长度km'])
rows_r = []
for c in range(1, 26):
    rows_r.append({'组合编号': c, '洪涝等级': (c - 1) // 5 + 1, '泥石流等级': (c - 1) % 5 + 1,
                   '道路长度km': round(float(road_by.get(c, 0.0)), 3),
                   '旧口径道路长度km': round(old_road_by.get(c, 0.0), 3)})
df_r = pd.DataFrame(rows_r)
df_r.to_csv(OUT / 'R2_各组合道路长度统计.csv', index=False, encoding='utf-8-sig')
road_in_new = float(df_r['道路长度km'].sum())
road_in_old = float(old_road['道路长度km'].sum())
log.info('道路: 新口径组合区内=%.3f km, 旧口径合计=%.3f km, 道路图层全长=%.3f km',
         road_in_new, road_in_old, road_total_full)

# ---------------- 5. 桥梁/学校/居民点 ----------------
bridge = gpd.read_file(CFG['bridge_shp'])
log.info('桥梁要素=%d', len(bridge))
rows_br = []
old_br = pd.read_csv(CFG['old_bridge_csv'])
for i, (_, r) in enumerate(bridge.iterrows(), 1):
    p = r.geometry.centroid if r.geometry.geom_type != 'Point' else r.geometry
    c = sample_combo(p.x, p.y)
    old_row = old_br.iloc[i - 1] if i - 1 < len(old_br) else None
    rows_br.append({'桥梁序号': i, '名称': str(r.get('NAME', '')).strip(),
                    '新组合编号': c,
                    '洪涝等级': None if c is None else (c - 1) // 5 + 1,
                    '泥石流等级': None if c is None else (c - 1) % 5 + 1,
                    '旧gridcode': None if old_row is None else int(old_row['gridcode']),
                    '旧(f,d)': None if old_row is None else f"({int(old_row['flood_class'])},{int(old_row['debris_class'])})"})
df_br = pd.DataFrame(rows_br)
df_br.to_csv(OUT / 'R2_桥梁新组合归属.csv', index=False, encoding='utf-8-sig')
log.info('桥梁新归属:\n%s', df_br.to_string())

fac = gpd.read_file(CFG['osm_facility'])
log.info('OSM设施点位=%d, 字段=%s', len(fac), list(fac.columns))
ftype_col = 'F_TYPE' if 'F_TYPE' in fac.columns else [c for c in fac.columns if 'TYPE' in c.upper()][0]
inside_col = 'INSIDE' if 'INSIDE' in fac.columns else [c for c in fac.columns if 'INSIDE' in c.upper()][0]
schools = fac[fac[ftype_col].astype(str).str.contains('学校') & (fac[inside_col].astype(str).str.upper() == 'Y')]
log.info('学校(流域内)=%d', len(schools))
old_sch = pd.read_csv(CFG['old_school_csv'])
old_sch_map = {str(r['学校名称']).strip(): int(r['组合分区编码']) for _, r in old_sch.iterrows()}
rows_s = []
for i, (_, r) in enumerate(schools.iterrows(), 1):
    p = r.geometry.centroid if r.geometry.geom_type != 'Point' else r.geometry
    c = sample_combo(p.x, p.y)
    nm = str(r.get('F_NAME', r.get('NAME', ''))).strip()
    rows_s.append({'学校序号': i, '名称': nm,
                   '新组合编号': c,
                   '洪涝等级': None if c is None else (c - 1) // 5 + 1,
                   '泥石流等级': None if c is None else (c - 1) % 5 + 1,
                   '旧组合分区编码': old_sch_map.get(nm)})
df_s = pd.DataFrame(rows_s)
df_s.to_csv(OUT / 'R2_学校新组合归属.csv', index=False, encoding='utf-8-sig')
log.info('学校新归属:\n%s', df_s.to_string())

settle = gpd.read_file(CFG['settle_shp'])
log.info('居民点要素=%d, 字段=%s', len(settle), list(settle.columns))
old_st = pd.read_csv(CFG['old_settle_csv'])
old_st_map = {str(r['居民点名称']).strip(): int(r['组合分区编码']) for _, r in old_st.iterrows()}
rows_st = []
for i, (_, r) in enumerate(settle.iterrows(), 1):
    p = r.geometry.centroid if r.geometry.geom_type != 'Point' else r.geometry
    c = sample_combo(p.x, p.y)
    nm = str(r.get('NAME', '')).strip()
    rows_st.append({'居民点序号': i, '名称': nm,
                    '新组合编号': c,
                    '洪涝等级': None if c is None else (c - 1) // 5 + 1,
                    '泥石流等级': None if c is None else (c - 1) % 5 + 1,
                    '旧组合分区编码': old_st_map.get(nm)})
df_st = pd.DataFrame(rows_st)
df_st.to_csv(OUT / 'R2_居民点新组合归属.csv', index=False, encoding='utf-8-sig')
log.info('居民点新归属:\n%s', df_st.to_string())

# ---------------- 6. 总体指标核对汇总 ----------------
phase4 = json.loads(Path(CFG['phase4']).read_text(encoding='utf-8'))
summary = {
    '人口': {'新口径组合区人口总量': pop_total_new,
           '旧口径合计': old_pop_total,
           'phase4洪涝pop_sum_valid': phase4['洪涝']['pop_sum_valid'],
           '差值(新-旧)': round(pop_total_new - old_pop_total, 2)},
    '建筑': {'76要素几何总面积m2': round(bldg_area_total, 1),
            'OSM78面几何总面积m2': round(float(g78['AREA_M2'].sum()), 1),
            '新口径相交面积合计m2': round(bldg_inter_total, 1),
            '旧口径相交面积合计m2': round(old_bldg_inter_total, 1),
            '差值(新-旧)': round(bldg_inter_total - old_bldg_inter_total, 1),
            '归属有效组合要素数': {'质心': n_cent, 'INSIDE': n_ins}},
    '道路': {'道路图层全长km': round(road_total_full, 3),
            '新口径组合区内km': round(road_in_new, 3),
            '旧口径合计km': round(road_in_old, 3),
            '差值(新-旧)': round(road_in_new - road_in_old, 3)},
    '公共设施': {'桥梁数': len(df_br), '学校数(流域内)': len(df_s), '居民点数': len(df_st)},
}
(OUT / 'R2_暴露重算总体核对.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                                              encoding='utf-8')
log.info('总体核对: %s', json.dumps(summary, ensure_ascii=False))

# ---------------- 7. 重点组合暴露变化 ----------------
# 旧重点组合取旧口径面积最大的组合（旧gridcode：13/14/11/17）及 (3,3)、(4,3)；
# (洪涝,泥石流) 一律以旧 Hazard_Combine_attr.csv 的权威映射为准，不手工猜测。
old_key_codes = [13, 14, 11, 17, 9, 1]
rows_k = []
for og in old_key_codes:
    fd = old2fd[og]                      # 旧attr权威映射
    nk = (fd[0] - 1) * 5 + fd[1]
    po = df_pop[df_pop['组合编号'] == nk].iloc[0]
    old_pop_row = old_pop[old_pop['Value'] == og]
    old_pop_v = float(old_pop_row['人口SUM'].iloc[0]) if len(old_pop_row) else None
    ob = old_bldg[old_bldg['gridcode'] == og]
    orr = old_road[old_road['gridcode'] == og]
    rows_k.append({'旧组合编号': og, '(洪涝,泥石流)': f'{fd[0]},{fd[1]}', '新组合编号': nk,
                   '旧像元数': int(old_attr.loc[old_attr['Value'] == og, 'Count'].iloc[0]),
                   '新像元数': int(po['像元数']),
                   '旧人口': old_pop_v, '新人口': float(po['人口总量']),
                   '旧建筑数': int(ob['轮廓数(质心口径)'].iloc[0]) if len(ob) else 0,
                   '新建筑数(质心)': int(df_b.loc[df_b['组合编号'] == nk, '建筑数量_质心口径'].iloc[0]),
                   '旧道路km': float(orr['道路长度km'].iloc[0]) if len(orr) else 0.0,
                   '新道路km': float(df_r.loc[df_r['组合编号'] == nk, '道路长度km'].iloc[0])})
df_k = pd.DataFrame(rows_k)
df_k.to_csv(OUT / 'R2_重点组合暴露变化对照.csv', index=False, encoding='utf-8-sig')
log.info('重点组合暴露变化:\n%s', df_k.to_string())

# ---------------- 8. 组合面图层（供GIS成果使用） ----------------
comb_polys.to_file(OUT / 'R2_Hazard_Combine_Std_Poly.gpkg', layer='组合面_标准口径25类',
                   driver='GPKG')
log.info('组合面 GPKG 已写出。')

verdict = {
    '组合类别数': 25, '共同有效区px': n_valid,
    '人口总量(新)': pop_total_new, '人口总量(旧)': old_pop_total,
    '建筑相交面积合计m2(新)': round(bldg_inter_total, 1),
    '建筑相交面积合计m2(旧)': round(old_bldg_inter_total, 1),
    '道路组合区长度km(新)': round(road_in_new, 3),
    '道路组合区长度km(旧)': round(road_in_old, 3),
    '桥梁/学校/居民点': [len(df_br), len(df_s), len(df_st)],
    '耗时秒': round(time.time() - T0, 1),
}
(OUT / 'R2_暴露重算结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2),
                                          encoding='utf-8')
log.info('R2-03 完成，总耗时 %.1fs', time.time() - T0)
