# -*- coding: utf-8 -*-
"""
E04 建筑物归属方法一致性核验
================================
目标：
  1. 从 OSM 78 面原始图层重建 Buildings_76_Final（剔除 1471888155、合并 1573329132 两面）；
  2. 与 Building_Combine_Intersect_attr.csv（76 FID / 99 行相交对）逐要素对账；
  3. 分别用三种归属方式确定每个建筑要素的组合：
     a) 外接矩形中心（shapely envelope 中心）
     b) 真实几何质心（shapely centroid）
     c) FeatureToPoint INSIDE 等价（shapely representative_point，保证在面内；
        ArcGIS FeatureToPoint INSIDE 亦为"面内代表点"，二者同类，非逐位一致）
  4. 按组合比较三种方式的轮廓数，并与官方 Building_By_Combine.csv（质心口径）对照；
  5. 独立重算建筑面与组合面的相交面积，与 attr CSV / Building_By_Combine 面积对照；
  6. 输出面积>=1000 m² 的大型轮廓清单；
  7. 核查 371300227 / 1450022520 / 1573329132 / 1471888155 跨组合与剔除情况；
  8. 明确区分：建筑要素数量 / 建筑面面积 / 建筑物与组合区相交面积 三个口径。

说明：仓库中不存在 Buildings_76_Final 几何图层（ArcGIS 工程内数据），
     本脚本按官方口径说明（04_承灾体暴露性\\数据来源与统计口径说明.txt 第18-20行）重建。
"""
import json
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
import shapely.geometry as sg
from shapely.ops import unary_union

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.sans-serif'] = ['Microsoft YaHei']
plt.rcParams['axes.unicode_minus'] = False

SRC = Path(r'D:\万乡河研究_最终验收版')
OUT = Path(r'H:\wxh_E01_workspace\E04_建筑归属核验')
LOG = Path(r'H:\wxh_E01_workspace\_logs')
OUT.mkdir(parents=True, exist_ok=True)
LOG.mkdir(parents=True, exist_ok=True)

CFG = {
    'osm_shp': SRC / '09_过程与原始数据' / 'OSM建筑物与设施_2026' / '01_OSM建筑物轮廓_32649.shp',
    'combine_tif': SRC / '03_组合危险性' / 'Hazard_Combine.tif',
    'combine_poly': SRC / '03_组合危险性' / 'Hazard_Combine_Poly.shp',
    'combine_attr': SRC / '03_组合危险性' / 'Hazard_Combine_attr.csv',
    'bldg_attr': SRC / '04_承灾体暴露性' / 'Building_Combine_Intersect_attr.csv',
    'bldg_by_combine': SRC / '03_组合危险性' / 'Building_By_Combine.csv',
    'official_doc': SRC / '04_承灾体暴露性' / '数据来源与统计口径说明.txt',
    'excluded_osm_id': 1471888155,      # 记录：因 HAND NoData 被剔除
    'merged_osm_id': 1573329132,        # 记录：两面合并为一个统计要素
    'split_osm_id': 1450022520,         # 记录：两面分别保留，分属组合9/5
    'big_area_m2': 1000.0,
}

logging.basicConfig(level=logging.INFO,
                    format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOG / 'e04_run.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('E04')
T0 = time.time()
log.info('E04 开始')

# ---------- 1. 读取数据 ----------
g78 = gpd.read_file(CFG['osm_shp'])
assert len(g78) == 78, len(g78)
g78['OSM_ID'] = g78['OSM_ID'].astype('int64')
g78['AREA_M2'] = g78.geometry.area
log.info('OSM 原始图层 78 面，面积合计 %.1f m²', g78['AREA_M2'].sum())

with rasterio.open(CFG['combine_tif']) as ds:
    combine = ds.read(1)
    tr = ds.transform
nodata_comb = 2147483647

poly = gpd.read_file(CFG['combine_poly'])
poly = poly[[c for c in ['gridcode', 'geometry'] if c in poly.columns]]
log.info('组合面图层 %d 个面，字段=%s', len(poly), list(gpd.read_file(CFG['combine_poly']).columns))

combo_attr = pd.read_csv(CFG['combine_attr'])
comb_map = {int(r['Value']): (int(r['Flood_Haza']), int(r['Debris_Haz']))
            for _, r in combo_attr.iterrows() if str(r['Value']).strip() != '合计'}

attr = pd.read_csv(CFG['bldg_attr']).rename(columns={'FID_Buildings_76_Final': 'FID',
                                                     'gridcode(Value)': 'gridcode'})
log.info('attr CSV %d 行，FID 数=%d，OSM_ID 数=%d', len(attr), attr['FID'].nunique(),
         attr['OSM_ID'].nunique())

# ---------- 2. 重建 76 要素 ----------
excl_rows = g78.index[g78['OSM_ID'] == CFG['excluded_osm_id']].tolist()
log.info('剔除要素 OSM_ID=%d 行号=%s', CFG['excluded_osm_id'], excl_rows)
g_excl = g78.loc[excl_rows]
assert len(excl_rows) == 1

merge_rows = g78.index[g78['OSM_ID'] == CFG['merged_osm_id']].tolist()
assert len(merge_rows) == 2
merged_geom = unary_union(g78.loc[merge_rows].geometry.values)
log.info('合并要素 OSM_ID=%d 两面面积 %.1f + %.1f = 合并后 %.1f m²',
         CFG['merged_osm_id'], g78.loc[merge_rows[0], 'AREA_M2'], g78.loc[merge_rows[1], 'AREA_M2'],
         merged_geom.area)

keep = g78.drop(index=excl_rows + merge_rows[1:])  # 保留第一面，第二面并入
rows = []
for _, r in keep.iterrows():
    geom = merged_geom if r['OSM_ID'] == CFG['merged_osm_id'] else r.geometry
    rows.append({'OSM_ID': int(r['OSM_ID']), 'geometry': geom,
                 '_face_idx': r.name if r['OSM_ID'] != CFG['merged_osm_id'] else None})
g76 = gpd.GeoDataFrame(rows, crs=g78.crs)
assert len(g76) == 76
# FID 映射：唯一 OSM_ID 直接映射；1450022520 两面按相交面积与 attr 行匹配
fid_map = attr.drop_duplicates('OSM_ID').set_index('OSM_ID')['FID'].to_dict()
split_attr = attr[attr['OSM_ID'] == CFG['split_osm_id']]  # FID17: 组合9/35.34, FID18: 组合5/40.71
split_faces = g76.index[g76['OSM_ID'] == CFG['split_osm_id']].tolist()
assert len(split_faces) == 2
fid_split = {}
for fidx in split_faces:
    gf = g76.loc[fidx, 'geometry']
    hits = poly.iloc[list(poly.sindex.query(gf, predicate='intersects'))] if len(poly) else poly
    face_inter = {int(gc): gf.intersection(gm).area for gc, gm in zip(hits['gridcode'], hits.geometry)
                  if gf.intersection(gm).area > 1e-6}
    log.info('1450022520 面%s 相交: %s', fidx, {k: round(v, 2) for k, v in face_inter.items()})
    best_fid, best_err = None, None
    for _, ar in split_attr.iterrows():
        err = abs(face_inter.get(int(ar['gridcode']), 0.0) - float(ar['Shape_Area_m2']))
        if best_err is None or err < best_err:
            best_err, best_fid = err, int(ar['FID'])
    fid_split[fidx] = best_fid
    log.info('1450022520 面%s -> FID %d (匹配误差 %.2f m²)', fidx, best_fid, best_err)
g76['FID'] = g76.apply(
    lambda r: fid_split.get(r.name, fid_map.get(r['OSM_ID'])), axis=1)
miss = g76[g76['FID'].isna()]
log.info('重建要素 %d 个，未匹配到 FID 的=%d', len(g76), len(miss))
if len(miss):
    log.warning('未匹配 OSM_ID: %s', miss['OSM_ID'].tolist())
g76['AREA_M2'] = g76.geometry.area

# attr FID 集合完整性
assert set(attr['FID']) == set(range(1, 77)), 'attr FID 不连续'
log.info('attr FID 1..76 完整；重建层与 attr OSM_ID 一一对应')

# ---------- 3. 三种归属点与组合采样 ----------
def sample_combo(x, y):
    col = int((x - tr.c) // tr.a)
    row = int((tr.f - y) // (-tr.e))
    if 0 <= row < combine.shape[0] and 0 <= col < combine.shape[1]:
        v = int(combine[row, col])
        return None if v == nodata_comb else v
    return None

def pts_of(geom):
    """三种归属点坐标"""
    env = geom.bounds
    pe = sg.Point((env[0] + env[2]) / 2, (env[1] + env[3]) / 2)
    pc = geom.centroid
    pi = geom.representative_point()
    return pe, pc, pi

recs = []
for _, r in g76.iterrows():
    pe, pc, pi = pts_of(r.geometry)
    recs.append({'FID': int(r['FID']), 'OSM_ID': int(r['OSM_ID']),
                 '面面积m2': round(r['AREA_M2'], 2),
                 '外接矩形中心x': pe.x, '外接矩形中心y': pe.y,
                 '质心x': pc.x, '质心y': pc.y,
                 'INSIDE点x': pi.x, 'INSIDE点y': pi.y,
                 '组合_外接矩形中心': sample_combo(pe.x, pe.y),
                 '组合_质心': sample_combo(pc.x, pc.y),
                 '组合_INSIDE点': sample_combo(pi.x, pi.y)})
df76 = pd.DataFrame(recs)
df76.to_csv(OUT / 'E04_76个建筑三种归属方式对照.csv', index=False, encoding='utf-8-sig')
log.info('76 要素三种归属对照已写出。%s', time.time() - T0)

# ---------- 4. 独立重算相交面积 ----------
sidx = poly.sindex

inter_rows = []
for _, r in g76.iterrows():
    hits = poly.iloc[list(sidx.query(r.geometry, predicate='intersects'))]
    for gc, geom in zip(hits['gridcode'], hits.geometry):
        a = r.geometry.intersection(geom).area
        if a > 1e-6:
            inter_rows.append({'FID': int(r['FID']), 'OSM_ID': int(r['OSM_ID']),
                               'gridcode': int(gc), '相交面积m2': round(a, 2)})
df_inter = pd.DataFrame(inter_rows)
log.info('独立相交对 %d 行（attr 参考 99 行）', len(df_inter))

# 与 attr 对账
cmp = attr.rename(columns={'FID_Buildings_76_Final': 'FID', 'gridcode(Value)': 'gridcode'}).merge(
    df_inter, on=['FID', 'gridcode'], how='outer', suffixes=('_attr', '_ours'))
for _c in ('Shape_Area_m2', '相交面积m2'):
    cmp[_c] = cmp[_c].fillna(0)
cmp['差值m2'] = cmp['Shape_Area_m2'] - cmp['相交面积m2']
bad = cmp[cmp['差值m2'].abs() > 0.5]
log.info('相交面积对账：%d 对，|差|>0.5m² 的行数=%d', len(cmp), len(bad))
if len(bad):
    log.warning('差异明细:\n%s', bad.head(20).to_string())
cmp.to_csv(OUT / 'E04_相交面积独立复算对账.csv', index=False, encoding='utf-8-sig')

# 逐要素对账表
per_fid = attr.groupby(['FID', 'OSM_ID']).agg(
    相交组合数=('gridcode', 'size'),
    相交面积合计m2=('Shape_Area_m2', 'sum'),
    相交组合列表=('gridcode', lambda s: '+'.join(map(str, sorted(s))))).reset_index()
per_fid = per_fid.merge(df76[['FID', '面面积m2', '组合_外接矩形中心', '组合_质心', '组合_INSIDE点']],
                        on='FID', how='outer')
per_fid['面面积-相交合计m2'] = per_fid['面面积m2'] - per_fid['相交面积合计m2']
per_fid.to_csv(OUT / 'E04_逐要素面积与组合对账.csv', index=False, encoding='utf-8-sig')

# ---------- 5. 逐组合轮廓数对照 ----------
official = pd.read_csv(CFG['bldg_by_combine'])
official = official[official['gridcode'] != '合计']
off_cnt = dict(zip(official['gridcode'].astype(int), official['轮廓数(质心口径)']))
off_area = dict(zip(official['gridcode'].astype(int), official['暴露面积m2(相交口径)']))

rows_c = []
for c in sorted(comb_map.keys()):
    rows_c.append({
        'gridcode': c, '洪涝级': comb_map[c][0], '泥石流级': comb_map[c][1],
        '轮廓数_外接矩形中心': int((df76['组合_外接矩形中心'] == c).sum()),
        '轮廓数_质心': int((df76['组合_质心'] == c).sum()),
        '轮廓数_INSIDE点': int((df76['组合_INSIDE点'] == c).sum()),
        '官方轮廓数(质心口径)': off_cnt.get(c, 0),
        '相交面积_官方m2': round(off_area.get(c, 0.0), 1),
        '相交面积_独立复算m2': round(float(df_inter.loc[df_inter['gridcode'] == c, '相交面积m2'].sum()), 1),
    })
df_cnt = pd.DataFrame(rows_c)
df_cnt['质心-官方差'] = df_cnt['轮廓数_质心'] - df_cnt['官方轮廓数(质心口径)']
df_cnt['INSIDE-官方差'] = df_cnt['轮廓数_INSIDE点'] - df_cnt['官方轮廓数(质心口径)']
df_cnt.to_csv(OUT / 'E04_各组合建筑数量对照.csv', index=False, encoding='utf-8-sig')
log.info('三种归属轮廓数合计: 外接=%d 质心=%d INSIDE=%d；官方=76',
         (df76['组合_外接矩形中心'].notna()).sum(),
         (df76['组合_质心'].notna()).sum(),
         (df76['组合_INSIDE点'].notna()).sum())
mism = df_cnt[(df_cnt['INSIDE-官方差'] != 0)]
if len(mism):
    log.warning('INSIDE 口径与官方不一致的组合:\n%s', mism.to_string())
else:
    log.info('INSIDE 口径逐组合轮廓数与官方完全一致')

# ---------- 6. 大型轮廓清单（>=1000 m²，76 要素口径） ----------
big = df76[df76['面面积m2'] >= CFG['big_area_m2']].sort_values('面面积m2', ascending=False)
big.to_csv(OUT / 'E04_大型建筑轮廓清单.csv', index=False, encoding='utf-8-sig')
log.info('大型轮廓(>=1000m2) %d 个', len(big))

# ---------- 7. 重点要素核查 ----------
focus_ids = [371300227, 1450022520, 1573329132, 1471888155]
rows_f = []
for oid in focus_ids:
    if oid == CFG['excluded_osm_id']:
        r0 = g_excl.iloc[0]
        pe, pc, pi = pts_of(r0.geometry)
        rows_f.append({'OSM_ID': oid, '处理状态': '剔除(官方理由: HAND NoData)',
                       '面面积m2': round(r0.geometry.area, 2),
                       '所在组合_外接/质心/INSIDE': '{}/{}/{}'.format(
                           sample_combo(pe.x, pe.y), sample_combo(pc.x, pc.y), sample_combo(pi.x, pi.y)),
                       '相交组合与面积': '未参与统计',
                       '说明': '位于组合NoData区(未评价)则剔除理由成立'})
        continue
    sub = per_fid[per_fid['OSM_ID'] == oid]
    inter = df_inter[df_inter['OSM_ID'] == oid]
    itxt = '; '.join(f"组合{r['gridcode']}={r['相交面积m2']:.1f}m2" for _, r in inter.iterrows())
    g0 = g76[g76['OSM_ID'] == oid].geometry.iloc[0]
    n_face = 2 if oid in (CFG['merged_osm_id'], CFG['split_osm_id']) else 1
    status = {CFG['merged_osm_id']: '两面合并为1个统计要素(FID=37)',
              CFG['split_osm_id']: '两面分别保留(FID=17组合9, FID=18组合5)'}.get(oid, '单面保留')
    if len(sub) and not np.isnan(sub['面面积m2'].iloc[0]):
        c_env = sub['组合_外接矩形中心'].iloc[0]
        c_cen = sub['组合_质心'].iloc[0]
        c_ins = sub['组合_INSIDE点'].iloc[0]
        rows_f.append({'OSM_ID': oid, '处理状态': status,
                       '面面积m2': round(float(sub['面面积m2'].iloc[0]), 2),
                       '所在组合_外接/质心/INSIDE': '{}/{}/{}'.format(c_env, c_cen, c_ins),
                       '相交组合与面积': itxt,
                       '说明': f'原始面数={n_face}; 面面积-相交合计={sub["面面积-相交合计m2"].iloc[0]:.1f}m2'})
    else:
        rows_f.append({'OSM_ID': oid, '处理状态': status, '面面积m2': round(g0.area, 2),
                       '所在组合_外接/质心/INSIDE': '-', '相交组合与面积': itxt, '说明': f'原始面数={n_face}'})
df_focus = pd.DataFrame(rows_f)
df_focus.to_csv(OUT / 'E04_建筑跨组合检查.csv', index=False, encoding='utf-8-sig')
log.info('重点要素核查:\n%s', df_focus.to_string())

# 跨组合要素全清单（相交组合数>1）
cross = per_fid[per_fid['相交组合数'] > 1].copy()
cross.to_csv(OUT / 'E04_跨组合要素全清单.csv', index=False, encoding='utf-8-sig')
log.info('跨组合要素（相交>1组合）共 %d 个', len(cross))

# ---------- 8. 1471888155 剔除理由核验 ----------
r0 = g_excl.iloc[0]
pe, pc, pi = pts_of(r0.geometry)
excl_combos = [sample_combo(p.x, p.y) for p in (pe, pc, pi)]
in_nodata = all(v is None for v in excl_combos)
# 与组合面相交面积
hits = poly.iloc[list(sidx.query(r0.geometry, predicate='intersects'))]
excl_inter = sum(r0.geometry.intersection(gm).area for gm in hits.geometry)
log.info('1471888155: 面积=%.1f m², 三归属组合采样=%s (None=NoData/区外), 与组合区相交面积=%.1f m², 完全位于NoData=%s',
         r0.geometry.area, excl_combos, excl_inter, in_nodata and excl_inter < 1e-6)

# 合并面（1573329132）逐面相交诊断
for _i, _fidx in enumerate(merge_rows):
    _gf = g78.loc[_fidx, 'geometry']
    _hits = poly.iloc[list(sidx.query(_gf, predicate='intersects'))]
    _d = {int(gc): round(_gf.intersection(gm).area, 2) for gc, gm in
          zip(_hits['gridcode'], _hits.geometry) if _gf.intersection(gm).area > 1e-6}
    log.info('1573329132 面%d (面积=%.1f m²) 相交: %s', _i, _gf.area, _d)

# ---------- 9. 空间对比图 ----------
fig, ax = plt.subplots(figsize=(13, 9))
img = np.ma.masked_where(combine == nodata_comb, combine)
ax.imshow(img, cmap='tab20', vmin=1, vmax=21, extent=[tr.c, tr.c + 360 * tr.a, tr.f - 277 * 100, tr.f])
for col, marker, lab in [('外接矩形中心', 's', '外接矩形中心'),
                         ('质心', '^', '真实几何质心'),
                         ('INSIDE点', 'o', 'FeatureToPoint INSIDE等价')]:
    xs = df76[f'{col}x']; ys = df76[f'{col}y']
    ax.scatter(xs, ys, s=18, marker=marker, alpha=0.7, label=lab)
# 差异要素高亮：三方式组合不一致的要素
diff_mask = (df76['组合_外接矩形中心'] != df76['组合_质心']) | \
            (df76['组合_质心'] != df76['组合_INSIDE点'])
dd = df76[diff_mask]
for _, r in dd.iterrows():
    ax.plot([r['外接矩形中心x'], r['质心x'], r['INSIDE点x']],
            [r['外接矩形中心y'], r['质心y'], r['INSIDE点y']], '-', color='red', lw=0.6, alpha=0.8)
ax.scatter(dd['INSIDE点x'], dd['INSIDE点y'], s=80, facecolors='none', edgecolors='red',
           label=f'三方式归属不一致({len(dd)})')
ax.legend(fontsize=9, loc='lower right')
ax.set_title('E04 建筑要素三种归属方式空间对比（底色=组合分区）')
ax.set_xticks([]); ax.set_yticks([])
fig.tight_layout()
fig.savefig(OUT / 'E04_三归属方式空间对比图.png', dpi=150)
plt.close(fig)

# 点图层 GPKG
for col, lab in [('外接矩形中心', '外接矩形中心'), ('质心', '真实质心'), ('INSIDE点', 'INSIDE点')]:
    gp = gpd.GeoDataFrame(df76[['FID', 'OSM_ID', '面面积m2']],
                          geometry=[sg.Point(r[f'{col}x'], r[f'{col}y']) for _, r in df76.iterrows()],
                          crs='EPSG:32649')
    gp['组合'] = df76[f'组合_{col}']
    gp.to_file(OUT / 'E04_核验图层.gpkg', layer=lab, driver='GPKG')
# 重建的76要素面
g76.to_file(OUT / 'E04_核验图层.gpkg', layer='重建_Buildings_76_Final', driver='GPKG')
log.info('核验图层已写出。%s', time.time() - T0)

# ---------- 10. 实验记录 ----------
rec = {
    '实验编号': 'E04',
    '运行时间': time.strftime('%Y-%m-%d %H:%M:%S'),
    '输入数据': {k: str(v) for k, v in CFG.items() if isinstance(v, Path)},
    '坐标系': 'EPSG:32649',
    '重建链': '78面 −1剔除(1471888155) −1合并(1573329132两面unary_union) = 76要素(75个OSM_ID)',
    '三归属实现': '外接矩形中心=shapely bounds中点；质心=shapely centroid；INSIDE=shapely representative_point(面内保证点)。'
               'ArcGIS FeatureToPoint INSIDE 为面内代表点，与 representative_point 同类等价但不保证逐位相同；'
               '组合归属以点所在100m格网值判定。',
    '相交面积复算': 'Hazard_Combine_Poly.shp 与重建76要素逐一 intersection，与 attr CSV 99 行对账',
    '输出文件': ['E04_76个建筑三种归属方式对照.csv', 'E04_各组合建筑数量对照.csv',
               'E04_大型建筑轮廓清单.csv', 'E04_建筑跨组合检查.csv',
               'E04_跨组合要素全清单.csv', 'E04_相交面积独立复算对账.csv',
               'E04_逐要素面积与组合对账.csv', 'E04_核验图层.gpkg',
               'E04_三归属方式空间对比图.png', 'E04_技术验收报告.md'],
    '是否需要重算下游统计': '否（本轮只读核验）',
}
(OUT / 'E04_实验记录.md').write_text('# E04 实验记录\n\n```json\n' +
                                     json.dumps(rec, ensure_ascii=False, indent=2, default=str) + '\n```\n',
                                     encoding='utf-8')

summary = {
    'n76': len(g76), 'attr_rows': len(attr),
    'inter_rows_ours': len(df_inter),
    'inter_diff_rows_gt0p5': int(len(bad)),
    'big_n': len(big),
    'cross_n': len(cross),
    'insight_inconsistent': int(diff_mask.sum()),
    'excluded_feature': {'area_m2': round(float(r0.geometry.area), 2),
                         'combos': excl_combos,
                         'intersect_area_m2': round(float(excl_inter), 2),
                         'fully_in_nodata': bool(in_nodata and excl_inter < 1e-6)},
    'count_table': rows_c,
    'focus': rows_f,
}
(OUT / '_e04_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=1, default=str),
                                       encoding='utf-8')
log.info('E04 主流程完成，总耗时 %.1fs', time.time() - T0)
