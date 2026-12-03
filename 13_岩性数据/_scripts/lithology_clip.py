# -*- coding: utf-8 -*-
"""
万乡河流域岩性数据裁剪管线（拿到 1:20万/1:25万/1:50万公开版数据后运行）
========================================================================
用法：
  py -3 lithology_clip.py                    # 使用脚本内 CONFIG
  或修改 CONFIG 中 input_paths / lithology_field 后运行

功能：
  1. 读取岩性矢量数据（shp / gdb / gpkg，任意坐标系，自动转换 EPSG:32649）；
  2. 用用户仓库流域边界（万乡河流域边界_32649.shp）裁剪；
  3. 质检：边界自相交/空洞检查、裁剪后面积 vs 698.50 km² 核验、逐岩性类别面积统计；
  4. 输出：裁剪 GPKG、图例字段清单 CSV（含每类面积，供图例归并决策）、
     按 03_组合危险性 网格(277×360@100m) 对齐的岩性栅格 GeoTIFF；
  5. 不做岩性赋分/归并（归并表由研究者依据原始图例填写后可再运行 --merge）。

注意：不覆盖任何原始数据，全部输出写入 OUT 目录。
"""
import sys
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio.features import rasterize

SRC = Path(r'D:\万乡河研究_最终验收版')
OUT = Path(SRC / '13_岩性数据' / '裁剪成果')

CONFIG = {
    # 岩性数据来源（从地质资料馆/公开版拿到后填写，支持多个输入，自动合并）
    'input_paths': [
        # r'D:\岩性原始数据\xxx.shp',
        # r'D:\岩性原始数据\xxx.gdb',
    ],
    'input_layer': None,          # gdb/gpkg 的图层名；shp 留 None
    # 岩性字段（原始图例字段，如 1:20万数据库的 年代地层+岩性组合 字段名）
    'lithology_field': None,      # 例如 'DMAQ'（年代+岩性组合代码），运行前必须确认
    'boundary_shp': SRC / '01_基础数据' / '万乡河流域边界_32649.shp',
    'target_crs': 'EPSG:32649',
    'expected_area_km2': 698.50,          # 面积核验参考值（容差 1%）
    'area_tol': 0.01,
    # 统一 100m 栅格模板（与 03_组合危险性\Hazard_Combine.tif 完全同网格）
    'grid_tif': SRC / '03_组合危险性' / 'Hazard_Combine.tif',
    'clip_mode': 'intersects',            # 裁剪方式：intersects / within
}

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s')
log = logging.getLogger('lithology_clip')

if not CONFIG['input_paths']:
    log.error('请在 CONFIG["input_paths"] 填入岩性数据路径后重新运行。')
    log.info('获取指引见 13_岩性数据\\00_下载渠道探测结论.md 第3节。')
    sys.exit(1)
if not CONFIG['lithology_field']:
    log.error('请先查看数据字段，指定原始岩性字段 CONFIG["lithology_field"]。')
    sys.exit(1)

OUT.mkdir(parents=True, exist_ok=True)

# ---------- 1. 边界质检 ----------
bnd = gpd.read_file(CONFIG['boundary_shp'])
if bnd.crs is None or bnd.crs.to_epsg() != 32649:
    bnd = bnd.to_crs(CONFIG['target_crs'])
geom = bnd.union_all() if hasattr(bnd, 'union_all') else bnd.unary_union
bnd_area = geom.area / 1e6
log.info('边界要素=%d, 面积=%.2f km², 有效=%s, 环数=%d（>1 说明有空洞）',
         len(bnd), bnd_area, geom.is_valid, len(list(geom.interiors)))
if not geom.is_valid:
    log.warning('边界存在自相交/无效几何，自动执行 buffer(0) 修复副本用于裁剪（原始文件不动）')
    geom_fix = geom.buffer(0)
else:
    geom_fix = geom

# ---------- 2. 读入并合并岩性数据 ----------
parts = []
for p in CONFIG['input_paths']:
    p = Path(p)
    if p.suffix.lower() == '.shp':
        g = gpd.read_file(p)
    else:
        g = gpd.read_file(p, layer=CONFIG['input_layer'])
    log.info('读取 %s：%d 要素，crs=%s', p.name, len(g), g.crs)
    parts.append(g)
gdf = pd.concat(parts, ignore_index=True)
lf = CONFIG['lithology_field']
if lf not in gdf.columns:
    log.error('字段 %s 不存在。实际字段：%s', lf, list(gdf.columns))
    sys.exit(1)
if gdf.crs is None:
    log.error('输入数据无坐标系定义，请先指定坐标系（不要猜测）。')
    sys.exit(1)
gdf = gdf.to_crs(CONFIG['target_crs'])
log.info('合并后要素=%d，已转换至 %s', len(gdf), CONFIG['target_crs'])

# ---------- 3. 裁剪 ----------
if CONFIG['clip_mode'] == 'within':
    clipped = gdf[gdf.geometry.within(geom_fix)].copy()
else:
    clipped = gdf[gdf.geometry.intersects(geom_fix)].copy()
    clipped['geometry'] = clipped.geometry.intersection(geom_fix)
clipped = clipped[~clipped.geometry.is_empty]
clipped['clip_area_m2'] = clipped.geometry.area
clip_km2 = clipped['clip_area_m2'].sum() / 1e6
log.info('裁剪后要素=%d，相交面积合计=%.2f km²', len(clipped), clip_km2)
ok = abs(clip_km2 - CONFIG['expected_area_km2']) / CONFIG['expected_area_km2'] <= CONFIG['area_tol']
log.info('面积核验: %.2f vs 参考 %.2f km²（容差 %.0f%%）→ %s',
         clip_km2, CONFIG['expected_area_km2'], CONFIG['area_tol'] * 100,
         '通过' if ok else '不通过（检查边界覆盖/投影/空洞）')

# ---------- 4. 图例字段清单（供归并决策，不自行归并） ----------
tbl = clipped.groupby(lf).agg(
    要素数=('clip_area_m2', 'size'), 面积km2=('clip_area_m2', lambda s: s.sum() / 1e6)).reset_index()
tbl['面积占比%'] = tbl['面积km2'] / clip_km2 * 100
tbl = tbl.sort_values('面积km2', ascending=False)
tbl.to_csv(OUT / '岩性图例字段清单_待归并.csv', index=False, encoding='utf-8-sig')
log.info('原始图例类别数=%d，清单已输出（归并表请研究者填写）', len(tbl))

# ---------- 5. 统一 100m 栅格 ----------
with rasterio.open(CONFIG['grid_tif']) as ds:
    gtr, gshape, gcrs = ds.transform, ds.shape, ds.crs
rast = rasterize(
    [(geom_, i + 1) for i, geom_ in enumerate(clipped.geometry)],
    out_shape=gshape, transform=gtr, fill=0, all_touched=False, dtype='int32')
# 类别编号对照表
code_tbl = pd.DataFrame({'栅格代码': range(1, len(clipped) + 1),
                         lf: clipped[lf].values})
code_tbl.to_csv(OUT / '岩性栅格代码对照表.csv', index=False, encoding='utf-8-sig')
prof = dict(driver='GTiff', height=gshape[0], width=gshape[1], count=1, dtype='int32',
            crs=gcrs, transform=gtr, nodata=0, compress='lzw')
with rasterio.open(OUT / '万乡河流域岩性_100m_32649.tif', 'w', **prof) as dst:
    dst.write(rast, 1)
log.info('100m 岩性栅格已写出（网格与 Hazard_Combine.tif 完全一致）')

# ---------- 6. 输出 GPKG ----------
clipped.drop(columns=[c for c in ['clip_area_m2'] if c in clipped.columns]).to_file(
    OUT / '万乡河流域岩性_裁剪_32649.gpkg', driver='GPKG')
log.info('裁剪矢量 GPKG 已写出。全部输出目录：%s', OUT)

# ---------- 7. 核验摘要 ----------
(OUT / '_核验摘要.txt').write_text(
    f"边界面积 = {bnd_area:.2f} km²\n"
    f"裁剪后相交面积 = {clip_km2:.2f} km²\n"
    f"参考面积 = {CONFIG['expected_area_km2']} km²\n"
    f"核验 = {'通过' if ok else '不通过'}\n"
    f"原始图例类别数 = {len(tbl)}\n"
    f"岩性字段 = {lf}\n", encoding='utf-8')
log.info('完成。')
