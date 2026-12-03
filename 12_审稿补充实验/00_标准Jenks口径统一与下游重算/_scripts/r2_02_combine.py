# -*- coding: utf-8 -*-
"""
第二轮-02：以标准Jenks五级栅格为输入，重建洪涝—泥石流双灾种组合
================================================================
输入（统一后标准口径）：
  Flood_Hazard_Class_Jenks5.tif, Debris_Hazard_Class_Jenks5.tif（R2-01已逐像元核验通过）
输出：
  - Hazard_Combine_Std.tif（组合栅格，编号=(洪涝-1)*5+泥石流，1..25，NoData=255）
  - 组合编号映射表、各组合像元数/面积/占比、5×5矩阵、共同有效区与NoData统计
  - 与旧 Hazard_Combine（operative口径，21组合）的对照
不预设组合数，按实际计算结果确定。
"""
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

SRC = Path(r'D:\万乡河研究_最终验收版')
HAZ = SRC / '02_危险性评价'
BASE = SRC / '12_审稿补充实验' / '00_标准Jenks口径统一与下游重算'
OUT = BASE / '02_双灾种组合重算'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = BASE / '_logs'
LOGD.mkdir(parents=True, exist_ok=True)

CFG = {
    'flood_cls': str(HAZ / 'Flood_Hazard_Class_Jenks5.tif'),
    'debris_cls': str(HAZ / 'Debris_Hazard_Class_Jenks5.tif'),
    'flood_index': str(HAZ / 'Flood_Hazard_Index.tif'),
    'debris_index': str(HAZ / 'Debris_Hazard_Index.tif'),
    'old_combine': str(SRC / '03_组合危险性' / 'Hazard_Combine.tif'),
    'old_attr': str(SRC / '03_组合危险性' / 'Hazard_Combine_attr.csv'),
    'pixel_area_m2': 10000.0,
    'out_tif': str(OUT / 'Hazard_Combine_Std.tif'),
}

import logging
logging.basicConfig(level=logging.INFO,
                    format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r2_02_combine.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('R2-02')
T0 = time.time()
log.info('R2-02 开始。配置: %s', json.dumps(CFG, ensure_ascii=False))

# ---- 读标准分级栅格 ----
rasters = {}
for hz, key in [('洪涝', 'flood_cls'), ('泥石流', 'debris_cls')]:
    with rasterio.open(CFG[key]) as ds:
        A = ds.read(1)
        rasters[hz] = dict(a=A, nodata=ds.nodata, transform=ds.transform, crs=str(ds.crs),
                           shape=ds.shape, res=ds.res, meta=ds.meta.copy())
    log.info('%s 分级栅格: shape=%s, crs=%s, nodata=%s, 有效=%d',
             hz, rasters[hz]['shape'], rasters[hz]['crs'], rasters[hz]['nodata'],
             int((A != rasters[hz]['nodata']).sum()))

# 空间参考与网格一致性
m_f, m_d = rasters['洪涝'], rasters['泥石流']
grid_ok = (m_f['shape'] == m_d['shape'] and m_f['transform'] == m_d['transform']
           and m_f['crs'] == m_d['crs'] and m_f['res'] == m_d['res'])
log.info('洪涝/泥石流分级栅格 网格与空间参考一致: %s', grid_ok)
assert grid_ok

F = m_f['a'].astype(np.int32); D = m_d['a'].astype(np.int32)
VF = F != int(m_f['nodata']); VD = D != int(m_d['nodata'])
VALID = VF & VD
n_valid = int(VALID.sum())
log.info('共同有效区=%d px；洪涝有效&泥石流NoData=%d；洪涝NoData&泥石流有效=%d；双方NoData=%d',
         n_valid, int((VF & ~VD).sum()), int((~VF & VD).sum()), int((~VF & ~VD).sum()))

# 指数栅格有效范围交叉核验
for hz, key, vm in [('洪涝', 'flood_index', VF), ('泥石流', 'debris_index', VD)]:
    with rasterio.open(CFG[key]) as ds:
        I = ds.read(1)
        iv = I != ds.nodata
    log.info('%s 指数栅格有效范围 与 分级栅格有效范围 一致: %s (差异=%d)',
             hz, bool((iv == vm).all()), int((iv ^ vm).sum()))

# ---- 组合编码 ----
combo = np.zeros(F.shape, dtype=np.int32)
combo[VALID] = (F[VALID] - 1) * 5 + D[VALID]      # 1..25
nodata_out = 255
combo_out = combo.astype(np.uint8)
combo_out[~VALID] = nodata_out

meta_out = m_f['meta'].copy()
meta_out.update(dtype='uint8', count=1, nodata=nodata_out, compress='lzw')
with rasterio.open(CFG['out_tif'], 'w', **meta_out) as ds:
    ds.write(combo_out, 1)
log.info('组合栅格已写出: %s (nodata=%d)', CFG['out_tif'], nodata_out)

# ---- 组合统计（按实际结果，不预设21种） ----
codes = np.unique(combo[VALID])
pairs = []
for c in codes:
    f_ = (int(c) - 1) // 5 + 1
    d_ = (int(c) - 1) % 5 + 1
    pairs.append((f_, d_))
cnt = {c: int((combo[VALID] == c).sum()) for c in codes}
log.info('实际出现的组合类别数 = %d（编号=%s）', len(codes), sorted(codes.tolist()))

rows = []
for c in sorted(codes.tolist()):
    f_, d_ = (c - 1) // 5 + 1, (c - 1) % 5 + 1
    px = cnt[c]
    rows.append({'组合编号': int(c), '洪涝等级': f_, '泥石流等级': d_,
                 '像元数': px, '面积km2': round(px * CFG['pixel_area_m2'] / 1e6, 4),
                 '占共同有效区比例%': round(px / n_valid * 100, 4)})
df_map = pd.DataFrame(rows)
df_map.to_csv(OUT / 'R2_组合编号映射与统计.csv', index=False, encoding='utf-8-sig')
log.info('组合映射表:\n%s', df_map.to_string())

# ---- 5×5矩阵 ----
mat = np.zeros((5, 5), dtype=np.int64)
for c, px in cnt.items():
    f_, d_ = (c - 1) // 5 + 1, (c - 1) % 5 + 1
    mat[f_ - 1, d_ - 1] = px
df_mat = pd.DataFrame(mat, index=[f'洪涝{i}' for i in range(1, 6)],
                      columns=[f'泥石流{i}' for i in range(1, 6)])
df_mat.to_csv(OUT / 'R2_组合矩阵5x5.csv', encoding='utf-8-sig')
log.info('5×5矩阵:\n%s', df_mat.to_string())
assert int(mat.sum()) == n_valid

# ---- 与旧组合对照 ----
attr_old = pd.read_csv(CFG['old_attr'])
attr_old = attr_old[attr_old['Value'].astype(str) != '合计']
old_pairs = {}
for _, r in attr_old.iterrows():
    old_pairs[(int(r['Flood_Haza']), int(r['Debris_Haz']))] = int(r['Count'])
log.info('旧组合（operative口径）类别数=%d', len(old_pairs))
cmp_rows = []
keys = sorted(set(old_pairs) | set(pairs))
for (f_, d_) in keys:
    old_px = old_pairs.get((f_, d_), 0)
    new_px = cnt.get((f_ - 1) * 5 + d_, 0)
    cmp_rows.append({'洪涝等级': f_, '泥石流等级': d_,
                     '旧口径px': old_px, '标准口径px': new_px, '差(新-旧)': new_px - old_px,
                     '旧面积km2': round(old_px * 0.01, 4), '新面积km2': round(new_px * 0.01, 4)})
df_cmp = pd.DataFrame(cmp_rows)
df_cmp.to_csv(OUT / 'R2_新旧组合对照.csv', index=False, encoding='utf-8-sig')
log.info('新旧组合对照:\n%s', df_cmp.to_string())

# 旧组合栅格编码核验（确认旧栅格编号规则）
with rasterio.open(CFG['old_combine']) as ds:
    O = ds.read(1)
    on = ds.nodata
ovals = np.unique(O[O != on])
log.info('旧组合栅格编码值=%s（%d类）', ovals.tolist(), len(ovals))

# ---- NoData统计 ----
total = F.size
nd_rows = [
    {'类别': '共同有效区（洪涝∩泥石流）', '像元数': n_valid, '面积km2': round(n_valid * 0.01, 4)},
    {'类别': '洪涝有效&泥石流NoData', '像元数': int((VF & ~VD).sum()),
     '面积km2': round(int((VF & ~VD).sum()) * 0.01, 4)},
    {'类别': '洪涝NoData&泥石流有效', '像元数': int((~VF & VD).sum()),
     '面积km2': round(int((~VF & VD).sum()) * 0.01, 4)},
    {'类别': '双方NoData', '像元数': int((~VF & ~VD).sum()),
     '面积km2': round(int((~VF & ~VD).sum()) * 0.01, 4)},
    {'类别': '全网格总计', '像元数': int(total), '面积km2': round(int(total) * 0.01, 4)},
]
pd.DataFrame(nd_rows).to_csv(OUT / 'R2_共同有效区与NoData统计.csv', index=False, encoding='utf-8-sig')
log.info('NoData统计:\n%s', pd.DataFrame(nd_rows).to_string())

verdict = {
    '输入': {'分级栅格': 'R2-01逐像元核验通过的标准Jenks五级栅格（沿用，未改）',
           '网格': '277×360 @100m EPSG:32649，洪涝/泥石流完全一致'},
    '组合编码': '编号=(洪涝等级-1)*5+泥石流等级，1..25；NoData=255',
    '实际组合类别数': int(len(codes)),
    '共同有效区px': n_valid,
    '五级矩阵和=共同有效区': bool(int(mat.sum()) == n_valid),
    '旧组合类别数': len(old_pairs),
    '输出栅格': CFG['out_tif'],
    '耗时秒': round(time.time() - T0, 1),
}
(OUT / 'R2_组合重算结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2),
                                          encoding='utf-8')
log.info('R2-02 完成，总耗时 %.1fs', time.time() - T0)
