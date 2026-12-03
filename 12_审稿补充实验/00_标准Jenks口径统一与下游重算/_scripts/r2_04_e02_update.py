# -*- coding: utf-8 -*-
"""
第二轮-04：E02 历史灾害邻域统计更新（统一标准Jenks口径）
========================================================
保留内容：
  - Hf/Hd 连续指数的均值/最大/最小统计与坐标扰动统计；
  - 事件与位置口径：3条事件记录（WX-01/04/05）对应2个独立位置
    （LOC-1 龙水站：WX-01 2017洪涝 与 WX-04 2019洪涝 同坐标；LOC-2 井门前：WX-05 2019泥石流）；
  - 窗口/半径配置与第一轮一致：LOC-1 3×3/5×5/11×11/21×21，半径100/250/500/1000m；
    LOC-2 11×11/21×21，半径250/500m。
更新内容：
  - 五级频数/比例改用 R2-01 逐像元核验通过的标准Jenks分级栅格（同一套口径）；
  - 组合类型Top5 改用标准口径 Hazard_Combine_Std.tif（25类），并给出(洪涝,泥石流)标注；
  - 明确边界：邻域命中仅作空间对照证据，不做AUC/ROC/预测准确率评价。
"""
import json
import time
import logging
import collections
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import geopandas as gpd

SRC = Path(r'D:\万乡河研究_最终验收版')
BASE = SRC / '12_审稿补充实验' / '00_标准Jenks口径统一与下游重算'
OUT = BASE / '04_E02邻域统计更新'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = BASE / '_logs'

CFG = {
    'hf': str(SRC / '02_危险性评价' / 'Flood_Hazard_Index.tif'),
    'hd': str(SRC / '02_危险性评价' / 'Debris_Hazard_Index.tif'),
    'hf_cls': str(SRC / '02_危险性评价' / 'Flood_Hazard_Class_Jenks5.tif'),
    'hd_cls': str(SRC / '02_危险性评价' / 'Debris_Hazard_Class_Jenks5.tif'),
    'combine_std': str(BASE / '02_双灾种组合重算' / 'Hazard_Combine_Std.tif'),
    'gpkg': str(SRC / '09_过程与原始数据' / '历史灾害数据库' / 'Wanxiang_Historical_Disaster_Points.gpkg'),
    'windows_loc1': [3, 5, 11, 21],
    'windows_loc2': [11, 21],
    'radii_loc1': [100, 250, 500, 1000],
    'radii_loc2': [250, 500],
    '第一轮脚本': '12_审稿补充实验/_scripts/e02_neighborhood.py（窗口/半径配置与统计模板沿用）',
}

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r2_04_e02_update.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('R2-04')
T0 = time.time()
log.info('R2-04 开始。配置: %s', json.dumps(CFG, ensure_ascii=False))

data, meta = {}, {}
for key in ['hf', 'hd', 'hf_cls', 'hd_cls', 'combine_std']:
    with rasterio.open(CFG[key]) as s:
        data[key] = s.read(1)
        meta[key] = {'crs': str(s.crs), 'transform': list(s.transform)[:6],
                     'shape': (s.height, s.width), 'nodata': s.nodata}
    log.info('%s: shape=%s nodata=%s', key, meta[key]['shape'], meta[key]['nodata'])
TR = rasterio.open(CFG['hf']).transform
H, W = data['hf'].shape
assert data['hd'].shape == data['hf_cls'].shape == data['hd_cls'].shape == data['combine_std'].shape == (H, W)

def rc_to_xy(r, c):
    return TR.c + (c + 0.5) * TR.a, TR.f + (r + 0.5) * TR.e

def xy_to_rc(x, y):
    return int((TR.f - y) / (-TR.e)), int((x - TR.c) / TR.a)

gdf = gpd.read_file(CFG['gpkg'])
log.info('历史灾害GPKG要素=%d, CRS=%s', len(gdf), gdf.crs)
gdf_utm = gdf.to_crs('EPSG:32649')
# 只取流域内事件记录（第一轮口径）：WX-01/WX-04/WX-05 共3条，对应2个独立位置
gdf_in = gdf_utm[gdf_utm['inside_watershed'].astype(str) == '是'].copy()
ev = {r['event_id']: {'geom': r.geometry, 'location': r['location'],
                      'accuracy': r['coordinate_accuracy'], 'type': r['disaster_type']}
      for _, r in gdf_in.iterrows()}
assert sorted(ev) == ['WX-01', 'WX-04', 'WX-05'], f'流域内事件应为3条: {sorted(ev)}'
loc1_ids = ['WX-01', 'WX-04']
assert np.allclose(np.array(ev['WX-01']['geom'].coords[0]), np.array(ev['WX-04']['geom'].coords[0])), \
    'WX-01与WX-04应同坐标（同一位置LOC-1）'
loc1_xy = np.array(ev['WX-01']['geom'].coords[0])
loc2_xy = np.array(ev['WX-05']['geom'].coords[0])
loc1_rc, loc2_rc = xy_to_rc(*loc1_xy), xy_to_rc(*loc2_xy)
log.info('口径确认: 3条事件记录=2个独立位置 LOC-1龙水站(WX-01/WX-04) rc=%s, LOC-2井门前(WX-05) rc=%s',
         loc1_rc, loc2_rc)

def combo_label(c):
    f_, d_ = (int(c) - 1) // 5 + 1, (int(c) - 1) % 5 + 1
    return f'组合{int(c)}(F{f_}D{d_})'

def window_stats(rc, win, event_ids, loc_label):
    r0 = rc[0] - win // 2
    c0 = rc[1] - win // 2
    sl = (slice(max(0, r0), min(H, r0 + win)), slice(max(0, c0), min(W, c0 + win)))
    rows = []
    for hazard, idx_key, cls_key in [('Hf', 'hf', 'hf_cls'), ('Hd', 'hd', 'hd_cls')]:
        idx = data[idx_key][sl]
        cls = data[cls_key][sl]
        valid = idx != -9999
        n_valid = int(valid.sum())
        freq = collections.Counter(cls[valid].tolist())
        row = {'事件': '+'.join(event_ids), '位置': loc_label, '窗口': f'{win}x{win}', '指标': hazard,
               '均值': round(float(idx[valid].mean()), 4) if n_valid else None,
               '最大': round(float(idx[valid].max()), 4) if n_valid else None,
               '最小': round(float(idx[valid].min()), 4) if n_valid else None,
               '有效像元数': n_valid, 'NoData比例': round(1 - n_valid / idx.size, 4)}
        for lv in range(1, 6):
            row[f'{lv}级像元数'] = int(freq.get(lv, 0))
            row[f'{lv}级比例%'] = round(freq.get(lv, 0) / n_valid * 100, 2) if n_valid else None
        rows.append(row)
    comb = data['combine_std'][sl]
    vcomb = comb[comb != 255]
    freqc = collections.Counter(vcomb.tolist())
    row = {'事件': '+'.join(event_ids), '位置': loc_label, '窗口': f'{win}x{win}',
           '指标': '组合(标准口径25类)', '均值': '', '最大': '', '最小': '',
           '有效像元数': int(vcomb.size), 'NoData比例': round(1 - vcomb.size / comb.size, 4)}
    top = freqc.most_common(5)
    row['组合构成Top5'] = '; '.join(f'{combo_label(k)}={v}({v / vcomb.size * 100:.1f}%)'
                              for k, v in top) if vcomb.size else ''
    rows.append(row)
    return rows

all_rows = []
for ids, rc, wins, label in [(loc1_ids, loc1_rc, CFG['windows_loc1'], 'LOC-1龙水站'),
                             (['WX-05'], loc2_rc, CFG['windows_loc2'], 'LOC-2井门前')]:
    for win in wins:
        all_rows.extend(window_stats(rc, win, ids, label))
df_win = pd.DataFrame(all_rows)
df_win.to_csv(OUT / 'R2_E02_历史灾害邻域统计_标准口径.csv', index=False, encoding='utf-8-sig')
log.info('邻域统计:\n%s', df_win.to_string())

def circle_stats(rc, radius_m, loc_label, event_ids):
    rad_cells = int(np.ceil(radius_m / 100.0))
    r0, r1 = max(0, rc[0] - rad_cells), min(H, rc[0] + rad_cells + 1)
    c0, c1 = max(0, rc[1] - rad_cells), min(W, rc[1] + rad_cells + 1)
    yy, xx = np.mgrid[r0:r1, c0:c1]
    xs = TR.c + (xx + 0.5) * TR.a
    ys = TR.f + (yy + 0.5) * TR.e
    cx, cy = rc_to_xy(*rc)
    dmask = (xs - cx) ** 2 + (ys - cy) ** 2 <= radius_m ** 2
    rows = []
    for hazard, idx_key, cls_key in [('Hf', 'hf', 'hf_cls'), ('Hd', 'hd', 'hd_cls')]:
        idx = data[idx_key][r0:r1, c0:c1]
        cls = data[cls_key][r0:r1, c0:c1]
        valid = (idx != -9999) & dmask
        n = int(valid.sum())
        freq = collections.Counter(cls[valid].tolist())
        row = {'事件': '+'.join(event_ids), '位置': loc_label, '扰动半径m': radius_m, '指标': hazard,
               '均值': round(float(idx[valid].mean()), 4) if n else None,
               '最大': round(float(idx[valid].max()), 4) if n else None,
               '最小': round(float(idx[valid].min()), 4) if n else None,
               '有效像元数': n}
        for lv in range(1, 6):
            row[f'{lv}级像元数'] = int(freq.get(lv, 0))
            row[f'{lv}级比例%'] = round(freq.get(lv, 0) / n * 100, 2) if n else None
        rows.append(row)
    return rows

pert_rows = []
for ids, rc, radii, label in [(loc1_ids, loc1_rc, CFG['radii_loc1'], 'LOC-1龙水站(±0.1~1km)'),
                              (['WX-05'], loc2_rc, CFG['radii_loc2'], 'LOC-2井门前(±0.5km)')]:
    for rad in radii:
        pert_rows.extend(circle_stats(rc, rad, label, ids))
df_pert = pd.DataFrame(pert_rows)
df_pert.to_csv(OUT / 'R2_E02_坐标扰动统计_标准口径.csv', index=False, encoding='utf-8-sig')
log.info('坐标扰动统计:\n%s', df_pert.to_string())

# 与第一轮五级频数一致性核对（第一轮 e02 用的就是标准分级栅格，应完全一致）
old = SRC / '12_审稿补充实验' / 'E02_历史灾害邻域' / 'E02_历史灾害邻域统计.csv'
same_note = '未找到第一轮CSV，跳过核对'
if old.exists():
    df_old = pd.read_csv(old)
    key_cols = ['事件', '位置', '窗口', '指标']
    mg = df_win.merge(df_old, on=key_cols, suffixes=('_new', '_old'))
    diff_rows = 0
    for lv in range(1, 6):
        a = mg[f'{lv}级像元数_new']; b = mg[f'{lv}级像元数_old']
        diff_rows += int((a.fillna(-1) != b.fillna(-1)).sum())
    same_note = f'第一轮五级频数与新口径复算逐行比对: 不一致行数={diff_rows}（0=完全一致）'
    log.info(same_note)

verdict = {
    '事件口径': '3条事件记录（WX-01/WX-04/WX-05）对应2个独立位置（LOC-1龙水站、LOC-2井门前）',
    '分级口径': '标准Jenks五级（R2-01逐像元核验通过的分级栅格）',
    '组合口径': 'Hazard_Combine_Std.tif 标准口径25类，Top5带(洪涝,泥石流)标注',
    '用途边界': '邻域命中仅作空间对照证据；不做AUC/ROC/预测准确率评价',
    '与第一轮五级频数核对': same_note,
    '耗时秒': round(time.time() - T0, 1),
}
(OUT / 'R2_E02_更新结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2),
                                          encoding='utf-8')
log.info('R2-04 完成，总耗时 %.1fs。%s', time.time() - T0, json.dumps(verdict, ensure_ascii=False))
