# -*- coding: utf-8 -*-
"""E13取证小计算：因子变异系数CV、信息熵、AHP有效权重辅助量、常数因子与岩性分布核验。
仅对现有因子栅格做统计，不重算模型、不改正式成果。"""
import json
import time
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

SRC = Path(r'D:\万乡河研究_最终验收版')
OUT = SRC / '12_审稿补充实验' / 'E10-E15_数据准备与可行性盘点'
LOGD = OUT / '_logs'
LOGD.mkdir(parents=True, exist_ok=True)
U = SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m'

CFG = {
    'ahp_xlsx': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / 'AHP权重' / 'AHP原始权重计算_全精度_20261109.xlsx'),
    'flood': {'F01': ('f01_dist_river_100m.tif', '数值'), 'F02': ('f02_drainage_density_100m.tif', '数值'),
              'F04': ('f04_hand_100m.tif', '数值'), 'F06': ('f06_slope_100m.tif', '数值'),
              'F07': ('f07_landcover_100m.tif', '类别'), 'F08': ('f08_rainfall_rx1day_100m.tif', '常量')},
    'debris': {'D01': ('d01_dist_channel_100m.tif', '数值'), 'D02': ('d02_dist_road_100m.tif', '数值'),
               'D04': ('f06_slope_100m.tif', '数值'), 'D05': ('d05_relief_100m.tif', '数值'),
               'D06': ('d06_lithology_100m.tif', '类别'), 'D07': ('f07_landcover_100m.tif', '类别'),
               'D08': ('f08_rainfall_rx1day_100m.tif', '常量')},
}
logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'e13_stats.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('E13')
T0 = time.time()

import re
W = {}
for hz, sheet in [('flood', '洪涝_全精度权重'), ('debris', '泥石流_全精度权重')]:
    raw = pd.read_excel(CFG['ahp_xlsx'], sheet_name=sheet, header=None)
    pat = re.compile(r'^(F0|D0)\d$')
    d = {}
    for r in range(len(raw)):
        c = raw.iloc[r, 1]
        if isinstance(c, str) and pat.match(c.strip()):
            d[c.strip()] = float(raw.iloc[r, 3])
    W[hz] = d

rows = []
lith_dist = None
for hz, factors in [('flood', CFG['flood']), ('debris', CFG['debris'])]:
    stats_ = {}
    for code, (fn, typ) in factors.items():
        with rasterio.open(U / fn) as ds:
            a = ds.read(1).astype(np.float64); nd = ds.nodata
        v = a[a != nd]
        cv = float(v.std() / v.mean()) if v.mean() != 0 else np.nan
        hist, _ = np.histogram(v, bins=100)
        p = hist / hist.sum(); p = p[p > 0]
        E = float(-(p * np.log(p)).sum())          # 0..ln100
        E_norm = E / np.log(100)
        stats_[code] = {'typ': typ, 'cv': cv, 'E_norm': E_norm, 'n': int(v.size),
                        'min': float(v.min()), 'max': float(v.max()), 'mean': float(v.mean()),
                        'std': float(v.std()), '唯一值数': int(len(np.unique(v)))}
        if code == 'D06':
            u, c = np.unique(v.astype(int), return_counts=True)
            lith_dist = {int(k_): int(x_) for k_, x_ in zip(u, c)}
    # AHP有效权重辅助量：数值因子 w·CV / Σ(w·CV)（类别/常量因子CV无意义，单独标注）
    num = {k_: s_ for k_, s_ in stats_.items() if s_['typ'] == '数值'}
    den = sum(W[hz][k_] * s_['cv'] for k_, s_ in num.items())
    den_e = sum(1 - s_['E_norm'] for s_ in stats_.values())
    for code, s_ in stats_.items():
        rows.append({'灾种': hz, '因子': code, '类型': s_['typ'],
                     'AHP权重(全精度)': W[hz][code],
                     'CV': round(s_['cv'], 4) if not np.isnan(s_['cv']) else '',
                     '归一化信息熵E/ln100': round(s_['E_norm'], 4),
                     '有效权重辅助量 w·CV/Σ(w·CV)': round(W[hz][code] * s_['cv'] / den, 4)
                     if code in num and den else '',
                     '熵权重辅助量 (1-E)/Σ(1-E)': round((1 - s_['E_norm']) / den_e, 4),
                     '有效像元': s_['n'], 'min': round(s_['min'], 3), 'max': round(s_['max'], 3),
                     'mean': round(s_['mean'], 3), 'std': round(s_['std'], 3),
                     '唯一值数': s_['唯一值数']})
df = pd.DataFrame(rows)
df.to_csv(OUT / 'E13_因子变异与有效权重辅助统计.csv', index=False, encoding='utf-8-sig')
log.info('\n%s', df.to_string())
if lith_dist:
    pd.DataFrame([{'岩性类别': k, '像元数': v} for k, v in lith_dist.items()]).to_csv(
        OUT / 'E13_岩性类别分布.csv', index=False, encoding='utf-8-sig')
    log.info('岩性分布: %s', lith_dist)
log.info('E13取证完成 %.1fs', time.time() - T0)
