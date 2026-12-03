# -*- coding: utf-8 -*-
"""
第二轮-08：E01 报告与结果文件一致性修正
========================================
问题定位（第一轮遗留）：
  1. S2/S3 出口距出口点距离在最终CSV(618.5/0.0 m)、运行汇总JSON(101671.6/101430.0 m)、
     e01_extend.log(同JSON错误值)之间不一致；报告正文§3.4用了约619 m（正确）。
  2. E01_运行汇总.json 的 t_zone 段为早期诊断口径（"(河网附近>150m)"聚合，95%），
     与最终 E01_T区D8去向检查.csv（流路终点+最近河段≤200m命名）口径不一致，未标注。
  3. _logs/e01_run.log 为首轮诊断性运行（出口吸附结果异常：U0→(1681,3098) acc=3128 km² 等），
     未标注为历史诊断，易与最终成果(e01_extend.log)混淆。
本轮修正：
  - 以实际DEM仿射变换(30m, origin 414459/2918545)+出口点(507383.996,2867830.244)+最终水文缓存
    的出口格网，独立复算六方案出口距离；
  - 生成修正版运行汇总JSON（距离字段修正、t_zone替换为最终CSV口径并保留原段标注为历史诊断）；
  - 核验T区去向CSV内部一致性（各方案像元合计、占比合计）；
  - 明确三种T区去向口径的界限与可表述结论。
"""
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

SRC = Path(r'D:\万乡河研究_最终验收版')
E01 = SRC / '12_审稿补充实验' / 'E01_烧录边界敏感性'
BASE = SRC / '12_审稿补充实验' / '00_标准Jenks口径统一与下游重算'
OUT = BASE / '08_E01报告一致性修正'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = BASE / '_logs'

CFG = {
    'dem': str(SRC / '01_基础数据' / 'working_dem_utm49n.tif'),
    'outlet_xy': (507383.9962370241, 2867830.2433539876),
    'exits': {'U0': (1686, 3096), 'B5': (1684, 3098), 'S1': (1690, 3097),
              'S0': (1690, 3097), 'S2': (1698, 3078), 'S3': (1690, 3097)},
    'csv': str(E01 / 'E01_S0_S3_边界面积对照.csv'),
    'json': str(E01 / 'E01_运行汇总.json'),
    'tzone_csv': str(E01 / 'E01_T区D8去向检查.csv'),
}

import logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r2_08_e01_consistency.log', mode='w',
                                                 encoding='utf-8'), logging.StreamHandler()])
log = logging.getLogger('R2-08')
T0 = time.time()
log.info('R2-08 开始')

# ---------- 1. 出口距离独立复算 ----------
with rasterio.open(CFG['dem']) as ds:
    tr = ds.transform
    dem_shape = ds.shape
ox, oy = CFG['outlet_xy']
col_o = int((ox - tr.c) / tr.a)
row_o = int((tr.f - oy) / (-tr.e))
log.info('DEM: shape=%s res=%s origin=(%.2f, %.2f)；出口点所在格=(行%d,列%d)',
         dem_shape, ds.res, tr.c, tr.f, row_o, col_o)

rows_d = []
for k, (r, c) in CFG['exits'].items():
    xc = tr.c + (c + 0.5) * tr.a
    yc = tr.f + (r + 0.5) * tr.e
    d = float(((xc - ox) ** 2 + (yc - oy) ** 2) ** 0.5)
    rows_d.append({'方案': k, '出口格网(行,列)': f'{r},{c}', '格网中心x': round(xc, 2),
                   '格网中心y': round(yc, 2), '复算距离m': round(d, 2)})
df_d = pd.DataFrame(rows_d)

# 与最终CSV、JSON对照
df_csv = pd.read_csv(CFG['csv'])
json0 = json.loads(Path(CFG['json']).read_text(encoding='utf-8'))
csv_d = dict(zip(df_csv['方案'], df_csv['出口距出口点m']))
json_d = {k: v.get('出口距出口点m') for k, v in json0['scenarios'].items()}
df_d['最终CSV值'] = df_d['方案'].map(csv_d)
df_d['JSON值'] = df_d['方案'].map(json_d)
df_d['复算-CSV差'] = (df_d['复算距离m'] - df_d['最终CSV值']).round(2)
df_d['JSON值是否错误'] = (df_d['JSON值'].round(2) != df_d['复算距离m'])
df_d.to_csv(OUT / 'R2_E01_出口距离核算.csv', index=False, encoding='utf-8-sig')
log.info('出口距离核算:\n%s', df_d.to_string())

# ---------- 2. T区去向CSV内部一致性核验 ----------
tz = pd.read_csv(CFG['tzone_csv'])
tz['去向'] = tz['去向'].astype(str)
g = tz.groupby('方案').agg(像元合计=('像元数', 'sum'), 面积合计km2=('面积km2', 'sum'),
                        占比合计=('占T区%', 'sum'), 行数=('去向', 'size')).reset_index()
g.to_csv(OUT / 'R2_E01_T区去向一致性核验.csv', index=False, encoding='utf-8-sig')
log.info('T区去向CSV按方案合计:\n%s', g.to_string())
tz_target = g['像元合计'].nunique() == 1
log.info('六方案T区像元总数是否一致: %s (合计=%s)', tz_target,
         g['像元合计'].unique().tolist())

# ---------- 3. 修正版运行汇总JSON ----------
fixed = json.loads(Path(CFG['json']).read_text(encoding='utf-8'))
fix_note = {}
for k, (r, c) in CFG['exits'].items():
    xc = tr.c + (c + 0.5) * tr.a
    yc = tr.f + (r + 0.5) * tr.e
    d = round(float(((xc - ox) ** 2 + (yc - oy) ** 2) ** 0.5), 2)
    old_v = fixed['scenarios'][k].get('出口距出口点m')
    fixed['scenarios'][k]['出口距出口点m'] = d
    if old_v is not None and abs(float(old_v) - d) > 0.5:
        fix_note[k] = {'原JSON值': old_v, '修正值': d}
fixed['scenarios']['S2']['备注'] = ('1000m备选(fallback)：250m主规则无候选；出口沟段流路重组，'
                                '距出口点618.47m（报告§3.4约619m一致）')
# t_zone 段：原JSON为历史诊断口径，替换为最终CSV口径并保留原段
if 't_zone' in fixed:
    fixed['t_zone_历史诊断_已废弃'] = fixed['t_zone']
    fixed.pop('t_zone')
    tz_final = []
    for _, r0 in tz.iterrows():
        tz_final.append({'方案': r0['方案'], '去向(流路终点+最近河段≤200m命名)': str(r0['去向']),
                         '像元数': int(r0['像元数']), '面积km2': float(r0['面积km2']),
                         '占T区%': float(r0['占T区%'])})
    fixed['t_zone'] = tz_final
fixed['R2修正说明'] = {
    '修正日期': time.strftime('%Y-%m-%d %H:%M:%S'),
    '距离字段修正': fix_note,
    't_zone口径': '原t_zone段为早期诊断口径("(河网附近>150m)"聚合)，已保留在'
               't_zone_历史诊断_已废弃；现行口径=沿D8流路追踪至终点+最近河段(≤200m)命名，'
               '与 E01_T区D8去向检查.csv 一致',
    '距离复算依据': 'DEM仿射变换(30m, origin 414459.0/2918545.24) + 出口点'
               '(507383.996, 2867830.244) + 最终水文缓存出口格网，独立复算',
    '日志标注': '_logs/e01_run.log 为首轮诊断性运行（出口吸附异常，成果已被'
             'e01_extend.log 最终复算取代），属历史诊断记录，不得作为成果引用',
}
(OUT / 'R2_E01_运行汇总_修正.json').write_text(json.dumps(fixed, ensure_ascii=False, indent=2),
                                               encoding='utf-8')
log.info('修正版JSON已写出。距离字段修正: %s', json.dumps(fix_note, ensure_ascii=False))

# ---------- 4. 三口径对照表 ----------
caliber_rows = [
    {'口径': '①沿D8流路追踪终点+最近河段(≤200m)命名', '载体': 'E01_T区D8去向检查.csv（最终）',
     '湘江数值': '约130.7-130.8 km²(33%)', '未命名': '(未命名河段)约230 km²(58%)',
     '结论边界': '仅支持"烧录≥10m后T区不再汇入万乡河口(≈0.1%)"'},
    {'口径': '②河网附近>150m聚合（历史诊断）', '载体': '原JSON t_zone段（已废弃标注）',
     '湘江数值': '无(被聚合为"(河网附近>150m)"95%)', '未命名': '-',
     '结论边界': '仅诊断用，不得引用'},
    {'口径': '③穿过T区的河段名（早期口径核查）', '载体': '报告§3.2注',
     '湘江数值': '湘江干流393.4 km²', '未命名': '-',
     '结论边界': '与①②口径不同不可直接相比；其含义是空间上穿过T区的河段名，非流路终点归属'},
]
pd.DataFrame(caliber_rows).to_csv(OUT / 'R2_E01_T区去向三口径对照.csv', index=False,
                                  encoding='utf-8-sig')
log.info('三口径对照:\n%s', pd.DataFrame(caliber_rows).to_string())

verdict = {
    '出口距离': {k: df_d.loc[df_d['方案'] == k, '复算距离m'].iloc[0] for k in CFG['exits']},
    '最终CSV距离与复算一致': bool((df_d['复算-CSV差'].abs() <= 0.02).all()),
    'JSON距离错误方案': list(fix_note.keys()),
    'T区CSV六方案像元合计一致': bool(tz_target),
    '耗时秒': round(time.time() - T0, 1),
}
(OUT / 'R2_E01_修正结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2),
                                          encoding='utf-8')
log.info('R2-08 完成，总耗时 %.1fs。%s', time.time() - T0, json.dumps(verdict, ensure_ascii=False))
