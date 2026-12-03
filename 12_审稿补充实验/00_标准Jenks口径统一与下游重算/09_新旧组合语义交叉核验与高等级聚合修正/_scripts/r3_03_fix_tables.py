# -*- coding: utf-8 -*-
"""
第三轮-05：第二轮受语义映射影响成果的修正版表格
================================================
第二轮以下表格按"旧新同编号直接对应"比较，属语义错误（旧5级=标准4+5级）：
  R2_新旧组合对照.csv / R2_重点组合暴露变化对照.csv / R2_各组合建筑暴露统计.csv 的旧口径比较字段
本脚本以逐像元交叉矩阵+语义映射重新生成修正版，另存本目录，不覆盖第二轮原件。
"""
import json
import time
import logging
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(r'D:\万乡河研究_最终验收版\12_审稿补充实验\00_标准Jenks口径统一与下游重算')
OUT = BASE / '09_新旧组合语义交叉核验与高等级聚合修正'
LOGD = OUT / '_logs'
SRC = Path(r'D:\万乡河研究_最终验收版')

CFG = {
    'r2_oldcmp': str(BASE / '02_双灾种组合重算' / 'R2_新旧组合对照.csv'),
    'r2_keycmp': str(BASE / '03_承灾体暴露重算' / 'R2_重点组合暴露变化对照.csv'),
    'r2_bldg': str(BASE / '03_承灾体暴露重算' / 'R2_各组合建筑暴露统计.csv'),
    'r3_cross': str(OUT / 'R3_旧新组合逐像元交叉矩阵.csv'),
    'r3_sem': str(OUT / 'R3_旧组合到新组合构成.csv'),
    'r3_keyagg': str(OUT / 'R3_旧重点组合语义聚合暴露对照.csv'),
    'old_attr': str(SRC / '03_组合危险性' / 'Hazard_Combine_attr.csv'),
    'old_bldg': str(SRC / '03_组合危险性' / 'Building_By_Combine.csv'),
}

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r3_03_fix_tables.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('R3-03')
T0 = time.time()
log.info('R3-03 开始')

# 语义映射
def sem_codes(f0, d0):
    def one(x):
        return [1] if x in (1, 2) else [4, 5] if x == 5 else [x - 1]
    return sorted((F - 1) * 5 + D for F in one(f0) for D in one(d0))

old_attr = pd.read_csv(CFG['old_attr'])
old_attr = old_attr[old_attr['Value'].astype(str) != '合计']
old_attr['Value'] = old_attr['Value'].astype(int)
old_fd = {int(r['Value']): (int(r['Flood_Haza']), int(r['Debris_Haz'])) for _, r in old_attr.iterrows()}
old_px = {int(r['Value']): int(r['Count']) for _, r in old_attr.iterrows()}

cross = pd.read_csv(CFG['r3_cross'], index_col=0)
old_labels = list(cross.index)
old_code_by_label = {lab: int(lab.split('(')[0].replace('旧', '')) for lab in old_labels}
cross_np = cross.values

def old_index(oc):
    for i, lab in enumerate(old_labels):
        if old_code_by_label[lab] == oc:
            return i
    raise KeyError(oc)

# ---------- 修正1：新旧组合对照（语义口径） ----------
rows = []
for oc in sorted(old_fd):
    f0, d0 = old_fd[oc]
    sem = sem_codes(f0, d0)
    agg = int(cross_np[old_index(oc), [c - 1 for c in sem]].sum())
    other = agg - old_px[oc]
    # 独占性：语义集合是否仅由该旧组合构成
    exclusive = all(int(cross_np[:, c - 1].sum()) == cross_np[old_index(oc), c - 1] for c in sem)
    rel = '一对一(精确)' if len(sem) == 1 and exclusive else ('一对多(精确闭合)' if exclusive else '一对多(非独占)')
    rows.append({'旧组合编号': oc, '旧(洪涝,泥石流)': f'{f0},{d0}',
                 '语义对应新组合(编号)': '+'.join(map(str, sem)),
                 '旧口径px': old_px[oc], '旧面积km2': round(old_px[oc] * 0.01, 2),
                 '语义聚合新px': agg, '语义聚合新面积km2': round(agg * 0.01, 2),
                 '差px': agg - old_px[oc],
                 '关系定性': rel,
                 '与第二轮R2_新旧组合对照.csv的区别': '第二轮按同编号(f,d)直接比较，'
                 f'如旧({f0},{d0})被误与同号新组合比较；本表按语义区间映射'})
df1 = pd.DataFrame(rows)
df1.to_csv(OUT / 'R3_修正_R2_新旧组合对照.csv', index=False, encoding='utf-8-sig')
log.info('修正新旧组合对照:\n%s', df1.to_string())

# ---------- 修正2：重点组合暴露变化对照 ----------
df_key = pd.read_csv(CFG['r3_keyagg'])
df_key.insert(0, '与第二轮R2_重点组合暴露变化对照.csv的区别',
              '第二轮按旧组合编号→同号新组合映射（如旧13→新25），语义错误；'
              '本表按旧(F,D)语义区间映射聚合（旧13→新19+20+24+25）')
df_key.to_csv(OUT / 'R3_修正_重点组合暴露变化对照.csv', index=False, encoding='utf-8-sig')
log.info('修正重点组合对照已写出')

# ---------- 修正3：各组合建筑暴露统计的旧口径比较字段 ----------
old_bldg = pd.read_csv(CFG['old_bldg'])
old_bldg = old_bldg[old_bldg['gridcode'].astype(str) != '合计']
old_bldg['gridcode'] = old_bldg['gridcode'].astype(int)
old_cnt = old_bldg.groupby('gridcode')['轮廓数(质心口径)'].sum().to_dict()
old_area = old_bldg.groupby('gridcode')['暴露面积m2(相交口径)'].sum().to_dict()

df_b = pd.read_csv(CFG['r2_bldg'])
rows_b = []
for _, r in df_b.iterrows():
    c = int(r['组合编号'])
    srcs = [(old_code_by_label[old_labels[i]], int(cross_np[i, c - 1]))
            for i in range(len(old_labels)) if cross_np[i, c - 1] > 0]
    exclusive = len(srcs) == 1
    cnt = int(sum(old_cnt.get(oc, 0) for oc, _ in srcs))
    area = float(sum(old_area.get(oc, 0.0) for oc, _ in srcs))
    rows_b.append({'组合编号': c, '洪涝等级': int(r['洪涝等级']), '泥石流等级': int(r['泥石流等级']),
                   '建筑数量_质心口径': int(r['建筑数量_质心口径']),
                   '建筑数量_INSIDE口径': int(r['建筑数量_INSIDE口径']),
                   '建筑相交面积m2': float(r['建筑相交面积m2']),
                   '旧来源组合(px)': '; '.join(f'旧{oc}={px}' for oc, px in srcs) or '无',
                   '旧来源独占': exclusive,
                   '旧口径建筑数量_语义聚合': cnt if srcs else 0,
                   '旧口径相交面积m2_语义聚合': round(area, 1) if srcs else 0.0,
                   '比较有效性': '可直接比较（独占来源）' if exclusive
                              else '仅参考（多旧组合混合来源，未拆分）'})
df_b2 = pd.DataFrame(rows_b)
df_b2.to_csv(OUT / 'R3_修正_R2_各组合建筑暴露统计.csv', index=False, encoding='utf-8-sig')
log.info('修正建筑暴露统计(旧口径字段):\n%s', df_b2[['组合编号', '旧来源组合(px)', '旧来源独占',
                                             '旧口径建筑数量_语义聚合']].to_string())

verdict = {'修正表数量': 3, '耗时秒': round(time.time() - T0, 1)}
(OUT / 'R3_修正表结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2),
                                        encoding='utf-8')
log.info('R3-03 完成 %.1fs', time.time() - T0)
