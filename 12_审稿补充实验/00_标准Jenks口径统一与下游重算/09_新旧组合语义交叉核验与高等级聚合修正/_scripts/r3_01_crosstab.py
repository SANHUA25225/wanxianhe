# -*- coding: utf-8 -*-
"""
第三轮-01/02/03：旧新组合语义交叉核验与高等级聚合统计
========================================================
背景：旧operative口径与新标准Jenks口径的等级编号同为1—5但区间不同：
  旧1级(H==全局最小) + 旧2级(min<H<=b1) = 标准1级(H<=b1)
  旧3级(b1<H<=b2) = 标准2级
  旧4级(b2<H<=b3) = 标准3级
  旧5级(H>b3) = 标准4级+标准5级
因此旧(5,5)的语义等价区 = 新组合19/20/24/25（F>=4且D>=4）= "较高及高等级交叠区A"，
而新组合25(F5,D5)=1.57km²是"最高等级交叠区B"。两者不得混称"双高"。
第二轮R2_重点组合暴露变化对照等按"同编号直接映射"比较（旧13→新25），属语义错误，本轮修正。

任务：
 1. 旧Hazard_Combine.tif × 新Hazard_Combine_Std.tif 逐像元交叉表（69726 px闭合）；
 2. 旧21类→新25类构成、新25类←旧来源构成、语义映射表（含一对一/一对多/非独占标注）；
 3. A区(新19/20/24/25)与B区(新25)全指标暴露统计（人口/建筑/道路/桥梁/学校/居民点）；
 4. 旧重点组合13/11/14/17/9/1 的语义聚合暴露对照与闭合核验。
"""
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

SRC = Path(r'D:\万乡河研究_最终验收版')
BASE = SRC / '12_审稿补充实验' / '00_标准Jenks口径统一与下游重算'
OUT = BASE / '09_新旧组合语义交叉核验与高等级聚合修正'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = OUT / '_logs'
LOGD.mkdir(parents=True, exist_ok=True)

CFG = {
    'old_combine': str(SRC / '03_组合危险性' / 'Hazard_Combine.tif'),
    'old_attr': str(SRC / '03_组合危险性' / 'Hazard_Combine_attr.csv'),
    'new_combine': str(BASE / '02_双灾种组合重算' / 'Hazard_Combine_Std.tif'),
    'r2_dir': str(BASE / '03_承灾体暴露重算'),
    'old_pop': str(SRC / '03_组合危险性' / 'Population_By_Combine.csv'),
    'old_bldg': str(SRC / '03_组合危险性' / 'Building_By_Combine.csv'),
    'old_road': str(SRC / '03_组合危险性' / 'Road_By_Combine.csv'),
    'pop_100m': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'pop_exposure_100m.tif'),
}

import logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r3_01_crosstab.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('R3-01')
T0 = time.time()
log.info('R3-01 开始')

# ---------- 读两张组合栅格 ----------
with rasterio.open(CFG['old_combine']) as ds:
    O = ds.read(1).astype(np.int32)
    tr = ds.transform
with rasterio.open(CFG['new_combine']) as ds:
    N = ds.read(1).astype(np.int32)
assert O.shape == N.shape
VALID = (O != 2147483647) & (N != 255)
n_valid = int(VALID.sum())
log.info('旧栅格有效=%d, 新栅格有效=%d, 共同有效=%d, 仅旧=%d, 仅新=%d',
         int((O != 2147483647).sum()), int((N != 255).sum()), n_valid,
         int(((O != 2147483647) & (N == 255)).sum()), int(((O == 2147483647) & (N != 255)).sum()))

old_attr = pd.read_csv(CFG['old_attr'])
old_attr = old_attr[old_attr['Value'].astype(str) != '合计']
old_attr['Value'] = old_attr['Value'].astype(int)
old_fd = {int(r['Value']): (int(r['Flood_Haza']), int(r['Debris_Haz'])) for _, r in old_attr.iterrows()}
old_codes = sorted(old_fd)
new_codes = list(range(1, 26))

o_v = O[VALID]; n_v = N[VALID]
# 交叉频数矩阵（行=旧21类, 列=新25类）
cross = np.zeros((len(old_codes), 25), dtype=np.int64)
for i, oc in enumerate(old_codes):
    cnt = np.bincount(n_v[o_v == oc], minlength=26)
    cross[i, :] = cnt[1:26]
df_cross = pd.DataFrame(cross, index=[f'旧{oc}(F{old_fd[oc][0]}D{old_fd[oc][1]})' for oc in old_codes],
                        columns=[f'新{c}(F{(c-1)//5+1}D{(c-1)%5+1})' for c in range(1, 26)])
df_cross.to_csv(OUT / 'R3_旧新组合逐像元交叉矩阵.csv', encoding='utf-8-sig')
log.info('交叉矩阵: 合计=%d (应为%d), 行合计和=%d, 列合计和=%d',
         int(cross.sum()), n_valid, int(cross.sum(axis=1).sum()), int(cross.sum(axis=0).sum()))
assert int(cross.sum()) == n_valid == 69726

def new_fd(c):
    return (c - 1) // 5 + 1, (c - 1) % 5 + 1

# 语义映射：旧f级→新F级集合；旧d级→新D级集合
# 旧1级(H==min)与旧2级(min<H<=b1)合并=标准1级；旧3=标2；旧4=标3；旧5=标4+标5（两灾种同构）
def sem_new_f(f_old):
    return [1] if f_old in (1, 2) else [4, 5] if f_old == 5 else [f_old - 1]
def sem_new_d(d_old):
    return [1] if d_old in (1, 2) else [4, 5] if d_old == 5 else [d_old - 1]

# ---------- 旧→新构成 + 语义映射核验 ----------
rows_comp = []
rows_sem = []
old_pop = pd.read_csv(CFG['old_pop']); old_pop = old_pop[old_pop['Value'].astype(str) != '合计']
old_pop_m = {int(r['Value']): float(r['人口SUM']) for _, r in old_pop.iterrows()}
old_bldg = pd.read_csv(CFG['old_bldg']); old_bldg = old_bldg[old_bldg['gridcode'].astype(str) != '合计']
old_bldg_m = {}
for _, r in old_bldg.iterrows():
    k = int(r['gridcode'])
    old_bldg_m[k] = old_bldg_m.get(k, 0.0) + float(r['暴露面积m2(相交口径)'])
old_road = pd.read_csv(CFG['old_road']); old_road = old_road[old_road['gridcode'].astype(str) != '合计']
old_road_m = {}
for _, r in old_road.iterrows():
    k = int(r['gridcode'])
    old_road_m[k] = old_road_m.get(k, 0.0) + float(r['道路长度km'])

# 新组合逐组合统计（衔接第二轮成果）
df_pop2 = pd.read_csv(Path(CFG['r2_dir']) / 'R2_各组合人口统计.csv')
df_b2 = pd.read_csv(BASE / '06_E04建筑归属更新' / 'R2_E04_各组合建筑归属与相交面积.csv')
df_r2 = pd.read_csv(Path(CFG['r2_dir']) / 'R2_各组合道路长度统计.csv')
pop2 = dict(zip(df_pop2['组合编号'], df_pop2['人口总量']))
bldg2 = dict(zip(df_b2['组合编号'], df_b2['相交面积m2']))
bcnt2 = dict(zip(df_b2['组合编号'], df_b2['质心归属要素数']))
road2 = dict(zip(df_r2['组合编号'], df_r2['道路长度km']))
bridges = pd.read_csv(Path(CFG['r2_dir']) / 'R2_桥梁新组合归属.csv')
schools = pd.read_csv(Path(CFG['r2_dir']) / 'R2_学校新组合归属.csv')
settles = pd.read_csv(Path(CFG['r2_dir']) / 'R2_居民点新组合归属.csv')

for oc in old_codes:
    f0, d0 = old_fd[oc]
    tot = int(cross[old_codes.index(oc)].sum())
    nz = [(c, int(cross[old_codes.index(oc), c - 1])) for c in range(1, 26)
          if cross[old_codes.index(oc), c - 1] > 0]
    comp = '; '.join(f'新{c}(F{new_fd(c)[0]}D{new_fd(c)[1]})={px}px({px/tot*100:.1f}%)' for c, px in nz)
    rows_comp.append({'旧组合': oc, '旧(F,D)': f'{f0},{d0}', '像元数': tot,
                      '面积km2': round(tot * 0.01, 2), '旧人口': old_pop_m.get(oc),
                      '新组合构成': comp})
    # 语义期望的新组合集合
    exp = {(F, D): 0 for F in sem_new_f(f0) for D in sem_new_d(d0)}
    got = {new_fd(c): px for c, px in nz}
    in_expected = all(new_fd(c) in exp for c, _ in nz)
    # 独占性：期望集合中的新组合是否完全由该旧组合构成
    exclusive = all(got.get(k, 0) == int(cross[:, (k[0]-1)*5 + k[1] - 1].sum()) for k in exp)
    rows_sem.append({'旧组合': oc, '旧(F,D)': f'{f0},{d0}',
                     '语义对应新组合': '; '.join(f'新{(k[0]-1)*5+k[1]}(F{k[0]}D{k[1]})' for k in sorted(exp)),
                     '实际落入新组合': comp,
                     '全部落入语义集合': in_expected,
                     '旧组合独占语义集合': exclusive,
                     '关系定性': '一对一(精确)' if (len(nz) == 1 and in_expected and exclusive)
                                else ('一对多(精确闭合)' if (in_expected and exclusive)
                                      else ('一对多(非独占)' if in_expected else '语义不一致!')),
                     '旧像元数': tot, '旧面积km2': round(tot * 0.01, 2)})
df_comp = pd.DataFrame(rows_comp)
df_comp.to_csv(OUT / 'R3_旧组合到新组合构成.csv', index=False, encoding='utf-8-sig')
df_sem = pd.DataFrame(rows_sem)
df_sem.to_csv(OUT / 'R3_旧新组合语义映射表.csv', index=False, encoding='utf-8-sig')
log.info('语义映射核验:\n%s', df_sem[['旧组合', '旧(F,D)', '关系定性', '全部落入语义集合']].to_string())

# ---------- 新→旧来源构成 ----------
rows_new = []
for c in range(1, 26):
    col = cross[:, c - 1]
    tot = int(col.sum())
    nz = [(oc, int(col[i])) for i, oc in enumerate(old_codes) if col[i] > 0]
    comp = '; '.join(f'旧{oc}(F{old_fd[oc][0]}D{old_fd[oc][1]})={px}px({px/tot*100:.1f}%)' for oc, px in nz)
    F, D = new_fd(c)
    rows_new.append({'新组合': c, '(F,D)': f'{F},{D}', '像元数': tot,
                     '面积km2': round(tot * 0.01, 2), '占共同有效区%': round(tot / n_valid * 100, 4),
                     '旧组合来源': comp})
pd.DataFrame(rows_new).to_csv(OUT / 'R3_新组合来源构成.csv', index=False, encoding='utf-8-sig')

# ---------- 任务2：A区/B区统计 ----------
def agg_stats(codes):
    px = int(sum(cross[:, c - 1].sum() for c in codes))
    px_direct = int(np.isin(N, codes).sum())
    assert px == px_direct
    pop = float(sum(pop2[c] for c in codes))
    barea = float(sum(bldg2.get(c, 0.0) for c in codes))
    bcnt = int(sum(bcnt2.get(c, 0) for c in codes))
    road = float(sum(road2.get(c, 0.0) for c in codes))
    br = int(bridges['新组合编号'].isin(codes).sum())
    sc = int(schools['新组合编号'].isin(codes).sum())
    st = int(settles['新组合编号'].isin(codes).sum())
    return {'像元数': px, '面积km2': round(px * 0.01, 2), '占共同有效区%': round(px / n_valid * 100, 4),
            '人口总量': round(pop, 1), '建筑数量_质心': bcnt, '建筑相交面积m2': round(barea, 1),
            '道路长度km': round(road, 3), '桥梁数': br, '学校数': sc, '居民点数': st}

A_CODES = [19, 20, 24, 25]   # F>=4 且 D>=4
B_CODES = [25]               # F=5 且 D=5
stat_A = agg_stats(A_CODES)
stat_B = agg_stats(B_CODES)
old13_px = int(cross[old_codes.index(13)].sum())
rows_ab = [
    {'口径': 'A 较高及高等级交叠区（新F>=4且D>=4，组合19/20/24/25）', **stat_A,
     '对应旧口径': f'旧组合13(旧5×旧5)={old13_px}px={old13_px*0.01:.2f}km²，与A区像元数相等={old13_px==stat_A["像元数"]}'},
    {'口径': 'B 最高等级交叠区（新F=5且D=5，组合25）', **stat_B,
     '对应旧口径': '旧口径无对应单一组合（旧5级=标准4+5级，无法表达F5×D5）'},
    {'口径': '参考：旧组合13（旧洪涝5级×旧泥石流5级，40.60km²）', '像元数': old13_px,
     '面积km2': round(old13_px * 0.01, 2), '占共同有效区%': round(old13_px / n_valid * 100, 4),
     '人口总量': old_pop_m.get(13), '建筑数量_质心': None,
     '建筑相交面积m2': round(old_bldg_m.get(13, 0.0), 1), '道路长度km': round(old_road_m.get(13, 0.0), 3),
     '桥梁数': None, '学校数': None, '居民点数': None, '对应旧口径': '旧口径"双高"即本组合'},
]
pd.DataFrame(rows_ab).to_csv(OUT / 'R3_高等级交叠区A与B统计.csv', index=False, encoding='utf-8-sig')
log.info('A区统计: %s', json.dumps(stat_A, ensure_ascii=False))
log.info('B区统计: %s', json.dumps(stat_B, ensure_ascii=False))
log.info('旧组合13 px=%d 与A区相等: %s', old13_px, old13_px == stat_A['像元数'])

# ---------- 任务3：旧重点组合语义聚合暴露对照 ----------
old_keys = [13, 11, 14, 17, 9, 1]
rows_k = []
for oc in old_keys:
    f0, d0 = old_fd[oc]
    exp_codes = sorted((F - 1) * 5 + D for F in sem_new_f(f0) for D in sem_new_d(d0))
    got_px = int(cross[old_codes.index(oc)].sum())
    agg_px = int(sum(cross[:, c - 1].sum() for c in exp_codes))
    # 该旧组合的像元全部落入语义集合；聚合区还可能包含其他旧组合来源
    other_px = agg_px - got_px
    rows_k.append({'旧组合': oc, '旧(F,D)': f'{f0},{d0}',
                   '语义聚合新组合': '+'.join(map(str, exp_codes)),
                   '旧像元数': got_px, '旧面积km2': round(got_px * 0.01, 2),
                   '语义聚合像元数': agg_px, '语义聚合面积km2': round(agg_px * 0.01, 2),
                   '聚合区-旧组合差px': other_px,
                   '聚合区其他旧来源': '; '.join(
                       f'旧{oc2}={int(cross[old_codes.index(oc2), c-1])}px' for c in exp_codes
                       for oc2 in old_codes if oc2 != oc and cross[old_codes.index(oc2), c-1] > 0) or '无',
                   '旧人口': old_pop_m.get(oc),
                   '语义聚合新人口': round(float(sum(pop2[c] for c in exp_codes)), 1),
                   '旧建筑相交面积m2': round(old_bldg_m.get(oc, 0.0), 1),
                   '语义聚合建筑相交面积m2': round(float(sum(bldg2.get(c, 0.0) for c in exp_codes)), 1),
                   '旧道路km': round(old_road_m.get(oc, 0.0), 3),
                   '语义聚合道路km': round(float(sum(road2.get(c, 0.0) for c in exp_codes)), 3)})
df_k = pd.DataFrame(rows_k)
df_k.to_csv(OUT / 'R3_旧重点组合语义聚合暴露对照.csv', index=False, encoding='utf-8-sig')
log.info('旧重点组合语义聚合对照:\n%s', df_k.to_string())

# ---------- 闭合核验 ----------
closure = {
    '交叉矩阵有效像元合计': int(cross.sum()),
    '共同有效像元数': n_valid,
    '闭合(像元)': int(cross.sum()) == n_valid == 69726,
    '面积合计km2': round(int(cross.sum()) * 0.01, 2),
    '闭合(面积697.26)': abs(int(cross.sum()) * 0.01 - 697.26) < 0.005,
    '旧栅格仅有效(新NoData)px': int(((O != 2147483647) & (N == 255)).sum()),
    '新栅格仅有效(旧NoData)px': int(((O == 2147483647) & (N != 255)).sum()),
    'A区px': stat_A['像元数'], 'A区=旧组合13': stat_A['像元数'] == old13_px,
    '语义不一致旧组合数': int((~df_sem['全部落入语义集合']).sum()),
}
(OUT / 'R3_总体核验结论.json').write_text(json.dumps(closure, ensure_ascii=False, indent=2),
                                           encoding='utf-8')
log.info('闭合核验: %s', json.dumps(closure, ensure_ascii=False))
log.info('R3-01 完成，耗时 %.1fs', time.time() - T0)
