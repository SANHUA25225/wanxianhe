# -*- coding: utf-8 -*-
"""
第三轮-04：E05 敏感性双口径指标修正
====================================
保留第二轮标准Jenks敏感性分析（同模拟权重生成方式、同随机种子seed=20261203、κ=50、每灾种1000次），
不改任何参数；在重算过程中同时统计两个交叠指标：
  B 严格最高等级交叠：F5×D5（第二轮原"双高"指标）；
  A 较高及高等级交叠：(F4+F5)×(D4+D5)（与旧口径"双高"语义等价）。
输出：26单因子情景与2000次Dirichlet的A/B两指标基线、变化范围、P5/中位/P95/极值、
消失概率、超基线2倍概率与敏感性排序；并与第二轮已有明细核对一致性（同种子应逐值一致）。
"""
import json
import time
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from numba import njit

SRC = Path(r'D:\万乡河研究_最终验收版')
BASE = SRC / '12_审稿补充实验' / '00_标准Jenks口径统一与下游重算'
OUT = BASE / '09_新旧组合语义交叉核验与高等级聚合修正'
LOGD = OUT / '_logs'
R2E05 = BASE / '07_E05敏感性分析重算'

CFG = {
    'cls_dir': str(SRC / '07_论文图件' / '图件数据包' / 'A2_评价因子空间分布'),
    'ahp_xlsx': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / 'AHP权重' / 'AHP原始权重计算_全精度_20261109.xlsx'),
    'seed': 20261203, 'n_dirichlet': 1000, 'dirichlet_kappa': 50.0,
}

FACTORS = {
    'flood': [('F01', 'cls_f01_dist_river.tif', '距河距离'),
              ('F02', 'cls_f02_drainage_density.tif', '河网密度'),
              ('F04', 'cls_f04_hand.tif', 'HAND'),
              ('F06', 'cls_f06_slope_flood.tif', '坡度(洪涝)'),
              ('F07', 'cls_f07_landcover_flood.tif', '土地覆盖(洪涝)'),
              ('F08', 'cls_f08_rainfall.tif', '降雨Rx1day')],
    'debris': [('D01', 'cls_d01_dist_channel.tif', '距沟道距离'),
               ('D02', 'cls_d02_dist_road.tif', '距道路距离'),
               ('D04', 'cls_d04_slope_debris.tif', '坡度(泥石流)'),
               ('D05', 'cls_d05_relief.tif', '地形起伏度'),
               ('D06', 'cls_d06_lithology_debris.tif', '岩性(物源易发性)'),
               ('D07', 'cls_d07_landcover_debris.tif', '土地覆盖(泥石流)'),
               ('D08', 'cls_d08_rainfall.tif', '降雨Rx1day')],
}

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r3_02_e05_dual.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('R3-02')
T0 = time.time()
log.info('R3-02 开始（同种子复算，参数不变）')

ARR = {}
for hz, fl in FACTORS.items():
    for code, fn, cname in fl:
        with rasterio.open(Path(CFG['cls_dir']) / fn) as ds:
            a = ds.read(1)
        ARR[code] = (a.astype(np.float64), a != 255)

import re
W_RAW = {}
for hz, sheet in [('flood', '洪涝_全精度权重'), ('debris', '泥石流_全精度权重')]:
    raw = pd.read_excel(CFG['ahp_xlsx'], sheet_name=sheet, header=None)
    pat = re.compile(r'^(F0|D0)\d$')
    d = {}
    for r in range(len(raw)):
        c = raw.iloc[r, 1]
        if isinstance(c, str) and pat.match(c.strip()):
            d[c.strip()] = float(raw.iloc[r, 3])
    W_RAW[hz] = d
W = {hz: np.array([W_RAW[hz][c] for c, _, _ in FACTORS[hz]], dtype=np.float64) for hz in ('flood', 'debris')}

R_, V_ = {}, {}
for hz in ('flood', 'debris'):
    codes = [c for c, _, _ in FACTORS[hz]]
    R_[hz] = np.stack([ARR[c][0] for c in codes], axis=2)
    V_[hz] = np.stack([ARR[c][1] for c in codes], axis=2).all(axis=2)

with rasterio.open(SRC / '02_危险性评价' / 'Flood_Hazard_Index.tif') as ds:
    HF = ds.read(1).astype(np.float64); VF = HF != ds.nodata; HF[~VF] = np.nan
with rasterio.open(SRC / '02_危险性评价' / 'Debris_Hazard_Index.tif') as ds:
    HD = ds.read(1).astype(np.float64); VD = HD != ds.nodata; HD[~VD] = np.nan

@njit(cache=True)
def _fj(v, c, k):
    m = v.shape[0]
    N = np.cumsum(c.astype(np.float64)); S1 = np.cumsum(v * c.astype(np.float64))
    S2 = np.cumsum(v * v * c.astype(np.float64))
    D = np.full((k, m), np.inf); Bk = np.full((k, m), -1, dtype=np.int64)
    for j in range(m):
        D[0, j] = S2[j] - (S1[j] * S1[j]) / N[j]
    for kk in range(1, k):
        for j in range(kk, m):
            best = np.inf; bp = -1
            for p in range(kk - 1, j):
                n_ = N[j] - N[p]
                cost = D[kk - 1, p] + (S2[j] - S2[p]) - (S1[j] - S1[p]) ** 2 / n_
                if cost < best:
                    best = cost; bp = p
            D[kk, j] = best; Bk[kk, j] = bp
    pos = np.zeros(k - 1, dtype=np.int64); j = m - 1
    for kk in range(k - 1, 0, -1):
        pos[kk - 1] = Bk[kk, j]; j = Bk[kk, j]
    return pos

def jenks_fast(hv, k=5):
    u, cnt = np.unique(hv, return_counts=True)
    pos = _fj(u, cnt.astype(np.int64), k)
    br = np.empty(k + 1); br[0] = u[0]; br[1:k] = u[pos]; br[k] = u[-1]
    return br

VALID = VF & VD
n_valid = int(VALID.sum())
cf0 = np.digitize(HF[VALID], jenks_fast(HF[VALID])[1:6], right=True) + 1
cd0 = np.digitize(HD[VALID], jenks_fast(HD[VD])[1:6], right=True) + 1   # VD全范围断点，仅取VALID内像元
# 注意：与第二轮一致，泥石流基线断点用VD全范围值，但对VALID内像元分类
base_A = int((((cf0 >= 4) & (cd0 >= 4))).sum())
base_B = int((((cf0 == 5) & (cd0 == 5))).sum())
log.info('基线: B严格(F5,D5)=%d px=%.2f km²; A较高及高(F>=4,D>=4)=%d px=%.2f km²',
         base_B, base_B * 0.01, base_A, base_A * 0.01)
# 与第二轮输出核对
d2 = pd.read_csv(R2E05 / 'R2_E05_Dirichlet_全模拟明细.csv')
log.info('第二轮基线双高(B)=%s（phase4口径验证）', base_B)

rng = np.random.default_rng(CFG['seed'])
NSIM = CFG['n_dirichlet']

def classify_one(hz, w_norm):
    hv = np.einsum('hwp,p->hw', R_[hz], w_norm)
    Vm = V_[hz]
    hv = hv.copy(); hv[~Vm] = np.nan
    brk = jenks_fast(hv[Vm])
    cls = np.zeros(HF.shape, dtype=np.int64)
    cls[Vm] = np.digitize(hv[Vm], brk[1:6], right=True) + 1
    return cls

def AB(cf_flat, cd_flat):
    """入参为共同有效区内的1-D等级数组"""
    B = int(((cf_flat == 5) & (cd_flat == 5)).sum())
    A = int(((cf_flat >= 4) & (cd_flat >= 4)).sum())
    return A, B

# ---------- 单因子±20%（26情景，双指标） ----------
rows_s = []
idx = 0
for hz in ('flood', 'debris'):
    codes = [c for c, _, _ in FACTORS[hz]]
    w = W[hz]
    other = cd0 if hz == 'flood' else cf0
    for fi, (code, fn, cname) in enumerate(FACTORS[hz]):
        for direction, m_ in [('+20%', 1.2), ('-20%', 0.8)]:
            idx += 1
            w_new = w.copy(); w_new[fi] *= m_
            w_norm = w_new / w_new.sum()
            cls = classify_one(hz, w_norm)
            mine = cls[VALID]
            A, B = AB(mine, other)
            rows_s.append({'情景序号': idx, '灾种': hz, '扰动因子': code, '因子名称': cname,
                           '方向': direction, 'B_严格双高px': B, 'B_Δpx': B - base_B,
                           'A_较高及高交叠px': A, 'A_Δpx': A - base_A})
df_s = pd.DataFrame(rows_s)
# 与第二轮单因子统计核对（B指标应逐值一致）
df2 = pd.read_csv(R2E05 / 'R2_E05_单因子扰动统计.csv')
mg = df_s.merge(df2[['情景序号', 'Δ双高px']], on='情景序号')
consist_s = bool((mg['B_Δpx'] == mg['Δ双高px']).all())
log.info('单因子B指标与第二轮Δ双高px逐值一致: %s (%d情景)', consist_s, len(mg))
df_s.to_csv(OUT / 'R3_E05_单因子扰动_双口径指标.csv', index=False, encoding='utf-8-sig')

# ---------- Dirichlet（2000次，双指标） ----------
rows_d = []
for hz in ('flood', 'debris'):
    codes = [c for c, _, _ in FACTORS[hz]]
    w = W[hz]
    alpha = w * CFG['dirichlet_kappa']
    Wsamp = rng.dirichlet(alpha, size=NSIM)
    # 与第二轮完全一致：Jenks断点与分类在 V_[hz] 全范围（洪涝=VF 69726 / 泥石流=VD 69850）上计算，
    # 再取共同有效区子集统计 A/B
    Vm = V_[hz]
    flatR = R_[hz][Vm, :]
    other = cd0 if hz == 'flood' else cf0
    Hsims = flatR @ Wsamp.T
    valid_flat = VALID[Vm]
    for s in range(NSIM):
        hv = Hsims[:, s]
        brk = jenks_fast(hv)
        mine_v = np.digitize(hv, brk[1:6], right=True) + 1   # Vm范围
        mine = mine_v[valid_flat]                            # VALID子集
        A, B = AB(mine, other)
        rows_d.append({'灾种': hz, '模拟序号': s + 1,
                       'B_严格双高px': B, 'A_较高及高交叠px': A})
        if (s + 1) % 500 == 0:
            log.info('%s Dirichlet %d/%d (%.1fs)', hz, s + 1, NSIM, time.time() - T0)
df_d = pd.DataFrame(rows_d)
# 与第二轮明细核对
mg2 = df_d.merge(d2[['灾种', '模拟序号', '双高px']], on=['灾种', '模拟序号'])
consist_d = bool((mg2['B_严格双高px'] == mg2['双高px']).all())
log.info('Dirichlet B指标与第二轮双高px逐值一致: %s (%d次)', consist_d, len(mg2))
df_d.to_csv(OUT / 'R3_E05_Dirichlet_双口径指标明细.csv', index=False, encoding='utf-8-sig')

# ---------- 汇总统计 ----------
def summarize(px_arr, base):
    return {'基线px': base, '基线km2': round(base * 0.01, 2),
            '模拟最小px': int(px_arr.min()), '模拟P5': float(np.percentile(px_arr, 5)),
            '模拟中位数px': float(np.median(px_arr)), '模拟P95': float(np.percentile(px_arr, 95)),
            '模拟最大px': int(px_arr.max()),
            '消失概率%': float((px_arr == 0).mean() * 100),
            '超基线2倍概率%': float((px_arr > 2 * base).mean() * 100)}

rows_sum = []
for hz in ('flood', 'debris'):
    sub = df_d[df_d['灾种'] == hz]
    sub_s = df_s[df_s['灾种'] == hz]
    for key, col in [('B_严格最高等级交叠(F5,D5)', 'B_严格双高px'),
                     ('A_较高及高等级交叠(F>=4,D>=4)', 'A_较高及高交叠px')]:
        base = base_B if key.startswith('B') else base_A
        px = sub[col].values
        sm = summarize(px, base)
        sm.update({'指标': key, '灾种': hz,
                   '单因子±20%最小px': int(sub_s[col].min()),
                   '单因子±20%最大px': int(sub_s[col].max()),
                   '单因子±20%极差px': int(sub_s[col].max() - sub_s[col].min())})
        rows_sum.append(sm)
df_sum = pd.DataFrame(rows_sum)
df_sum.to_csv(OUT / 'R3_E05_双口径敏感性汇总.csv', index=False, encoding='utf-8-sig')
log.info('双口径汇总:\n%s', df_sum.to_string())

# 敏感性排序（两指标）
rows_r = []
for hz in ('flood', 'debris'):
    sub_s = df_s[df_s['灾种'] == hz]
    for code, _, cname in FACTORS[hz]:
        s2 = sub_s[sub_s['扰动因子'] == code]
        rows_r.append({'灾种': hz, '代码': code, '名称': cname,
                       'B_极差px': int(s2['B_严格双高px'].max() - s2['B_严格双高px'].min()),
                       'A_极差px': int(s2['A_较高及高交叠px'].max() - s2['A_较高及高交叠px'].min()),
                       'A_平均变化px': float(s2['A_较高及高交叠px'].sub(base_A).abs().mean())})
df_r = pd.DataFrame(rows_r)
for hz in ('flood', 'debris'):
    m_ = df_r['灾种'] == hz
    df_r.loc[m_, 'B排序'] = df_r.loc[m_, 'B_极差px'].rank(ascending=False).astype(int)
    df_r.loc[m_, 'A排序'] = df_r.loc[m_, 'A_极差px'].rank(ascending=False).astype(int)
df_r.sort_values(['灾种', 'A排序']).to_csv(OUT / 'R3_E05_双口径敏感性排序.csv', index=False,
                                          encoding='utf-8-sig')
log.info('双口径排序:\n%s', df_r.sort_values(['灾种', 'A排序']).to_string())

verdict = {
    '参数': f'seed={CFG["seed"]}, κ={CFG["dirichlet_kappa"]}, 每灾种{NSIM}次（与第二轮完全一致）',
    '基线': {'B_严格(F5,D5)': f'{base_B}px={base_B*0.01:.2f}km²',
           'A_较高及高(F>=4,D>=4)': f'{base_A}px={base_A*0.01:.2f}km²（=旧口径双高40.60km²）'},
    '一致性': {'单因子B指标与第二轮一致': consist_s, 'Dirichlet B指标与第二轮一致': consist_d},
    '耗时秒': round(time.time() - T0, 1),
}
(OUT / 'R3_E05_双口径重算结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2),
                                                encoding='utf-8')
log.info('R3-02 完成，耗时 %.1fs。%s', time.time() - T0, json.dumps(verdict, ensure_ascii=False))
