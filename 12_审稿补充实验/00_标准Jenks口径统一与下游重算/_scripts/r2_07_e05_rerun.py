# -*- coding: utf-8 -*-
"""
第二轮-07：E05 AHP权重敏感性分析重算（标准Jenks口径基线）
==========================================================
与第一轮 e05_run.py 的差异：
  - 基线与所有情景的分类一律使用标准Jenks口径 classify_std =
      np.digitize(H, brk[1:6], right=True) + 1（brk=[min,b1..b4,max]）；
    不再使用把全局最小值当作第一个内部断点的旧operative口径（digitize brk[0:5] + class6并入5）。
  - 基线分级=标准口径：flood [24960,20500,11694,6429,6143]，debris [8101,15199,22752,16301,7497]；
    基线双高(5,5)=157 px=1.57 km²。
保留设置：13因子±20%扰动后立即重新归一化；每情景重新计算H、Jenks断点、分级转移矩阵、
双灾种组合矩阵；Dirichlet(α=κ·w, κ=50, seed=20261203, 每灾种1000次)；保留权重分布与模拟明细。
"""
import json
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from numba import njit

SRC = Path(r'D:\万乡河研究_最终验收版')
BASE = SRC / '12_审稿补充实验' / '00_标准Jenks口径统一与下游重算'
OUT = BASE / '07_E05敏感性分析重算'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = BASE / '_logs'

CFG = {
    'cls_dir': str(SRC / '07_论文图件' / '图件数据包' / 'A2_评价因子空间分布'),
    'ahp_xlsx': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / 'AHP权重' / 'AHP原始权重计算_全精度_20261109.xlsx'),
    'flood_index': str(SRC / '02_危险性评价' / 'Flood_Hazard_Index.tif'),
    'debris_index': str(SRC / '02_危险性评价' / 'Debris_Hazard_Index.tif'),
    'seed': 20261203,
    'n_dirichlet': 1000,
    'dirichlet_kappa': 50.0,
    'perturb': 0.20,
    'n_classes': 5,
    '口径': '标准Jenks: digitize(H, brk[1:6], right=True)+1，brk=[min,b1..b4,max]',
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

logging.basicConfig(level=logging.INFO,
                    format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r2_07_e05_rerun.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('R2-07')
T0 = time.time()
log.info('R2-07 开始。配置: %s', json.dumps(CFG, ensure_ascii=False))

# ==================== 0. 因子栅格与全精度权重 ====================
ARR = {}
for hz, fl in FACTORS.items():
    for code, fn, cname in fl:
        with rasterio.open(Path(CFG['cls_dir']) / fn) as ds:
            a = ds.read(1)
        v = a != 255
        ARR[code] = (a.astype(np.float64), v)
log.info('13个因子分级栅格读取完成（与第一轮同源，网格277×360@100m一致）')

wf_raw = pd.read_excel(CFG['ahp_xlsx'], sheet_name='洪涝_全精度权重', header=None)
wd_raw = pd.read_excel(CFG['ahp_xlsx'], sheet_name='泥石流_全精度权重', header=None)

def parse_weights(raw, code_col=1, w_col=3):
    import re
    pat = re.compile(r'^(F0|D0)\d$')
    out = {}
    for r in range(len(raw)):
        c = raw.iloc[r, code_col]
        if isinstance(c, str) and pat.match(c.strip()):
            out[c.strip()] = float(raw.iloc[r, w_col])
    return out

W_RAW = {'flood': parse_weights(wf_raw), 'debris': parse_weights(wd_raw)}
W = {}
for hz in ('flood', 'debris'):
    codes = [c for c, _, _ in FACTORS[hz]]
    W[hz] = np.array([W_RAW[hz][c] for c in codes], dtype=np.float64)
    log.info('%s 全精度权重: Σ=%.16f', hz, W[hz].sum())
assert abs(W['flood'].sum() - 1) < 1e-12 and abs(W['debris'].sum() - 1) < 1e-12

def build_base(hz):
    codes = [c for c, _, _ in FACTORS[hz]]
    R = np.stack([ARR[c][0] for c in codes], axis=2)
    V = np.stack([ARR[c][1] for c in codes], axis=2).all(axis=2)
    Hb = np.einsum('hwp,p->hw', R, W[hz])
    Hb[~V] = np.nan
    return Hb, V, R

HF, VF, RF = build_base('flood')
HD, VD, RD = build_base('debris')

# 基线复现 vs 官方栅格（差异应仅为浮点存储级）
for hz, Hb, fname in [('flood', HF, CFG['flood_index']), ('debris', HD, CFG['debris_index'])]:
    with rasterio.open(fname) as ds:
        off = ds.read(1).astype(np.float64)
        off[off == ds.nodata] = np.nan
    both = np.isfinite(Hb) & np.isfinite(off)
    log.info('%s 因子重算H vs 官方栅格: 重合=%d, 最大差=%.3e', hz, both.sum(),
             np.max(np.abs(Hb[both] - off[both])))

# 基线H直接采用官方指数栅格（保证基线断点/分级与正式成果栅格完全一致；
# 因子重算H与官方差仅~2.4e-7，但Jenks唯一值频数DP对末位敏感，故基线用存储值）
for hz, key in [('flood', 'flood_index'), ('debris', 'debris_index')]:
    with rasterio.open(CFG[key]) as ds:
        Hi = ds.read(1).astype(np.float64)
        Vi = Hi != ds.nodata
    if hz == 'flood':
        HF, VF = Hi, Vi
        HF[~VF] = np.nan
    else:
        HD, VD = Hi, Vi
        HD[~VD] = np.nan
    log.info('%s 基线H改用官方指数栅格: 有效=%d', hz, int(Vi.sum()))

# ==================== 精确Fisher-Jenks（numba） ====================
@njit(cache=True)
def _fisher_jenks_counts(v, c, k):
    m = v.shape[0]
    N = np.cumsum(c.astype(np.float64))
    S1 = np.cumsum(v * c.astype(np.float64))
    S2 = np.cumsum(v * v * c.astype(np.float64))
    D = np.full((k, m), np.inf)
    Bk = np.full((k, m), -1, dtype=np.int64)
    for j in range(m):
        D[0, j] = S2[j] - (S1[j] * S1[j]) / N[j]
    for kk in range(1, k):
        for j in range(kk, m):
            best = np.inf
            bp = -1
            for p in range(kk - 1, j):
                n_ = N[j] - N[p]
                cost = D[kk - 1, p] + (S2[j] - S2[p]) - (S1[j] - S1[p]) ** 2 / n_
                if cost < best:
                    best = cost
                    bp = p
            D[kk, j] = best
            Bk[kk, j] = bp
    pos = np.zeros(k - 1, dtype=np.int64)
    j = m - 1
    for kk in range(k - 1, 0, -1):
        pos[kk - 1] = Bk[kk, j]
        j = Bk[kk, j]
    return pos

def jenks_fast(h_valid, k=5):
    u, cnt = np.unique(h_valid, return_counts=True)
    pos = _fisher_jenks_counts(u, cnt.astype(np.int64), k)
    br = np.empty(k + 1)
    br[0] = u[0]
    br[1:k] = u[pos]
    br[k] = u[-1]
    return br

def classify_std(h, brk):
    """标准Jenks口径（本轮统一基线）"""
    return np.digitize(h, brk[1:6], right=True) + 1

# ==================== 基线（标准口径） ====================
BRK = {'flood': jenks_fast(HF[np.isfinite(HF)]), 'debris': jenks_fast(HD[np.isfinite(HD)])}
log.info('基线断点(标准): flood=%s debris=%s',
         [round(x, 7) for x in BRK['flood']], [round(x, 7) for x in BRK['debris']])
CLS_F = np.zeros(HF.shape, dtype=np.int64); CLS_F[VF] = classify_std(HF[VF], BRK['flood'])
CLS_D = np.zeros(HD.shape, dtype=np.int64); CLS_D[VD] = classify_std(HD[VD], BRK['debris'])
cf_v = CLS_F[VF]; cd_v = CLS_D[VD]           # 各灾种自身有效范围（用于五级基线统计）
log.info('基线标准口径五级: flood=%s debris=%s',
         np.bincount(cf_v, minlength=6)[1:6].tolist(), np.bincount(cd_v, minlength=6)[1:6].tolist())
# 与官方分级栅格逐像元一致（R2-01已核验，此处快速复核）
with rasterio.open(SRC / '02_危险性评价' / 'Flood_Hazard_Class_Jenks5.tif') as ds:
    _t = ds.read(1)
assert (CLS_F[VF] == _t[VF]).all(), '基线洪涝分级与官方栅格不一致'
with rasterio.open(SRC / '02_危险性评价' / 'Debris_Hazard_Class_Jenks5.tif') as ds:
    _d = ds.read(1)
assert (CLS_D[VD] == _d[VD]).all(), '基线泥石流分级与官方栅格不一致'
log.info('基线分级与官方 *_Class_Jenks5.tif 逐像元一致: True')

VALID = VF & VD
n_valid = int(VALID.sum())
cf0 = CLS_F[VALID]; cd0 = CLS_D[VALID]       # 共同有效区内基线（用于变化检测/转移矩阵）
base_pair = {}
for a_, b_ in zip(CLS_F[VALID], CLS_D[VALID]):
    base_pair[(int(a_), int(b_))] = base_pair.get((int(a_), int(b_)), 0) + 1
log.info('基线组合类别数=%d, 双高(5,5)=%d px=%.2f km²', len(base_pair),
         base_pair.get((5, 5), 0), base_pair.get((5, 5), 0) * 0.01)

CLASS_NAMES = ['1级', '2级', '3级', '4级', '5级']

def scenario_metrics(cls_f_new, cls_d_new):
    cf = cls_f_new[VALID]; cd = cls_d_new[VALID]
    pair = {}
    for a_, b_ in zip(cf, cd):
        pair[(int(a_), int(b_))] = pair.get((int(a_), int(b_)), 0) + 1
    cls_f_cnt = np.bincount(cf, minlength=6)[1:6]
    cls_d_cnt = np.bincount(cd, minlength=6)[1:6]
    changed = int(((cf != cf0) | (cd != cd0)).sum())
    return dict(cls_f_cnt=cls_f_cnt, cls_d_cnt=cls_d_cnt, changed=changed,
                changed_frac=changed / n_valid, dh=pair.get((5, 5), 0),
                high_f=int(cls_f_cnt[3:].sum()), high_d=int(cls_d_cnt[3:].sum()),
                n_active=len(pair), pair=pair)

base_m = scenario_metrics(CLS_F, CLS_D)
log.info('基线: 双高=%d, 高洪涝=%d, 高泥石流=%d, 活跃组合=%d',
         base_m['dh'], base_m['high_f'], base_m['high_d'], base_m['n_active'])

# ==================== 1. 单因子±20%扰动 ====================
log.info('==== 单因子±20%%扰动（26情景, 标准 口径） ====')
rows_single = []
trans_single = {}
pair_single = {}
scen_idx = 0
for hz in ('flood', 'debris'):
    codes = [c for c, _, _ in FACTORS[hz]]
    R = RF if hz == 'flood' else RD
    Vm = VF if hz == 'flood' else VD
    Hb = HF if hz == 'flood' else HD
    w = W[hz]
    for fi, (code, fn, cname) in enumerate(FACTORS[hz]):
        for direction, f_mult in [('+20%', 1.2), ('-20%', 0.8)]:
            scen_idx += 1
            w_new = w.copy()
            w_new[fi] *= f_mult
            S = w_new.sum()
            w_norm = w_new / S
            hv = np.einsum('hwp,p->hw', R, w_norm)
            hv[~Vm] = np.nan
            brk = jenks_fast(hv[Vm])
            cls_new = np.zeros_like(Hb, dtype=np.int64)
            cls_new[Vm] = classify_std(hv[Vm], brk)
            cf_n, cd_n = (cls_new, CLS_D) if hz == 'flood' else (CLS_F, cls_new)
            m = scenario_metrics(cf_n, cd_n)
            row = {'情景序号': scen_idx, '类型': f'单因子{direction}', '灾种': hz,
                   '扰动因子': code, '因子名称': cname,
                   '原始权重': w[fi], '扰动后权重(归一化)': w_norm[fi], '归一化系数S': S,
                   '边界min': brk[0], '边界1': brk[1], '边界2': brk[2], '边界3': brk[3],
                   '边界4': brk[4], '边界max': brk[5],
                   '变化像元数': m['changed'], '变化像元比例': round(m['changed_frac'], 6),
                   '双高面积km2': m['dh'] * 0.01, '高洪涝面积km2': m['high_f'] * 0.01,
                   '高泥石流面积km2': m['high_d'] * 0.01,
                   '活跃组合数': m['n_active'],
                   'Δ双高px': m['dh'] - base_m['dh'],
                   'Δ高洪涝px': m['high_f'] - base_m['high_f'],
                   'Δ高泥石流px': m['high_d'] - base_m['high_d']}
            for i, cn in enumerate(CLASS_NAMES):
                row[f'洪涝{cn}px'] = int(m['cls_f_cnt'][i])
                row[f'泥石流{cn}px'] = int(m['cls_d_cnt'][i])
            rows_single.append(row)
            base_cls_flat = cf0 if hz == 'flood' else cd0
            new_cls_flat = cf_n if hz == 'flood' else cd_n
            trans_single[(code, direction, hz)] = np.bincount(
                base_cls_flat * 10 + new_cls_flat[VALID], minlength=60).reshape(6, 10)[1:6, 1:6]
            pair_single[(code, direction, hz)] = m['pair']
            log.info('情景%02d %s %s %s: 变化px=%d (%.3f%%), 双高=%d (Δ%d)',
                     scen_idx, hz, code, direction, m['changed'],
                     m['changed_frac'] * 100, m['dh'], m['dh'] - base_m['dh'])
df_single = pd.DataFrame(rows_single)
df_single.to_csv(OUT / 'R2_E05_单因子扰动统计.csv', index=False, encoding='utf-8-sig')
t_rows = []
for (code, direction, hz), tm in trans_single.items():
    for i in range(5):
        for j in range(5):
            if tm[i, j] > 0:
                t_rows.append({'灾种': hz, '扰动因子': code, '方向': direction,
                               '原等级': i + 1, '新等级': j + 1, '像元数': int(tm[i, j])})
pd.DataFrame(t_rows).to_csv(OUT / 'R2_E05_单因子_等级转移矩阵.csv', index=False, encoding='utf-8-sig')
pc_rows = []
KEY_PAIRS = [(5, 5), (5, 4), (5, 3), (4, 5), (2, 5), (5, 2), (4, 4), (3, 3)]
for (code, direction, hz), pair in pair_single.items():
    for key in KEY_PAIRS:
        pc_rows.append({'灾种': hz, '扰动因子': code, '方向': direction,
                        '组合(洪涝,泥石流)': f'{key[0]}x{key[1]}',
                        '基线px': base_m['pair'].get(key, 0),
                        '情景px': pair.get(key, 0),
                        'Δpx': pair.get(key, 0) - base_m['pair'].get(key, 0)})
pd.DataFrame(pc_rows).to_csv(OUT / 'R2_E05_单因子_组合矩阵变化.csv', index=False, encoding='utf-8-sig')
log.info('单因子扰动完成。%.1fs', time.time() - T0)

# ==================== 2. Dirichlet 随机扰动 ====================
log.info('==== Dirichlet（每灾种%d次, κ=%g, seed=%d, 标准口径） ====',
         CFG['n_dirichlet'], CFG['dirichlet_kappa'], CFG['seed'])
rng = np.random.default_rng(CFG['seed'])
NSIM = CFG['n_dirichlet']
dir_rows = []
weight_samples = {}
for hz in ('flood', 'debris'):
    codes = [c for c, _, _ in FACTORS[hz]]
    w = W[hz]
    alpha = w * CFG['dirichlet_kappa']
    Wsamp = rng.dirichlet(alpha, size=NSIM)
    weight_samples[hz] = Wsamp
    R = RF if hz == 'flood' else RD
    Vm = VF if hz == 'flood' else VD
    flatR = R[Vm, :]
    Hsims = flatR @ Wsamp.T
    for s in range(NSIM):
        hv = Hsims[:, s]
        brk = jenks_fast(hv)
        cls_new = np.zeros(HF.shape, dtype=np.int64)
        cls_new[Vm] = classify_std(hv, brk)
        cf_n, cd_n = (cls_new, CLS_D) if hz == 'flood' else (CLS_F, cls_new)
        m = scenario_metrics(cf_n, cd_n)
        row = {'灾种': hz, '模拟序号': s + 1}
        for i, c_ in enumerate(codes):
            row[f'w_{c_}'] = Wsamp[s, i]
        new_flat = cf_n if hz == 'flood' else cd_n
        for i, cn in enumerate(CLASS_NAMES):
            row[f'{cn}px'] = int((new_flat[VALID] == i + 1).sum())
        row['变化像元数'] = m['changed']
        row['变化像元比例'] = m['changed_frac']
        row['双高px'] = m['dh']
        row['高洪涝px'] = m['high_f']
        row['高泥石流px'] = m['high_d']
        row['活跃组合数'] = m['n_active']
        dir_rows.append(row)
        if (s + 1) % 200 == 0:
            log.info('%s Dirichlet %d/%d (%.1fs)', hz, s + 1, NSIM, time.time() - T0)
df_dir = pd.DataFrame(dir_rows)
df_dir.to_csv(OUT / 'R2_E05_Dirichlet_全模拟明细.csv', index=False, encoding='utf-8-sig')
log.info('Dirichlet 模拟完成。%.1fs', time.time() - T0)

# 权重范围统计
wstat_rows = []
for hz in ('flood', 'debris'):
    codes = [c for c, _, _ in FACTORS[hz]]
    Ws = weight_samples[hz]
    for i, (c_, _, n_) in enumerate(FACTORS[hz]):
        wcol = Ws[:, i]
        wstat_rows.append({'灾种': hz, '代码': c_, '名称': n_, '原始权重': W[hz][i],
                           'α(κ·w)': CFG['dirichlet_kappa'] * W[hz][i],
                           '样本最小': wcol.min(), '样本P5': np.percentile(wcol, 5),
                           '样本中位': np.median(wcol), '样本P95': np.percentile(wcol, 95),
                           '样本最大': wcol.max(), '样本均值': wcol.mean(),
                           '样本标准差': wcol.std(), '变异系数CV': wcol.std() / wcol.mean()})
pd.DataFrame(wstat_rows).to_csv(OUT / 'R2_E05_Dirichlet_权重范围统计.csv', index=False,
                                encoding='utf-8-sig')

# 分级面积统计
cls_rows = []
for hz in ('flood', 'debris'):
    sub = df_dir[df_dir['灾种'] == hz]
    base_cnt = np.bincount(cf0 if hz == 'flood' else cd0, minlength=6)[1:6]
    denom = 69726 if hz == 'flood' else 69850
    for i, cn in enumerate(CLASS_NAMES):
        px = sub[f'{cn}px'].values
        cls_rows.append({'灾种': hz, '等级': cn, '基线px': int(base_cnt[i]),
                         '模拟最小px': int(px.min()), '模拟P5': float(np.percentile(px, 5)),
                         '模拟中位px': float(np.median(px)), '模拟P95': float(np.percentile(px, 95)),
                         '模拟最大px': int(px.max()),
                         '基线占比%': round(base_cnt[i] / denom * 100, 4),
                         '中位占比%': round(np.median(px) / denom * 100, 4)})
pd.DataFrame(cls_rows).to_csv(OUT / 'R2_E05_Dirichlet_分级面积统计.csv', index=False,
                              encoding='utf-8-sig')

# 组合矩阵统计（重点组合 + 活跃组合数分布）
combo_summary = []
for hz in ('flood', 'debris'):
    R = RF if hz == 'flood' else RD
    Vm = VF if hz == 'flood' else VD
    flatR = R[Vm, :]
    Wsamp = weight_samples[hz]
    Hsims = flatR @ Wsamp.T
    other = CLS_D if hz == 'flood' else CLS_F
    pair_counts = {p_: np.zeros(NSIM, dtype=np.int64) for p_ in KEY_PAIRS}
    nact = np.zeros(NSIM, dtype=np.int64)
    dhv = np.zeros(NSIM, dtype=np.int64)
    for s in range(NSIM):
        hv = Hsims[:, s]
        brk = jenks_fast(hv)
        c_full = np.zeros(HF.shape, dtype=np.int64)
        c_full[Vm] = classify_std(hv, brk)
        a_ = c_full if hz == 'flood' else other
        b_ = other if hz == 'flood' else c_full
        pair_all = np.bincount(a_[VALID] * 10 + b_[VALID], minlength=100)
        nact[s] = int((pair_all > 0).sum())
        dhv[s] = pair_all[55]
        for p_ in KEY_PAIRS:
            pair_counts[p_][s] = pair_all[p_[0] * 10 + p_[1]]
    for p_ in KEY_PAIRS:
        px = pair_counts[p_]
        combo_summary.append({'灾种': hz, '组合(洪涝,泥石流)': f'{p_[0]}x{p_[1]}',
                              '基线px': base_m['pair'].get(p_, 0),
                              '模拟最小px': int(px.min()), '模拟P5': float(np.percentile(px, 5)),
                              '模拟中位px': float(np.median(px)),
                              '模拟P95': float(np.percentile(px, 95)),
                              '模拟最大px': int(px.max()),
                              'P(组合消失)%': float((px == 0).mean() * 100),
                              'P(面积超基线2倍)%': float((px > 2 * base_m['pair'].get(p_, 0)).mean() * 100)})
    combo_summary.append({'灾种': hz, '组合(洪涝,泥石流)': '活跃组合总数',
                          '基线px': base_m['n_active'],
                          '模拟最小px': int(nact.min()), '模拟P5': float(np.percentile(nact, 5)),
                          '模拟中位px': float(np.median(nact)), '模拟P95': float(np.percentile(nact, 95)),
                          '模拟最大px': int(nact.max()), 'P(组合消失)%': np.nan,
                          'P(面积超基线2倍)%': np.nan})
pd.DataFrame(combo_summary).to_csv(OUT / 'R2_E05_Dirichlet_组合矩阵统计.csv', index=False,
                                   encoding='utf-8-sig')
log.info('Dirichlet 统计汇总完成。%.1fs', time.time() - T0)

# ==================== 3. 敏感性排序 ====================
rank_rows = []
for hz in ('flood', 'debris'):
    sub = df_single[df_single['灾种'] == hz]
    for code, _, cname in FACTORS[hz]:
        s2 = sub[sub['扰动因子'] == code]
        dh_range = s2['双高面积km2'].max() - s2['双高面积km2'].min()
        changed_mean = s2['变化像元比例'].mean()
        cls5_col = '洪涝5级px' if hz == 'flood' else '泥石流5级px'
        cls5_range = s2[cls5_col].max() - s2[cls5_col].min()
        wsd = float(weight_samples[hz][:, [c for c, _, _ in FACTORS[hz]].index(code)].std())
        rank_rows.append({'灾种': hz, '代码': code, '名称': cname,
                          '原始权重': W[hz][[c for c, _, _ in FACTORS[hz]].index(code)],
                          '±20%双高面积极差km2': dh_range,
                          '±20%平均变化像元比例': changed_mean,
                          '±20%五级像元极差': cls5_range,
                          'Dirichlet权重标准差': wsd})
df_rank = pd.DataFrame(rank_rows)
for hz in ('flood', 'debris'):
    m_ = df_rank['灾种'] == hz
    df_rank.loc[m_, '敏感性综合排名'] = df_rank.loc[
        m_, ['±20%双高面积极差km2', '±20%平均变化像元比例']].mean(axis=1).rank(
        ascending=False).astype(int)
df_rank.sort_values(['灾种', '敏感性综合排名']).to_csv(OUT / 'R2_E05_敏感性排序.csv',
                                                    index=False, encoding='utf-8-sig')
log.info('敏感性排序:\n%s', df_rank.sort_values(['灾种', '敏感性综合排名']).to_string())

# ==================== 4. 核验图 ====================
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.sans-serif'] = ['Microsoft YaHei']
plt.rcParams['axes.unicode_minus'] = False
fig, axes = plt.subplots(2, 2, figsize=(15, 10))
ax = axes[0, 0]
for hz, cc in [('flood', 'tab:blue'), ('debris', 'tab:red')]:
    sub = df_dir[df_dir['灾种'] == hz]
    ax.hist(sub['双高px'] * 0.01, bins=40, alpha=0.55, color=cc, label=f'{hz} 双高面积')
    ax.axvline(base_m['dh'] * 0.01, color=cc, ls='--', lw=1.5)
ax.set_xlabel('双高组合面积 km²'); ax.set_ylabel('模拟次数')
ax.set_title('Dirichlet 模拟：双高组合面积分布（标准口径基线=虚线）'); ax.legend()
ax = axes[0, 1]
for hz in ('flood', 'debris'):
    sub = df_dir[df_dir['灾种'] == hz]
    ax.hist(sub['变化像元比例'].values * 100, bins=40, alpha=0.55, label=f'{hz} 等级变化比例')
ax.set_xlabel('等级变化像元比例 %'); ax.set_ylabel('模拟次数')
ax.set_title('Dirichlet 模拟：等级变化分布'); ax.legend()
ax = axes[1, 0]
labels, vals = [], []
for hz in ('flood', 'debris'):
    for code, _, cname in FACTORS[hz]:
        s2 = df_single[(df_single['灾种'] == hz) & (df_single['扰动因子'] == code)]
        labels.append(code)
        vals.append(s2['双高面积km2'].max() - s2['双高面积km2'].min())
ax.bar(labels, vals, color=['tab:blue'] * 6 + ['tab:red'] * 7)
ax.set_ylabel('双高面积极差 km²')
ax.set_title('单因子±20%：双高组合面积极差（蓝=洪涝因子, 红=泥石流因子）')
ax.tick_params(axis='x', rotation=45)
ax = axes[1, 1]
for hz, cc in [('flood', 'tab:blue'), ('debris', 'tab:red')]:
    codes = [c for c, _, _ in FACTORS[hz]]
    wsd = [float(weight_samples[hz][:, i].std()) for i in range(len(codes))]
    ax.bar([f'{c}' for c in codes], wsd, alpha=0.7, color=cc, label=hz)
ax.set_ylabel('Dirichlet 权重标准差'); ax.set_title('Dirichlet 模拟：各因子权重离散度')
ax.legend(); ax.tick_params(axis='x', rotation=45)
fig.tight_layout()
fig.savefig(OUT / 'R2_E05_核验图.png', dpi=150)
plt.close(fig)

verdict = {
    '口径': '标准Jenks: digitize(H, brk[1:6], right=True)+1',
    '基线五级': {'flood': np.bincount(cf0, minlength=6)[1:6].tolist(),
             'debris': np.bincount(cd0, minlength=6)[1:6].tolist()},
    '基线双高(5,5)px': base_m['dh'],
    '单因子情景数': 26, 'Dirichlet': f'每灾种{NSIM}次, κ=50, seed={CFG["seed"]}',
    '耗时秒': round(time.time() - T0, 1),
}
(OUT / 'R2_E05_重算结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2),
                                          encoding='utf-8')
log.info('R2-07 完成，总耗时 %.1fs。%s', time.time() - T0, json.dumps(verdict, ensure_ascii=False))
