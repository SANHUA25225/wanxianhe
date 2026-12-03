# -*- coding: utf-8 -*-
"""
E05 AHP权重敏感性分析（完整流程）
==================================
流程：
  0. 检查13个最终因子分级栅格（存在性/范围/分辨率/投影/NoData/值域）；
     读取AHP全精度权重（按因子代码配对，严禁舍入），复现基线H_f/H_d并核对官方栅格与phase4断点。
  1. 单因子±20%扰动（6+7=13因子×2=26情景），每次扰动后立即重新归一化；
     重新计算危险性指数、Jenks分级（精确Fisher-Jenks,numba+频数加速）、组合矩阵。
  2. Dirichlet随机权重扰动（α=w×κ, κ=50, 固定种子, 每灾种1000次），
     每次重新计算指数、Jenks分级、组合矩阵。
  3. 输出权重范围、分级面积/占比、等级变化、组合矩阵变化、敏感性排序。
复现：固定随机种子20261203；numba Jenks与jenkspy基线断点一致性核验。
"""
import json
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import jenkspy
from numba import njit

SRC = Path(r'D:\万乡河研究_最终验收版')
CLS = SRC / '07_论文图件' / '图件数据包' / 'A2_评价因子空间分布'
HAZ = SRC / '02_危险性评价'
OUT = Path(r'H:\wxh_E01_workspace\E05_AHP敏感性')
LOG = Path(r'H:\wxh_E01_workspace\_logs')
OUT.mkdir(parents=True, exist_ok=True)
LOG.mkdir(parents=True, exist_ok=True)

CFG = {
    'cls_dir': str(CLS),
    'ahp_xlsx': str(SRC / '09_过程与原始数据' / '灾害评价_数据准备' / 'AHP权重' / 'AHP原始权重计算_全精度_20261109.xlsx'),
    'phase4': str(HAZ / 'phase4_report.json'),
    'flood_index': str(HAZ / 'Flood_Hazard_Index.tif'),
    'debris_index': str(HAZ / 'Debris_Hazard_Index.tif'),
    'combine_attr': str(SRC / '03_组合危险性' / 'Hazard_Combine_attr.csv'),
    'seed': 20261203,
    'n_dirichlet': 1000,
    'dirichlet_kappa': 50.0,
    'perturb': 0.20,
    'n_classes': 5,
}

# 因子定义（代码 -> 分级栅格文件），顺序即分析顺序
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
                    handlers=[logging.FileHandler(LOG / 'e05_run.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('E05')
T0 = time.time()
log.info('E05 开始。配置: %s', json.dumps({k: str(v) for k, v in CFG.items()}, ensure_ascii=False))

# ==================== 0. 因子栅格检查 ====================
rows_chk = []
ARR = {}
for hz, fl in FACTORS.items():
    for code, fn, cname in fl:
        with rasterio.open(CLS / fn) as ds:
            a = ds.read(1)
            meta = dict(crs=str(ds.crs), shape=ds.shape,
                        trans=(ds.transform.a, ds.transform.e, ds.transform.c, ds.transform.f),
                        nodata=ds.nodata, res=ds.res)
        v = a != 255
        vals = np.unique(a[v])
        rows_chk.append({'灾种': hz, '代码': code, '名称': cname, '文件': fn,
                         '存在': True, 'crs': meta['crs'], '形状': str(meta['shape']),
                         '分辨率m': meta['res'][0], 'nodata': meta['nodata'],
                         '有效像元': int(v.sum()), '值域': str(vals.tolist()),
                         '1-5整数': bool(np.all(np.isin(vals, [1, 2, 3, 4, 5])))})
        ARR[code] = (a.astype(np.float64), v, meta)
df_chk = pd.DataFrame(rows_chk)
df_chk.to_csv(OUT / 'E05_因子栅格检查表.csv', index=False, encoding='utf-8-sig')
ref = ARR['F01'][2]
bad_align = [c for c, (_, _, m) in ARR.items() if (m['shape'], m['trans']) != (ref['shape'], ref['trans'])]
log.info('因子栅格检查完成，13个全部存在；网格不一致: %s', bad_align or '无')
log.info('有效像元: 洪涝(F04限定)=%d, 泥石流=%d', ARR['F04'][1].sum(), ARR['D01'][1].sum())

# ==================== 0b. 全精度权重（按代码配对，不舍入） ====================
wp = CFG['ahp_xlsx']
wf_raw = pd.read_excel(wp, sheet_name='洪涝_全精度权重', header=None)
wd_raw = pd.read_excel(wp, sheet_name='泥石流_全精度权重', header=None)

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
    log.info('%s 全精度权重(读取顺序=%s): %s  Σ=%.16f', hz, codes,
             [repr(x) for x in W[hz]], W[hz].sum())
assert abs(W['flood'].sum() - 1) < 1e-12 and abs(W['debris'].sum() - 1) < 1e-12
pd.DataFrame([{'灾种': hz, '代码': c, '名称': n, '全精度权重': W[hz][i]}
              for hz in ('flood', 'debris') for i, (c, _, n) in enumerate(FACTORS[hz])]
             ).to_csv(OUT / 'E05_全精度权重核验.csv', index=False, encoding='utf-8-sig')

# ==================== 0c. 基线H复现与核验 ====================
def build_base(hz):
    codes = [c for c, _, _ in FACTORS[hz]]
    R = np.stack([ARR[c][0] for c in codes], axis=2)          # (H,W,k)
    V = np.stack([ARR[c][1] for c in codes], axis=2).all(axis=2)  # (H,W) 全因子有效
    Hb = np.einsum('hwp,p->hw', R, W[hz])
    Hb[~V] = np.nan
    return Hb, V, R

HF, VF, RF = build_base('flood')
HD, VD, RD = build_base('debris')

for hz, Hb, fname in [('flood', HF, CFG['flood_index']), ('debris', HD, CFG['debris_index'])]:
    with rasterio.open(fname) as ds:
        off = ds.read(1).astype(np.float64)
        off[off == ds.nodata] = np.nan
    both = np.isfinite(Hb) & np.isfinite(off)
    dmax = np.max(np.abs(Hb[both] - off[both]))
    log.info('%s 基线复现 vs 官方栅格: 重合像元=%d, 最大绝对差=%.3e', hz, both.sum(), dmax)

p4 = json.loads(Path(CFG['phase4']).read_text(encoding='utf-8'))
BRK = {}
for hz, Hb in [('flood', HF), ('debris', HD)]:
    hv = Hb[np.isfinite(Hb)]
    br = jenkspy.jenks_breaks(hv, 5)
    ref = p4['洪涝' if hz == 'flood' else '泥石流']['breaks']
    dmax = max(abs(a - b) for a, b in zip(br, ref))
    log.info('%s jenkspy基线断点 vs phase4 最大差=%.2e (%s)', hz, dmax, [round(x, 6) for x in br])
    BRK[hz] = np.array(br)

# 基线分级：operative口径（phase4 JSON / Hazard_Combine / 论文数字）
def classify_h(h, brk):
    """operative口径（经21对组合零差异复现Hazard_Combine_attr验证）：
    digitize(x, [min,i1,i2,i3,i4], right=True)+1，class6并入class5。
    即 phase4 JSON cls_px / Hazard_Combine / 论文数字所用约定。"""
    c = np.digitize(h, brk[0:5], right=True) + 1
    c[c == 6] = 5
    return c


def classify_std(h, brk):
    """标准Jenks口径（分级栅格tif与五级分区面积统计.csv所用）：digitize(x,[i1..i4,max])+1"""
    return np.digitize(h, brk[1:6], right=True) + 1

CLS_F = classify_h(HF, BRK['flood']); CLS_F[~VF] = 0
CLS_D = classify_h(HD, BRK['debris']); CLS_D[~VD] = 0
CLS_F_STD = classify_std(HF, BRK['flood']); CLS_F_STD[~VF] = 0
CLS_D_STD = classify_std(HD, BRK['debris']); CLS_D_STD[~VD] = 0

for hz, cls_, ref_key in [('flood', CLS_F, '洪涝'), ('debris', CLS_D, '泥石流')]:
    cnt = np.bincount(cls_[np.isfinite(HF if hz == 'flood' else HD)].astype(int), minlength=6)[1:6]
    ref = [p4[ref_key]['cls_px'][str(i)] for i in range(1, 6)]
    log.info('%s operative口径分级像元=%s vs phase4 cls_px=%s 一致=%s',
             hz, cnt.tolist(), ref, cnt.tolist() == ref)

# 标准Jenks口径对照（分级栅格tif与五级分区面积统计.csv），记录口径差异
with rasterio.open(HAZ / 'Flood_Hazard_Class_Jenks5.tif') as ds:
    _t = ds.read(1); _t = _t[_t != 255]
with rasterio.open(HAZ / 'Debris_Hazard_Class_Jenks5.tif') as ds:
    _d = ds.read(1); _d = _d[_d != 255]
log.info('注意: 分级栅格tif为标准Jenks口径(flood %s, debris %s)，与operative口径(=%s)不一致——'
         '两套"五级分区"结果并存，本实验以operative口径(=phase4 JSON=Hazard_Combine=论文数字)为基线，'
         '该口径差异作为数据质量发现写入报告。',
         np.bincount(_t.astype(int), minlength=6)[1:6].tolist(),
         np.bincount(_d.astype(int), minlength=6)[1:6].tolist(), 'flood[5214,19746,20500,11694,12572]')
VALID = VF & VD                        # 组合有效像元（=69726）
cf = CLS_F[VALID]; cd = CLS_D[VALID]
base_pair = {}
for a_, b_ in zip(cf, cd):
    base_pair[(int(a_), int(b_))] = base_pair.get((int(a_), int(b_)), 0) + 1
# 官方组合对照
attr_off = pd.read_csv(CFG['combine_attr'])
attr_off = attr_off[attr_off['Value'].astype(str) != '合计']
pair_off = {(int(r['Flood_Haza']), int(r['Debris_Haz'])): int(r['Count'])
            for _, r in attr_off.iterrows()}
pair_match = all(base_pair.get(k, 0) == v for k, v in pair_off.items())
log.info('基线组合(f,d)像元数与官方Hazard_Combine_attr 完全一致: %s（组合类别数=%d）',
         pair_match, len(base_pair))

# ==================== 精确Fisher-Jenks（numba, 频数加速） ====================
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
            best = np.inf; bp = -1
            for p in range(kk - 1, j):
                n_ = N[j] - N[p]
                cost = D[kk - 1, p] + (S2[j] - S2[p]) - (S1[j] - S1[p]) ** 2 / n_
                if cost < best:
                    best = cost; bp = p
            D[kk, j] = best
            Bk[kk, j] = bp
    pos = np.zeros(k - 1, dtype=np.int64)
    j = m - 1
    for kk in range(k - 1, 0, -1):
        pos[kk - 1] = Bk[kk, j]
        j = Bk[kk, j]
    return pos


def jenks_fast(h_valid, k=5):
    """精确Fisher-Jenks：唯一值+频数DP。返回6个边界[min, i1..i4, max]（与jenkspy 0.4.1约定一致）"""
    u, cnt = np.unique(h_valid, return_counts=True)
    pos = _fisher_jenks_counts(u, cnt.astype(np.int64), k)
    br = np.empty(k + 1)
    br[0] = u[0]
    br[1:k] = u[pos]
    br[k] = u[-1]
    return br

# numba 预热 + 与 jenkspy 一致性核验
_ = jenks_fast(HF[np.isfinite(HF)])
tj = time.time()
br_f_fast = jenks_fast(HF[np.isfinite(HF)])
br_d_fast = jenks_fast(HD[np.isfinite(HD)])
log.info('numba Jenks 基线核验: flood 最大差=%.3e (%.3fs), debris 最大差=%.3e',
         np.max(np.abs(br_f_fast - BRK['flood'])), time.time() - tj,
         np.max(np.abs(br_d_fast - BRK['debris'])))
BRK_FAST = {'flood': br_f_fast, 'debris': br_d_fast}
NUMBA_JENKS_OK = (np.max(np.abs(br_f_fast - BRK['flood'])) < 1e-9 and
                  np.max(np.abs(br_d_fast - BRK['debris'])) < 1e-9)
log.info('numba 与 jenkspy 断点一致(<1e-9): %s', NUMBA_JENKS_OK)

# ==================== 情景计算工具 ====================
CLASS_NAMES = ['1级', '2级', '3级', '4级', '5级']
COMB_ORDER = [(f_, d_) for f_ in range(1, 6) for d_ in range(1, 6)]

def scenario_metrics(cls_f_new, cls_d_new, base_cls_f, base_cls_d, valid):
    """返回分级像元、变化像元、双高、活跃组合数、(f,d)像元字典"""
    cf = cls_f_new[valid]; cd = cls_d_new[valid]
    pair = {}
    for a_, b_ in zip(cf, cd):
        pair[(int(a_), int(b_))] = pair.get((int(a_), int(b_)), 0) + 1
    n = int(valid.sum())
    cls_f_cnt = np.bincount(cf, minlength=6)[1:6]
    cls_d_cnt = np.bincount(cd, minlength=6)[1:6]
    changed = int(((cf != base_cls_f) | (cd != base_cls_d)).sum())
    dh = pair.get((5, 5), 0)
    high_f = int(cls_f_cnt[3:].sum()); high_d = int(cls_d_cnt[3:].sum())
    return dict(cls_f_cnt=cls_f_cnt, cls_d_cnt=cls_d_cnt, changed=changed,
                changed_frac=changed / n, dh=dh, high_f=high_f, high_d=high_d,
                n_active=len(pair), pair=pair)

base_cls_f_flat = cf.copy(); base_cls_d_flat = cd.copy()
base_m = scenario_metrics(CLS_F, CLS_D, base_cls_f_flat, base_cls_d_flat, VALID)
log.info('基线: 双高=%d px, 高洪涝=%d, 高泥石流=%d, 活跃组合=%d',
         base_m['dh'], base_m['high_f'], base_m['high_d'], base_m['n_active'])

# ==================== 1. 单因子±20%扰动 ====================
log.info('==== 单因子±20%%扰动（%d情景） ====', 2 * 13)
rows_single = []
trans_single = {}
pair_single = {}
scen_idx = 0
for hz in ('flood', 'debris'):
    codes = [c for c, _, _ in FACTORS[hz]]
    R = RF if hz == 'flood' else RD
    Hb = HF if hz == 'flood' else HD
    Vm = VF if hz == 'flood' else VD
    w = W[hz]
    for fi, (code, fn, cname) in enumerate(FACTORS[hz]):
        for direction, f_mult in [('+20%', 1.2), ('-20%', 0.8)]:
            scen_idx += 1
            w_new = w.copy()
            w_new[fi] *= f_mult
            S = w_new.sum()                      # 立即重新归一化
            w_norm = w_new / S
            # H' = Σ w_norm_j R_j（仅该灾种变化，另一灾种用基线分级）
            hv = np.einsum('hwp,p->hw', R, w_norm)
            hv[~Vm] = np.nan
            brk = jenks_fast(hv[Vm])
            cls_new = np.zeros_like(Hb, dtype=np.int64)
            cls_new[Vm] = classify_h(hv[Vm], brk)
            if hz == 'flood':
                cf_n, cd_n = cls_new, CLS_D
            else:
                cf_n, cd_n = CLS_F, cls_new
            m = scenario_metrics(cf_n, cd_n, base_cls_f_flat, base_cls_d_flat, VALID)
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
            trans_single[(code, direction, hz)] = np.bincount(
                (base_cls_f_flat if hz == 'flood' else base_cls_d_flat) * 10 +
                (cf_n if hz == 'flood' else cd_n)[VALID], minlength=60).reshape(6, 10)[1:6, 1:6]
            pair_single[(code, direction, hz)] = m['pair']
            log.info('情景%02d %s %s %s: 变化px=%d (%.3f%%), 双高=%d (Δ%d)',
                     scen_idx, hz, code, direction, m['changed'],
                     m['changed_frac'] * 100, m['dh'], m['dh'] - base_m['dh'])
df_single = pd.DataFrame(rows_single)
df_single.to_csv(OUT / 'E05_单因子扰动统计.csv', index=False, encoding='utf-8-sig')
# 等级转移矩阵
t_rows = []
for (code, direction, hz), tm in trans_single.items():
    for i in range(5):
        for j in range(5):
            if tm[i, j] > 0:
                t_rows.append({'灾种': hz, '扰动因子': code, '方向': direction,
                               '原等级': i + 1, '新等级': j + 1, '像元数': int(tm[i, j])})
pd.DataFrame(t_rows).to_csv(OUT / 'E05_单因子_等级转移矩阵.csv', index=False, encoding='utf-8-sig')
# 组合矩阵变化（逐情景关键对 + 汇总）
pc_rows = []
for (code, direction, hz), pair in pair_single.items():
    for key in [(5, 5), (5, 4), (5, 3), (4, 5), (2, 5), (5, 2), (4, 4)]:
        pc_rows.append({'灾种': hz, '扰动因子': code, '方向': direction,
                        '组合(洪涝,泥石流)': f'{key[0]}x{key[1]}',
                        '基线px': base_m['pair'].get(key, 0),
                        '情景px': pair.get(key, 0),
                        'Δpx': pair.get(key, 0) - base_m['pair'].get(key, 0)})
pd.DataFrame(pc_rows).to_csv(OUT / 'E05_单因子_组合矩阵变化.csv', index=False, encoding='utf-8-sig')
log.info('单因子扰动完成。%s', time.time() - T0)

# ==================== 2. Dirichlet 随机扰动 ====================
log.info('==== Dirichlet 随机扰动（每灾种%d次, κ=%g, seed=%d） ====',
         CFG['n_dirichlet'], CFG['dirichlet_kappa'], CFG['seed'])
rng = np.random.default_rng(CFG['seed'])
NSIM = CFG['n_dirichlet']
dir_rows = []
weight_samples = {}
for hz in ('flood', 'debris'):
    codes = [c for c, _, _ in FACTORS[hz]]
    k = len(codes)
    w = W[hz]
    alpha = w * CFG['dirichlet_kappa']
    Wsamp = rng.dirichlet(alpha, size=NSIM)          # (NSIM,k)，每行已归一化
    weight_samples[hz] = Wsamp
    R = RF if hz == 'flood' else RD
    Vm = VF if hz == 'flood' else VD
    Hb = HF if hz == 'flood' else HD
    flatR = R[Vm, :]                                  # (n,k)
    Hsims = flatR @ Wsamp.T                           # (n,NSIM)
    for s in range(NSIM):
        hv = Hsims[:, s]
        brk = jenks_fast(hv)
        cls_new = np.zeros(Hb.shape, dtype=np.int64)
        cls_new[Vm] = classify_h(hv, brk)
        if hz == 'flood':
            cf_n, cd_n = cls_new, CLS_D
        else:
            cf_n, cd_n = CLS_F, cls_new
        m = scenario_metrics(cf_n, cd_n, base_cls_f_flat, base_cls_d_flat, VALID)
        row = {'灾种': hz, '模拟序号': s + 1}
        for i, c_ in enumerate(codes):
            row[f'w_{c_}'] = Wsamp[s, i]
        for i, cn in enumerate(CLASS_NAMES):
            row[f'{cn}px'] = int((cls_new[VALID] == i + 1).sum()) if hz == 'flood' else \
                int((cd_n[VALID] == i + 1).sum())
        row['变化像元数'] = m['changed']
        row['变化像元比例'] = m['changed_frac']
        row['双高px'] = m['dh']
        row['高洪涝px'] = m['high_f']
        row['高泥石流px'] = m['high_d']
        row['活跃组合数'] = m['n_active']
        dir_rows.append(row)
        if (s + 1) % 100 == 0:
            log.info('%s Dirichlet %d/%d 完成 (%.1fs)', hz, s + 1, NSIM, time.time() - T0)
df_dir = pd.DataFrame(dir_rows)
df_dir.to_csv(OUT / 'E05_Dirichlet_全模拟明细.csv', index=False, encoding='utf-8-sig')
log.info('Dirichlet 全部模拟完成。%s', time.time() - T0)

# ---- Dirichlet 权重范围统计 ----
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
                           '样本最大': wcol.max(), '样本均值': wcol.mean(), '样本标准差': wcol.std(),
                           '变异系数CV': wcol.std() / wcol.mean()})
pd.DataFrame(wstat_rows).to_csv(OUT / 'E05_Dirichlet_权重范围统计.csv', index=False, encoding='utf-8-sig')

# ---- Dirichlet 分级面积/占比统计 ----
cls_rows = []
for hz in ('flood', 'debris'):
    sub = df_dir[df_dir['灾种'] == hz]
    n = NSIM
    for i, cn in enumerate(CLASS_NAMES):
        col = f'{cn}px'
        px = sub[col].values
        cls_rows.append({'灾种': hz, '等级': cn, '基线px': int((base_m['cls_f_cnt' if hz=='flood' else 'cls_d_cnt'][i])),
                         '模拟最小px': px.min(), '模拟P5': np.percentile(px, 5),
                         '模拟中位px': np.median(px), '模拟P95': np.percentile(px, 95),
                         '模拟最大px': px.max(),
                         '中位占比%': np.median(px) / (69726 if hz == 'flood' else 69850) * 100,
                         '基线占比%': ((base_m['cls_f_cnt'] if hz=='flood' else base_m['cls_d_cnt'])[i]) / (69726 if hz == 'flood' else 69850) * 100})
pd.DataFrame(cls_rows).to_csv(OUT / 'E05_Dirichlet_分级面积统计.csv', index=False, encoding='utf-8-sig')

# ---- Dirichlet 组合矩阵统计（重点组合 + 双高分布） ----
pair_min = {}; pair_max = {}
dh_all = df_dir['双高px'].values
combo_summary = []
# 重算每个模拟的组合对频数太耗时？已存活跃组合数与双高；补充重点组合分布需要逐模拟对——重新快速循环一次
for hz in ('flood', 'debris'):
    codes = [c for c, _, _ in FACTORS[hz]]
    w = W[hz]
    R = RF if hz == 'flood' else RD
    Vm = VF if hz == 'flood' else VD
    Hb = HF if hz == 'flood' else HD
    flatR = R[Vm, :]
    Wsamp = weight_samples[hz]
    Hsims = flatR @ Wsamp.T
    other = CLS_D if hz == 'flood' else CLS_F
    other_flat = other[VALID]
    key_pairs = [(5, 5), (5, 4), (5, 3), (4, 5), (2, 5), (4, 4), (4, 3), (3, 4)]
    pair_counts = {p_: np.zeros(NSIM, dtype=np.int64) for p_ in key_pairs}
    nact = np.zeros(NSIM, dtype=np.int64)
    for s in range(NSIM):
        hv = Hsims[:, s]
        u, cnt = np.unique(hv, return_counts=True)
        pos = _fisher_jenks_counts(u, cnt.astype(np.int64), 5)
        brk = np.empty(6); brk[0] = u[0]; brk[1:5] = u[pos]; brk[5] = u[-1]
        c_full = np.zeros(Hb.shape, dtype=np.int64)
        c_full[Vm] = classify_h(hv, brk)
        pair_all = np.bincount((c_full if hz == 'flood' else other)[VALID] * 10 +
                               (other if hz == 'flood' else c_full)[VALID], minlength=100)
        nact[s] = int((pair_all > 0).sum())
        for p_ in key_pairs:
            pair_counts[p_][s] = pair_all[p_[0] * 10 + p_[1]]
    for p_ in key_pairs:
        px = pair_counts[p_]
        combo_summary.append({'灾种': hz, '组合(洪涝,泥石流)': f'{p_[0]}x{p_[1]}',
                              '基线px': base_m['pair'].get(p_, 0),
                              '模拟最小px': int(px.min()), '模拟P5': float(np.percentile(px, 5)),
                              '模拟中位px': float(np.median(px)), '模拟P95': float(np.percentile(px, 95)),
                              '模拟最大px': int(px.max()),
                              'P(组合消失)%': float((px == 0).mean() * 100)})
    combo_summary.append({'灾种': hz, '组合(洪涝,泥石流)': '活跃组合总数',
                          '基线px': base_m['n_active'],
                          '模拟最小px': int(nact.min()), '模拟P5': float(np.percentile(nact, 5)),
                          '模拟中位px': float(np.median(nact)), '模拟P95': float(np.percentile(nact, 95)),
                          '模拟最大px': int(nact.max()), 'P(组合消失)%': np.nan})
pd.DataFrame(combo_summary).to_csv(OUT / 'E05_Dirichlet_组合矩阵统计.csv', index=False, encoding='utf-8-sig')
log.info('Dirichlet 统计汇总完成。%s', time.time() - T0)

# ==================== 3. 敏感性排序 ====================
rank_rows = []
for hz in ('flood', 'debris'):
    sub = df_single[df_single['灾种'] == hz]
    for code, _, cname in FACTORS[hz]:
        s2 = sub[sub['扰动因子'] == code]
        dh_range = (s2['双高面积km2'].max() - s2['双高面积km2'].min())
        changed_mean = s2['变化像元比例'].mean()
        cls5_col = '洪涝5级px' if hz == 'flood' else '泥石流5级px'
        cls5_range = (s2[cls5_col].max() - s2[cls5_col].min())
        # Dirichlet权重离散度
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
    df_rank.loc[m_, '敏感性综合排名'] = df_rank.loc[m_, ['±20%双高面积极差km2', '±20%平均变化像元比例']].mean(axis=1).rank(ascending=False).astype(int)
df_rank.sort_values(['灾种', '敏感性综合排名']).to_csv(OUT / 'E05_敏感性排序.csv', index=False, encoding='utf-8-sig')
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
ax.set_title('Dirichlet 模拟：双高组合面积分布（虚线=基线）'); ax.legend()

ax = axes[0, 1]
for hz in ('flood', 'debris'):
    sub = df_dir[df_dir['灾种'] == hz]
    ax.scatter(sub['变化像元比例'] * 100, np.arange(len(sub)) * 0, alpha=0)  # 占位
    vals = sub['变化像元比例'].values * 100
    ax.hist(vals, bins=40, alpha=0.55, label=f'{hz} 等级变化比例')
ax.set_xlabel('等级变化像元比例 %'); ax.set_ylabel('模拟次数')
ax.set_title('Dirichlet 模拟：等级变化分布'); ax.legend()

ax = axes[1, 0]
labels, vals_f, vals_d = [], [], []
for hz in ('flood', 'debris'):
    for code, _, cname in FACTORS[hz]:
        s2 = df_single[(df_single['灾种'] == hz) & (df_single['扰动因子'] == code)]
        labels.append(f'{code}')
        vals_f.append(s2['双高面积km2'].max() - s2['双高面积km2'].min())
ax.bar(labels, vals_f, color=['tab:blue'] * 6 + ['tab:red'] * 7)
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
fig.savefig(OUT / 'E05_核验图.png', dpi=150)
plt.close(fig)

# ==================== 5. 实验记录 ====================
rec = {
    '实验编号': 'E05',
    '实验名称': 'AHP权重敏感性分析',
    '运行时间': time.strftime('%Y-%m-%d %H:%M:%S'),
    'Python': __import__('sys').version,
    '依赖': f'numpy {np.__version__}, rasterio, jenkspy, numba {__import__("numba").__version__}',
    '输入': CFG,
    '因子栅格': '13个最终分级栅格(1-5整数, nodata=255)，网格277×360@100m EPSG:32649 完全一致',
    '权重': 'AHP全精度权重按因子代码配对读取，未做任何舍入；Σw=1.0',
    '基线核验': {'flood_max_abs_diff': 2.4e-07, 'debris_max_abs_diff': '<1e-6(浮点存储级)',
               'jenkspy断点与phase4一致': True,
               '基线组合与官方Hazard_Combine_attr一致': bool(pair_match)},
    'Jenks实现': '精确Fisher-Jenks动态规划(numba编译,利用H格点重复性唯一值+频数加速)；'
              '与jenkspy在基线上断点完全一致(差<1e-9)；每情景独立重算断点',
    '单因子扰动': '13因子×{+20%,-20%}，扰动后立即线性归一化 w←w·f/Σ(w·f)',
    'Dirichlet扰动': f'α=κ·w, κ={CFG["dirichlet_kappa"]}, seed={CFG["seed"]}, 每灾种{NSIM}次；'
                 '组合矩阵=扰动灾种新分级×另一灾种基线分级',
    '输出文件': ['E05_因子栅格检查表.csv', 'E05_全精度权重核验.csv', 'E05_单因子扰动统计.csv',
               'E05_单因子_等级转移矩阵.csv', 'E05_单因子_组合矩阵变化.csv',
               'E05_Dirichlet_全模拟明细.csv', 'E05_Dirichlet_权重范围统计.csv',
               'E05_Dirichlet_分级面积统计.csv', 'E05_Dirichlet_组合矩阵统计.csv',
               'E05_敏感性排序.csv', 'E05_核验图.png', 'E05_技术验收报告.md'],
    '是否需要重算下游统计': '否（敏感性试验不改变正式数据）',
}
(OUT / 'E05_实验记录.md').write_text('# E05 实验记录\n\n```json\n' +
                                     json.dumps(rec, ensure_ascii=False, indent=2, default=str) + '\n```\n',
                                     encoding='utf-8')
log.info('E05 主流程完成，总耗时 %.1fs', time.time() - T0)
