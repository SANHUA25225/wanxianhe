# -*- coding: utf-8 -*-
"""
E06：洪涝与泥石流危险性空间关联分析
====================================
性质声明：本分析为空间统计与描述性关联分析，不构成因果分析；
期望频数Eij是"两字段独立叠加"的统计参照，不是真实灾害发生概率。
推断性结果仅来自第五节的空间约束随机化（toroidal shift + 区块置换），
其零假设为"两灾种危险性场在空间上独立叠加（保持各自空间结构）"。

内容：
 1. 输入核验（投影/分辨率/仿射/共同有效区69726px=697.26km2/NoData/对齐）与R2矩阵一致性；
 2. 5×5实际频数矩阵、独立期望Eij=行边际×列边际/N、O/E比、标准化残差、面积差；
 3. 关联强度：Cramér's V（名义）、互信息MI与NMI（名义）、Spearman/Kendall（有序）；
 4. 空间自相关：Queen邻接Moran's I（Hf、Hd），距离衰减与相关范围估计；
 5. 空间约束随机化：toroidal shift（999次，seed=20261212）与区块置换（8/16像元两尺度，199次×2），
    零假设=保持各自空间结构的独立叠加；禁止纯随机打乱像元标签。
"""
import json
import time
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from scipy import sparse
from scipy import stats

SRC = Path(r'D:\万乡河研究_最终验收版')
BASE = SRC / '12_审稿补充实验'
OUT = BASE / 'E06_双灾种空间关联'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = OUT / '_logs'
LOGD.mkdir(parents=True, exist_ok=True)
R2 = BASE / '00_标准Jenks口径统一与下游重算'

CFG = {
    'flood_index': str(SRC / '02_危险性评价' / 'Flood_Hazard_Index.tif'),
    'debris_index': str(SRC / '02_危险性评价' / 'Debris_Hazard_Index.tif'),
    'flood_cls': str(SRC / '02_危险性评价' / 'Flood_Hazard_Class_Jenks5.tif'),
    'debris_cls': str(SRC / '02_危险性评价' / 'Debris_Hazard_Class_Jenks5.tif'),
    'combine_std': str(R2 / '02_双灾种组合重算' / 'Hazard_Combine_Std.tif'),
    'r2_matrix': str(R2 / '02_双灾种组合重算' / 'R2_组合矩阵5x5.csv'),
    'seed': 20261212,
    'n_shift': 999,
    'n_block_perm': 199,
    'block_sizes_cells': [8, 16],
    'max_lag_cells': 40,
    'pixel_area_km2': 0.01,
}

logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'e06_run.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('E06')
T0 = time.time()
log.info('E06 开始。配置: %s', json.dumps(CFG, ensure_ascii=False))

# ==================== 1. 输入核验 ====================
grids = {}
metas = {}
for key, p in [('flood_index', CFG['flood_index']), ('debris_index', CFG['debris_index']),
               ('flood_cls', CFG['flood_cls']), ('debris_cls', CFG['debris_cls']),
               ('combine_std', CFG['combine_std'])]:
    with rasterio.open(p) as ds:
        grids[key] = ds.read(1)
        metas[key] = {'shape': ds.shape, 'crs': str(ds.crs), 'transform': tuple(ds.transform)[:6],
                      'res': ds.res, 'nodata': ds.nodata}
ref = metas['flood_cls']
align_ok = all(m['shape'] == ref['shape'] and m['transform'] == ref['transform']
               and m['crs'] == ref['crs'] for m in metas.values())
log.info('五张栅格对齐核验: %s', align_ok)
assert align_ok
HFg = grids['flood_index'].astype(np.float64)
HDg = grids['debris_index'].astype(np.float64)
VF = HFg != metas['flood_index']['nodata']
VD = HDg != metas['debris_index']['nodata']
F = grids['flood_cls'].astype(np.int32)
D = grids['debris_cls'].astype(np.int32)
VFc = F != metas['flood_cls']['nodata']
VDc = D != metas['debris_cls']['nodata']
VALID = VFc & VDc
n_valid = int(VALID.sum())
area_valid = n_valid * CFG['pixel_area_km2']
log.info('共同有效区=%d px=%.2f km² (洪涝有效%d, 泥石流有效%d, 分级与指数有效范围一致: %s/%s)',
         n_valid, area_valid, int(VF.sum()), int(VD.sum()),
         bool((VF == VFc).all()), bool((VD == VDc).all()))
assert n_valid == 69726 and abs(area_valid - 697.26) < 0.005
# 与指数栅格NoData一致性
assert bool((VF == VFc).all()) and bool((VD == VDc).all())
comb_check = grids['combine_std']
f_ = F[VALID]; d_ = D[VALID]
assert bool((comb_check[VALID].astype(np.int32) == ((f_ - 1) * 5 + d_)).all()), '组合栅格与分级不一致'

# ==================== 2. 实际矩阵 / 期望矩阵 / 残差 ====================
O = np.zeros((5, 5), dtype=np.int64)
for a_, b_ in zip(f_, d_):
    O[a_ - 1, b_ - 1] += 1
N = n_valid
r_marg = O.sum(axis=1)
c_marg = O.sum(axis=0)
log.info('实际矩阵:\n%s', pd.DataFrame(O, index=[f'F{i}' for i in range(1, 6)],
                                      columns=[f'D{i}' for i in range(1, 6)]).to_string())
# 与R2矩阵一致性
r2m = pd.read_csv(CFG['r2_matrix'], index_col=0)
r2m.columns = [c.replace('泥石流', 'D') for c in r2m.columns]
r2m.index = [i.replace('洪涝', 'F') for i in r2m.index]
r2m = r2m.loc[[f'F{i}' for i in range(1, 6)], [f'D{i}' for i in range(1, 6)]]
match_r2 = bool((pd.DataFrame(O, index=r2m.index, columns=r2m.columns).values == r2m.values).all())
log.info('与第二轮 R2_组合矩阵5x5.csv 逐项一致: %s', match_r2)
assert match_r2

E = np.outer(r_marg, c_marg) / N
ratio = O / E
resid = (O - E) / np.sqrt(E)
idx = [f'F{i}' for i in range(1, 6)]; cols = [f'D{i}' for i in range(1, 6)]
pd.DataFrame(O, index=idx, columns=cols).to_csv(OUT / 'E06_5x5实际频数矩阵.csv', encoding='utf-8-sig')
pd.DataFrame(np.round(E, 2), index=idx, columns=cols).to_csv(OUT / 'E06_独立期望矩阵.csv', encoding='utf-8-sig')
pd.DataFrame(np.round(ratio, 4), index=idx, columns=cols).to_csv(OUT / 'E06_观察期望比矩阵.csv', encoding='utf-8-sig')
res_tbl = []
for i in range(5):
    for j in range(5):
        res_tbl.append({'洪涝等级': i + 1, '泥石流等级': j + 1,
                        '实际频数': int(O[i, j]), '期望频数': round(float(E[i, j]), 2),
                        'O/E比': round(float(ratio[i, j]), 4),
                        '标准化残差': round(float(resid[i, j]), 3),
                        '实际面积km2': round(int(O[i, j]) * 0.01, 2),
                        '期望面积km2': round(float(E[i, j]) * 0.01, 2),
                        '面积差km2': round((int(O[i, j]) - float(E[i, j])) * 0.01, 2)})
pd.DataFrame(res_tbl).to_csv(OUT / 'E06_标准化残差与面积差表.csv', index=False, encoding='utf-8-sig')
marg = pd.DataFrame({'行边际F': r_marg, '行占比%': np.round(r_marg / N * 100, 4)},
                    index=idx)
marg.loc['合计'] = [N, 100.0]
marg2 = pd.DataFrame({'列边际D': c_marg, '列占比%': np.round(c_marg / N * 100, 4)}, index=cols)
marg2.loc['合计'] = [N, 100.0]
marg.to_csv(OUT / 'E06_行边际分布.csv', encoding='utf-8-sig')
marg2.to_csv(OUT / 'E06_列边际分布.csv', encoding='utf-8-sig')
log.info('期望矩阵:\n%s', pd.DataFrame(np.round(E, 1), index=idx, columns=cols).to_string())
log.info('标准化残差:\n%s', pd.DataFrame(np.round(resid, 2), index=idx, columns=cols).to_string())

# ==================== 3. 关联强度 ====================
chi2_stat = float(((O - E) ** 2 / E).sum())
cramers_v = float(np.sqrt(chi2_stat / (N * (min(5, 5) - 1))))
P = O / N
px_ = P.sum(axis=1); py_ = P.sum(axis=0)
MI = float(np.nansum(np.where(O > 0, P * np.log(P / np.outer(px_, py_)), 0)))
Hx = float(-(px_ * np.log(px_)).sum())
Hy = float(-(py_ * np.log(py_)).sum())
Hxy = float(-(P[P > 0] * np.log(P[P > 0])).sum())
NMI = MI / np.sqrt(Hx * Hy)
NMI2 = MI / Hxy
sp, sp_p = stats.spearmanr(f_, d_)
kt, kt_p = stats.kendalltau(f_, d_, variant='b')
assoc = pd.DataFrame([
    {'指标': "Cramér's V", '类型': '名义分类关联', '数值': round(cramers_v, 4),
     '说明': '基于Pearson卡方；0=独立，1=完全关联；卡方=%0.1f' % chi2_stat},
    {'指标': '互信息MI (nats)', '类型': '名义分类关联', '数值': round(MI, 4),
     '说明': '联合分布与独立分布的KL散度；不解释为灾害发生概率'},
    {'指标': '归一化互信息NMI=MI/sqrt(Hx·Hy)', '类型': '名义分类关联', '数值': round(NMI, 4),
     '说明': 'Hx=%.4f, Hy=%.4f nats' % (Hx, Hy)},
    {'指标': '归一化互信息NMI=MI/H(X,Y)', '类型': '名义分类关联', '数值': round(NMI2, 4),
     '说明': '以联合熵为上界'},
    {'指标': 'Spearman等级相关ρ', '类型': '有序等级关联', '数值': round(float(sp), 4),
     '说明': '等级1—5有序；p≈%g（普通显著性公式未作空间修正，仅描述参考）' % sp_p},
    {'指标': 'Kendall τ-b', '类型': '有序等级关联', '数值': round(float(kt), 4),
     '说明': '含并列等级校正；p≈%g（同上，仅描述参考）' % kt_p},
])
assoc.to_csv(OUT / 'E06_关联强度统计.csv', index=False, encoding='utf-8-sig')
log.info('关联强度:\n%s', assoc.to_string())

# ==================== 4. 空间自相关（Queen邻接 Moran's I + 距离衰减） ====================
H, W = ref['shape']
idx_map = np.full((H, W), -1, dtype=np.int64)
idx_map[VALID] = np.arange(n_valid)
pairs = []
DIRS = [(0, 1), (1, 0), (1, 1), (1, -1)]
for dr, dc in DIRS:
    s1 = (slice(max(0, -dr), H - max(dr, 0)), slice(max(0, -dc), W - max(dc, 0)))
    s2 = (slice(max(0, dr), H - max(-dr, 0)), slice(max(0, dc), W - max(-dc, 0)))
    v = VALID[s1] & VALID[s2]
    a = idx_map[s1][v]; b = idx_map[s2][v]
    pairs.append((a, b))
ai = np.concatenate([p[0] for p in pairs]); bi = np.concatenate([p[1] for p in pairs])
# 对称化（去重即可不严格，Queen权重按无向对计）
rows_w = np.concatenate([ai, bi]); cols_w = np.concatenate([bi, ai])
Wsp = sparse.csr_matrix((np.ones(len(rows_w)), (rows_w, cols_w)), shape=(n_valid, n_valid))
S0 = float(Wsp.sum())
n_link_undirected = len(ai)
log.info('Queen权重: 无向邻接对=%d, S0=%.0f, 平均邻接数=%.3f', n_link_undirected, S0, 2 * n_link_undirected / n_valid)

def morans_i(x):
    z = x - x.mean()
    num = float(z @ (Wsp @ z))
    return (n_valid / S0) * num / float(z @ z)

mi_rows = []
for name, x in [('Hf洪涝指数', HFg[VALID]), ('Hd泥石流指数', HDg[VALID])]:
    I1 = morans_i(x)
    mi_rows.append({'变量': name, '方法': "Moran's I (Queen邻接, 100m)", '数值': round(I1, 4),
                    'n': n_valid, 'S0': S0, '无向邻接对': n_link_undirected})
    log.info('%s Moran I(Queen) = %.4f', name, I1)
pd.DataFrame(mi_rows).to_csv(OUT / 'E06_MoransI_Queen.csv', index=False, encoding='utf-8-sig')

# 距离衰减：方向偏移相关（在2-D掩膜数组上计算，仅统计双方均有效的像元对）
decay_rows = []
ranges = {}
for name, X2 in [('Hf洪涝指数', np.where(VALID, HFg, 0.0)),
                 ('Hd泥石流指数', np.where(VALID, HDg, 0.0))]:
    mu = float(X2[VALID].mean())
    sd = float(X2[VALID].std())
    zm = np.where(VALID, X2 - mu, 0.0)
    for k in range(1, CFG['max_lag_cells'] + 1):
        rs = []
        for dr, dc in [(k, 0), (0, k), (k, k), (k, -k)]:
            s1 = (slice(max(0, -dr), H - max(dr, 0)), slice(max(0, -dc), W - max(dc, 0)))
            s2 = (slice(max(0, dr), H - max(-dr, 0)), slice(max(0, dc), W - max(-dc, 0)))
            v = VALID[s1] & VALID[s2]
            a = zm[s1][v]; b = zm[s2][v]
            if a.size > 100:
                rs.append(float((a * b).mean()) / sd ** 2)
        r = float(np.mean(rs))
        decay_rows.append({'变量': name, '滞后k(像元)': k, '距离m': k * 100,
                           '平均相关r': round(r, 4)})
    xarr = np.array([row['平均相关r'] for row in decay_rows if row['变量'] == name])
    # 相关范围：r首次<0.05的滞后；以及1/e阈值
    below = np.where(xarr < 0.05)[0]
    below_e = np.where(xarr < np.exp(-1) * xarr[0])[0]
    ranges[name] = {'r<0.05范围m': int((below[0] + 1) * 100) if below.size else None,
                    'r<1/e·r(100m)范围m': int((below_e[0] + 1) * 100) if below_e.size else None}
    log.info('%s 距离衰减: %s', name, ranges[name])
pd.DataFrame(decay_rows).to_csv(OUT / 'E06_空间相关距离衰减.csv', index=False, encoding='utf-8-sig')

# ==================== 5. 空间约束随机化 ====================
# 方法A：toroidal shift——对泥石流分级场整体做环形平移(dx,dy)，完全保持其空间结构与自相关；
# 零假设：两场独立叠加。每次平移后重新取共同有效区并计算卡方/Cramér's V/MI。
Fg = np.where(VFc, F, 0)
Dg = np.where(VDc, D, 0)
rng = np.random.default_rng(CFG['seed'])

def joint_stats(fmask, fcls, dmask, dcls):
    m = fmask & dmask
    n = int(m.sum())
    if n == 0:
        return None
    fc = fcls[m]; dc = dcls[m]
    Om = np.zeros((5, 5), dtype=np.int64)
    np.add.at(Om, (fc - 1, dc - 1), 1)
    rm = Om.sum(axis=1); cm = Om.sum(axis=0)
    Em = np.outer(rm, cm) / n
    chi = float(((Om - Em) ** 2 / Em).sum())
    v = float(np.sqrt(chi / (n * 4)))
    Pm = Om / n
    rmx = Pm.sum(axis=1); cmy = Pm.sum(axis=0)
    mi = float(np.nansum(np.where(Om > 0, Pm * np.log(Pm / np.outer(rmx, cmy)), 0)))
    return chi, v, mi, n

obs_chi, obs_v, obs_mi, _ = joint_stats(VFc, F, VDc, D)
shift_rows = []
cnt_ge = {'chi': 0, 'v': 0, 'mi': 0}
t1 = time.time()
for it in range(CFG['n_shift']):
    dx = int(rng.integers(0, W))
    dy = int(rng.integers(0, H))
    if dx == 0 and dy == 0:
        dx = 1
    Dg_s = np.roll(Dg, (dy, dx), axis=(0, 1))
    VDc_s = np.roll(VDc, (dy, dx), axis=(0, 1))
    st = joint_stats(VFc, F, VDc_s, Dg_s)
    chi, v, mi, n = st
    cnt_ge['chi'] += chi >= obs_chi
    cnt_ge['v'] += v >= obs_v
    cnt_ge['mi'] += mi >= obs_mi
    shift_rows.append({'迭代': it + 1, 'dx': dx, 'dy': dy, '共同有效n': n,
                       '卡方': round(chi, 1), 'CramersV': round(v, 5), 'MI': round(mi, 5)})
p_shift = {k: (cnt_ge[k] + 1) / (CFG['n_shift'] + 1) for k in cnt_ge}
log.info('Toroidal shift %d次完成 (%.1fs)。观察值: 卡方=%.1f, V=%.4f, MI=%.4f; p=%s',
         CFG['n_shift'], time.time() - t1, obs_chi, obs_v, obs_mi, json.dumps(p_shift))
pd.DataFrame(shift_rows).to_csv(OUT / 'E06_置换零分布_toroidal_shift.csv', index=False, encoding='utf-8-sig')

# 方法B：区块置换（保持块内结构）——把泥石流栅格按b×b像元块整体搬运置换
block_rows = []
for b in CFG['block_sizes_cells']:
    t2 = time.time()
    nbx = W // b; nby = H // b          # 核心整块区（floor），边缘条带不参与置换
    cnt_ge_b = {'chi': 0, 'v': 0}
    perms = []
    for it in range(CFG['n_block_perm']):
        perm = rng.permutation(nbx * nby)
        Dg_p = Dg.copy(); VDc_p = VDc.copy()   # 边缘条带保持原值
        core_h, core_w = nby * b, nbx * b
        for k in range(nbx * nby):
            src = perm[k]
            sy, sx = divmod(src, nbx)
            ty, tx = divmod(k, nbx)
            ys = slice(ty * b, min((ty + 1) * b, core_h))
            xs = slice(tx * b, min((tx + 1) * b, core_w))
            Dg_p[ys, xs] = Dg[sy * b:sy * b + b, sx * b:sx * b + b]
            VDc_p[ys, xs] = VDc[sy * b:sy * b + b, sx * b:sx * b + b]
        st = joint_stats(VFc, F, VDc_p, Dg_p)
        chi, v, mi, n = st
        cnt_ge_b['chi'] += chi >= obs_chi
        cnt_ge_b['v'] += v >= obs_v
        perms.append({'迭代': it + 1, '共同有效n': n, '卡方': round(chi, 1), 'CramersV': round(v, 5)})
    p_b = {k: (cnt_ge_b[k] + 1) / (CFG['n_block_perm'] + 1) for k in cnt_ge_b}
    log.info('区块置换 b=%d像元 (%dx%d块) %d次 (%.1fs): p=%s',
             b, nby, nbx, CFG['n_block_perm'], time.time() - t2, json.dumps(p_b))
    pd.DataFrame(perms).to_csv(OUT / f'E06_置换零分布_区块{b}x{b}.csv', index=False, encoding='utf-8-sig')
    block_rows.append({'区块尺寸(像元)': b, '实际尺寸m': b * 100, '置换次数': CFG['n_block_perm'],
                       'p(卡方)': p_b['chi'], 'p(V)': p_b['v'],
                       '说明': '整块搬运，保留块内空间结构；块边界处结构截断'})

summary = {
    '观察统计': {'卡方': round(obs_chi, 1), 'CramersV': round(obs_v, 5), 'MI': round(obs_mi, 5)},
    'toroidal_shift': {'次数': CFG['n_shift'], 'p值': p_shift,
                       '零假设': '两危险性场独立叠加（各场空间结构经环形平移完整保留）'},
    '区块置换': block_rows,
    '种子': CFG['seed'],
    '方法限制': '环形平移在NoData区域引入跨边界混合；区块置换在块边界截断结构；'
             '两种零分布均非"完全随机标签"，故未使用普通置换P值',
}
(OUT / 'E06_空间约束检验汇总.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                                               encoding='utf-8')

# ==================== 6. 参数配置与结论 ====================
cfg_out = dict(CFG)
cfg_out.update({'queen_无向邻接对': n_link_undirected, 'S0': S0,
                '相关范围估计': ranges,
                '共同有效区px': n_valid, '共同有效区km2': area_valid,
                '与R2矩阵一致': match_r2})
(OUT / 'E06_参数配置.json').write_text(json.dumps(cfg_out, ensure_ascii=False, indent=2, default=str),
                                       encoding='utf-8')
log.info('E06 完成，总耗时 %.1fs', time.time() - T0)
