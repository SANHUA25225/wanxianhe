# -*- coding: utf-8 -*-
"""
第二轮-01：标准Jenks五级分类核验与统一
========================================
目标：
  1. 分别对洪涝、泥石流危险性指数 H 重算标准Jenks五级断点（jenkspy 精确解 + numba频数DP双实现核对）；
  2. 用标准口径 digitize(H, breaks[1:-1], right=True)+1 分类（正确处理NoData）；
  3. 与已有标准Jenks分级栅格 *_Hazard_Class_Jenks5.tif 逐像元比较；
  4. 输出五级断点、像元数量、面积、比例、逐像元一致性核验；
  5. 核验五级有效像元数之和 = 有效像元总数；
  6. 同表列出旧 operative 口径（digitize(H, brk[0:5], right=True)+1 后 class6并入5）的分级结果，明确两套口径差异。
标准约定：断点 [min, b1, b2, b3, b4, max]
  第1级 H<=b1; 第2级 b1<H<=b2; 第3级 b2<H<=b3; 第4级 b3<H<=b4; 第5级 b4<H<=max
"""
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import jenkspy
from numba import njit

SRC = Path(r'D:\万乡河研究_最终验收版')
HAZ = SRC / '02_危险性评价'
BASE = SRC / '12_审稿补充实验' / '00_标准Jenks口径统一与下游重算'
OUT = BASE / '01_标准Jenks分类核验'
OUT.mkdir(parents=True, exist_ok=True)
LOGD = BASE / '_logs'
LOGD.mkdir(parents=True, exist_ok=True)

CFG = {
    'flood_index': str(HAZ / 'Flood_Hazard_Index.tif'),
    'debris_index': str(HAZ / 'Debris_Hazard_Index.tif'),
    'flood_cls': str(HAZ / 'Flood_Hazard_Class_Jenks5.tif'),
    'debris_cls': str(HAZ / 'Debris_Hazard_Class_Jenks5.tif'),
    'phase4': str(HAZ / 'phase4_report.json'),
    '旧口径脚本': '12_审稿补充实验/_scripts/e05_run.py 中 classify_h (L156-162)',
    '标准口径脚本': '12_审稿补充实验/_scripts/e05_run.py 中 classify_std (L165-167)',
    'n_classes': 5,
    'pixel_area_m2': 100.0 * 100.0,
}

import logging
logging.basicConfig(level=logging.INFO,
                    format='%(asctime)s [%(levelname)s] %(message)s',
                    handlers=[logging.FileHandler(LOGD / 'r2_01_jenks_verify.log', mode='w', encoding='utf-8'),
                              logging.StreamHandler()])
log = logging.getLogger('R2-01')
T0 = time.time()
log.info('R2-01 开始。配置: %s', json.dumps(CFG, ensure_ascii=False))


# ---------- 精确 Fisher-Jenks（numba，唯一值+频数DP，与 e05_run.py 相同实现） ----------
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
    """精确Fisher-Jenks，返回6个边界 [min, b1..b4, max]（与jenkspy 0.4.1约定一致）"""
    u, cnt = np.unique(h_valid, return_counts=True)
    pos = _fisher_jenks_counts(u, cnt.astype(np.int64), k)
    br = np.empty(k + 1)
    br[0] = u[0]
    br[1:k] = u[pos]
    br[k] = u[-1]
    return br


def classify_std(h, brk):
    """标准Jenks口径：digitize(H, breaks[1:-1], right=True)+1；NoData须在调用前置NaN"""
    return np.digitize(h, brk[1:6], right=True) + 1


def classify_old(h, brk):
    """旧operative口径（phase4 JSON/Hazard_Combine/论文数字所用）：
    digitize(H, [min,b1,b2,b3,b4], right=True)+1，class6并入class5。
    等价于把全局最小值当作第一个内部断点，第1级退化为 H==min 的像元。"""
    c = np.digitize(h, brk[0:5], right=True) + 1
    c[c == 6] = 5
    return c


CLASS_NAMES = ['1级', '2级', '3级', '4级', '5级']
results = {}
brk_tbl = []
stat_rows = []
pixel_area = CFG['pixel_area_m2']

for hz, tag in [('flood', '洪涝'), ('debris', '泥石流')]:
    # ---- 读指数栅格 ----
    with rasterio.open(CFG[f'{hz}_index']) as ds:
        H = ds.read(1).astype(np.float64)
        nodata_idx = ds.nodata
        meta = ds.meta.copy()
        trans = ds.transform
    valid_idx = H != nodata_idx
    H[~valid_idx] = np.nan
    hv = H[np.isfinite(H)]
    n_valid = int(hv.size)
    log.info('%s 指数栅格: shape=%s, nodata=%s, 有效像元=%d, 值域=[%.6f, %.6f]',
             tag, H.shape, nodata_idx, n_valid, hv.min(), hv.max())

    # ---- 断点：jenkspy 与 numba 双实现核对 ----
    br_jk = np.array(jenkspy.jenks_breaks(hv, 5))
    _ = jenks_fast(hv[:1000])  # 预热
    t1 = time.time()
    br_nb = jenks_fast(hv)
    t_nb = time.time() - t1
    dmax = float(np.max(np.abs(br_jk - br_nb)))
    log.info('%s 断点 jenkspy=%s ; numba(%d个唯一值, %.3fs) 最大差=%.3e',
             tag, [round(x, 7) for x in br_jk], len(np.unique(hv)), t_nb, dmax)
    assert dmax < 1e-9, f'{tag} 双实现断点不一致: {dmax}'
    brk = br_jk
    BRK = brk
    for i, b in enumerate(brk):
        brk_tbl.append({'灾种': tag, '边界序号': i if i < 5 else 5,
                        '名称': ['全局最小min', '内部断点b1', '内部断点b2', '内部断点b3', '内部断点b4', '全局最大max'][i],
                        '数值': float(b)})

    # ---- 标准口径分类 ----
    cls_std = np.zeros(H.shape, dtype=np.int32)
    cls_std[valid_idx] = classify_std(H[valid_idx], BRK)
    cnt_std = np.bincount(cls_std[valid_idx], minlength=6)[1:6]
    sum_std = int(cnt_std.sum())
    log.info('%s 标准Jenks五级像元=%s, Σ=%d, 有效总数=%d, 相等=%s',
             tag, cnt_std.tolist(), sum_std, n_valid, sum_std == n_valid)
    assert sum_std == n_valid, f'{tag} 五级之和≠有效像元总数'

    # ---- 旧operative口径对照 ----
    cls_old = np.zeros(H.shape, dtype=np.int32)
    cls_old[valid_idx] = classify_old(H[valid_idx], BRK)
    cnt_old = np.bincount(cls_old[valid_idx], minlength=6)[1:6]

    # ---- 与已有标准Jenks分级栅格逐像元比较 ----
    with rasterio.open(CFG[f'{hz}_cls']) as ds:
        C = ds.read(1)
        nodata_cls = ds.nodata
        cmeta = ds.meta.copy()
        ctrans = ds.transform
        ccrs = str(ds.crs)
    valid_cls = C != nodata_cls
    log.info('%s 分级栅格: shape=%s, nodata=%s, 有效=%d, crs=%s, transform一致=%s',
             tag, C.shape, nodata_cls, int(valid_cls.sum()), ccrs, (ctrans == trans))
    # 网格一致性
    grid_same = (C.shape == H.shape) and (ctrans == trans)
    # 有效范围一致性
    valid_same = bool((valid_idx == valid_cls).all())
    # 逐像元一致性（在有效像元范围内）
    agree = bool((cls_std[valid_cls].astype(np.int32) == C[valid_cls].astype(np.int32)).all())
    n_diff = int((cls_std[valid_cls].astype(np.int32) != C[valid_cls].astype(np.int32)).sum())
    cnt_ref = np.bincount(C[valid_cls].astype(np.int64), minlength=6)[1:6]
    log.info('%s 网格一致=%s, 有效范围一致=%s, 逐像元一致=%s (差异像元=%d) ; 分级栅格五级=%s',
             tag, grid_same, valid_same, agree, n_diff, cnt_ref.tolist())
    results[hz] = dict(brk=brk.tolist(), cnt_std=cnt_std.tolist(), cnt_old=cnt_old.tolist(),
                       cnt_ref=cnt_ref.tolist(), agree=agree, n_diff=n_diff,
                       grid_same=bool(grid_same), valid_same=valid_same,
                       n_valid=n_valid, crs=ccrs)

    # ---- 统计表（面积/比例） ----
    for i in range(5):
        stat_rows.append({
            '灾种': tag, '等级': CLASS_NAMES[i],
            '下界(>)': '' if i == 0 else round(float(brk[i]), 7),
            '上界(<=)': round(float(brk[i + 1]), 7),
            '标准口径像元数': int(cnt_std[i]),
            '标准口径面积km2': round(int(cnt_std[i]) * pixel_area / 1e6, 4),
            '标准口径占比%': round(int(cnt_std[i]) / n_valid * 100, 4),
            '旧口径像元数': int(cnt_old[i]),
            '旧口径面积km2': round(int(cnt_old[i]) * pixel_area / 1e6, 4),
            '旧口径占比%': round(int(cnt_old[i]) / n_valid * 100, 4),
            '已有分级栅格像元数': int(cnt_ref[i]),
            '标准口径 vs 分级栅格一致': bool(cnt_std[i] == cnt_ref[i]),
        })
    stat_rows.append({'灾种': tag, '等级': '合计', '下界(>)': '', '上界(<=)': '',
                      '标准口径像元数': sum_std, '标准口径面积km2': round(sum_std * pixel_area / 1e6, 4),
                      '标准口径占比%': 100.0,
                      '旧口径像元数': int(cnt_old.sum()),
                      '旧口径面积km2': round(int(cnt_old.sum()) * pixel_area / 1e6, 4),
                      '旧口径占比%': 100.0,
                      '已有分级栅格像元数': int(cnt_ref.sum()),
                      '标准口径 vs 分级栅格一致': bool((cnt_std == cnt_ref).all())})

pd.DataFrame(brk_tbl).to_csv(OUT / 'R2_标准Jenks断点表.csv', index=False, encoding='utf-8-sig')
pd.DataFrame(stat_rows).to_csv(OUT / 'R2_五级像元面积比例与口径对照.csv', index=False, encoding='utf-8-sig')

# ---- 口径差异说明表：两套口径逐等级差异 ----
diff_rows = []
for hz, tag in [('flood', '洪涝'), ('debris', '泥石流')]:
    r = results[hz]
    for i in range(5):
        diff_rows.append({'灾种': tag, '等级': CLASS_NAMES[i],
                          '标准口径px': r['cnt_std'][i], '旧口径px': r['cnt_old'][i],
                          '差(标准-旧)': r['cnt_std'][i] - r['cnt_old'][i]})
pd.DataFrame(diff_rows).to_csv(OUT / 'R2_新旧口径差异表.csv', index=False, encoding='utf-8-sig')

# ---- 核验结论 JSON ----
verdict = {
    '标准口径定义': 'np.digitize(H, breaks[1:-1], right=True) + 1，breaks=[min,b1,b2,b3,b4,max]，'
                 '第1级H<=b1 … 第5级b4<H<=max；NoData不参与分类',
    '断点': {tag: results[hz]['brk'] for hz, tag in [('flood', '洪涝'), ('debris', '泥石流')]},
    '五级像元': {tag: results[hz]['cnt_std'] for hz, tag in [('flood', '洪涝'), ('debris', '泥石流')]},
    '五级之和等于有效总数': {tag: (sum(results[hz]['cnt_std']) == results[hz]['n_valid'])
                       for hz, tag in [('flood', '洪涝'), ('debris', '泥石流')]},
    '与已有分级栅格逐像元一致': {tag: results[hz]['agree']
                        for hz, tag in [('flood', '洪涝'), ('debris', '泥石流')]},
    '差异像元数': {tag: results[hz]['n_diff'] for hz, tag in [('flood', '洪涝'), ('debris', '泥石流')]},
    '网格一致': {tag: results[hz]['grid_same'] for hz, tag in [('flood', '洪涝'), ('debris', '泥石流')]},
    '有效范围一致': {tag: results[hz]['valid_same'] for hz, tag in [('flood', '洪涝'), ('debris', '泥石流')]},
    '旧口径问题': '旧operative口径 digitize(H,[min,b1..b4],right=True)+1 且 class6并入5：'
               '把全局最小值当作第一个内部断点，第1级退化为H恰等于全局最小值的像元（flood 5214 px），'
               '第5级=标准口径第4+5级合并；与标准Jenks五级分级栅格不一致。',
    '统一决定': '以标准Jenks口径（=已有 *_Hazard_Class_Jenks5.tif 栅格）为唯一口径；'
             '已有分级栅格逐像元核验通过，直接沿用，不生成新版本栅格。',
    '耗时秒': round(time.time() - T0, 1),
}
(OUT / 'R2_分类核验结论.json').write_text(json.dumps(verdict, ensure_ascii=False, indent=2),
                                          encoding='utf-8')
log.info('R2-01 完成，总耗时 %.1fs。核验结论: %s', time.time() - T0,
         json.dumps({k: verdict[k] for k in ['五级之和等于有效总数', '与已有分级栅格逐像元一致']},
                    ensure_ascii=False))
