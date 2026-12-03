# -*- coding: utf-8 -*-
"""E05诊断：定位泥石流基线H与官方栅格差异的来源"""
import numpy as np, pandas as pd, rasterio, json
from pathlib import Path
SRC = Path(r'D:\万乡河研究_最终验收版')
CLS = SRC / '07_论文图件' / '图件数据包' / 'A2_评价因子空间分布'
HAZ = SRC / '02_危险性评价'

DEB = [('D01', 'cls_d01_dist_channel.tif', 0.214994428204336),
       ('D02', 'cls_d02_dist_road.tif', 0.09659363290502303),
       ('D04', 'cls_d04_slope_debris.tif', 0.2536662390688275),
       ('D05', 'cls_d05_relief.tif', 0.1324732356524333),
       ('D06', 'cls_d06_lithology_debris.tif', 0.1785483495915567),
       ('D07', 'cls_d07_landcover_debris.tif', 0.07059806336363027),
       ('D08', 'cls_d08_rainfall.tif', 0.05312605121419336)]

arrays = {}
for code, fn, w in DEB:
    with rasterio.open(CLS / fn) as ds:
        arrays[code] = ds.read(1).astype(np.float64)

with rasterio.open(HAZ / 'Debris_Hazard_Index.tif') as ds:
    Hd_off = ds.read(1).astype(np.float64)
    nd = ds.nodata
Hd_off[Hd_off == nd] = np.nan

H = np.zeros_like(Hd_off)
for code, fn, w in DEB:
    a = arrays[code].copy(); a[a == 255] = 0
    H += w * a
H[arrays['D01'] == 255] = np.nan  # 有效掩膜（除HAND外泥石流因子全部69850）

valid = np.isfinite(H) & np.isfinite(Hd_off)
diff = Hd_off[valid] - H[valid]
print('diff 统计: mean=%.4f std=%.4f min=%.4f max=%.4f' % (diff.mean(), diff.std(), diff.min(), diff.max()))
# diff 与各因子的关系：按因子等级分组均值
for code, fn, w in DEB:
    a = arrays[code][valid]
    g = pd.Series(diff).groupby(a).mean()
    print('%s 分级均值diff:' % code, {int(k): round(v, 4) for k, v in g.items()})
# 尝试四舍五入4位小数权重
wr = [round(w, 4) for _, _, w in DEB]
H2 = np.zeros_like(Hd_off)
for (code, fn, w), wr_i in zip(DEB, wr):
    a = arrays[code].copy(); a[a == 255] = 0
    H2 += wr_i * a
H2[arrays['D01'][0] == 255] = np.nan
d2 = Hd_off[valid] - H2[valid]
print('round4权重 diff: max=%.4f mean=%.4f' % (np.abs(d2).max(), d2.mean()))
# 反解权重: 对每个等级组合不现实；检查官方H是否等于另一组(逆向)因子或旧版本
# 分级对照：官方断点
p4 = json.loads((HAZ / 'phase4_report.json').read_text(encoding='utf-8'))
brk = p4['泥石流']['breaks']
def classify(hv, breaks):
    return np.digitize(hv, breaks[1:6]) + 1
cls_off = classify(Hd_off[valid], brk)
u, c = np.unique(cls_off, return_counts=True)
print('官方H×官方断点 分级像元:', dict(zip(u.tolist(), c.tolist())), ' phase4:', p4['泥石流']['cls_px'])
import jenkspy
brk_mine = jenkspy.jenks_breaks(H[valid], 5)
cls_mine_off_brk = classify(H[valid], brk)
u2, c2 = np.unique(cls_mine_off_brk, return_counts=True)
print('复算H×官方断点 分级像元:', dict(zip(u2.tolist(), c2.tolist())))
cls_mine = classify(H[valid], brk_mine)
u3, c3 = np.unique(cls_mine, return_counts=True)
print('复算H×复算断点 分级像元:', dict(zip(u3.tolist(), c3.tolist())))
