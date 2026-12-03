# -*- coding: utf-8 -*-
"""诊断: 出口吸附规则 + 复算acc与原始缓存一致性"""
import numpy as np

SRC = r"D:\万乡河研究_最终验收版\09_过程与原始数据"
E01 = r"H:\wxh_E01_workspace\E01_烧录边界敏感性"

z0 = np.load(SRC + r"\hydro_cache.npz")
zb = np.load(SRC + r"\hydro_cache_burned.npz")
mu = np.load(SRC + r"\口径核查\masks.npz")
A, B = mu["A"], mu["B"]
my = np.load(E01 + r"\E01_U0_水文缓存.npz")

acc0, fdir0 = z0["acc"], z0["fdir"]
accb = zb["acc"]
accm = my["acc"]

print("参考: A.sum()=%d B.sum()=%d" % (A.sum(), B.sum()))
print("原始未烧录 acc[1686,3096] =", acc0[1686, 3096])
print("原始未烧录 acc[1690,3097] =", acc0[1690, 3097])
print("原始烧录   acc[1690,3097] =", accb[1690, 3097])
print("原始烧录   acc[1686,3096] =", accb[1686, 3096])
print("复算U0     acc[1686,3096] =", accm[1686, 3096])
print("复算U0     acc[1690,3097] =", accm[1690, 3097])

# 邻域表: 出口点格网(1690,3097)周围 ±10 行的acc(原始未烧录/原始烧录/复算)
r0, c0 = 1690, 3097
print("\n行,列 | 原始未烧录acc | 原始烧录acc | 复算U0 acc")
for r in range(r0 - 10, r0 + 6):
    print(r, c0, "|", acc0[r, c0], "|", accb[r, c0], "|", accm[r, c0])

# 复算与原始整体一致性(抽样比较acc)
sample = (acc0[::7, ::7], accm[::7, ::7])
diff = np.abs(sample[0] - sample[1])
rel = np.where(sample[0] > 1000, diff / sample[0], np.nan)
print("\nacc抽样(每7像元) 中位相对差(>1000像元处):", np.nanmedian(rel))
agree = ((sample[0] > 5000) == (sample[1] > 5000)).mean()
print("高acc(>5000)判定一致率:", agree)
