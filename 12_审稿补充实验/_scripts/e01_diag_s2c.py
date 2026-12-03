# -*- coding: utf-8 -*-
"""S2深度诊断: 万乡河干流在30m烧录下的流路重组定位"""
import numpy as np

acc = np.load(r"H:\wxh_E01_workspace\_scripts\S2_acc_diag.npy")
fdir = np.load(r"H:\wxh_E01_workspace\_scripts\S2_fdir_diag.npy")
mref = np.load(r"D:\万乡河研究_最终验收版\09_过程与原始数据\口径核查\masks.npz")
S0b = mref["B"]; Tm = mref["T"]
offs = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1), 16: (0, -1), 32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}
H, W = fdir.shape

# S0万乡河主干: S0流域内acc最大的上游链
z0 = np.load(r"D:\万乡河研究_最终验收版\09_过程与原始数据\hydro_cache_burned.npz")
acc0, fdir0 = z0["acc"], z0["fdir"]

# 沿S0主干从出口上行, 取若干参考点, 再在S2中随流
r, c = 1690, 3097
path_up = [(r, c)]
for _ in range(2000):
    f = fdir0[r, c]
    if f <= 0: break
    dr, dc = offs[f]; r, c = r - dr, c - dc
    path_up.append((r, c))
print("S0出口上行主干长度:", len(path_up))
print("\n步 | 格网(行,列) | S0 acc(km²) | S2 acc(km²)")
for i in range(0, len(path_up), 100):
    rr, cc = path_up[i]
    print(f"{i:5d} | ({rr},{cc}) | {acc0[rr,cc]*0.0009:8.1f} | {acc[rr,cc]*0.0009:8.1f}")

# 在S2中, S0流域内S2高acc点及其出口位置
m_in = S0b & (acc > 100000)
ys, xs = np.where(m_in)
print("\nS0流域内S2 acc>100k像元数:", len(ys))
# 每个这样的点随流到终止, 统计终点
from collections import Counter
terms = Counter()
for k in range(0, len(ys), max(1, len(ys) // 300)):
    r, c = int(ys[k]), int(xs[k])
    for _ in range(100000):
        f = fdir[r, c]
        if f not in offs:
            break
        dr, dc = offs[f]; r, c = r + dr, c + dc
        if not (0 <= r < H and 0 <= c < W): break
    terms[(r, c)] += 1
for (rr, cc), n in terms.most_common(10):
    print("S0流域水在S2中的去向终点:", (rr, cc), "像元权重", n, "S2acc(km²)=", round(acc[rr, cc] * 0.0009, 1),
          "在S0流域内:", bool(S0b[rr, cc]), "在T区:", bool(Tm[rr, cc]))
