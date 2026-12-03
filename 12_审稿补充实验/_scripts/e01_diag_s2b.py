# -*- coding: utf-8 -*-
"""S2流路诊断: fdir分布/洼地数/环检测/大河位置对比"""
import numpy as np

acc = np.load(r"H:\wxh_E01_workspace\_scripts\S2_acc_diag.npy")
fdir = np.load(r"H:\wxh_E01_workspace\_scripts\S2_fdir_diag.npy")

u, c = np.unique(fdir, return_counts=True)
print("S2 fdir uniques:", dict(zip(u.tolist(), c.tolist())))

zref = np.load(r"D:\万乡河研究_最终验收版\09_过程与原始数据\hydro_cache_burned.npz")
fref, aref = zref["fdir"], zref["acc"]
print("S0 fdir uniques:", {int(k): int(v) for k, v in zip(*np.unique(fref, return_counts=True))})
print("S0 max acc at:", np.unravel_index(np.argmax(aref), aref.shape), aref.max())
print("S2 max acc at:", np.unravel_index(np.argmax(acc), acc.shape), acc.max())

# S2/S0 汇流累积>5000像元的通道重合率
big_s2 = acc > 5000; big_s0 = aref > 5000
print("通道(>5000像元)重合率:", round(float((big_s2 & big_s0).sum() / (big_s2 | big_s0).sum()), 4),
      "| S2大流路像元:", int(big_s2.sum()), "S0:", int(big_s0.sum()))

# S2出口窗口fdir==-1(洼地/无法流出)数量
win = fdir[1670:1710, 3077:3117]
print("出口40x40窗口 fdir==-1数:", int((win == -1).sum()), " fdir==0数:", int((win == 0).sum()),
      " 有效数:", int((win > 0).sum()))

# 环检测: 从(1690,3097)随流600步
recv_map = {}
offs = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1), 16: (0, -1), 32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}
H, W = fdir.shape
def next_cell(r, c):
    f = fdir[r, c]
    if f not in offs: return None
    dr, dc = offs[f]; return r + dr, c + dc
r, c = 1690, 3097
path = []
seen = {}
for i in range(600):
    key = (r, c)
    if key in seen:
        print("环! 起点重复于步", i, "首次出现于步", seen[key], "位置", key, "acc=", acc[r, c])
        break
    seen[key] = i; path.append(key)
    nc = next_cell(r, c)
    if nc is None:
        print("流路终止于步", i, "位置", (r, c), "fdir=", fdir[r, c], "acc=", acc[r, c])
        break
    r, c = nc
else:
    print("600步未终止, 末端", (r, c), "acc=", acc[r, c])
