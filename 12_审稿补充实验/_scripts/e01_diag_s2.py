# -*- coding: utf-8 -*-
"""诊断S2(30m)出口吸附失败原因: 检查出口邻域acc分布"""
import numpy as np
from pysheds.grid import Grid

if not hasattr(np, "in1d"):
    def _in1d(x, y, **kw):
        return np.isin(np.ravel(x), np.ravel(y))
    np.in1d = _in1d

DEM = r"H:\wxh_E01_workspace\E01_烧录边界敏感性\E01_S2_DEM工作副本.tif"
grid = Grid.from_raster(DEM, data_name="dem")
dem = grid.read_raster(DEM)
pit = grid.fill_pits(dem)
dep = grid.fill_depressions(pit)
res = grid.resolve_flats(dep)
fdir = grid.flowdir(res)
acc = np.asarray(grid.accumulation(fdir), dtype=np.float64)

np.save(r"H:\wxh_E01_workspace\_scripts\S2_acc_diag.npy", acc)
np.save(r"H:\wxh_E01_workspace\_scripts\S2_fdir_diag.npy", fdir.astype(np.int32))

r0, c0 = 1690, 3097
print("acc max:", acc.max(), "acc[1690,3097]:", acc[r0, c0])
print("窗口±10 acc(>=100000像元的格网):")
for r in range(r0 - 10, r0 + 6):
    row = acc[r, c0 - 10:c0 + 6]
    marks = "".join("X" if (v * 0.0009 >= 90 and v * 0.0009 <= 1500) else ("." if v > 0 else " ") for v in row)
    print(r, marks, "|", " ".join(f"{v*0.0009:.0f}" for v in row[:6]))
print("\n全图 acc*0.0009 在[90,1500]km²的像元数:", int(((acc * 0.0009 >= 90) & (acc * 0.0009 <= 1500)).sum()))
