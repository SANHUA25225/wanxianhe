# -*- coding: utf-8 -*-
"""E02准备: 检查危险性栅格元数据 + 历史灾害GPKG点"""
import sqlite3
import rasterio
import numpy as np

BASE = r"D:\万乡河研究_最终验收版"
for p in [BASE + r"\02_危险性评价\Flood_Hazard_Index.tif",
          BASE + r"\02_危险性评价\Debris_Hazard_Index.tif",
          BASE + r"\02_危险性评价\Flood_Hazard_Class_Jenks5.tif",
          BASE + r"\02_危险性评价\Debris_Hazard_Class_Jenks5.tif",
          BASE + r"\03_组合危险性\Hazard_Combine.tif"]:
    with rasterio.open(p) as s:
        a = s.read(1)
        print(p.split("\\")[-1], "|", s.crs, "|", s.width, "x", s.height, "| res", s.res,
              "| origin", (s.transform.c, s.transform.f), "| nodata", s.nodata, "| dtype", s.dtypes[0],
              "| min/max", float(np.nanmin(a[a != (s.nodata if s.nodata is not None else np.inf)])) if (a != (s.nodata if s.nodata is not None else 0)).any() else None,
              float(a.max()))

con = sqlite3.connect(BASE + r"\09_过程与原始数据\历史灾害数据库\Wanxiang_Historical_Disaster_Points.gpkg")
cur = con.cursor()
tabs = [r[0] for r in cur.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()]
print("tables:", tabs)
for t in tabs:
    if t.startswith("gpkg_") or t.startswith("rtree_") or t.startswith("srs") or t == "gpkg_contents":
        continue
    cols = [c[1] for c in cur.execute(f"PRAGMA table_info('{t}')").fetchall()]
    print("\n==", t, "cols:", cols)
    for row in cur.execute(f"SELECT * FROM '{t}'").fetchall():
        print("  ", [str(x)[:60] for x in row])
for row in cur.execute("SELECT table_name, srs_id FROM gpkg_contents").fetchall():
    print("contents:", row)
