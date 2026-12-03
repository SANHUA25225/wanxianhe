# -*- coding: utf-8 -*-
"""E03 预检：核查输入栅格元数据与对齐情况"""
import json, sys
import numpy as np
import rasterio
from pathlib import Path

SRC = Path(r'D:\万乡河研究_最终验收版')

files = {
    'Hazard_Combine': SRC / '03_组合危险性' / 'Hazard_Combine.tif',
    'pop_exposure_100m': SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'pop_exposure_100m.tif',
    'f07_landcover_100m': SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'f07_landcover_100m.tif',
    'f05_elevation_100m': SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '统一因子栅格_100m' / 'f05_elevation_100m.tif',
    'WorldCover10m': SRC / '09_过程与原始数据' / '灾害评价_数据准备' / '论文依据交付包_20261108' / '02_岩性与土地覆盖' / 'A05_土地覆盖' / '万乡河流域土地覆盖2021_10m_32649.tif',
    'phase4_report': SRC / '02_危险性评价' / 'phase4_report.json',
}

out = {}
for name, p in files.items():
    if not p.exists():
        out[name] = {'exists': False}
        continue
    if name == 'phase4_report':
        with open(p, 'r', encoding='utf-8') as f:
            txt = f.read()
        out[name] = {'exists': True, 'size_bytes': len(txt), 'head': txt[:2000]}
        continue
    with rasterio.open(p) as ds:
        info = {
            'exists': True,
            'crs': str(ds.crs),
            'shape': [ds.height, ds.width],
            'transform': list(ds.transform)[:6],
            'bounds': list(ds.bounds),
            'nodata': ds.nodata,
            'dtype': ds.dtypes[0],
        }
        a = ds.read(1)
        if a.dtype.kind in 'iu' or name != 'WorldCover10m':
            af = a.astype('float64')
            af[(a == ds.nodata) if ds.nodata is not None else np.zeros_like(a, dtype=bool)] = np.nan
            vals, cnts = np.unique(af[~np.isnan(af)], return_counts=True)
            # 限制输出条数
            if len(vals) <= 40:
                info['unique_values'] = {str(v): int(c) for v, c in zip(vals, cnts)}
            else:
                info['n_unique'] = int(len(vals))
                info['min'], info['max'] = float(np.nanmin(a.astype('float64'))), float(np.nanmax(a.astype('float64')))
        out[name] = info

print(json.dumps(out, ensure_ascii=False, indent=1, default=str))
