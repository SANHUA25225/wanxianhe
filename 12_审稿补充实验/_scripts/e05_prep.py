# -*- coding: utf-8 -*-
"""E05 预检：因子栅格核验、全精度权重、基线H复现、Jenks性能方案评估"""
import json, time
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio

SRC = Path(r'D:\万乡河研究_最终验收版')
CLS = SRC / '07_论文图件' / '图件数据包' / 'A2_评价因子空间分布'
HAZ = SRC / '02_危险性评价'

FACTORS = {
    'flood': [('F01', 'cls_f01_dist_river.tif', '距河距离', 0.415658),
              ('F02', 'cls_f02_drainage_density.tif', '河网密度', 0.177453),
              ('F04', 'cls_f04_hand.tif', 'HAND', 0.177453),
              ('F06', 'cls_f06_slope_flood.tif', '坡度(洪涝)', 0.104708),
              ('F07', 'cls_f07_landcover_flood.tif', '土地覆盖(洪涝)', 0.062363),
              ('F08', 'cls_f08_rainfall.tif', '降雨Rx1day', 0.062363)],
    'debris': [('D01', 'cls_d01_dist_channel.tif', '距沟道距离', 0.214994),
               ('D02', 'cls_d02_dist_road.tif', '距道路距离', 0.096594),
               ('D04', 'cls_d04_slope_debris.tif', '坡度(泥石流)', 0.253666),
               ('D05', 'cls_d05_relief.tif', '地形起伏度', 0.132473),
               ('D06', 'cls_d06_lithology_debris.tif', '岩性(物源易发性)', 0.178548),
               ('D07', 'cls_d07_landcover_debris.tif', '土地覆盖(泥石流)', 0.070598),
               ('D08', 'cls_d08_rainfall.tif', '降雨Rx1day', 0.053126)],
}

# 1. 因子栅格元数据与值域
rows = []
arrays = {}
for hz, fl in FACTORS.items():
    for code, fn, cname, w in fl:
        p = CLS / fn
        with rasterio.open(p) as ds:
            a = ds.read(1)
            meta = dict(crs=str(ds.crs), shape=ds.shape, trans=list(ds.transform)[:6], nodata=ds.nodata)
        vals, cnts = np.unique(a[a != 255], return_counts=True)
        rows.append({'灾种': hz, '代码': code, '文件': fn, '名称': cname,
                     'crs': meta['crs'], 'shape': str(meta['shape']), 'nodata': meta['nodata'],
                     '有效像元': int(cnts.sum()), '最小值': float(vals.min()), '最大值': float(vals.max()),
                     '唯一值': str(vals.tolist())})
        arrays[code] = (a, meta)
df = pd.DataFrame(rows)
print(df.to_string())

# 对齐核验
ref = arrays['F01'][1]['trans'], arrays['F01'][1]['shape']
mism = [c for c, (a, m) in arrays.items() if (m['trans'], m['shape']) != (ref[0], ref[1])]
print('\n网格不一致的因子:', mism or '无（全部一致）')

# 2. 全精度权重读取（不做任何舍入）
wp = SRC / '09_过程与原始数据' / '灾害评价_数据准备' / 'AHP权重' / 'AHP原始权重计算_全精度_20261109.xlsx'
wf = pd.read_excel(wp, sheet_name='洪涝_全精度权重', header=None)
wd = pd.read_excel(wp, sheet_name='泥石流_全精度权重', header=None)
w_flood = [float(wf.iloc[r, 3]) for r in range(13, 19)]
w_debris = [float(wd.iloc[r, 3]) for r in range(14, 21)]
print('\n洪涝全精度权重:', [repr(x) for x in w_flood], '和=', repr(sum(w_flood)))
print('泥石流全精度权重:', [repr(x) for x in w_debris], '和=', repr(sum(w_debris)))

# 3. 基线H复现
def build_H(codes, ws):
    shape = arrays[codes[0]][0].shape
    H = np.zeros(shape, dtype=np.float64)
    valid = np.ones(shape, bool)
    for c, w in zip(codes, ws):
        a = arrays[c][0].astype(np.float64)
        v = a != 255
        valid &= v
        a[~v] = 0
        H += w * a
    H[~valid] = np.nan
    return H, valid

def to_codes(hz):
    return [c for c, *_ in FACTORS[hz]]

HF, vf = build_H(to_codes('flood'), w_flood)
HD, vd = build_H(to_codes('debris'), w_debris)

with rasterio.open(HAZ / 'Flood_Hazard_Index.tif') as ds:
    ra = ds.read(1).astype(np.float64)
    print('官方H_f栅格: dtype=%s nodata=%s 有效=%d min=%.4f max=%.4f' % (
        ds.dtypes[0], ds.nodata, int(np.isfinite(ra).sum()), float(np.nanmin(ra)), float(np.nanmax(ra))))
    Hf_off = ra
with rasterio.open(HAZ / 'Debris_Hazard_Index.tif') as ds:
    rb = ds.read(1).astype(np.float64)
    Hd_off = rb
both_f = np.isfinite(HF) & np.isfinite(Hf_off)
dff = np.max(np.abs(HF[both_f] - Hf_off[both_f]))
both_d = np.isfinite(HD) & np.isfinite(Hd_off)
ddd = np.max(np.abs(HD[both_d] - Hd_off[both_d]))
print('基线H复现 vs 官方栅格: flood 重合像元=%d 最大绝对差=%.2e, debris 重合=%d 最大绝对差=%.2e'
      % (both_f.sum(), dff, both_d.sum(), ddd))
print('有效像元 flood=%d (参考69726), debris=%d (参考69850)' % (vf.sum(), vd.sum()))

# 4. Jenks 与唯一值统计
import jenkspy
p4 = json.loads((HAZ / 'phase4_report.json').read_text(encoding='utf-8'))
hv_f = HF[vf]; hv_d = HD[vd]
t = time.time(); br_f = jenkspy.jenks_breaks(hv_f, 5); t_f = time.time() - t
t = time.time(); br_d = jenkspy.jenks_breaks(hv_d, 5); t_d = time.time() - t
print('\njenkspy 基线断点 flood(%d values, %.1fs):' % (vf.sum(), t_f), br_f)
print('官方 phase4 断点 flood:', p4['洪涝']['breaks'])
print('jenkspy 基线断点 debris(%d values, %.1fs):' % (vd.sum(), t_d), br_d)
print('官方 phase4 断点 debris:', p4['泥石流']['breaks'])
print('\nH唯一值数: flood=%d, debris=%d' % (len(np.unique(hv_f)), len(np.unique(hv_d))))
