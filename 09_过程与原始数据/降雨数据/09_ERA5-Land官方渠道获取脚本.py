# -*- coding: utf-8 -*-
"""
ERA5-Land 官方渠道（哥白尼CDS）获取脚本 — 万乡河流域 2017-06-25 至 2017-07-02 逐小时降雨
====================================================================================
使用前提（一次性注册，约10分钟）：
  1. 打开 https://cds.climate.copernicus.eu/how-to-api
  2. 注册/登录账号
  3. 在个人页面 https://cds.climate.copernicus.eu/profile 生成 "Personal Access Token"
  4. 在本机用户目录建立文件 %USERPROFILE%\\.cdsapirc ，内容两行：
       url: https://cds.climate.copernicus.eu/api
       key: 粘贴你的Token
  5. 命令行执行: pip install cdsapi xarray netcdf4

之后运行本脚本即可。输出：ERA5-Land 0.1度 逐小时总降水量 NetCDF，
覆盖范围：109.7E-112.0E, 25.0N-27.0N（含万乡河流域）。
首次运行时CDS会排队（通常几分钟到几十分钟），脚本会等待。
"""
import cdsapi
import xarray as xr
import numpy as np
import csv, os

OUT = r'D:\Guilin_Disaster_Chain\万乡河流域\降雨数据'
NC_PATH = os.path.join(OUT, 'ERA5-Land_2017暴雨过程_逐小时.nc')
CSV_PATH = os.path.join(OUT, '10_ERA5-Land官方版_2017暴雨过程_流域中心点逐小时.csv')

c = cdsapi.Client()
c.retrieve(
    'reanalysis-era5-land',
    {
        'variable': ['total_precipitation'],
        'year': '2017',
        'month': ['06', '07'],
        'day': ['25', '26', '27', '28', '29', '30', '01', '02'],
        'time': ['%02d:00' % h for h in range(24)],
        'area': [27.0, 109.7, 25.0, 112.0],   # [北, 西, 南, 东]
        'data_format': 'netcdf',
        'download_format': 'unarchived',
    },
    NC_PATH,
)
print('下载完成:', NC_PATH)

# 提取流域中心点序列并转CSV（北京时间）
ds = xr.open_dataset(NC_PATH)
tp = ds['tp'].sel(latitude=26.0317, longitude=110.9198, method='nearest')
vals = tp.values  # 单位: 米
rows = []
for i, t in enumerate(tp.time.values):
    rows.append([str(t)[:13], round(float(vals[i]) * 1000, 3)])
with open(CSV_PATH, 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f)
    w.writerow(['时间(UTC,需+8h为北京时间)', '小时降雨量(mm)'])
    w.writerows(rows)
print('CSV已写出:', CSV_PATH, '行数:', len(rows))
print('注意: ERA5-Land时间戳为UTC，逐小时累计需自行+8小时对齐北京时后再做日汇总。')
