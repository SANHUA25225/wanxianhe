万乡河流域 分级因子栅格与流域掩膜包
生成日期: 2026-11-08
坐标系: EPSG:32649 (UTM 49N) | 网格: 100m | 360×277 | origin(473300, 2892800)

01_分级因子栅格_1-5级/  13个分级TIF (uint8)
  洪涝6个: cls_f01_dist_river / cls_f02_drainage_density / cls_f04_hand /
           cls_f06_slope_flood / cls_f07_landcover_flood / cls_f08_rainfall
  泥石流7个: cls_d01_dist_channel / cls_d02_dist_road / cls_d04_slope_debris /
           cls_d05_relief / cls_d06_lithology_debris / cls_d07_landcover_debris / cls_d08_rainfall
  编码: 1~5 = 极低/低/中/高/极高 (值越大危险性越高); NoData = 255
  HAND流域内124个NoData像元以255保留

02_网格模板与流域掩膜/
  100m_grid_template.tif  统一网格模板(同时即掩膜: 1=流域内69850像元, 255=NoData)
  万乡河流域_流域掩膜_100m_32649.tif  独立二值掩膜(1=流域内, 0=流域外, 无NoData)

用途: 阶段4 AHP加权叠加(H=Σwi×Ri)的分级输入与评价范围控制
分级依据: 见《因子分级依据与危险性方向说明(最终模型版本).xlsx》
