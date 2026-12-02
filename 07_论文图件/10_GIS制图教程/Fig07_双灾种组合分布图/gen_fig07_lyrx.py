# -*- coding: utf-8 -*-
"""
生成 Fig07_双灾种组合分布_配色.lyrx（ArcGIS Pro 图层文件）
- 带数据源连接：指向 图件数据包\\Fig07_双灾种组合分布\\Hazard_Combine.tif
- 渲染器：Value 字段唯一值符号化，21种组合双变量配色 + 官方映射标注
- 加载后即可显示完整配色；也可通过"应用图层符号系统"工具借用其配色
"""
import json, os

OUT_DIR = r"D:\万乡河研究_最终验收版\07_论文图件\10_GIS制图教程\Fig07_双灾种组合分布图"
SRC_DIR = r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包\Fig07_双灾种组合分布"
OUT = os.path.join(OUT_DIR, "Fig07_双灾种组合分布_配色.lyrx")

# 值 → (R, G, B, 标注)；组合编号以 Hazard_Combine_attr.csv 官方映射为准
CLASSES = [
    (1,  245, 212, 102, "洪涝中等×泥石流中等(组合1)"),
    (2,  236, 192, 58,  "洪涝中等×泥石流较高(组合2)"),
    (3,  217, 165, 33,  "洪涝中等×泥石流高(组合3)"),
    (4,  171, 214, 155, "洪涝较低×泥石流中等(组合4)"),
    (5,  240, 162, 84,  "洪涝较高×泥石流较高(组合5)"),
    (6,  226, 129, 46,  "洪涝较高×泥石流高(组合6)"),
    (7,  212, 232, 203, "洪涝较低×泥石流较低(组合7)"),
    (8,  251, 223, 181, "洪涝较高×泥石流较低(组合8)"),
    (9,  247, 194, 132, "洪涝较高×泥石流中等(组合9)"),
    (10, 127, 194, 108, "洪涝较低×泥石流较高(组合10)"),
    (11, 229, 113, 95,  "洪涝高×泥石流较高(组合11)"),
    (12, 251, 231, 156, "洪涝中等×泥石流较低(组合12)"),
    (13, 200, 68,  53,  "洪涝高×泥石流高(组合13)"),
    (14, 85,  168, 69,  "洪涝较低×泥石流高(组合14)"),
    (15, 88,  134, 188, "洪涝低×泥石流高(组合15)"),
    (16, 127, 169, 209, "洪涝低×泥石流较高(组合16)"),
    (17, 239, 154, 143, "洪涝高×泥石流中等(组合17)"),
    (18, 246, 194, 187, "洪涝高×泥石流较低(组合18)"),
    (19, 169, 200, 228, "洪涝低×泥石流中等(组合19)"),
    (20, 253, 243, 200, "洪涝中等×泥石流低(组合20)"),
    (21, 207, 227, 242, "洪涝低×泥石流较低(组合21)"),
]

def fill_symbol(r, g, b):
    """栅格唯一值类符号：CIMPolygonSymbol + 纯色填充（无描边）"""
    return {
        "type": "CIMPolygonSymbol",
        "symbolLayers": [
            {
                "type": "CIMSolidFill",
                "enable": True,
                "color": {"type": "CIMRGBColor", "r": r, "g": g, "b": b, "alpha": 100},
            }
        ],
    }

classes = []
for v, r, g, b, label in CLASSES:
    classes.append({
        "type": "CIMUniqueValueClass",
        "editable": True,
        "label": label,
        "name": label,
        "visible": True,
        "symbol": fill_symbol(r, g, b),
        "values": [
            {"type": "CIMUniqueValue", "fieldValues": [str(v)], "isNull": False}
        ],
    })

renderer = {
    "type": "CIMUniqueValueRenderer",
    "fields": ["Value"],
    "useDefaultSymbol": False,
    "defaultSymbol": {
        "type": "CIMPolygonSymbol",
        "symbolLayers": [
            {
                "type": "CIMSolidFill",
                "enable": True,
                "color": {"type": "CIMRGBColor", "r": 255, "g": 255, "b": 255, "alpha": 0},
            }
        ],
    },
    "defaultSymbolName": "",
    "groups": [
        {"type": "CIMUniqueValueGroup", "classes": classes}
    ],
    "polygonMinAngle": 0.0,
    "polygonMaxAngle": 360.0,
}

layer = {
    "type": "CIMRasterLayer",
    "name": "Fig07_双灾种组合分布_配色",
    "uRI": "CIMPATH=layers/fig07_hazard_combine_uvr.xml",
    "visibility": True,
    "expanded": True,
    "layerType": "Operational",
    "authoringApp": "ArcGISPro",
    "spatialReference": {"latestWkid": 32649, "wkid": 32649},
    "dataConnection": {
        "type": "CIMStandardDataConnection",
        "workspaceConnectionString": "DATABASE=" + SRC_DIR,
        "workspaceFactory": "RasterWorkspace",
        "dataset": "Hazard_Combine.tif",
        "datasetType": "esriRasterLayer",
    },
    "renderer": renderer,
    "transparency": 0.0,
}

doc = {"layerDefinitions": [layer], "version": "3.0.0"}

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(doc, f, ensure_ascii=False, indent=1)
print("已生成:", OUT)
