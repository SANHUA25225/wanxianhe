# -*- coding: utf-8 -*-
"""生成《非GIS图件统计数据汇总.xlsx》（全部数值与源文件一致，合计/占比用公式）"""
import os
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

ROOT = r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图"
OUT  = os.path.join(ROOT, "02_统计数据整理", "非GIS图件统计数据汇总.xlsx")

F_HEADER = Font(name="黑体", size=10.5, bold=True, color="FFFFFF")
F_TITLE  = Font(name="黑体", size=13, bold=True, color="1F4E79")
F_SEC    = Font(name="黑体", size=11, bold=True, color="1F4E79")
F_BODY   = Font(name="宋体", size=10.5)
F_NOTE   = Font(name="宋体", size=9.5, color="808080")
FILL_H   = PatternFill("solid", fgColor="1F4E79")
FILL_Z   = PatternFill("solid", fgColor="F7F9FC")
THIN     = Side(style="thin", color="D9DEE7")
BORDER   = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)
AL_C     = Alignment(horizontal="center", vertical="center", wrap_text=True)
AL_L     = Alignment(horizontal="left", vertical="center", wrap_text=True)

def put_table(ws, r, headers, rows, widths=None):
    for j, h in enumerate(headers, 1):
        c = ws.cell(row=r, column=j, value=h)
        c.font = F_HEADER; c.fill = FILL_H; c.alignment = AL_C; c.border = BORDER
    r += 1
    for i, row in enumerate(rows):
        for j, v in enumerate(row, 1):
            c = ws.cell(row=r, column=j, value=v)
            c.font = F_BODY; c.border = BORDER
            c.alignment = AL_C if j > 1 else AL_L
            if i % 2 == 1: c.fill = FILL_Z
        r += 1
    if widths:
        for j, w in enumerate(widths, 1):
            ws.column_dimensions[get_column_letter(j)].width = w
    return r

def sec(ws, r, title):
    ws.cell(row=r, column=1, value=title).font = F_SEC
    return r + 1

wb = Workbook()

# ============ 01_汇总总览 ============
ws = wb.active; ws.title = "01_汇总总览"
ws["A1"] = "万乡河流域论文非GIS图件统计数据汇总"; ws["A1"].font = F_TITLE
ws["A2"] = "生成日期：2026-11-23　所有数值均可追溯到图件数据包源文件，详见02_统计数据整理\\各图数据来源说明"
ws["A2"].font = F_NOTE
rows = [
    ["Fig02", "研究技术路线图", "无统计数字（六阶段流程）", "PPTX可编辑+PNG(2480×3508)+PDF", "完成"],
    ["Fig04", "洪涝危险性等级面积及占比统计图", "Fig03\\phase4_report.json（5源交叉验证）", "PNG/SVG/TIFF/PDF", "完成"],
    ["Fig06", "泥石流危险性等级面积及占比统计图", "Fig05\\phase4_report.json（5源交叉验证）", "PNG/SVG/TIFF/PDF", "完成"],
    ["Fig08", "双灾种组合矩阵热力图", "Hazard_Combine_attr.csv + 矩阵CSV双重对账", "PNG/SVG/TIFF/PDF", "完成"],
    ["Fig10", "典型组合地形指标对比图", "栅格逐像元提取（用户批准）+汇总CSV对账", "PNG/SVG/TIFF/PDF", "完成"],
    ["Fig12", "典型组合承灾体暴露对比图", "Combine_Exposure_Matrix_formatted.csv", "PNG/SVG/TIFF/PDF", "完成"],
    ["A1", "AHP权重对比图", "A1\\3个权重xlsx（全精度值）", "PNG/SVG/TIFF/PDF", "完成"],
    ["A3", "公共设施暴露统计图", "A3\\3个逐点CSV", "PNG/SVG/TIFF/PDF", "完成"],
]
r = put_table(ws, 4, ["编号", "图件名称", "数据来源", "输出格式", "状态"], rows, [8, 32, 40, 28, 8])

# ============ 02_五级分区面积 ============
ws2 = wb.create_sheet("02_五级分区面积统计")
ws2["A1"] = "Fig04/Fig06 危险性五级分区面积统计（1像元=0.01km²）"; ws2["A1"].font = F_TITLE
hdr = ["等级", "洪涝像元", "洪涝面积(km²)", "洪涝占比", "泥石流像元", "泥石流面积(km²)", "泥石流占比"]
r = put_table(ws2, 3, hdr, [], None) if False else 3
for j, h in enumerate(hdr, 1):
    c = ws2.cell(row=r, column=j, value=h)
    c.font = F_HEADER; c.fill = FILL_H; c.alignment = AL_C; c.border = BORDER
r += 1
first = r
flood_px = [5214, 19746, 20500, 11694, 12572]
deb_px   = [3, 8098, 15199, 22752, 23798]
for lv, fpx, dpx in zip(["低危险", "较低危险", "中等危险", "较高危险", "高危险"], flood_px, deb_px):
    ws2.cell(row=r, column=1, value=lv).font = F_BODY
    ws2.cell(row=r, column=2, value=fpx).font = F_BODY
    ws2.cell(row=r, column=3, value=f"=B{r}*0.01").number_format = "0.00"
    ws2.cell(row=r, column=4, value=f"=C{r}/697.26").number_format = "0.00%"
    ws2.cell(row=r, column=5, value=dpx).font = F_BODY
    ws2.cell(row=r, column=6, value=f"=E{r}*0.01").number_format = "0.00"
    ws2.cell(row=r, column=7, value=f"=F{r}/698.50").number_format = "0.00%"
    for j in range(1, 8):
        ws2.cell(row=r, column=j).border = BORDER
        if (r - first) % 2 == 1: ws2.cell(row=r, column=j).fill = FILL_Z
    r += 1
ws2.cell(row=r, column=1, value="合计")
ws2.cell(row=r, column=2, value=f"=SUM(B{first}:B{r-1})")
ws2.cell(row=r, column=3, value=f"=SUM(C{first}:C{r-1})").number_format = "0.00"
ws2.cell(row=r, column=4, value=f"=SUM(D{first}:D{r-1})").number_format = "0.00%"
ws2.cell(row=r, column=5, value=f"=SUM(E{first}:E{r-1})")
ws2.cell(row=r, column=6, value=f"=SUM(F{first}:F{r-1})").number_format = "0.00"
ws2.cell(row=r, column=7, value=f"=SUM(G{first}:G{r-1})").number_format = "0.00%"
for j in range(1, 8):
    ws2.cell(row=r, column=j).border = BORDER
    ws2.cell(row=r, column=j).font = Font(name="宋体", size=10.5, bold=True)
r += 2
ws2.cell(row=r, column=1, value="口径：洪涝分母=69726像元(697.26km²)；泥石流分母=69850像元(698.50km²)，差124像元=洪涝HAND未评价像元，两套分母不混用。Fig04/06文件夹内过时CSV已弃用。").font = F_NOTE
for j, w in enumerate([10, 12, 14, 12, 12, 15, 12], 1):
    ws2.column_dimensions[get_column_letter(j)].width = w

# ============ 03_组合矩阵 ============
ws3 = wb.create_sheet("03_组合矩阵21种组合")
ws3["A1"] = "Fig08 洪涝—泥石流组合矩阵（官方编码映射，合计69726像元=697.26km²）"; ws3["A1"].font = F_TITLE
hdr = ["组合编码", "洪涝等级", "泥石流等级", "像元数", "面积(km²)", "是否典型组合"]
r = put_table(ws3, 3, hdr, [
    [1, "中等", "中等", 4837, 48.37, ""],
    [2, "中等", "较高", 6144, 61.44, ""],
    [3, "中等", "高", 5712, 57.12, ""],
    [4, "较低", "中等", 3911, 39.11, ""],
    [5, "较高", "较高", 3211, 32.11, ""],
    [6, "较高", "高", 3485, 34.85, ""],
    [7, "较低", "较低", 972, 9.72, ""],
    [8, "较高", "较低", 2142, 21.42, ""],
    [9, "较高", "中等", 2856, 28.56, ""],
    [10, "较低", "较高", 7050, 70.50, ""],
    [11, "高", "较高", 4261, 42.61, "★典型"],
    [12, "中等", "较低", 3804, 38.04, ""],
    [13, "高", "高", 4060, 40.60, "★典型"],
    [14, "较低", "高", 7813, 78.13, ""],
    [15, "低", "高", 2728, 27.28, ""],
    [16, "低", "较高", 2059, 20.59, ""],
    [17, "高", "中等", 3115, 31.15, "★典型"],
    [18, "高", "较低", 1136, 11.36, ""],
    [19, "低", "中等", 424, 4.24, ""],
    [20, "中等", "低", 3, 0.03, ""],
    [21, "低", "较低", 3, 0.03, ""],
], [10, 10, 10, 10, 12, 14])
ws3.cell(row=r, column=1, value="合计"); ws3.cell(row=r, column=4, value=f"=SUM(D4:D{r-1})")
ws3.cell(row=r, column=5, value=f"=SUM(E4:E{r-1})").number_format = "0.00"
for j in range(1, 7):
    ws3.cell(row=r, column=j).font = Font(name="宋体", size=10.5, bold=True)
    ws3.cell(row=r, column=j).border = BORDER
ws3.cell(row=r + 2, column=1, value="注：未出现组合（泥石流低×洪涝低/较低/较高/高）不占用编码，矩阵中记0。").font = F_NOTE

# ============ 04_Fig10地形指标 ============
ws4 = wb.create_sheet("04_典型组合地形指标")
ws4["A1"] = "Fig10 典型组合地形指标（提取值 vs 汇总表对账）"; ws4["A1"].font = F_TITLE
r = put_table(ws4, 3, ["组合", "提取n(30m)", "高程均值-提取(m)", "高程均值-汇总(m)",
                        "坡度均值-提取(°)", "坡度均值-汇总(°)",
                        "HAND均值-提取(m)", "HAND均值-汇总(m)"],
    [["13", 45170, 514.4, 514.8, 17.5, 17.5, 32.5, 32.3],
     ["11", 47341, 266.8, 269.0, 5.3, 5.3, 10.6, 10.7],
     ["17", 34457, 226.4, 226.6, 3.9, 3.9, 8.8, 8.7]],
    [8, 12, 15, 15, 14, 14, 14, 14])
r += 1
ws4.cell(row=r, column=1, value="坡度均值完全一致；高程/HAND差异为30m边界重投影与HAND 100m版本所致，均<0.9%。外围300m环带坡度均值（仅有汇总）：组合13=8.6°、11=1.9°、17=3.1°；环带陡坡>15°占比：17.9/0.0/0.0%；组合11/17近河道陡坡占比为\"-\"（未统计，非0）。").font = F_NOTE
ws4.merge_cells(start_row=r, start_column=1, end_row=r + 1, end_column=8)

# ============ 05_Fig12暴露统计 ============
ws5 = wb.create_sheet("05_承灾体暴露统计")
ws5["A1"] = "Fig12 典型组合承灾体暴露统计（含与总体对比）"; ws5["A1"].font = F_TITLE
hdr = ["组合", "面积(km²)", "人口(人)", "建筑实际相交面积(m²)", "道路实际相交长度(km)", "建筑轮廓数(质心)",
       "人口占总体", "建筑占总体", "道路占总体"]
r = put_table(ws5, 3, hdr, [], None) if False else 3
for j, h in enumerate(hdr, 1):
    c = ws5.cell(row=r, column=j, value=h)
    c.font = F_HEADER; c.fill = FILL_H; c.alignment = AL_C; c.border = BORDER
r += 1
first = r
data = [["组合13（高×高）", 40.60, 12363.5, 24804.4, 32.445, 2],
        ["组合11（高×较高）", 42.61, 34562.0, 22629.8, 26.546, 26],
        ["组合17（高×中等）", 31.15, 30211.1, 27981.1, 7.589, 30]]
for row in data:
    for j, v in enumerate(row, 1):
        ws5.cell(row=r, column=j, value=v).font = F_BODY
    ws5.cell(row=r, column=7, value=f"=C{r}/131518.6").number_format = "0.00%"
    ws5.cell(row=r, column=8, value=f"=D{r}/88926.9").number_format = "0.00%"
    ws5.cell(row=r, column=9, value=f"=E{r}/129.908").number_format = "0.00%"
    for j in range(1, 10):
        ws5.cell(row=r, column=j).border = BORDER
        if (r - first) % 2 == 1: ws5.cell(row=r, column=j).fill = FILL_Z
    r += 1
ws5.cell(row=r, column=1, value="三组合合计")
ws5.cell(row=r, column=2, value=f"=SUM(B{first}:B{r-1})").number_format = "0.00"
ws5.cell(row=r, column=3, value=f"=SUM(C{first}:C{r-1})").number_format = "0.0"
ws5.cell(row=r, column=4, value=f"=SUM(D{first}:D{r-1})").number_format = "0.0"
ws5.cell(row=r, column=5, value=f"=SUM(E{first}:E{r-1})").number_format = "0.000"
ws5.cell(row=r, column=6, value=f"=SUM(F{first}:F{r-1})")
for j in range(1, 10):
    ws5.cell(row=r, column=j).border = BORDER
    ws5.cell(row=r, column=j).font = Font(name="宋体", size=10.5, bold=True)
r += 1
for j, v in enumerate(["双灾种组合有效区域总体", "—", 131518.6, 88926.9, 129.908, "76要素/75唯一OSM_ID"], 1):
    ws5.cell(row=r, column=j, value=v).font = F_BODY
r += 2
ws5.cell(row=r, column=1, value="口径：人口=GHS-POP 100m分区求和；建筑=76要素Intersect实际相交面积（旧88934.5为78轮廓口径，已修正弃用）；道路=Intersect相交长度。面积分母（40.60/42.61/31.15km²）可核。").font = F_NOTE
for j, w in enumerate([18, 10, 11, 18, 18, 18, 10, 10, 10], 1):
    ws5.column_dimensions[get_column_letter(j)].width = w

# ============ 06_AHP权重 ============
ws6 = wb.create_sheet("06_AHP权重")
ws6["A1"] = "A1 AHP权重与一致性检验（全精度值）"; ws6["A1"].font = F_TITLE
r = sec(ws6, 3, "洪涝评价体系（6因子）")
r = put_table(ws6, r, ["指标", "权重", "分级方案（见源xlsx）"], [
    ["距河距离", 0.4156583718, "见洪涝AHP最终权重表.xlsx"],
    ["河网密度", 0.1774533614, "同上"], ["HAND", 0.1774533614, "同上"],
    ["坡度", 0.1047084256, "同上"], ["土地覆盖", 0.0623632399, "同上"],
    ["降雨", 0.0623632399, "同上"]], [20, 16, 34])
ws6.cell(row=r, column=1, value="合计"); ws6.cell(row=r, column=2, value=f"=SUM(B5:B{r-1})").number_format = "0.0000000000"
for j in range(1, 4): ws6.cell(row=r, column=j).font = Font(name="宋体", size=10.5, bold=True)
r += 1
ws6.cell(row=r, column=1, value="λmax=6.0695148051，CI=0.0139029610，CR=0.0112120653<0.1（RI=1.24）").font = F_NOTE
r += 2
r = sec(ws6, r, "泥石流评价体系（7因子）")
r = put_table(ws6, r, ["指标", "权重", "分级方案（见源xlsx）"], [
    ["坡度", 0.2536662391, "见泥石流AHP最终权重表.xlsx"],
    ["距潜在沟道距离", 0.2149944282, "同上"], ["岩性", 0.1785483496, "同上"],
    ["地形起伏度", 0.1324732357, "同上"], ["距道路距离", 0.0965936329, "同上"],
    ["土地覆盖", 0.0705980634, "同上"], ["降雨", 0.0531260512, "同上"]], None)
row0 = r - 7
ws6.cell(row=r, column=1, value="合计"); ws6.cell(row=r, column=2, value=f"=SUM(B{row0}:B{r-1})").number_format = "0.0000000000"
for j in range(1, 4): ws6.cell(row=r, column=j).font = Font(name="宋体", size=10.5, bold=True)
r += 1
ws6.cell(row=r, column=1, value="λmax=7.1147943772，CI=0.0191323962，CR=0.0144942396<0.1（RI=1.32）").font = F_NOTE

# ============ 07_公共设施 ============
ws7 = wb.create_sheet("07_公共设施统计")
ws7["A1"] = "A3 公共设施及居民点统计"; ws7["A1"].font = F_TITLE
r = put_table(ws7, 3, ["类别", "数量", "组合13", "组合11", "组合17", "其他组合", "口径说明"], [
    ["桥梁（DLG）", 8, 1, 2, 1, 4, "8座桥梁；点落入组合区计数"],
    ["学校空间要素（OSM）", 8, 2, 4, 1, 1, "8要素=7所独立学校（全州二中2要素）"],
    ["居民点（DLG主表）", 5, 2, 1, 1, 1, "5处；逐点落入组合区计数"],
    ["居民点记录（OSM）", 26, "—", "—", "—", "—", "仅计数无清单；独立数据源，不与DLG 5处相加"],
], [20, 8, 8, 8, 8, 10, 46])
r += 1
ws7.cell(row=r, column=1, value="注：桥梁/学校/居民点前三行数量列=各组合计数之和；OSM居民点26处未做组合归属（无逐点坐标清单）。").font = F_NOTE

wb.save(OUT)
print("OK ->", OUT)
