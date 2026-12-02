# -*- coding: utf-8 -*-
"""
生成《非GIS制图数据检查报告.xlsx》
数据来源：D:\万乡河研究_最终验收版\07_论文图件\图件数据包 及 06_数据验收记录
仅读取原始数据，不修改任何原始文件。
"""
import os
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

ROOT = r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图"
PKG  = r"D:\万乡河研究_最终验收版\07_论文图件\图件数据包"
OUT_DIR = os.path.join(ROOT, "01_数据检查报告")
OUT  = os.path.join(OUT_DIR, "非GIS制图数据检查报告.xlsx")

# ---------- 建立目录结构 ----------
SUBDIRS = ["01_数据检查报告","02_统计数据整理","03_Python脚本","04_图件PNG","05_图件SVG",
           "06_图件TIFF","07_图件PDF","08_可编辑PPTX","09_最终验收报告"]
for d in SUBDIRS:
    os.makedirs(os.path.join(ROOT, d), exist_ok=True)

# ---------- 样式 ----------
F_HEADER = Font(name="黑体", size=10.5, bold=True, color="FFFFFF")
F_TITLE  = Font(name="黑体", size=13, bold=True, color="1F4E79")
F_BODY   = Font(name="宋体", size=10.5)
F_NOTE   = Font(name="宋体", size=9.5, color="808080")
F_BOLD   = Font(name="宋体", size=10.5, bold=True)
FILL_H   = PatternFill("solid", fgColor="1F4E79")
FILL_Z   = PatternFill("solid", fgColor="F7F9FC")
FILL_SEC = PatternFill("solid", fgColor="DCE6F1")
THIN     = Side(style="thin", color="D9DEE7")
BORDER   = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)
AL_C     = Alignment(horizontal="center", vertical="center", wrap_text=True)
AL_L     = Alignment(horizontal="left", vertical="center", wrap_text=True)

def style_row(ws, r, ncols, zebra=False, header=False, section=False):
    for c in range(1, ncols+1):
        cell = ws.cell(row=r, column=c)
        cell.border = BORDER
        cell.alignment = AL_L if c in (1,) or ncols >= 5 else AL_C
        if header:
            cell.font = F_HEADER; cell.fill = FILL_H; cell.alignment = AL_C
        elif section:
            cell.font = Font(name="黑体", size=10.5, bold=True, color="1F4E79")
            cell.fill = FILL_SEC
        else:
            cell.font = F_BODY
            if zebra: cell.fill = FILL_Z

def put_table(ws, start_row, headers, rows, widths=None, zebra=True):
    """写入表头+数据，返回下一可用行号"""
    r = start_row
    for j, h in enumerate(headers, 1):
        ws.cell(row=r, column=j, value=h)
    style_row(ws, r, len(headers), header=True)
    r += 1
    for i, row in enumerate(rows):
        for j, v in enumerate(row, 1):
            ws.cell(row=r, column=j, value=v)
        style_row(ws, r, len(headers), zebra=(zebra and i % 2 == 1))
        r += 1
    if widths:
        for j, w in enumerate(widths, 1):
            ws.column_dimensions[get_column_letter(j)].width = w
    return r

wb = Workbook()

# ============================================================
# Sheet 1  01_检查总览
# ============================================================
ws = wb.active; ws.title = "01_检查总览"
ws["A1"] = "万乡河流域论文非GIS图件 · 数据检查总览"; ws["A1"].font = F_TITLE
ws["A2"] = "检查日期：2026-11-23　数据包：D:\\万乡河研究_最终验收版\\07_论文图件\\图件数据包　权威口径依据：06_数据验收记录_20261112.txt"
ws["A2"].font = F_NOTE
rows = [
    ["Fig02","研究技术路线图","完备（无数据依赖）","任务书六阶段流程","纯示意图，不涉及统计数字；以PPTX制作并导出PNG/PDF"],
    ["Fig04","洪涝危险性等级面积及占比统计图","完备（待确认口径）","Fig03\\phase4_report.json","权威五级值经5个独立来源交叉验证一致；Fig04文件夹内两份CSV为过时错误值，建议弃用（待用户确认）"],
    ["Fig06","泥石流危险性等级面积及占比统计图","完备（待确认口径）","Fig05\\phase4_report.json","权威五级值已验证；低危险仅3像元(0.03km²)需如实呈现；与矩阵差124像元=洪涝HAND未评价像元，属已知口径"],
    ["Fig08","洪涝—泥石流组合矩阵热力图","完备","Fig08\\Combine_Exposure_Matrix_formatted.csv + Hazard_Combine_attr.csv","21种组合齐全；组合编码采用项目官方映射(非行列推算)；4种未出现组合显示为0"],
    ["Fig10","典型组合地形指标对比图","部分完备","Fig10\\典型组合地形指标实测汇总.csv + 4个栅格","仅有均值/范围汇总，不能伪装成箱线图；箱线图需从现有栅格×组合掩膜逐像元提取（待批准）；外围300m环带仅有均值，无逐像元数据"],
    ["Fig12","典型组合承灾体暴露对比图","完备","Combine_Exposure_Matrix_formatted.csv","人口/建筑实际相交面积/道路长度三组合及总体齐全；建筑面积为76要素严格口径88926.9m²"],
    ["A1","洪涝与泥石流AHP权重对比图","完备","A1\\3个xlsx + 任务书全精度权重","两套权重、分级方案、λmax/CI/CR齐全；权重合计=1"],
    ["A3","公共设施及居民点空间要素统计图","完备","A3\\3个CSV + 2个xlsx","桥梁8座/学校8要素(=7所)/DLG居民点5处；OSM居民点26处仅有计数，须独立标注数据来源，不得与5处相加"],
]
r = put_table(ws, 4, ["编号","图件名称","数据状态","主要数据来源","核查结论"], rows, widths=[8,30,20,42,60])

# ============================================================
# Sheet 2  02_图件数据核查明细
# ============================================================
ws2 = wb.create_sheet("02_图件数据核查明细")
ws2["A1"] = "逐文件核查明细（仅列与8项非GIS图件直接相关的文件）"; ws2["A1"].font = F_TITLE
detail = [
    ["Fig03/04","Fig03_洪涝危险性空间分布\\phase4_report.json","valid_px=69726；cls_px{1:5214,2:19746,3:20500,4:11694,5:12572}；Jenks断点6个","洪涝有效评价面积697.26km²，像元0.01km²","完整","Fig04权威数据源，与暴露性统计xlsx、验收记录VAT、矩阵、brief合并值一致"],
    ["Fig04","Fig04_洪涝等级面积统计\\洪涝与泥石流五级分区面积统计.csv","洪涝五级像元24960/20500/11694/6429/6143","—","内容与权威值冲突","过时错误值（洪涝1/2级错误、4/5级错误），与5个权威来源冲突，建议弃用，待用户确认"],
    ["Fig04","Fig04_洪涝等级面积统计\\分区质量核验.csv","过时核验记录","—","内容过时","与上述CSV同源的过时文件，一并弃用"],
    ["Fig05/06","Fig05_泥石流危险性空间分布\\phase4_report.json","valid_px=69850；cls_px{1:3,2:8098,3:15199,4:22752,5:23798}","泥石流有效评价面积698.50km²","完整","Fig06权威数据源；低危险3像元=0.03km²，制图时不得夸大"],
    ["Fig06","Fig06_泥石流等级面积统计\\洪涝与泥石流五级分区面积统计.csv","泥石流五级像元8101/15199/22752/16301/7497","—","内容与权威值冲突","过时错误值，仅3级/较高与权威接近但1/2/5级错误，建议弃用"],
    ["Fig08","Fig08_组合矩阵热力图\\Combine_Exposure_Matrix_formatted.csv","组合编码、洪涝等级、泥石流等级、像元数、面积km²、人口、建筑面积、建筑轮廓数、道路km、桥梁、学校、居民点","基础分区=Hazard_Combine 21组合69726像元；洪涝124个HAND未评价像元为NoData不参与","完整","矩阵按洪涝分级汇总=phase4洪涝五级完全一致；泥石流分级汇总与phase4差41/56/27像元=洪涝NoData而泥石流已评价像元，对账成立"],
    ["Fig07/08","Hazard_Combine_attr.csv","组合编码VALUE与Flood_Haza/Debris_Haz等级映射","官方编码映射","完整","组合编号以此为准，不得按矩阵行列自行推算"],
    ["Fig10","Fig10_典型组合地形指标对比\\典型组合地形指标实测汇总.csv","组合13/11/17的高程均值、坡度均值与范围、HAND均值与范围、外围300m环带坡度均值、环带陡坡占比、近河道陡坡占比","坡度/HAND基于30m DEM与30m HAND栅格在组合分区掩膜内统计","汇总级完整，逐像元缺失","仅均值/范围；箱线图需逐像元分布（栅格已备：Hazard_Combine.tif/slope.tif/HAND.tif/working_dem_utm49n.tif）；环带11/17陡坡占比为\u201c-\u201d（未统计）而非0"],
    ["Fig12","Fig12_典型组合暴露对比\\数据来源与统计口径说明.txt","人口=GHS-POP 100m分区求和；建筑=Intersect实际相交面积；道路=Intersect相交长度；建筑轮廓数=质心归属","见文件正文","完整","建筑面积88926.9为严格76要素口径；旧88934.5含2个被剔除轮廓份额，勿混用"],
    ["A1","A1_AHP权重对比\\洪涝AHP最终权重表.xlsx","因子名称、分级方案、权重（4位小数）、CR","洪涝6因子，权重合计=1；λmax=6.0695,CI=0.0139,CR=0.0112","完整","制图用任务书全精度权重；分级方案可入图注"],
    ["A1","A1_AHP权重对比\\泥石流AHP最终权重表.xlsx","因子名称、分级方案、权重（4位小数）、CR","泥石流7因子，权重合计=1；λmax=7.1148,CI=0.0191,CR=0.0145","完整","同上"],
    ["A1","A1_AHP权重对比\\AHP最终权重表_阶段4输入_20261108.xlsx","阶段4加权叠加输入版权重","两套体系独立","完整","与上述两表一致"],
    ["A3","A3_公共设施暴露统计\\Bridge_Combine_SJ_formatted.csv","桥梁逐点组合归属，共8座(DLG口径)","点落入组合区计数，Join_Count均=1","完整","A3制图直接可用"],
    ["A3","A3_公共设施暴露统计\\School_Combine_SJ_formatted.csv","学校逐点组合归属，8个OSM空间要素（全州二中含主校区与高中部2要素）","空间要素口径","完整","论文表述用\u201c学校空间要素数量\u201d，不得写成8所独立学校"],
    ["A3","A3_公共设施暴露统计\\Settlement_Combine_SJ_formatted.csv","DLG主表居民点逐点组合归属，共5处","点落入组合区计数","完整","OSM另有26处居民点记录仅有计数无清单，如展示须独立标源，不得与5处相加"],
    ["A3","A3_公共设施暴露统计\\洪涝承灾体暴露性统计.xlsx / 泥石流承灾体暴露性统计.xlsx","含\u201cJenks断点与分区像元\u201dsheet，与phase4一致；暴露性合计为旧78轮廓口径88934.5","—","分级像元完整；暴露合计为旧口径","仅采用其Jenks断点sheet作交叉验证；暴露面积一律用矩阵88926.9"],
]
r = put_table(ws2, 3, ["相关图件","数据文件","关键字段/内容","统计口径","完整性","核查结论"], detail, widths=[10,44,48,34,14,48])
ws2.freeze_panes = "A4"

# ============================================================
# Sheet 3  03_权威数据摘录
# ============================================================
ws3 = wb.create_sheet("03_权威数据摘录")
ws3["A1"] = "权威数据摘录（制图唯一依据；占比/合计均为公式实时计算）"; ws3["A1"].font = F_TITLE
LEVELS = ["低危险","较低危险","中等危险","较高危险","高危险"]

def block(ws, r, title):
    ws.cell(row=r, column=1, value=title).font = Font(name="黑体", size=11, bold=True, color="1F4E79")
    return r + 1

# --- A. Fig04 洪涝五级 ---
r = block(ws3, 3, "A. Fig04 洪涝危险性五级统计（来源：Fig03\\phase4_report.json；分母=洪涝有效评价面积697.26km²=69726像元）")
hdr = ["等级","像元数","面积(km²)","占比(%)"]
for j,h in enumerate(hdr,1): ws3.cell(row=r,column=j,value=h)
style_row(ws3, r, 4, header=True); r += 1
first = r
flood_px = [5214,19746,20500,11694,12572]
for lv,px in zip(LEVELS,flood_px):
    ws3.cell(row=r,column=1,value=lv); ws3.cell(row=r,column=2,value=px)
    ws3.cell(row=r,column=3,value=f"=B{r}*0.01").number_format="0.00"
    ws3.cell(row=r,column=4,value=f"=C{r}/697.26").number_format="0.00%"
    style_row(ws3, r, 4); r += 1
ws3.cell(row=r,column=1,value="合计"); ws3.cell(row=r,column=2,value=f"=SUM(B{first}:B{r-1})")
ws3.cell(row=r,column=3,value=f"=SUM(C{first}:C{r-1})").number_format="0.00"
ws3.cell(row=r,column=4,value=f"=SUM(D{first}:D{r-1})").number_format="0.00%"
style_row(ws3, r, 4); r += 1
ws3.cell(row=r,column=1,value="校验：较高+高 ="); ws3.cell(row=r,column=3,value=f"=C{first+3}+C{first+4}").number_format="0.00"
ws3.cell(row=r,column=4,value=f"=(C{first+3}+C{first+4})/697.26").number_format="0.00%"
style_row(ws3, r, 4); r += 1
ws3.cell(row=r,column=1,value="任务书口径：较高+高=242.66km²(34.80%)；较低+中=402.46km²(57.72%)").font = F_NOTE
r += 3

# --- B. Fig06 泥石流五级 ---
r = block(ws3, r, "B. Fig06 泥石流危险性五级统计（来源：Fig05\\phase4_report.json；分母=泥石流有效评价面积698.50km²=69850像元）")
for j,h in enumerate(hdr,1): ws3.cell(row=r,column=j,value=h)
style_row(ws3, r, 4, header=True); r += 1
first = r
deb_px = [3,8098,15199,22752,23798]
for lv,px in zip(LEVELS,deb_px):
    ws3.cell(row=r,column=1,value=lv); ws3.cell(row=r,column=2,value=px)
    ws3.cell(row=r,column=3,value=f"=B{r}*0.01").number_format="0.00"
    ws3.cell(row=r,column=4,value=f"=C{r}/698.50").number_format="0.00%"
    style_row(ws3, r, 4); r += 1
ws3.cell(row=r,column=1,value="合计"); ws3.cell(row=r,column=2,value=f"=SUM(B{first}:B{r-1})")
ws3.cell(row=r,column=3,value=f"=SUM(C{first}:C{r-1})").number_format="0.00"
ws3.cell(row=r,column=4,value=f"=SUM(D{first}:D{r-1})").number_format="0.00%"
style_row(ws3, r, 4); r += 1
ws3.cell(row=r,column=1,value="注：泥石流分级像元合计69850=洪涝有效69726+124个(洪涝HAND未评价而泥石流已评价像元)；较高+高=465.50km²(66.64%)").font = F_NOTE
r += 3

# --- C. Fig08 5×5矩阵 ---
r = block(ws3, r, "C. Fig08 洪涝(纵轴)×泥石流(横轴)组合矩阵——像元数（来源：Combine_Exposure_Matrix_formatted.csv，按官方编码映射排列）")
mhdr = ["洪涝\\泥石流","低危险","较低危险","中等危险","较高危险","高危险","行合计"]
for j,h in enumerate(mhdr,1): ws3.cell(row=r,column=j,value=h)
style_row(ws3, r, 7, header=True); r += 1
# 矩阵: (洪涝行, 泥石流列) -> 编码:像元
M = [
    ["低危险","—","21:3","19:424","16:2059","15:2728"],
    ["较低危险","—","7:972","4:3911","10:7050","14:7813"],
    ["中等危险","20:3","12:3804","1:4837","2:6144","3:5712"],
    ["较高危险","—","8:2142","9:2856","5:3211","6:3485"],
    ["高危险","—","18:1136","17:3115","11:4261","13:4060"],
]
mfirst = r
for row in M:
    ws3.cell(row=r,column=1,value=row[0])
    vals=[]
    for cell in row[1:]:
        if cell=="—":
            ws3.cell(row=r,column=len(vals)+2,value=0)
        else:
            code,px = cell.split(":")
            ws3.cell(row=r,column=len(vals)+2,value=int(px))
        vals.append(1)
    ws3.cell(row=r,column=7,value=f"=SUM(B{r}:F{r})")
    style_row(ws3, r, 7); r += 1
ws3.cell(row=r,column=1,value="列合计")
for c in range(2,7):
    col = get_column_letter(c)
    ws3.cell(row=r,column=c,value=f"=SUM({col}{mfirst}:{col}{r-1})")
ws3.cell(row=r,column=7,value=f"=SUM(B{r}:F{r})")
style_row(ws3, r, 7); r += 1
ws3.cell(row=r,column=1,value="注：单元格数值=像元数(1像元=0.01km²)；\u201c—\u201d表示该组合实际未出现，计0；泥石流低危险仅3像元且全部落于洪涝中等。组合编号以Hazard_Combine_attr.csv官方映射为准：1(中,中) 2(中,较高) 3(中,高) 4(较低,中) 5(较高,较高) 6(较高,高) 7(较低,较低) 8(较高,较低) 9(较高,中) 10(较低,较高) 11(高,较高) 12(中,较低) 13(高,高) 14(较低,高) 15(低,高) 16(低,较高) 17(高,中) 18(高,较低) 19(低,中) 20(中,低) 21(低,较低)。").font = F_NOTE
ws3.cell(row=r,column=1).alignment = AL_L
ws3.merge_cells(start_row=r, start_column=1, end_row=r+2, end_column=7)
r += 4

# --- D. Fig12 暴露对比 ---
r = block(ws3, r, "D. Fig12 典型组合承灾体暴露统计（来源：Combine_Exposure_Matrix_formatted.csv）")
dhdr = ["组合","面积(km²)","人口(人)","建筑实际相交面积(m²)","建筑轮廓数(质心)","道路实际相交长度(km)"]
for j,h in enumerate(dhdr,1): ws3.cell(row=r,column=j,value=h)
style_row(ws3, r, 6, header=True); r += 1
dfirst = r
for name,a,p,b,n,rd in [("组合13(高×高)",40.60,12363.5,24804.4,2,32.445),
                        ("组合11(高×较高)",42.61,34562.0,22629.8,26,26.546),
                        ("组合17(高×中)",31.15,30211.1,27981.1,30,7.589)]:
    for j,v in enumerate([name,a,p,b,n,rd],1):
        ws3.cell(row=r,column=j,value=v)
    style_row(ws3, r, 6); r += 1
ws3.cell(row=r,column=1,value="三组合合计")
for c,col in [(2,"B"),(3,"C"),(4,"D"),(5,"E"),(6,"F")]:
    cell = ws3.cell(row=r,column=c,value=f"=SUM({col}{dfirst}:{col}{r-1})")
    if c in (2,4): cell.number_format="0.0"
    if c==6: cell.number_format="0.000"
style_row(ws3, r, 6); r += 1
for j,v in enumerate(["双灾种组合有效区域总体","—",131518.6,88926.9,"76(要素)/75(OSM_ID)",129.908],1):
    ws3.cell(row=r,column=j,value=v)
style_row(ws3, r, 6); r += 1
ws3.cell(row=r,column=1,value="注：人口=GHS-POP 100m分区求和；建筑=76要素与组合区Intersect实际面积；建筑轮廓数=质心唯一归属(与面积为两个口径)；道路=Intersect相交拆分长度。").font = F_NOTE
r += 2

# --- E. A1 AHP权重 ---
r = block(ws3, r, "E. A1 AHP权重与一致性检验（来源：A1\\3个xlsx；数值为任务书全精度值）")
ahdr = ["灾种","指标","权重"]
ws3.cell(row=r,column=1,value="洪涝（6因子）").font = F_BOLD; r += 1
for j,h in enumerate(ahdr,1): ws3.cell(row=r,column=j,value=h)
style_row(ws3, r, 3, header=True); r += 1
f1 = r
for k,w in [("距河距离",0.4156583718),("河网密度",0.1774533614),("HAND",0.1774533614),
            ("坡度",0.1047084256),("土地覆盖",0.0623632399),("降雨",0.0623632399)]:
    ws3.cell(row=r,column=1,value="洪涝"); ws3.cell(row=r,column=2,value=k)
    c=ws3.cell(row=r,column=3,value=w); c.number_format="0.0000000000"
    style_row(ws3, r, 3); r += 1
ws3.cell(row=r,column=2,value="合计"); ws3.cell(row=r,column=3,value=f"=SUM(C{f1}:C{r-1})").number_format="0.0000000000"
style_row(ws3, r, 3); r += 1
ws3.cell(row=r,column=2,value="一致性：λmax=6.0695148051，CI=0.0139029610，CR=0.0112120653<0.1（RI=1.24）").font = F_NOTE; r += 2
ws3.cell(row=r,column=1,value="泥石流（7因子）").font = F_BOLD; r += 1
for j,h in enumerate(ahdr,1): ws3.cell(row=r,column=j,value=h)
style_row(ws3, r, 3, header=True); r += 1
f2 = r
for k,w in [("坡度",0.2536662391),("距潜在沟道距离",0.2149944282),("岩性",0.1785483496),
            ("地形起伏度",0.1324732357),("距道路距离",0.0965936329),("土地覆盖",0.0705980634),("降雨",0.0531260512)]:
    ws3.cell(row=r,column=1,value="泥石流"); ws3.cell(row=r,column=2,value=k)
    c=ws3.cell(row=r,column=3,value=w); c.number_format="0.0000000000"
    style_row(ws3, r, 3); r += 1
ws3.cell(row=r,column=2,value="合计"); ws3.cell(row=r,column=3,value=f"=SUM(C{f2}:C{r-1})").number_format="0.0000000000"
style_row(ws3, r, 3); r += 1
ws3.cell(row=r,column=2,value="一致性：λmax=7.1147943772，CI=0.0191323962，CR=0.0144942396<0.1（RI=1.32）").font = F_NOTE; r += 2

# --- F. A3 公共设施 ---
r = block(ws3, r, "F. A3 公共设施及居民点统计（来源：A3\\3个CSV + 2个xlsx）")
r = put_table(ws3, r, ["类别","数量","统计口径","数据来源与表述要求"],
    [["桥梁","8座","DLG空间要素，逐点落入组合区计数","Bridge_Combine_SJ_formatted.csv；可表述为8座桥梁"],
     ["学校","8个空间要素（=7所独立学校）","OSM空间要素口径；全州二中含主校区与高中部2要素","School_Combine_SJ_formatted.csv；论文表述用\u201c学校空间要素数量\u201d"],
     ["居民点(DLG主表)","5处","DLG空间要素，逐点落入组合区计数","Settlement_Combine_SJ_formatted.csv"],
     ["居民点(OSM)","26处记录（仅计数，无逐点清单）","独立数据源，未纳入DLG主表统计","如展示必须独立标注来源；严禁与DLG 5处相加为31处"]],
    widths=[18,26,44,50])

# --- G. Fig10 可用汇总 ---
r = block(ws3, r+1, "G. Fig10 现有汇总级数据（来源：Fig10\\典型组合地形指标实测汇总.csv；仅有均值/范围，无逐像元分布）")
r = put_table(ws3, r, ["组合","高程均值(m)","坡度均值(°)","坡度范围(°)","HAND均值(m)","HAND范围(m)","外围300m环带坡度均值(°)","环带陡坡>15°占比(%)","近河道陡坡占比(%)"],
    [["13 双高",514.8,17.5,"0–59.2",32.3,"0–457.7",8.6,17.9,34.2],
     ["11 高×较高",269.0,5.3,"0–45.7",10.7,"0–614.7",1.9,0.0,"-（未统计）"],
     ["17 高×中",226.6,3.9,"0–28.4",8.7,"0–467.6",3.1,0.0,"-（未统计）"]],
    widths=[14,12,12,12,12,12,20,18,16])
ws3.cell(row=r,column=1,value="注：\u201c-\u201d为未统计，不得当作0。箱线图需逐像元分布：需从Hazard_Combine.tif×(slope.tif/HAND.tif/working_dem_utm49n.tif)提取；外围300m环带无逐像元数据，环带箱线图不可行，只能用均值柱状或图注说明。").font = F_NOTE
ws3.merge_cells(start_row=r, start_column=1, end_row=r+1, end_column=9)
ws3.column_dimensions["A"].width = 18
for col in "BCDEFG": ws3.column_dimensions[col].width = 16

# ============================================================
# Sheet 4  04_冲突与口径差异记录
# ============================================================
ws4 = wb.create_sheet("04_冲突与口径差异记录")
ws4["A1"] = "数据冲突与口径差异记录（处理前须逐项确认，不自行取舍）"; ws4["A1"].font = F_TITLE
conf = [
    [1,"洪涝五级面积冲突","Fig04\\洪涝与泥石流五级分区面积统计.csv、分区质量核验.csv vs Fig03\\phase4_report.json等5个权威来源","CSV值(24960/20500/11694/6429/6143)与权威值(5214/19746/20500/11694/12572)不一致","建议弃用两份过时CSV，采用phase4_report.json","待用户确认"],
    [2,"泥石流五级面积冲突","Fig06\\洪涝与泥石流五级分区面积统计.csv vs Fig05\\phase4_report.json等5个权威来源","CSV值(8101/15199/22752/16301/7497)与权威值(3/8098/15199/22752/23798)不一致","建议弃用，采用phase4_report.json","待用户确认"],
    [3,"建筑面积口径差异","矩阵CSV 88926.9m²(严格76要素) vs 暴露性统计xlsx合计88934.5m²(旧78轮廓口径)","差7.6m²为2个被剔除轮廓的份额，验收记录第6节已记载修正","一律采用88926.9；旧值不进入任何图件","已定口径"],
    [4,"泥石流分级像元与矩阵差124","phase4泥石流五级合计69850 vs 矩阵(洪涝有效区)69726","差值124=洪涝HAND未评价而泥石流已评价像元(较低41/中等56/较高27)","非错误；Fig06/Fig08图注说明分母差异","已核验"],
    [5,"学校数量表述","School_Combine_SJ_formatted.csv 8要素 vs 独立学校7所","全州二中含主校区与高中部2要素","表述为\u201c8个学校空间要素(7所)\u201d","已定口径"],
    [6,"居民点两套来源","DLG主表5处 vs OSM 26处记录","来源不同、口径不同，OSM仅有计数无清单","不相加；OSM如展示须独立标源","已定口径"],
    [7,"Fig10环带陡坡占比\u201c-\u201d","典型组合地形指标实测汇总.csv 组合11/17近河道陡坡占比","\"-\"=未统计，与0含义不同","不得将\"-\"绘为0；图注说明","已定口径"],
    [8,"Fig10箱线图数据缺失","仅有均值/范围汇总CSV","箱线图需要逐像元分布，汇总数据不能伪装成箱线图","方案：从现有栅格(Hazard_Combine.tif×slope/HAND/DEM)按组合掩膜逐像元提取（属数据提取非新GIS分析，待批准）；300m环带仅均值，改用均值柱状小面板或图注说明","待用户批准"],
]
r = put_table(ws4, 3, ["序号","事项","涉及文件","差异/冲突描述","处理建议","状态"], conf, widths=[6,18,40,44,44,12])
for i in range(4, 4+len(conf)):
    ws4.row_dimensions[i].height = 46
ws4.freeze_panes = "A4"

# ============================================================
# Sheet 5  05_数据包文件清单（动态扫描）
# ============================================================
ws5 = wb.create_sheet("05_数据包文件清单")
ws5["A1"] = "图件数据包完整文件清单（脚本自动扫描，只读）"; ws5["A1"].font = F_TITLE
files = []
for dirpath, dirnames, filenames in os.walk(PKG):
    rel = os.path.relpath(dirpath, PKG)
    if rel == ".": rel = "(根目录)"
    for fn in sorted(filenames):
        sz = os.path.getsize(os.path.join(dirpath, fn))
        files.append([rel, fn, round(sz/1024, 1)])
r = put_table(ws5, 3, ["所在文件夹","文件名","大小(KB)"], files, widths=[36,52,12])
ws5.freeze_panes = "A4"

wb.save(OUT)
print("OK ->", OUT, "| 文件清单行数:", len(files))
