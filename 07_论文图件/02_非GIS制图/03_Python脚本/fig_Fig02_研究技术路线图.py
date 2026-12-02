# -*- coding: utf-8 -*-
"""
Fig02 万乡河流域洪涝—泥石流双灾种危险性组合及承灾体暴露分析技术路线图
生成方式：
  1) python-pptx 生成A4竖版可编辑PPTX（六阶段带式布局，非大量小方框）
  2) 通过本机PowerPoint COM导出高清PNG（约300dpi）与PDF
输出：08_可编辑PPTX\\Fig02_研究技术路线图.pptx + 04_图件PNG + 07_图件PDF
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style_common import OUT_ROOT
from pptx import Presentation
from pptx.util import Cm, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE
from pptx.oxml.ns import qn

DARK   = RGBColor(0x1F, 0x4E, 0x79)
BAND   = RGBColor(0xF2, 0xF6, 0xFA)
GREY   = RGBColor(0x59, 0x59, 0x59)
BLACK  = RGBColor(0x26, 0x26, 0x26)
WHITE  = RGBColor(0xFF, 0xFF, 0xFF)
ARROWC = RGBColor(0x8A, 0xA5, 0xC0)

def set_font(run, size, bold=False, color=BLACK, latin="Times New Roman", ea="宋体"):
    f = run.font
    f.size = Pt(size); f.bold = bold; f.color.rgb = color; f.name = latin
    rPr = run._r.get_or_add_rPr()
    eaEl = rPr.find(qn("a:ea"))
    if eaEl is None:
        eaEl = rPr.makeelement(qn("a:ea"), {}); rPr.append(eaEl)
    eaEl.set("typeface", ea)

def add_box(slide, x, y, w, h, shape=MSO_SHAPE.ROUNDED_RECTANGLE):
    s = slide.shapes.add_shape(shape, Cm(x), Cm(y), Cm(w), Cm(h))
    s.shadow.inherit = False
    s.fill.solid(); s.fill.fore_color.rgb = BAND
    s.line.color.rgb = RGBColor(0xB8, 0xC8, 0xD8); s.line.width = Pt(0.75)
    try:  # 圆角调小
        s.adjustments[0] = 0.06
    except Exception:
        pass
    return s

def set_text(s, lines, valign=MSO_ANCHOR.MIDDLE):
    tf = s.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = valign
    tf.margin_left = Cm(0.35); tf.margin_right = Cm(0.35)
    tf.margin_top = Cm(0.12); tf.margin_bottom = Cm(0.12)
    first = True
    for spec in lines:
        p = tf.paragraphs[0] if first else tf.add_paragraph()
        first = False
        p.alignment = PP_ALIGN.CENTER if spec.get("center") else PP_ALIGN.LEFT
        p.space_after = Pt(spec.get("after", 2))
        for txt, kw in spec["runs"]:
            r = p.add_run(); r.text = txt
            set_font(r, kw.get("size", 11), kw.get("bold", False),
                     kw.get("color", BLACK), kw.get("latin", "Times New Roman"),
                     kw.get("ea", "宋体"))

def band(slide, x, y, w, h, head, body_lines):
    s = add_box(slide, x, y, w, h)
    set_text(s, [{"runs": [(head, dict(size=11.5, bold=True, color=DARK, ea="黑体"))],
                  "center": True, "after": 4}] + body_lines)
    return s

prs = Presentation()
prs.slide_width  = Cm(21.0)
prs.slide_height = Cm(29.7)
slide = prs.slides.add_slide(prs.slide_layouts[6])   # 空白版式

# ---- 标题 ----
tb = slide.shapes.add_textbox(Cm(0.8), Cm(0.7), Cm(19.4), Cm(1.4))
set_text(tb, [{"runs": [("万乡河流域洪涝—泥石流双灾种危险性组合",
                         dict(size=15, bold=True, color=DARK, ea="黑体"))],
               "center": True, "after": 2},
              {"runs": [("及承灾体暴露分析技术路线图",
                         dict(size=15, bold=True, color=DARK, ea="黑体"))],
               "center": True}])

X, W = 1.3, 18.4     # 带状区横坐标与宽度
y = 2.6

# ---- 阶段一 数据准备与预处理 ----
band(slide, X, y, W, 2.7, "阶段一　数据准备与预处理", [
    {"runs": [("DEM及地形数据、降雨数据、河流及道路数据、土地覆盖数据、岩性数据、",
               dict(size=10.5)), ("", dict(size=10.5))], "center": True, "after": 1},
    {"runs": [("人口格网、建筑物及公共设施、历史灾害资料", dict(size=10.5)),
              ("　（统一至EPSG:32649 / 100m网格）", dict(size=10.5, color=GREY))],
     "center": True}])
y += 2.7 + 0.62

def arrow(y):
    s = slide.shapes.add_shape(MSO_SHAPE.DOWN_ARROW, Cm(10.15), Cm(y), Cm(0.7), Cm(0.62))
    s.shadow.inherit = False
    s.fill.solid(); s.fill.fore_color.rgb = ARROWC; s.line.fill.background()

arrow(y); y += 0.62

# ---- 阶段二 评价指标构建 ----
band(slide, X, y, W, 3.5, "阶段二　评价指标构建", [
    {"runs": [("洪涝评价指标（6项）：", dict(size=10.5, bold=True)),
              ("距河距离、河网密度、HAND、坡度、土地覆盖、降雨", dict(size=10.5))],
     "center": True, "after": 2},
    {"runs": [("泥石流评价指标（7项）：", dict(size=10.5, bold=True)),
              ("坡度、距潜在沟道距离、岩性、地形起伏度、距道路距离、土地覆盖、降雨",
               dict(size=10.5))], "center": True, "after": 2},
    {"runs": [("各因子完成分级与赋值（统一100m网格）", dict(size=9.5, color=GREY))],
     "center": True}])
y += 3.5 + 0.62
arrow(y); y += 0.62

# ---- 阶段三 AHP ----
band(slide, X, y, W, 2.6, "阶段三　AHP权重计算与一致性检验", [
    {"runs": [("洪涝、泥石流两套评价体系分别构建判断矩阵，独立计算AHP权重",
               dict(size=10.5))], "center": True, "after": 2},
    {"runs": [("一致性检验：", dict(size=10.5, bold=True)),
              ("洪涝 CR=0.0112＜0.1，泥石流 CR=0.0145＜0.1，均通过检验",
               dict(size=10.5))], "center": True}])
y += 2.6 + 0.62
arrow(y); y += 0.62

# ---- 阶段四 单灾种危险性评价 ----
band(slide, X, y, W, 2.7, "阶段四　单灾种危险性评价", [
    {"runs": [("洪涝危险性指数 H", dict(size=10.5)),
              ("f", dict(size=10.5)), ("=Σw", dict(size=10.5)),
              ("i", dict(size=10.5)), ("R", dict(size=10.5)),
              ("i", dict(size=10.5)),
              ("；泥石流危险性指数 H", dict(size=10.5)),
              ("d", dict(size=10.5)), ("=Σw", dict(size=10.5)),
              ("j", dict(size=10.5)), ("R", dict(size=10.5)),
              ("j", dict(size=10.5))], "center": True, "after": 2},
    {"runs": [("自然断点法（Jenks）分为五级 → 输出洪涝、泥石流危险性分区结果",
               dict(size=10.5))], "center": True}])
y += 2.7 + 0.62
arrow(y); y += 0.62

# ---- 阶段五 双灾种组合分析 ----
band(slide, X, y, W, 2.8, "阶段五　双灾种组合分析", [
    {"runs": [("洪涝五级分区 × 泥石流五级分区空间组合 → 构建5×5组合矩阵",
               dict(size=10.5))], "center": True, "after": 2},
    {"runs": [("识别实际出现的21种组合；重点分析", dict(size=10.5)),
              ("组合13（高×高）、组合11（高×较高）、组合17（高×中等）",
               dict(size=10.5, bold=True, color=DARK))], "center": True}])
y += 2.8 + 0.62
arrow(y); y += 0.62

# ---- 阶段六 典型组合与承灾体暴露分析 ----
band(slide, X, y, W, 3.0, "阶段六　典型组合与承灾体暴露分析", [
    {"runs": [("典型组合地形指标比较：高程、HAND、坡度、外围300m环带坡度",
               dict(size=10.5))], "center": True, "after": 2},
    {"runs": [("承灾体暴露统计：", dict(size=10.5, bold=True)),
              ("人口暴露、建筑实际相交面积、道路实际相交长度、桥梁、学校、居民点",
               dict(size=10.5))], "center": True}])
y += 3.0

# ---- 底注 ----
tb2 = slide.shapes.add_textbox(Cm(1.3), Cm(28.6), Cm(18.4), Cm(0.8))
set_text(tb2, [{"runs": [("注：流程内容与项目实际完成进度一致；组合编号采用项目官方编码"
                          "（组合13=洪涝高×泥石流高，组合11=洪涝高×泥石流较高，组合17=洪涝高×泥石流中等）。",
                          dict(size=8.5, color=GREY))], "center": True}])

pptx_path = os.path.join(OUT_ROOT, "08_可编辑PPTX", "Fig02_研究技术路线图.pptx")
os.makedirs(os.path.dirname(pptx_path), exist_ok=True)
prs.save(pptx_path)
print("PPTX已保存:", pptx_path)

# ---- 通过PowerPoint COM导出PNG(约300dpi)与PDF ----
import win32com.client
import pythoncom
pythoncom.CoInitialize()
app = win32com.client.Dispatch("PowerPoint.Application")
pres = app.Presentations.Open(pptx_path.replace("\\\\", "\\"), WithWindow=False)
png_path = os.path.join(OUT_ROOT, "04_图件PNG", "Fig02_研究技术路线图.png")
pdf_path = os.path.join(OUT_ROOT, "07_图件PDF", "Fig02_研究技术路线图.pdf")
pres.Slides(1).Export(png_path, "PNG", 2480, 3508)   # A4@300dpi
pres.SaveAs(pdf_path, 32)                             # ppSaveAsPDF
pres.Close()
app.Quit()
print("已导出:", png_path)
print("已导出:", pdf_path)

note = """Fig02_研究技术路线图 · 数据来源说明
================================================================
图名：万乡河流域洪涝—泥石流双灾种危险性组合及承灾体暴露分析技术路线图

生成方式：
1. 可编辑源文件：08_可编辑PPTX\\Fig02_研究技术路线图.pptx
   （A4竖版21×29.7cm，python-pptx生成，全部为可编辑形状与文本）
2. 高位PNG：04_图件PNG\\Fig02_研究技术路线图.png（2480×3508px，约300dpi）
3. 矢量PDF：07_图件PDF\\Fig02_研究技术路线图.pdf
   （PNG/PDF由本机PowerPoint自PPTX导出，三者内容完全一致）

版式说明：六阶段带式布局（数据准备与预处理→评价指标构建→AHP权重计算
与一致性检验→单灾种危险性评价→双灾种组合分析→典型组合与承灾体暴露
分析），阶段间以箭头衔接，避免大量小方框。

内容依据（与项目实际完成进度一致）：
1. 阶段一~二：因子清单与任务书"评价指标构建"一致。
2. 阶段三：CR取自AHP权重表（洪涝0.0112、泥石流0.0145，均<0.1）。
3. 阶段四：Jenks自然断点五级分级（phase4_report.json）。
4. 阶段五：21种实际组合与重点组合13/11/17（Hazard_Combine_attr.csv官方编码）。
5. 阶段六：地形指标与承灾体暴露统计（已完成内容如实呈现，
   未将潜在传导通道表述为已证实灾害链）。
"""
with open(os.path.join(OUT_ROOT, "02_统计数据整理",
                       "Fig02_研究技术路线图_数据来源说明.txt"), "w", encoding="utf-8") as f:
    f.write(note)
print("数据来源说明已写入 02_统计数据整理")
