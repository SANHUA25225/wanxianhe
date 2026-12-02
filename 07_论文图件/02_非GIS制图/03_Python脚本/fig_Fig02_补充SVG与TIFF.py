# -*- coding: utf-8 -*-
"""
Fig02 补充输出：SVG（matplotlib矢量绘制，与PPTX同版式）与 TIFF（300dpi，由PNG转换）
说明：本机PowerPoint版本不支持SVG导出，故SVG由脚本按同一版式绘制；
      内容与 08_可编辑PPTX\\Fig02_研究技术路线图.pptx 一致。
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style_common import OUT_ROOT
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from PIL import Image

plt.rcParams.update({
    "font.family": ["Times New Roman", "SimHei"],
    "axes.unicode_minus": False,
    "svg.fonttype": "none",   # SVG中保留文本，可编辑
})

DARK, BAND, EDGE, GREY, ARROWC = "#1F4E79", "#F2F6FA", "#B8C8D8", "#595959", "#8AA5C0"

fig = plt.figure(figsize=(21 / 2.54, 29.7 / 2.54))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 21); ax.set_ylim(0, 29.7)
ax.axis("off")

def band(y_top, h, head, lines):
    """y_top为距页面顶部的cm值，转为matplotlib底部坐标绘制"""
    y0 = 29.7 - y_top - h
    ax.add_patch(FancyBboxPatch((1.3, y0), 18.4, h,
                 boxstyle="round,pad=0,rounding_size=0.18",
                 facecolor=BAND, edgecolor=EDGE, linewidth=0.8))
    cx = 10.5
    ax.text(cx, y0 + h - 0.5, head, ha="center", va="center",
            fontsize=11.5, fontweight="bold", color=DARK, family="SimHei")
    for i, (txt, kw) in enumerate(lines):
        ax.text(cx, y0 + h - 1.15 - i * 0.55, txt, ha="center", va="center",
                fontsize=kw.get("size", 10.5), color=kw.get("color", "#262626"))

def arrow(y_top):
    y0 = 29.7 - y_top - 0.62
    ax.add_patch(FancyArrowPatch((10.5, y0 + 0.62), (10.5, y0),
                 arrowstyle="-|>", mutation_scale=13,
                 color=ARROWC, linewidth=1.6))

ax.text(10.5, 29.7 - 1.25, "万乡河流域洪涝—泥石流双灾种危险性组合",
        ha="center", va="center", fontsize=15, fontweight="bold", color=DARK, family="SimHei")
ax.text(10.5, 29.7 - 2.05, "及承灾体暴露分析技术路线图",
        ha="center", va="center", fontsize=15, fontweight="bold", color=DARK, family="SimHei")

y = 2.6
band(y, 2.7, "阶段一　数据准备与预处理", [
    ("DEM及地形数据、降雨数据、河流及道路数据、土地覆盖数据、岩性数据、", {}),
    ("人口格网、建筑物及公共设施、历史灾害资料　（统一至EPSG:32649 / 100m网格）", {"size": 9.8})])
y += 2.7 + 0.62; arrow(y); y += 0.62
band(y, 3.5, "阶段二　评价指标构建", [
    ("洪涝评价指标（6项）：距河距离、河网密度、HAND、坡度、土地覆盖、降雨", {}),
    ("泥石流评价指标（7项）：坡度、距潜在沟道距离、岩性、地形起伏度、距道路距离、土地覆盖、降雨", {}),
    ("各因子完成分级与赋值（统一100m网格）", {"size": 9.5, "color": GREY})])
y += 3.5 + 0.62; arrow(y); y += 0.62
band(y, 2.6, "阶段三　AHP权重计算与一致性检验", [
    ("洪涝、泥石流两套评价体系分别构建判断矩阵，独立计算AHP权重", {}),
    ("一致性检验：洪涝 CR=0.0112＜0.1，泥石流 CR=0.0145＜0.1，均通过检验", {})])
y += 2.6 + 0.62; arrow(y); y += 0.62
band(y, 2.7, "阶段四　单灾种危险性评价", [
    ("洪涝危险性指数 Hf=Σwi·Ri；泥石流危险性指数 Hd=Σwj·Rj", {}),
    ("自然断点法（Jenks）分为五级 → 输出洪涝、泥石流危险性分区结果", {})])
y += 2.7 + 0.62; arrow(y); y += 0.62
band(y, 2.8, "阶段五　双灾种组合分析", [
    ("洪涝五级分区 × 泥石流五级分区空间组合 → 构建5×5组合矩阵", {}),
    ("识别实际出现的21种组合；重点分析组合13（高×高）、组合11（高×较高）、组合17（高×中等）",
     {"color": DARK})])
y += 2.8 + 0.62; arrow(y); y += 0.62
band(y, 3.0, "阶段六　典型组合与承灾体暴露分析", [
    ("典型组合地形指标比较：高程、HAND、坡度、外围300m环带坡度", {}),
    ("承灾体暴露统计：人口暴露、建筑实际相交面积、道路实际相交长度、桥梁、学校、居民点", {})])

ax.text(10.5, 1.0, "注：流程内容与项目实际完成进度一致；组合编号采用项目官方编码\n"
                   "（组合13=洪涝高×泥石流高，组合11=洪涝高×泥石流较高，组合17=洪涝高×泥石流中等）。",
        ha="center", va="center", fontsize=8.5, color=GREY)

svg_path = os.path.join(OUT_ROOT, "05_图件SVG", "Fig02_研究技术路线图.svg")
fig.savefig(svg_path)
print("已导出:", svg_path)

# ---- TIFF（300dpi，由2480×3508高清PNG转换） ----
src = os.path.join(OUT_ROOT, "04_图件PNG", "Fig02_研究技术路线图.png")
dst = os.path.join(OUT_ROOT, "06_图件TIFF", "Fig02_研究技术路线图.tiff")
Image.open(src).convert("RGB").save(dst, dpi=(300, 300), compression="tiff_lzw")
print("已导出:", dst)
