# -*- coding: utf-8 -*-
"""万乡河流域论文非GIS图件 · 统一学术样式模块（所有图件脚本共用）"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_ROOT = r"D:\万乡河研究_最终验收版\07_论文图件\02_非GIS制图"

# 学术配色（低饱和、易区分，避免过度鲜艳）
C_BLUE   = "#4C72B0"
C_ORANGE = "#DD8452"
C_GREEN  = "#55A868"
C_RED    = "#C44E52"
C_GREY   = "#8C8C8C"
COMBO_COLORS = {"13": "#C44E52", "11": "#4C72B0", "17": "#55A868"}  # 组合13/11/17固定配色

# 危险性五级统一配色（低→高：蓝/绿/黄/橙/红，低饱和，洪涝与泥石流一致）
HAZARD5 = ["#6EA6CB", "#9DCA8C", "#F2C453", "#E88B4E", "#CB4B42"]

CM = 1 / 2.54          # cm -> inch
SINGLE_COL = 8.5 * CM  # 单栏 8.5 cm
DOUBLE_COL = 17.0 * CM # 双栏 17 cm


def setup_style():
    plt.rcParams.update({
        # 英文与数字用 Times New Roman；中文字形回退宋体（matplotlib>=3.7 支持逐字回退）
        "font.family": ["Times New Roman", "SimSun"],
        "axes.unicode_minus": False,
        "font.size": 9,
        "axes.titlesize": 9.5,
        "axes.labelsize": 9,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "lines.linewidth": 1.2,
        "patch.linewidth": 0.6,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
    })


def save_all(fig, name):
    """按交付规范导出4种格式：PNG(450dpi)/TIFF(300dpi)/SVG(矢量)/PDF(矢量)"""
    spec = [("04_图件PNG", ".png", dict(dpi=450)),
            ("05_图件SVG", ".svg", {}),
            ("06_图件TIFF", ".tiff", dict(dpi=300)),
            ("07_图件PDF", ".pdf", {})]
    paths = []
    for sub, ext, kw in spec:
        d = os.path.join(OUT_ROOT, sub)
        os.makedirs(d, exist_ok=True)
        p = os.path.join(d, name + ext)
        fig.savefig(p, **kw)
        paths.append(p)
    print("已导出:", *[os.path.basename(p) for p in paths], sep="\n  ")
    return paths


def despine(ax, keep=("left", "bottom")):
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(side in keep)
