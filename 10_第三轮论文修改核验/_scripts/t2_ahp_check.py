# -*- coding: utf-8 -*-
"""
第三轮核验·T2 AHP原始矩阵核验
原则：由《AHP判断矩阵与一致性检验_洪涝泥石流.xlsx》提取的原始判断矩阵出发，
用numpy特征根法独立重算 λmax/CI/CR 与权重，与论文已采用值对账；
不从权重反推矩阵。输出CSV+XLSX至 10_第三轮论文修改核验\。
"""
import numpy as np
import csv, os
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment

OUT = r"D:\万乡河研究_最终验收版\10_第三轮论文修改核验"
os.makedirs(OUT, exist_ok=True)

# ---- 原始判断矩阵（上三角为原始判断，源自AHP判断矩阵与一致性检验_洪涝泥石流.xlsx）----
FLOOD_CODES = ["F01距河距离", "F02河网密度", "F04HAND", "F06坡度(洪涝)", "F07土地覆盖(洪涝)", "F08降雨Rx1day"]
FLOOD_UPPER = [  # 上三角（含对角线）
    [1, 3, 3, 4, 5, 5],
    [None, 1, 1, 2, 3, 3],
    [None, None, 1, 2, 3, 3],
    [None, None, None, 1, 2, 2],
    [None, None, None, None, 1, 1],
    [None, None, None, None, None, 1],
]
DEBRIS_CODES = ["D04坡度(泥石流)", "D01距沟道距离", "D06岩性(物源)", "D05地形起伏度", "D02距道路距离", "D07土地覆盖(泥石流)", "D08降雨Rx1day"]
DEBRIS_UPPER = [
    [1, 1, 2, 2, 3, 3, 4],
    [None, 1, 1, 2, 2, 3, 4],
    [None, None, 1, 1, 2, 3, 4],
    [None, None, None, 1, 1, 2, 3],
    [None, None, None, None, 1, 1, 2],
    [None, None, None, None, None, 1, 1],
    [None, None, None, None, None, None, 1],
]

def build_upper(upper):
    n = len(upper)
    A = np.ones((n, n), dtype="float64")
    for i in range(n):
        for j in range(i + 1, n):
            A[i, j] = float(upper[i][j])
            A[j, i] = 1.0 / float(upper[i][j])
    return A

def eig_check(A, RI):
    n = A.shape[0]
    w, v = np.linalg.eig(A)
    k = int(np.argmax(w.real))
    lam = float(w[k].real)
    vec = np.abs(v[:, k].real)
    wi = vec / vec.sum()
    CI = (lam - n) / (n - 1)
    CR = CI / RI
    return lam, CI, CR, wi

# 论文已采用值（用户给定的核对基准，与全精度表一致）
KNOWN = {
    "flood": dict(lam=6.0695148051, CI=0.0139029610, CR=0.0112120653,
                  w=[0.4156583718, 0.1774533614, 0.1774533614, 0.1047084256,
                     0.0623632399, 0.0623632399]),
    "debris": dict(lam=7.1147943772, CI=0.0191323962, CR=0.0144942396,
                   w=[0.2536662391, 0.2149944282, 0.1785483496, 0.1324732357,
                      0.0965936329, 0.0705980634, 0.0531260512]),
}

results = {}
for key, codes, upper, RI in [("flood", FLOOD_CODES, FLOOD_UPPER, 1.24),
                              ("debris", DEBRIS_CODES, DEBRIS_UPPER, 1.32)]:
    A = build_upper(upper)
    lam, CI, CR, wi = eig_check(A, RI)
    kw = KNOWN[key]
    print(f"==== {key} 独立重算 ====")
    print(f"λmax 重算={lam:.10f}  论文={kw['lam']:.10f}  |差|={abs(lam-kw['lam']):.2e}")
    print(f"CI   重算={CI:.10f}  论文={kw['CI']:.10f}  |差|={abs(CI-kw['CI']):.2e}")
    print(f"CR   重算={CR:.10f}  论文={kw['CR']:.10f}  |差|={abs(CR-kw['CR']):.2e}")
    for c, a, b in zip(codes, wi, kw["w"]):
        print(f"  w {c:<18} 重算={a:.10f} 论文={b:.10f} |差|={abs(a-b):.2e}")
    results[key] = dict(A=A, codes=codes, lam=lam, CI=CI, CR=CR, wi=wi, RI=RI)

    # CSV：判断矩阵
    csvp = os.path.join(OUT, f"AHP判断矩阵_{'洪涝' if key=='flood' else '泥石流'}.csv")
    with open(csvp, "w", newline="", encoding="utf-8-sig") as f:
        wtr = csv.writer(f)
        wtr.writerow(["因子"] + codes)
        for i, c in enumerate(codes):
            wtr.writerow([c] + [f"{A[i,j]:.6g}".rstrip("0").rstrip(".") if A[i,j]!=int(A[i,j]) else int(A[i,j]) for j in range(len(codes))])

# ---- XLSX 复核表 ----
wb = openpyxl.Workbook()
hd_fill = PatternFill("solid", fgColor="1F4E79")
hd_font = Font(name="黑体", color="FFFFFF", bold=True, size=10)
body_font = Font(name="宋体", size=10)

def style_header(ws, row, ncol):
    for j in range(1, ncol + 1):
        c = ws.cell(row=row, column=j)
        c.fill = hd_fill; c.font = hd_font
        c.alignment = Alignment(horizontal="center", vertical="center")

ws = wb.active; ws.title = "复核总表"
rows = [
    ["项目", "论文已采用值", "本次独立重算值", "绝对差", "结论"],
    ["洪涝 λmax", 6.0695148051, round(results["flood"]["lam"], 10), None, None],
    ["洪涝 CI", 0.0139029610, round(results["flood"]["CI"], 10), None, None],
    ["洪涝 CR", 0.0112120653, round(results["flood"]["CR"], 10), None, None],
    ["泥石流 λmax", 7.1147943772, round(results["debris"]["lam"], 10), None, None],
    ["泥石流 CI", 0.0191323962, round(results["debris"]["CI"], 10), None, None],
    ["泥石流 CR", 0.0144942396, round(results["debris"]["CR"], 10), None, None],
]
for r in rows:
    ws.append(r)
for i in range(2, 8):
    ws.cell(row=i, column=4, value=f"=ABS(B{i}-C{i})")
    ws.cell(row=i, column=5, value=f'=IF(D{i}<1E-8,"一致","需人工复核")')
style_header(ws, 1, 5)
ws.append([])
ws.append(["说明：重算方法=numpy.linalg.eig特征根法；矩阵源自《AHP判断矩阵与一致性检验_洪涝泥石流.xlsx》上三角原始判断，未从权重反推。"])
ws.append(["RI取值：n=6→1.24，n=7→1.32（Saaty随机一致性）。"])
ws.append(["矩阵版本检查：两个工作簿（判断矩阵表与全精度表20261109）所载矩阵完全一致，为唯一版本；阶段4加权叠加输入=《AHP原始权重计算_全精度_20261109.xlsx》全精度权重。"])

ws2 = wb.create_sheet("洪涝_权重对账")
ws2.append(["排序", "因子", "全精度表权重", "本次重算权重", "绝对差", "round4与定稿一致"])
style_header(ws2, 1, 6)
for i, c in enumerate(FLOOD_CODES):
    ws2.append([i + 1, c, KNOWN["flood"]["w"][i], round(results["flood"]["wi"][i], 10),
                f"=ABS(C{i+2}-D{i+2})", '=IF(ROUND(C%d,4)=ROUND(D%d,4),"一致","不一致")' % (i + 2, i + 2)])
ws2.append(["合计", "", f"=SUM(C2:C{len(FLOOD_CODES)+1})", f"=SUM(D2:D{len(FLOOD_CODES)+1})", "", ""])

ws3 = wb.create_sheet("泥石流_权重对账")
ws3.append(["排序", "因子", "全精度表权重", "本次重算权重", "绝对差", "round4与定稿一致"])
style_header(ws3, 1, 6)
for i, c in enumerate(DEBRIS_CODES):
    ws3.append([i + 1, c, KNOWN["debris"]["w"][i], round(results["debris"]["wi"][i], 10),
                f"=ABS(C{i+2}-D{i+2})", '=IF(ROUND(C%d,4)=ROUND(D%d,4),"一致","不一致")' % (i + 2, i + 2)])
ws3.append(["合计", "", f"=SUM(C2:C{len(DEBRIS_CODES)+1})", f"=SUM(D2:D{len(DEBRIS_CODES)+1})", "", ""])

for s in (ws, ws2, ws3):
    for row in s.iter_rows(min_row=2):
        for c in row:
            if c.value is not None:
                c.font = body_font
    for col in s.columns:
        wl = max(len(str(c.value)) if c.value else 0 for c in col)
        s.column_dimensions[col[0].column_letter].width = min(max(wl * 1.9, 10), 42)

wb.save(os.path.join(OUT, "AHP权重与一致性复核表.xlsx"))
print("\n已输出: AHP判断矩阵_洪涝.csv / AHP判断矩阵_泥石流.csv / AHP权重与一致性复核表.xlsx")
