# -*- coding: utf-8 -*-
"""Fig7_e  证据分层整合模型示意图（框—箭头图，非数据图）。

P13 结论号（措辞上限取自 P13_interpretation_candidate_list.tsv 的 causal_ceiling）：
  Q01 混样池层组成关联（T 相对占比↑）；Q03 小鼠文库层描述性干预关联（S03 收缩）；
  Q04 配体-受体-靶基因共变候选（髓系为主，CD8/CXCL12–CXCR4 为次级候选）；
  Q05/Q06 人源观察性定位与空间共现；Q07 探索性疗效关联；Q08/Q15 CAF 程序无统一 ICI/预后方向；
  Q10 ENPP1 水解胞外 cGAMP 未测量；Q11 人源 ENPP1 抑制增敏 ICI 未测量；Q13 DC/髓系次级来源；
  Q16 跨队列 meta 不可估计（k<2）。
证据编码（边与节点边框一致）：
  实线深色 = 湿实验已证：体外 Enpp1-In 使 CAF p-IκBα 升高（shSting 可逆；p-p65 vs Ctrl 不显著）、CXCL12/Mdk 分泌升高
            （ELISA，shSting 可逆）、条件培养基降低 OSCC 活力（体外节点，不连到体内结局）；
            体内 MOC2 抑瘤与 CD8⁺/CD4⁺ 占 CD3⁺CD45⁺ 比例升高（"T/CD8 fraction ↑"，门内占比，非绝对浸润量）。
            （2026-11-25 按实验原始定量表复算修订。
             同日按 Codex 组图复核 #7 删去 CXCL12/Mdk → 体内肿瘤控制实线，新增体外活力节点。）
  虚线      = 本研究计算候选/关联（S03 收缩、髓系通讯网络、CXCL12–CXCR4 候选、人源保守、ICI 关联）。
  灰色点线  = 未检验（ENPP1 水解胞外 cGAMP → STING；人源 ENPP1i 增敏 ICI）。
数据：无数值输入；节点与边的证据等级依据 P13 结论表与湿实验面板索引（作图数据与代码/experimental_panels/面板索引.tsv）。
雕琢（2026-10-28）：按组图整行宽度放宽为 177 × 95 mm（画布 175 × 93 mm 坐标）；节点、边、线型编码与 Q 标签不变，
      只放宽间距、略放大节点框；边端点改为由节点几何自动取锚点，保证箭头贴边。
"""
import os, sys
import numpy as np

sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle
from matplotlib.colors import to_rgb

OUT = SOP + "/01_主图单图/Fig7"
NAME = "Fig7_e_evidence_tiered_model"

# 2026-11-24 8 pt 重排：画布 175 × 93 → 175 × 85 mm（组图一页高度所限）；全部文字 8 pt；
#   节点框按 8 pt 文字加宽（S03 34→36、STING 28→30、MYE 36→39 mm），纵向间距压缩；节点、边、线型编码不变。
FW, FH = 175, 85
fig = plt.figure(figsize=(FW * MM, FH * MM))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, FW); ax.set_ylim(0, FH); ax.set_aspect("equal"); ax.axis("off")

WET = DARK                     # 湿实验已证
COMP = "#2B6A8F"               # 计算候选/关联
NT = "#A0A0A0"                 # 未检验
STY = {"wet": dict(color=WET, ls="-", lw=1.1),
       "comp": dict(color=COMP, ls=(0, (3.2, 1.8)), lw=1.0),
       "nt": dict(color=NT, ls=(0, (0.9, 1.4)), lw=1.1)}
SUB = "#4D4D4D"
G = {}                         # 节点几何：name -> (cx, cy, w, h)

def tint(c, a):
    c = np.array(to_rgb(c)); return tuple(c * a + (1 - a))

def A(name, side, f=0.0):
    """节点锚点：side ∈ l/r/t/b；f 为沿该边的偏移（mm，向右/向上为正）。"""
    cx, cy, w, h = G[name]
    return {"l": (cx - w / 2, cy + f), "r": (cx + w / 2, cy + f),
            "t": (cx + f, cy + h / 2), "b": (cx + f, cy - h / 2)}[side]

def mid(p, q, t=0.5):
    return (p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t)

def node(name, cx, cy, w, h, text, ev, fill="white", sub=None, bold=False, zorder=3):
    G[name] = (cx, cy, w, h)
    st = STY[ev]
    p = FancyBboxPatch((cx - w / 2, cy - h / 2), w, h, boxstyle="round,pad=0,rounding_size=1.6",
                       facecolor=fill, edgecolor=st["color"], lw=0.9 if ev != "nt" else 1.0,
                       ls=st["ls"], zorder=zorder)
    ax.add_patch(p)
    if sub:
        ax.text(cx, cy + 1.25, text, ha="center", va="center", fontsize=8, color=DARK,
                linespacing=1.05, zorder=zorder + 1, fontweight="bold" if bold else "normal")
        ax.text(cx, cy - h / 2 + 1.75, sub, ha="center", va="center", fontsize=8, color=SUB,
                zorder=zorder + 1)
    else:
        ax.text(cx, cy, text, ha="center", va="center", fontsize=8, color=DARK if ev != "nt" else "#6E6E6E",
                linespacing=1.05, zorder=zorder + 1, fontweight="bold" if bold else "normal")

def edge(pts, ev, head="arrow", zorder=2):
    st = STY[ev]
    pts = np.asarray(pts, float)
    end = pts[-1]; prev = pts[-2]
    v = end - prev; L = np.hypot(*v); u = v / L; n = np.array([-u[1], u[0]])
    hl, hw = 1.9, 0.95
    line_end = end - u * (hl * 0.85 if head == "arrow" else 0.0)
    path = np.vstack([pts[:-1], line_end])
    ax.plot(path[:, 0], path[:, 1], color=st["color"], ls=st["ls"], lw=st["lw"],
            solid_capstyle="butt", dash_capstyle="butt", zorder=zorder)
    if head == "arrow":
        tri = np.array([end, end - u * hl + n * hw, end - u * hl - n * hw])
        ax.add_patch(Polygon(tri, closed=True, facecolor=st["color"], edgecolor="none", zorder=zorder + 0.1))
    elif head == "tbar":
        a, b = end + n * 1.5, end - n * 1.5
        ax.plot([a[0], b[0]], [a[1], b[1]], color=st["color"], lw=st["lw"] + 0.3, ls="-",
                solid_capstyle="butt", zorder=zorder + 0.1)

def tag(x, y, s, zorder=6):
    ax.text(x, y, s, ha="center", va="center", fontsize=8, color=DARK, fontweight="bold", zorder=zorder,
            bbox=dict(boxstyle="round,pad=0.18,rounding_size=0.7", facecolor="white", edgecolor=GREY, lw=0.45))

def note(x, y, s, ha="center", va="center", color=SUB, zorder=5):
    ax.text(x, y, s, ha=ha, va=va, fontsize=8, color=color, linespacing=1.0, zorder=zorder)

# ── 背景分区 ──────────────────────────────────────────────────────
ax.add_patch(FancyBboxPatch((1, 35.0), 173, 49.0, boxstyle="round,pad=0,rounding_size=2.4",
                            facecolor="#FBF7F2", edgecolor="none", zorder=0))
ax.add_patch(FancyBboxPatch((1, 6.5), 173, 26.0, boxstyle="round,pad=0,rounding_size=2.4",
                            facecolor="#F1F5F8", edgecolor="none", zorder=0))
ax.text(10, 81.6, "Mouse · MOC2 OSCC", ha="left", va="center", fontsize=8, fontweight="bold", color="#8A6A4A")
ax.text(10, 30.1, "Human · HNSCC/OSCC tissue and ICI cohorts", ha="left", va="center", fontsize=8,
        fontweight="bold", color="#4F6B82")

# ── 节点 ─────────────────────────────────────────────────────────
XA, XB, XC, XD = 37.0, 76.0, 114.5, 153.5      # 四列中心
Y1, Y2, Y3 = 72.2, 47.6, 19.0                 # 三行中心
node("S03", XA, Y1, 36, 12, "ENPP1-high contractile\nECM-CAF (S03)", "comp",
     fill=tint(CAF_COLOR["CAF_S03"], 0.16), bold=True)
node("cGAMP", XB, Y1, 21, 10, "Extracellular\ncGAMP", "nt")
node("STING", XC, Y1, 30, 12, "CAF STING–NF-κB", "wet", fill=tint(CELLTYPE_COLOR["CAF_fibroblast"], 0.16),
     sub="activation")
node("CXCL", XD, Y1, 28, 12, "CXCL12 / Mdk\nsecretion", "wet", fill=tint(CELLTYPE_COLOR["CAF_fibroblast"], 0.16))
node("MYE", XA, Y2, 39, 11, "Stromal–myeloid\nremodeling", "comp",
     fill=tint(CELLTYPE_COLOR["Osteoclast_like_myeloid"], 0.14), sub="osteoclast-like myeloid axes")
# 药物（胶囊）
G["DRUG"] = (XB, Y2, 21, 8.6)
ax.add_patch(FancyBboxPatch((XB - 10.5, Y2 - 4.3), 21, 8.6, boxstyle="round,pad=0,rounding_size=4.3",
                            facecolor=ARM_COLOR["ENPP1i"], edgecolor=ARM_EDGE["ENPP1i"], lw=0.9, zorder=3))
ax.text(XB, Y2 + 1.4, "Enpp1-In", ha="center", va="center", fontsize=8, fontweight="bold", color=DARK, zorder=4)
ax.text(XB, Y2 - 1.9, "± αPD-1", ha="center", va="center", fontsize=8, color=DARK, zorder=4)
# 体内容器
# 2026-11-25（Codex 组图复核 #7、数字复核 #4）：体内容器收窄到 T/CD8 与肿瘤控制两节点（右缘 170.5 → 140.0），
#   右侧腾出位置放体外 "OSCC viability ↓ (CM, in vitro)" 节点；"T/CD8 accumulation" → "T/CD8 fraction ↑"
#   （流式读数是门内占比，不是绝对浸润量）。
VX0, VX1, VY0, VY1 = 97.0, 140.0, Y2 - 8.9, Y2 + 7.9
ax.add_patch(FancyBboxPatch((VX0, VY0), VX1 - VX0, VY1 - VY0, boxstyle="round,pad=0,rounding_size=1.8",
                            facecolor="none", edgecolor=WET, lw=0.6, ls="-", zorder=1.5))
ax.text(VX0 + 1.7, VY0 + 1.8, "in vivo", ha="left", va="center", fontsize=8, color=SUB, style="italic", zorder=4)
XT, XU = 110.0, 129.5                          # 体内两节点中心（T/CD8、肿瘤控制）
node("TCD8", XT, Y2 + 1.4, 17.5, 10.5, "T/CD8\nfraction ↑", "wet", fill=tint(CELLTYPE_COLOR["T_cell_CD4_CD8"], 0.16))
node("TUM", XU, Y2 + 1.4, 15.5, 10.5, "Tumour\ncontrol", "wet", fill=tint(CELLTYPE_COLOR["Epithelial_malignant"], 0.30))
# 体外 OSCC 活力节点（条件培养基实验；与体内结局分开）
node("VIAB", XD + 2.0, Y2 + 1.4, 23.5, 10.5, "OSCC viability ↓\n(CM, in vitro)", "wet",
     fill=tint(CELLTYPE_COLOR["Epithelial_malignant"], 0.14))
node("HUM", XA, Y3, 36, 12, "Human conservation", "comp", fill="white", sub="scRNA · bulk · spatial")
node("ICI", XC, Y3, 34, 12, "ICI-response-aligned\nCD8/DC programs", "comp", fill=tint(CELLTYPE_COLOR["Dendritic"], 0.14))
node("SENS", XD, Y3, 29, 12, "ENPP1i sensitises\npatients to ICI", "nt")

# ── 边 ──────────────────────────────────────────────────────────
# Enpp1-In ⊣ S03（计算：S03 占比与状态内 Enpp1 下降）
p0, p1 = A("DRUG", "t", -6.0), A("S03", "b", 10.0)
edge([p0, p1], "comp", head="tbar")
mq = mid(p0, p1, 0.5)
note(mq[0] + 1.5, mq[1] + 1.5, "S03 share,\nEnpp1 ↓", ha="left", va="bottom")
# S03 ⊣ cGAMP ⋯ STING（未检验）
edge([A("S03", "r"), (A("cGAMP", "l")[0] - 0.9, Y1)], "nt", head="tbar")
edge([A("cGAMP", "r"), A("STING", "l")], "nt", head="arrow")
# Enpp1-In → STING–NF-κB（湿实验，体外）
p0, p1 = A("DRUG", "t", 6.0), A("STING", "b", -10.0)
edge([p0, p1], "wet", head="arrow")
mw = mid(p0, p1, 0.5)
# 2026-11-25：按实验定量表复算，p-p65 Ctrl vs Enpp1-In P = 0.135（ns），只保留 p-IκBα（P = 3.7e-6）
note(mw[0] + 8.3, mw[1] + 1.8, "in vitro: p-IκBα ↑\nshSting-reversible", ha="left", color=DARK)
# STING–NF-κB → CXCL12/Mdk（ELISA）
edge([A("STING", "r"), A("CXCL", "l")], "wet", head="arrow")
note((A("STING", "r")[0] + A("CXCL", "l")[0]) / 2, Y1 + 2.4, "ELISA", color=DARK)
# CXCL12/Mdk → 体外 OSCC 活力↓（条件培养基，Fig 5D）
# 2026-11-25（Codex 组图复核 #7）：删去 CXCL12/Mdk → 体内 "Tumour control" 的实线；CM 实验只连到体外活力节点。
#   体内肿瘤控制只由药物节点（Enpp1-In ± αPD-1 → in vivo 容器）连入。
edge([A("CXCL", "b", 2.0), A("VIAB", "t")], "wet", head="arrow")
# CXCL12/Mdk ⇢ T/CD8（CXCL12–CXCR4 候选，计算）
p0, p1 = A("CXCL", "b", -10.0), A("TCD8", "t", 6.0)
edge([p0, p1], "comp", head="arrow")
mc = mid(p0, p1, 0.5)
note(mc[0] + 6.5, mc[1], "CXCL12–\nCXCR4", ha="left")
# Enpp1-In → 体内结局（湿实验）
edge([A("DRUG", "r"), (VX0, Y2)], "wet", head="arrow")
# S03 ⇢ 髓系重塑（计算）
p0, p1 = A("S03", "b"), A("MYE", "t")
edge([p0, p1], "comp", head="arrow")
# S03 ⇢ 人源保守（计算；沿左侧走线）
XL = 6.0
edge([A("S03", "l"), (XL, Y1), (XL, Y3), A("HUM", "l")], "comp", head="arrow")
# T/CD8 ⇢ ICI CD8/DC 程序（计算）
edge([A("TCD8", "b"), A("ICI", "t", XT - XC)], "comp", head="arrow")   # 竖直
# 肿瘤控制 ⋯ 人源 ENPP1i 增敏（未检验）
edge([A("TUM", "b", 3.0), A("SENS", "t", -9.0)], "nt", head="arrow")
# 人源保守 — ICI 程序：CAF 程序与 ICI 无统一方向（计算）
p0, p1 = A("HUM", "r"), A("ICI", "l")
edge([p0, p1], "comp", head=None)
xm = (p0[0] + p1[0]) / 2
note(xm, Y3 + 4.0, "CAF programs vs ICI / OS:\nno uniform direction")
note(xm, Y3 - 3.5, "state- and cohort-specific")
# 节点附注
y_n = A("HUM", "b")[1] - 2.8
note(A("HUM", "l")[0], y_n, "fibroblast-dominant; DC/myeloid secondary", ha="left", color=SUB)
note(A("ICI", "l")[0], y_n, "exploratory; none at FDR < 0.05", ha="left", color=SUB)

# ── 图例 ─────────────────────────────────────────────────────────
ly = 2.8
def leg(x, ev, label):
    st = STY[ev]
    ax.plot([x, x + 9], [ly, ly], color=st["color"], ls=st["ls"], lw=st["lw"], solid_capstyle="butt",
            dash_capstyle="butt")
    ax.text(x + 10.5, ly, label, ha="left", va="center", fontsize=8, color=DARK)
leg(3.0, "wet", "Experimental evidence (this study)")
leg(73.4, "comp", "Computational candidates / associations")
leg(150.2, "nt", "Not tested")

p = save_panel(fig, OUT, NAME)
print(p, panel_size_mm(p[0]))
