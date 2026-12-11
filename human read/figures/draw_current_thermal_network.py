"""Draw the existing Stage 4 mean3 thermal network; no model computation.

Run with Python + matplotlib. Outputs PNG and SVG beside this script.
Model sources: thermal_reduction_stage4/thermal4_build.m and
thermal_reference_stage3/thermal_ref_build.m. Geometry is not to scale.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.font_manager import FontProperties


OUT = Path(__file__).resolve().parent
REG = FontProperties(fname="C:/Windows/Fonts/msyh.ttc")
BOLD = FontProperties(fname="C:/Windows/Fonts/msyhbd.ttc")
plt.rcParams.update({"mathtext.fontset": "dejavusans", "svg.fonttype": "none"})

NAVY = "#203B52"
INK = "#263B49"
MUTED = "#647681"
LINE = "#A6B4BF"
BLUE = "#326C94"
PALE = "#EAF1F6"
WATER = "#287EAC"
ORANGE = "#B86C20"
HEAT_PALE = "#FCF2E6"

fig, ax = plt.subplots(figsize=(16, 10), dpi=200)
fig.subplots_adjust(0, 0, 1, 1)
fig.patch.set_facecolor("white")
ax.set_xlim(0, 160)
ax.set_ylim(100, 0)
ax.axis("off")


def label(x, y, value, size=16, color=INK, bold=False, ha="center"):
    return ax.text(x, y, value, ha=ha, va="center", fontsize=size,
                   color=color, fontproperties=BOLD if bold else REG)


def math(x, y, value, size=17, color=INK, ha="center"):
    return ax.text(x, y, "$" + value + "$", ha=ha, va="center",
                   fontsize=size, color=color)


def box(x, y, w, h, fill="white", edge=NAVY, lw=1.7, radius=1.2):
    p = FancyBboxPatch((x, y), w, h,
                      boxstyle=f"round,pad=0,rounding_size={radius}",
                      facecolor=fill, edgecolor=edge, linewidth=lw)
    ax.add_patch(p)
    return p


def line(points, color=NAVY, lw=1.6, **kwargs):
    xs, ys = zip(*points)
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round", **kwargs)


def arrow(start, end, color=NAVY, lw=1.8, scale=16):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>",
                                mutation_scale=scale, lw=lw, color=color,
                                shrinkA=0, shrinkB=0))


def resistor(x1, x2, y, amplitude=1.3, color=NAVY):
    a, b = x1 + 2, x2 - 2
    points = [(x1, y), (a, y)]
    for j in range(7):
        points.append((a + (j + .5) * (b-a)/7,
                       y + amplitude * (1 if j % 2 == 0 else -1)))
    points += [(b, y), (x2, y)]
    line(points, color=color, lw=1.6)


# Restrained colour: title band, source layer, and state/coolant labels.
box(5, 2.3, 150, 8.4, fill=PALE, edge=PALE, lw=0, radius=1.1)
label(80, 6.4, "单片燃料电池瞬态热网络", 27, NAVY, True)
label(80, 14.0, "当前三状态模型：内部平均温度 + 左侧板温度 + 右侧板温度", 16, MUTED)

# Heat flow signs. Heat is allowed to reverse during transients.
arrow((46, 24), (29, 24), NAVY)
math(37.5, 20.5, "Q_L", 19)
arrow((114, 24), (131, 24), NAVY)
math(122.5, 20.5, "Q_R", 19)

# The two independent lumped plates; no extra plate conduction resistance.
for x, side, sub in [(8, "阳极侧板体", "L"), (132, "阴极侧板体", "R")]:
    box(x, 29, 20, 22, lw=2)
    label(x+10, 33.7, side, 15, NAVY, True)
    math(x+10, 40.2, f"T_{{B,{sub}}}", 23, BLUE)
    math(x+10, 46.5, f"C_{{B,{sub}}}", 17)

# Plate/GDL contact resistances are separate from internal layer conduction.
for x1, x2, sub in [(28, 48, "L"), (112, 132, "R")]:
    resistor(x1, x2, 40.5)
    label((x1+x2)/2, 33.1, "接触热阻", 13, MUTED)
    math((x1+x2)/2, 47.4, f"R_{{c,{sub}}}", 16)

# Seven physical layers. These are not seven independent dynamic states.
names = ["AGDL", "AMPL", "ACL", "膜", "CCL", "CMPL", "CGDL"]
x0, total, width = 48, 64, 64/7
box(x0, 29, total, 22, edge=NAVY, lw=1.8, radius=.5)
for k, name in enumerate(names):
    x = x0 + k*width
    if k == 4:
        ax.add_patch(Rectangle((x, 29.1), width, 15.7,
                               facecolor=HEAT_PALE, edgecolor="none"))
    if k:
        line([(x, 29.2), (x, 44.8)], LINE, .9)
    label(x+width/2, 33.9, name, 13.3, ORANGE if k == 4 else NAVY,
          bold=(k == 4))
    resistor(x, x+width, 40.5, amplitude=.85,
             color=ORANGE if k == 4 else NAVY)
line([(48, 44.8), (112, 44.8)], LINE, .9)
label(80, 48, "沿厚度方向导热 · 各层温度重构", 13.5, MUTED)

# Source is introduced once, in the CCL, rather than split between plates.
xccl = x0 + 4.5*width
math(xccl, 20.0, "Q_{\\mathrm{CCL}}(t)", 20, ORANGE)
arrow((xccl, 23.1), (xccl, 29), ORANGE, 2.2)
label(62, 24.1, "内部七层组件", 14, NAVY, True)

# A bracket associates one mean state/one total heat capacity with all 7 layers.
line([(48, 52.4), (48, 54), (112, 54), (112, 52.4)], LINE, 1.2)
line([(80, 54), (80, 56)], LINE, 1.2)
box(55, 56, 50, 12.3, fill="white", edge=BLUE, lw=1.6)
math(80, 60, "T_M,\\quad C_M=\\sum_{\\ell=1}^{7} C_\\ell", 18.5, BLUE)
label(80, 65.1, "热容加权平均 · 单片代表温度", 14.5, NAVY)
label(80, 72.0, "内部温度分布：含储热修正的重构", 14, MUTED)
label(80, 76.0, "CCL 温度等局部温度由重构获得", 13, MUTED)

# Two independent quasi-steady water branches. Water is not a thermal state.
for x, cx, sub in [(5, 18, "L"), (115, 142, "R")]:
    arrow((cx, 51), (cx, 66), WATER, 2.0)
    math(cx+3 if sub == "L" else cx-3, 56.8,
         f"Q_{{\\mathrm{{cool}},{sub}}}", 17, WATER,
         ha="left" if sub == "L" else "right")
    label(cx+3 if sub == "L" else cx-3, 61.8, "板—水等效换热",
          12.2, MUTED, ha="left" if sub == "L" else "right")
    box(x, 66, 40, 12, edge=WATER, lw=1.5)
    label(x+20, 69.6, "左侧独立水冷支路" if sub == "L" else "右侧独立水冷支路",
          14, WATER, True)
    math(x+20, 74.2,
         f"T_{{\\mathrm{{in}},{sub}}}\\;\\longrightarrow\\;T_{{\\mathrm{{out}},{sub}}}"
         f"\\quad (\\dot m_{sub})", 16, WATER)

# State energy balances are explanations of the network, not added nodes.
line([(6, 82), (154, 82)], "#D5DFE6", 1)
for x, title, eq in [
    (29, "左板储热", "C_{B,L}\\dot T_{B,L}=Q_L-Q_{\\mathrm{cool},L}"),
    (80, "内部组件储热", "C_M\\dot T_M=Q_{\\mathrm{CCL}}-Q_L-Q_R"),
    (131, "右板储热", "C_{B,R}\\dot T_{B,R}=Q_R-Q_{\\mathrm{cool},R}"),
]:
    label(x, 85.3, title, 14, NAVY, True)
    math(x, 90, eq, 16)

label(80, 96.4,
      "箭头为热流正方向，实际可反向；两侧热流分别求解；冷却液采用准稳态温升。层厚示意，非比例。",
      12.2, MUTED)

stem = OUT / "当前三状态模型_单片热网络"
fig.savefig(stem.with_suffix(".png"), dpi=220, facecolor="white")
fig.savefig(stem.with_suffix(".svg"), facecolor="white")
plt.close(fig)
print(stem.with_suffix(".png"))
print(stem.with_suffix(".svg"))
