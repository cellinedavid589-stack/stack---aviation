"""Draw the documented ideal shared-plate stack thermal topology.

This is an explanatory figure, not an implemented stack model or simulation.
Source: human read/方案一_阶段1_热控制体与典型参数.md, sections 3 and 5.
Each cell has one internal mean-temperature state and heat capacity. Each
physical plate has one separate temperature and one separately counted heat
capacity. Connections denote reconstructed interface heat flows, not a new
constant-resistance law applied directly to the mean temperatures.
Run with Python + matplotlib; PNG and SVG are saved beside this script.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.font_manager import FontProperties

OUT = Path(__file__).resolve().parent
REG = FontProperties(fname="C:/Windows/Fonts/msyh.ttc")
BOLD = FontProperties(fname="C:/Windows/Fonts/msyhbd.ttc")
plt.rcParams.update({"mathtext.fontset": "dejavusans", "svg.fonttype": "none"})
NAVY = "#203B52"
INK = "#263B49"
MUTED = "#647681"
LINE = "#D5DFE6"
BLUE = "#326C94"
PALE = "#EAF1F6"
WATER = "#287EAC"
ORANGE = "#B86C20"

fig, ax = plt.subplots(figsize=(21, 12.8), dpi=200)
fig.subplots_adjust(0, 0, 1, 1)
fig.patch.set_facecolor("white")
ax.set_xlim(0, 210)
ax.set_ylim(128, 0)
ax.axis("off")


def label(x, y, value, size=17, color=INK, bold=False, ha="center"):
    return ax.text(x, y, value, ha=ha, va="center", fontsize=size,
                   color=color, fontproperties=BOLD if bold else REG)


def math(x, y, value, size=19, color=INK, ha="center"):
    return ax.text(x, y, "$"+value+"$", ha=ha, va="center", fontsize=size,
                   color=color)


def box(x, y, w, h, fill="white", edge=NAVY, lw=1.8, radius=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
        boxstyle=f"round,pad=0,rounding_size={radius}",
        facecolor=fill, edgecolor=edge, linewidth=lw))


def line(points, color=NAVY, lw=1.6, **kwargs):
    xs, ys = zip(*points)
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round", **kwargs)


def arrow(start, end, color=NAVY, lw=1.8, scale=17):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>",
        mutation_scale=scale, lw=lw, color=color, shrinkA=0, shrinkB=0))


box(5, 2.5, 200, 10, fill=PALE, edge=PALE, lw=0)
label(105, 7.5, "电堆层面的热网络与逐片储热", 30, NAVY, True)
label(105, 18, "每片内部组件独立储热，相邻单片通过同一块共享板传热", 19, MUTED)

# A portion of an N-cell chain; the omitted section lies between B2 and B(N-1).
plate_centres = [(14, "0", False), (64, "1", True), (114, "2", True),
                 (146, "N-1", True), (196, "N", False)]
cell_centres = [(39, "1", "第 1 片"), (89, "2", "第 2 片"),
                (171, "N", "第 N 片")]
yb, hb = 40, 25

# Each physical plate stores energy once, including an interior shared plate.
for x, b, shared in plate_centres:
    label(x, 35.2, "共享板" if shared else "外侧板", 15.3, NAVY, shared)
    box(x-8, yb, 16, hb, edge=NAVY, lw=1.7)
    math(x, 44.8, f"B_{{{b}}}", 19, NAVY)
    math(x, 52.8, f"T_{{B,{b}}}", 19, NAVY)
    math(x, 60.3, f"C_{{B,{b}}}", 18.5, BLUE)

# A source is the total of layer inputs. Its allocation remains in reconstruction.
for x, i, name in cell_centres:
    math(x, 27.7, f"Q_{{{i}}}(t)", 22, ORANGE)
    arrow((x, 31.3), (x, 40), ORANGE, 2)
    box(x-12, yb, 24, hb, edge=BLUE, lw=2.3)
    label(x, 44.9, name+"内部组件", 16, NAVY, True)
    math(x, 52.5, f"T_{{M,{i}}}(t)", 23, NAVY)
    math(x, 60.2, f"C_{{M,{i}}}", 24, BLUE)

# Heat arrows use outward-from-cell sign convention. They are outputs from
# contact conduction/internal reconstruction, not new lumped resistor elements.
for x, i, _ in cell_centres:
    arrow((x-12, 52.2), (x-17, 52.2), NAVY, 1.8, 14)
    arrow((x+12, 52.2), (x+17, 52.2), NAVY, 1.8, 14)
    math(x-14.7, 47.4, f"Q_{{{i},L}}", 13, NAVY)
    math(x+14.7, 47.4, f"Q_{{{i},R}}", 13, NAVY)

line([(122, 52.2), (126, 52.2)], NAVY, 1.6)
math(130, 52.2, "\\cdots", 23, MUTED)
line([(134, 52.2), (138, 52.2)], NAVY, 1.6)

# Independently labelled cooling branches; manifolds are intentionally omitted.
for x, b, _ in plate_centres:
    arrow((x, 65), (x, 80), WATER, 1.8, 16)
    math(x+2.5, 72.5, f"Q_{{c,{b}}}", 15, WATER, "left")
    box(x-12, 80, 24, 13.5, edge=WATER, lw=1.4)
    label(x, 84, "冷却支路", 14.5, WATER, True)
    math(x, 89.3, f"T_{{\\mathrm{{in}},{b}}}\\to T_{{\\mathrm{{out}},{b}}}",
         15, WATER)

# Distinguish state capacities from necessarily different numerical values.
label(39, 69.6, "独立温度与热容", 14.5, BLUE)
label(89, 69.6, "独立温度与热容", 14.5, BLUE)
label(171, 69.6, "独立温度与热容", 14.5, BLUE)
label(105, 98.6, "各板对应独立并联水冷支路；冷却液准稳态温升，分配与汇集歧管在图中省略。",
      15, MUTED)

line([(5, 103), (205, 103)], LINE, 1.1)
label(52, 107.5, "单片内部组件的储热", 17, NAVY, True)
math(52, 114.3,
     "C_{M,i}\\dot T_{M,i}=\\sum_{\\ell=1}^{7}Q_{i,\\ell}-Q_{i,L}-Q_{i,R}", 21)
label(157, 107.5, "整堆固体热容：每块共享板只计一次", 17, NAVY, True)
math(157, 114.3,
     "C_{\\mathrm{stack}}=\\sum_{i=1}^{N}C_{M,i}+\\sum_{b=0}^{N}C_{B,b}", 21)

label(105, 122,
      "热源按层分配；热流由内部温度重构与接触导热求得，可反向。相同结构与物性可取相同热容，逐片温度仍独立演化。",
      13.2, MUTED)
label(105, 126,
      "阶段1共享板理想拓扑的扩展示意；当前程序已实现单片原型，整堆共享板装配尚未实现。",
      13.2, MUTED)

stem = OUT / "电堆热网络_逐片热容与共享板_示意"
fig.savefig(stem.with_suffix(".png"), dpi=200, facecolor="white")
fig.savefig(stem.with_suffix(".svg"), facecolor="white")
plt.close(fig)
print("Stack thermal diagram saved (PNG + SVG).")
