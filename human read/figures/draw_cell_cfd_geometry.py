"""Draw the current single-cell geometry inventory as an annotated schematic.

Source: ../08_电堆几何参数调查与CFD建模输入_20261118.md.
Known dimensions are preserved; dashed connections and M/C callouts explicitly
leave unconfirmed layout and conflicting parameter meanings unresolved.
This is not CAD, a mesh, or a proposed physical redesign. Run with Python and
matplotlib. PNG and editable-text SVG are saved beside this script.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle


OUT = Path(__file__).resolve().parent
STEM = "单片燃料电池_CFD几何结构与待确认项_20261118"
REG = FontProperties(fname="C:/Windows/Fonts/msyh.ttc")
BOLD = FontProperties(fname="C:/Windows/Fonts/msyhbd.ttc")
plt.rcParams.update({"svg.fonttype": "none", "font.family": "Microsoft YaHei"})
NAVY = "#203B52"
INK = "#243746"
MUTED = "#647683"
LINE = "#D9E2E9"
BLUE = "#256A99"
GREEN = "#28765D"
AMBER = "#A56519"
RED = "#B34545"
PALE = "#EDF4F8"

fig, ax = plt.subplots(figsize=(24, 18), dpi=180)
fig.subplots_adjust(0, 0, 1, 1)
fig.patch.set_facecolor("white")
ax.set_xlim(0, 240)
ax.set_ylim(180, 0)
ax.axis("off")


def text(x, y, value, size=14, color=INK, bold=False, ha="left", rotation=0):
    return ax.text(x, y, value, fontsize=size, color=color,
                   fontproperties=BOLD if bold else REG, ha=ha, va="center",
                   rotation=rotation)


def rect(x, y, w, h, fill="white", edge=LINE, lw=1.2, dashed=False):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor=edge,
                           linewidth=lw, linestyle=(0, (4, 3)) if dashed else "-"))


def line(x1, y1, x2, y2, color=LINE, lw=1.0, dashed=False):
    ax.plot([x1, x2], [y1, y2], color=color, linewidth=lw,
            linestyle=(0, (4, 3)) if dashed else "-")


def arrow(x1, y1, x2, y2, color=BLUE, style="-|>", lw=1.2, dashed=False):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle=style,
        mutation_scale=12, linewidth=lw, color=color, shrinkA=0, shrinkB=0,
        linestyle=(0, (4, 3)) if dashed else "-"))


def hdim(x1, x2, y, value, color=BLUE, size=13):
    arrow(x1, y, x2, y, color, "<->", 1.0)
    line(x1, y-0.7, x1, y+0.7, color)
    line(x2, y-0.7, x2, y+0.7, color)
    artist = text((x1+x2)/2, y-1.8, value, size, color, ha="center")
    artist.set_bbox(dict(facecolor="white", edgecolor="none", pad=0.8))


def vdim(x, y1, y2, value, color=BLUE, size=13, rotation=0):
    arrow(x, y1, x, y2, color, "<->", 1.0)
    line(x-0.7, y1, x+0.7, y1, color)
    line(x-0.7, y2, x+0.7, y2, color)
    text(x+1.5, (y1+y2)/2, value, size, color, rotation=rotation)


def panel(x, y, w, h, title):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
        boxstyle="round,pad=0,rounding_size=1.3", facecolor="white",
        edgecolor=LINE, linewidth=1.2))
    text(x+3, y+4, title, 18, NAVY, True)
    line(x+3, y+7.5, x+w-3, y+7.5)


def badge(x, y, code, color, w=5.7):
    ax.add_patch(FancyBboxPatch((x, y-1.65), w, 3.3,
        boxstyle="round,pad=0,rounding_size=0.65", facecolor="white",
        edgecolor=color, linewidth=1.0))
    text(x+w/2, y, code, 11.5, color, True, ha="center")


# Header and semantic legend. No color is used to imply a validated CAD source.
text(5, 6, "单片燃料电池｜CFD 几何结构与尺寸核对", 29, NAVY, True)
text(235, 6, "当前源码参数 · 2026-11-18", 12, MUTED, ha="right")
text(5, 12, "尺寸以标注为准，示意不按比例；连接线不指定孔位、流向或 U/Z 型布局。", 14, MUTED)
text(148, 12, "源码值", 12, BLUE, True)
text(168, 12, "派生候选", 12, GREEN, True)
badge(193, 12, "M", AMBER, 4)
text(199, 12, "缺失/待定", 12, AMBER)
badge(219, 12, "C", RED, 4)
text(225, 12, "冲突", 12, RED)

# A. Unfolded connectivity plus all six manifold cross-section dimensions.
panel(5, 19, 143, 70, "A  三侧流路与歧管截面")
text(9, 30, "介质", 12, MUTED)
text(37, 30, "入口歧管截面", 12, MUTED, ha="center")
text(90, 30, "代表通道段（仅画少量线条）", 12, MUTED, ha="center")
text(133, 30, "出口截面", 12, MUTED, ha="center")

flows = [
    (44, "阳极", "H2", "45 × 25", "45 × 40", "254 mm", "115 条；w × h = 0.5 × 0.4 mm"),
    (61, "阴极", "空气", "95 × 40", "95 × 25", "254 mm", "115 条；w × h = 0.5 × 0.4 mm"),
    (78, "冷却", "液体", "254 × 35", "254 × 20", "137.5 mm*", "50 条；w × h = 0.8 × 0.3 mm"),
]
for y, name, medium, inlet, outlet, length, description in flows:
    text(10, y-1.2, name, 14, NAVY, True)
    text(10, y+2.0, medium, 10.5, MUTED)
    rect(25, y-4, 24, 8, PALE, BLUE)
    text(37, y, inlet, 14, BLUE, True, ha="center")
    rect(125, y-4, 19, 8, PALE, BLUE)
    text(134.5, y, outlet, 13, BLUE, True, ha="center")
    arrow(49, y, 65, y, AMBER, dashed=True)
    arrow(115, y, 123, y, AMBER, dashed=True)
    text(57, y-2.2, "?", 14, AMBER, True, ha="center")
    rect(67, y-4, 46, 8, "#F7FAFC", BLUE)
    for offset in [-2.8, -1.4, 0, 1.4, 2.8]:
        line(68.5, y+offset, 111.5, y+offset, BLUE, 0.8)
    hdim(67, 113, y-5.2, "L = "+length, BLUE, 12)
    text(90, y+6.3, description, 12, BLUE, ha="center")
text(9, 87, "歧管尺寸单位：mm；孔位与连接区待定 [M2/M3]。  * 冷却长度为热面积口径。", 11.5, AMBER)

# B. Local section sizes do not assign where channels lie inside a real plate.
panel(153, 19, 82, 70, "B  小流道局部截面")
text(157, 30, "气体侧：矩形等效截面；圆角/斜壁待定 [M4]", 12.5, MUTED)
rect(161, 40, 64, 14, "#DFE5E9", NAVY)
for x in [169, 193]:
    rect(x, 46, 10, 8, "#E4F1FA", BLUE)
rect(161, 54, 64, 3.6, "#CBD7DF", NAVY)
text(193, 42.5, "板体 / 肋（局部示意）", 12, NAVY, ha="center")
text(193, 55.8, "GDL", 11, NAVY, True, ha="center")
hdim(169, 179, 35, "w = 0.5 mm", BLUE, 12)
hdim(179, 193, 38, "rib = 0.7 mm ? [M4]", AMBER, 11.5)
vdim(208, 46, 54, "h = 0.4 mm", BLUE, 12)
text(157, 61, "0.7 来自代码表达式；0.2 mm 是偏移量，不是肋宽。", 11.5, AMBER)
text(157, 66, "冷却通道：独立截面", 12.5, NAVY, True)
rect(170, 74, 24, 9, "#E4F1FA", BLUE)
hdim(170, 194, 72, "w = 0.8 mm", BLUE, 12)
vdim(199, 74, 83, "h = 0.3 mm", BLUE, 12)
text(157, 87, "未指定冷却槽层位、肋距或槽底厚度 [M5]。", 11.5, AMBER)

# C. Layer order is known; visual layer thicknesses are intentionally expanded.
panel(5, 94, 143, 70, "C  厚度方向各层与活性区尺度")
text(13, 105, "层序（薄层放大，不按厚度比例）", 12.5, MUTED)
text(68, 105, "模型厚度", 12.5, MUTED)
layers = [
    ("阳极侧等效板组件", "4.3 mm [C1]", 6, "#DCE3E8", True),
    ("AGDL  阳极气体扩散层", "195 μm", 4.5, "#CBD7DF", False),
    ("AMPL  阳极微孔层", "20 μm", 4.5, "#A7BAC8", False),
    ("ACL  阳极催化层", "10 μm", 4.5, "#EDD7AE", False),
    ("MEM  质子交换膜", "50.8 μm [C2]", 4.5, "#D3E6DE", False),
    ("CCL  阴极催化层", "10 μm", 4.5, "#EDD7AE", False),
    ("CMPL  阴极微孔层", "20 μm", 4.5, "#A7BAC8", False),
    ("CGDL  阴极气体扩散层", "195 μm", 4.5, "#CBD7DF", False),
    ("阴极侧等效板组件", "4.3 mm [C1]", 6, "#DCE3E8", True),
]
y = 109
for name, thickness, height, fill, board in layers:
    rect(13, y, 49, height, fill, "white", 1.2)
    text(37.5, y+height/2, name, 12.5, NAVY, board, ha="center")
    text(68, y+height/2, thickness, 13, RED if "[C" in thickness else BLUE, True)
    y += height
arrow(9, 115, 9, 146.5, NAVY)
text(9, 111.8, "+z", 12, NAVY, ha="center")
text(13, 156.5, "七层合计：500.8 μm = 0.5008 mm", 14, BLUE, True)

text(100, 105, "候选活性区平面 [M1]", 12.5, GREEN, True)
rect(105, 116, 36, 36*137.5/254, "#F5FAF7", GREEN, 1.5, dashed=True)
hdim(105, 141, 112, "254 mm", GREEN, 13)
arrow(101.5, 116, 101.5, 116+36*137.5/254, GREEN, "<->", 1.0)
text(98.8, 125.7, "137.5 mm", 12, GREEN, ha="center", rotation=90)
text(123, 122.5, "A = 349.25 cm²", 15, BLUE, True, ha="center")
text(123, 128.5, "254 × 137.5 = 34925 mm²", 10.5, GREEN, ha="center")
text(123, 140, "仅说明面积相容", 13, GREEN, True, ha="center")
text(123, 145, "不是已确认的板外轮廓", 12, AMBER, ha="center")
text(9, 161, "板内气槽/冷却槽的装配层位、接触面及压缩后层厚仍待确认 [M5]。", 11.5, AMBER)

# D. Missing inputs and incompatible scopes are separated from known values.
panel(153, 94, 82, 70, "D  建模前需确认的项目")
text(157, 105, "编号与图中标记对应；缺失项未擅自补值。", 12, MUTED)
notes = [
    (111, "M1", "活性区形状、板外形、密封边及开孔范围。"),
    (117, "M2", "流道路径、弯道、分组及进出口过渡区。"),
    (123, "M3", "歧管孔坐标、朝向、圆角及接头几何。"),
    (129, "M4", "气体肋宽定义和边缘余量；不能直接铺115个周期。"),
    (135, "M5", "冷却肋距、槽底厚度、层位及压缩/侵入量。"),
]
for y, code, value in notes:
    badge(157, y, code, AMBER)
    text(164, y, value, 11.5, INK)
line(157, 139, 231, 139)
badge(157, 144, "C1", RED)
text(164, 143, "4.3 mm 同时用于板厚与歧管分级间距。", 12, RED, True)
text(164, 147, "两者尚未统一，不能直接当作装堆重复节距。", 11.5, INK)
badge(157, 155, "C2", RED)
text(164, 153.5, "膜厚 50.8 / 18 μm；面积 349.25 / 50 cm²。", 12, RED, True)
text(164, 158, "前者：性能/热模型；后者：衰退默认值。", 11.5, INK)

# Compact provenance and drawing scope are retained in the exported artifact.
line(5, 168, 235, 168)
text(5, 171.5, "图示口径：单片代表流场；歧管画的是截面符号，不是板上孔位。直线通道仅作尺寸示意，不确认实际流场类型。", 12, MUTED)
text(5, 175.2, "来源：initialize_pemfc_transient_v1.m L44–63；Output_V.m L27–66；Output_T.m L21；thermal_ref_parameters.m；ccl_life_default_params.m。", 10.5, MUTED)
text(235, 178, "配套：08_电堆几何参数调查与CFD建模输入_20261118.md", 10.5, MUTED, ha="right")

fig.canvas.draw()
renderer = fig.canvas.get_renderer()
outside = []
for artist in ax.texts:
    bounds = artist.get_window_extent(renderer)
    if bounds.x0 < 0 or bounds.y0 < 0 or bounds.x1 > fig.bbox.width or bounds.y1 > fig.bbox.height:
        outside.append(artist.get_text())
if outside:
    raise RuntimeError(f"Text outside figure: {outside}")
fig.savefig(OUT / f"{STEM}.png", dpi=180, facecolor="white")
fig.savefig(OUT / f"{STEM}.svg", facecolor="white")
plt.close(fig)
print("Saved PNG and SVG.")
