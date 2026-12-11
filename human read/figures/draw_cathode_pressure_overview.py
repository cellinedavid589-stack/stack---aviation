"""Draw the confirmed cathode pressure network; a schematic, not a simulation."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.font_manager import FontProperties

OUT = Path(__file__).resolve().parent
FONT = FontProperties(fname="C:/Windows/Fonts/msyh.ttc")
INK, GRAY, LOOP = "#263442", "#68737d", "#bd3435"
COL = {"k": "#73a448", "f": "#5598c7", "l": "#f0c326"}
plt.rcParams.update({"font.family": "Microsoft YaHei", "mathtext.fontset": "stix",
                     "svg.fonttype": "path", "axes.unicode_minus": False})


def label(ax, x, y, value, size=13, color=INK, ha="center", va="center"):
    ax.text(x, y, value, fontsize=size, fontproperties=FONT, color=color,
            ha=ha, va=va, zorder=8)


def wire(ax, x1, y1, x2, y2):
    ax.plot([x1, x2], [y1, y2], color=INK, lw=1.55, zorder=1)


def arrow(ax, x1, y1, x2, y2, color=INK, lw=1.3):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops={"arrowstyle": "-|>", "mutation_scale": 10,
                            "lw": lw, "color": color}, zorder=2)


def node(ax, x, y):
    ax.plot(x, y, "o", ms=4.4, mfc="white", mec=INK, mew=1.15, zorder=6)


def resistor(ax, x, y, key, vertical=False):
    w, h = (0.20, 0.36) if vertical else (0.42, 0.22)
    ax.add_patch(Rectangle((x-w/2, y-h/2), w, h, facecolor=COL[key],
                           edgecolor="white", lw=0.5, zorder=4))


def control_volume(ax, x, y, width, height):
    ax.add_patch(Rectangle((x, y), width, height, facecolor="#f3f7fa",
                           edgecolor="#b9c9d7", lw=0.95, ls=(0, (4, 3)), zorder=0))


def draw_overview(ax, heading=None):
    """Show adjacent-cell pairs; gaps omit complete repeated network sections."""
    ax.set_xlim(-1.65, 17.4)
    ax.set_ylim(-0.2, 10.5)
    ax.axis("off")
    if heading:
        label(ax, -1.55, 10.23, heading, 15, ha="left")
    top, bottom = 8.15, 1.65
    boundary = 0.3
    cells = [("1", 3.5), ("2", 6.7), ("i-1", 8.2),
             ("i", 11.4), ("n-1", 12.9), ("n", 16.1)]
    # Draw a full resistor group only between genuinely adjacent nodes.
    spans = [(boundary, 3.5, "1"), (3.5, 6.7, "2"),
             (8.2, 11.4, "i"), (12.9, 16.1, "n")]
    for left, right, index in spans:
        mid = (left+right)/2
        for side, y in [("in", top), ("out", bottom)]:
            control_volume(ax, left, y-0.22, right-left, 0.44)
            suffix = " 无 k" if ((side == "in" and index == "n")
                                   or (side == "out" and index == "1")) else ""
            label(ax, mid, y+(0.99 if side == "in" else -0.99),
                  rf"$CV_{{m,\mathrm{{{side}}},{index}}}$"+suffix, 10.5, GRAY)
            wire(ax, left, y, right, y)
            keys = ["k", "f", "l"] if side == "in" else ["l", "f", "k"]
            positions = [left+(right-left)*v for v in (0.24, 0.50, 0.76)]
            for key, x in zip(keys, positions):
                absent = key == "k" and ((side == "in" and index == "n")
                                         or (side == "out" and index == "1"))
                if not absent:
                    resistor(ax, x, y, key)
            if side == "in":
                arrow(ax, right-0.49, y, right-0.13, y)
            else:
                arrow(ax, left+0.49, y, left+0.13, y)

    for left, right in [(6.7, 8.2), (11.4, 12.9)]:
        for y in (top, bottom):
            wire(ax, left, y, left+0.25, y)
            wire(ax, right-0.25, y, right, y)
            label(ax, (left+right)/2, y+0.01, r"$\cdots$", 25)
        label(ax, (left+right)/2, (top+bottom)/2, r"$\cdots$", 25, GRAY)

    for index, x in [("0", boundary)]+cells:
        for side, y, dy in [("in", top, 0.48), ("out", bottom, -0.48)]:
            node(ax, x, y)
            label(ax, x, y+dy, rf"$j_{{\mathrm{{{side}}},{index}}}$", 13)

    dy = (top-bottom)/4
    for index, x in cells:
        wire(ax, x, top, x, bottom)
        for r in range(1, 5):
            center = top-(r-0.5)*dy
            control_volume(ax, x-0.28, top-r*dy, 0.56, dy)
            resistor(ax, x, center, "f", vertical=True)
            if index == "1":
                label(ax, x+0.29, center, rf"$f_{r}$", 12, ha="left")
            if r < 4:
                face = top-r*dy
                node(ax, x, face)
                if index == "1":
                    label(ax, x-0.37, face, rf"$j_{{c,1,{r}}}$", 11, ha="right")
        resistor(ax, x, top-0.36, "l", vertical=True)
        resistor(ax, x, bottom+0.36, "l", vertical=True)
        if index == "1":
            label(ax, x+0.29, top-0.36, r"$l_{\mathrm{in}}$", 11, ha="left")
            label(ax, x+0.29, bottom+0.36, r"$l_{\mathrm{out}}$", 11, ha="left")
        arrow(ax, x, top-dy-0.16, x, top-dy-0.52)
        node(ax, x, top)
        node(ax, x, bottom)
        label(ax, x, 0.53, "单片 $"+index+"$", 12)

    for left, right, index in [(3.5, 6.7, "2"), (8.2, 11.4, "i"),
                                (12.9, 16.1, "n")]:
        center = (left+right)/2
        angle = np.linspace(np.pi/2, -1.38*np.pi, 120)
        xx = center+0.94*np.cos(angle)
        yy = 4.9+1.9*np.sin(angle)
        ax.plot(xx, yy, color=LOOP, lw=1.45, zorder=1)
        arrow(ax, xx[-4], yy[-4], xx[-1], yy[-1], LOOP, 1.45)
        label(ax, center, 4.9, rf"$\mathrm{{Loop}}_{{{index}}}$", 17, LOOP)

    arrow(ax, -1.48, top, boundary-0.1, top)
    label(ax, -0.95, top+0.46, r"$\dot m_{\mathrm{in}}$", 16)
    arrow(ax, boundary-0.1, bottom, -1.48, bottom)
    label(ax, -0.95, bottom+0.47, r"$\dot m_{\mathrm{out}}$", 16)
    arrow(ax, 7.3, 9.62, 13.4, 9.62)
    label(ax, 10.35, 10.12, "入口歧管流向", 11, GRAY)
    arrow(ax, 13.4, -0.1, 7.3, -0.1)


def main():
    fig = plt.figure(figsize=(17.5, 7.5), facecolor="white")
    ax = fig.add_axes([0.035, 0.17, 0.93, 0.81])
    draw_overview(ax)
    for x, key, caption in [(0.16, "k", "动力学压降"),
                             (0.40, "f", "摩擦 / 流道段压降"),
                             (0.72, "l", "局部损失")]:
        fig.add_artist(Rectangle((x, 0.093), 0.023, 0.019,
                                 transform=fig.transFigure, facecolor=COL[key],
                                 edgecolor="none"))
        fig.text(x+0.032, 0.102, rf"$\Delta p_{{\mathrm{{{key}}}}}$  "+caption,
                 fontproperties=FONT, fontsize=14, color=INK, va="center")
    fig.text(0.5, 0.038,
             "U 型 · 空心点为压力节点 · 虚线框为控制体 · 每片四个整段流阻 · 省略号表示重复网络",
             fontproperties=FONT, fontsize=11, color=GRAY, ha="center")
    for suffix in ("png", "svg"):
        fig.savefig(OUT/f"cathode_pressure_overview.{suffix}", dpi=190,
                    facecolor="white")
    plt.close(fig)
    print("Generated cathode_pressure_overview.png and .svg")


if __name__ == "__main__":
    main()
