"""Draw the cathode node/control-volume network confirmed on 2026-10-04."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.font_manager import FontProperties

OUT = Path(__file__).resolve().parent
FONT = FontProperties(fname="C:/Windows/Fonts/msyh.ttc")
plt.rcParams.update({"font.family": "Microsoft YaHei", "mathtext.fontset": "dejavusans",
                     "svg.fonttype": "path", "axes.unicode_minus": False})
INK, GRAY, BLUE, GREEN = "#23374a", "#637183", "#2477a9", "#298267"
BG_BLUE, BG_GREEN = "#eef7fc", "#eef8f2"
fig = plt.figure(figsize=(18, 13), facecolor="white")
fig.text(.045, .967, "阴极节点网络与控制体分布", fontproperties=FONT, fontsize=23, color=INK)
fig.text(.045, .94, "U 型布置 · 以 n = 3 示意 · 几何非比例图 · 本图仅定义连接与控制体，压降项在下一部分叠加",
         fontproperties=FONT, fontsize=11.5, color=GRAY)
fig.text(.045, .913, "○  空心点 j：边界、连接点或流道界面      ●  实心小点 c：控制体中心代表点      虚线框：控制体范围",
         fontproperties=FONT, fontsize=12, color=INK)

def axes(rect, xmax, ymax):
    ax = fig.add_axes(rect)
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, ymax)
    ax.axis("off")
    return ax

def text(ax, x, y, value, size=11, color=INK, ha="left", va="center"):
    return ax.text(x, y, value, fontsize=size, color=color, ha=ha, va=va, fontproperties=FONT)

def line(ax, x1, y1, x2, y2, color=INK, lw=1.5, style="-"):
    ax.plot([x1,x2], [y1,y2], color=color, lw=lw, ls=style, zorder=3)

def arrow(ax, x1, y1, x2, y2, color=INK):
    ax.annotate("", xy=(x2,y2), xytext=(x1,y1),
                arrowprops={"arrowstyle":"->", "lw":1.4, "color":color}, zorder=4)

def dot(ax, x, y, hollow=False, color=INK):
    ax.plot(x, y, "o", ms=8 if hollow else 4.8, mec=color,
            mfc="white" if hollow else color, mew=1.6 if hollow else 1, zorder=8)

def box(ax, x, y, w, h, color=BLUE, bg=BG_BLUE):
    ax.add_patch(Rectangle((x,y),w,h, ec=color, fc=bg, lw=1.1, ls=(0,(4,3)), zorder=1))

def dimension(ax, left, right, y, label, size=11):
    ax.annotate("", xy=(right,y), xytext=(left,y),
                arrowprops={"arrowstyle":"|-|","lw":.7,"color":GRAY})
    text(ax,(left+right)/2,y-4,label,size,GRAY,"center")

# A: U-type whole network. Each manifold has n+1 hollow nodes and n CVs.
a = axes([.045,.365,.92,.515],198,132)
text(a,0,129,"A  全堆连接：每侧 4 个空心节点、3 个歧管控制体；每片 4 个流道控制体",15)
xs = [22,72,122,172]
for side,y in [("in",101),("out",27)]:
    for i in range(1,4):
        left,right=xs[i-1],xs[i]
        middle=(left+right)/2
        box(a,left,y-4.2,right-left,8.4)
        line(a,left,y,right,y,BLUE,2)
        dot(a,middle,y,color=BLUE)
        text(a,middle,y+(11 if side=="in" else -11),
             rf"$CV_{{m,{side},{i}}}$",12,BLUE,"center")
        if side=="in":
            arrow(a,left+3,y,right-4,y,BLUE)
        else:
            arrow(a,right-3,y,left+4,y,BLUE)
    for k,x in enumerate(xs):
        dot(a,x,y,hollow=True)
        text(a,x,y+(6 if side=="in" else -6),rf"$j_{{{side},{k}}}$",12,INK,"center")
    # Closed continuation after the last cell junction; no additional control volume.
    line(a,175,y-3.5,175,y+3.5,GRAY,1.5)
    text(a,178,y,"末端",10,GRAY)
for i,x in enumerate(xs[1:],1):
    line(a,x,101,x,27,GREEN,1.8)
    height=(101-27)/4
    for r in range(1,5):
        upper=101-(r-1)*height
        lower=upper-height
        cy=(upper+lower)/2
        box(a,x-5,lower,10,height,GREEN,BG_GREEN)
        dot(a,x,cy,color=GREEN)
        text(a,x+8,cy,rf"$CV_{{c,{i},{r}}}$",10.5,GREEN)
        arrow(a,x,upper-1.5,x,lower+1.5,GREEN)
        if r < 4:
            dot(a,x,lower,hollow=True)
            text(a,x-6,lower,rf"$j_{{c,{i},{r}}}$",9.5,INK,"right")
    # Redraw junctions above the branch paths.
    dot(a,x,101,hollow=True)
    dot(a,x,27,hollow=True)
    text(a,x,3,f"单片 {i}",12,INK,"center")
arrow(a,1,101,18,101,BLUE)
text(a,0,113,"入口边界",11)
text(a,0,91,r"$P_C,\ \dot m_{\mathrm{in}}$",11)
arrow(a,18,27,1,27,BLUE)
text(a,0,39,"出口边界",11)
text(a,0,16,r"$P_{\mathrm{out}}$ 待求",10)
for i in range(3):
    dimension(a,xs[i],xs[i+1],121,r"$L$",11)

# B: one complete manifold edge; the central dot only represents CV state.
b = axes([.045,.07,.425,.25],100,95)
text(b,0,92,"B  歧管控制体：整段一条流阻边",14)
box(b,10,37,80,18)
line(b,10,46,90,46,BLUE,2)
dot(b,10,46,True); dot(b,90,46,True); dot(b,50,46,color=BLUE)
arrow(b,15,46,84,46,BLUE)
text(b,10,29,r"$j_{in,i-1}$",12,ha="center")
text(b,90,29,r"$j_{in,i}$",12,ha="center")
text(b,50,63,r"$c_{m,in,i}$",12,BLUE,"center")
text(b,50,77,r"$CV_{m,in,i}$：整段采用同一组物性",12,BLUE,"center")
dimension(b,10,90,19,r"$L$")
text(b,50,0,"一组物性 · 一条边流量 · 全长 L 整体计算压降",10.5,GRAY,"center")

# C: four whole-CV edges with interface pressure nodes.
c = axes([.525,.07,.43,.25],100,95)
text(c,0,92,"C  单片四个整段流阻：压力位置在控制体端面",13)
left,right,y=7,93,46
length=(right-left)/4
line(c,left,y,right,y,GREEN,1.8)
for r in range(1,5):
    start=left+(r-1)*length
    centre=start+length/2
    box(c,start,37,length,18,GREEN,BG_GREEN)
    dot(c,centre,y,color=GREEN)
    text(c,centre,65,rf"$c_{{c,i,{r}}}$",10.8,GREEN,"center")
    text(c,centre,77,rf"$CV_{{c,i,{r}}}$",10.8,GREEN,"center")
    arrow(c,start+1.7,y,start+length-1.7,y,GREEN)
    dimension(c,start,start+length,19,r"$L_c/4$",10)
for r in range(5):
    x=left+r*length
    dot(c,x,y,True)
    label=r"$j_{in,i}$" if r==0 else (r"$j_{out,i}$" if r==4 else rf"$j_{{c,i,{r}}}$")
    text(c,x,29,label,10,ha="center")
text(c,50,0,"每条边覆盖一个控制体；中心实心点仅记录代表状态",10.5,GRAY,"center")

fig.text(.045,.025,"空心点为整段流阻的压力端点；中心实心点记录控制体代表状态。每个控制体对应一条完整流阻边。",
         fontproperties=FONT,fontsize=11,color=GRAY)
fig.savefig(OUT/"cathode_node_network_v3.png",dpi=160,facecolor="white")
fig.savefig(OUT/"cathode_node_network_v3.svg",facecolor="white")
plt.close(fig)
print("Created cathode_node_network_v3.png and cathode_node_network_v3.svg")
