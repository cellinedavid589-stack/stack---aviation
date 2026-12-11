"""Draw pressure-loss locations for the cathode network; no model simulation."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.font_manager import FontProperties
from draw_cathode_pressure_overview import draw_overview

OUT=Path(__file__).resolve().parent
FONT=FontProperties(fname="C:/Windows/Fonts/msyh.ttc")
plt.rcParams.update({"font.family":"Microsoft YaHei","mathtext.fontset":"dejavusans",
                     "svg.fonttype":"path","axes.unicode_minus":False})
INK,GRAY="#25364a","#64748b"
COL={"k":"#73a448","l":"#f0c326","f":"#5598c7"}
PALE="#f4f7fa"
fig=plt.figure(figsize=(18,12),facecolor="white")
fig.text(.045,.968,"阴极压降网络：三类压降及控制体归属",fontproperties=FONT,fontsize=23,color=INK)
fig.text(.045,.94,"U 型 · 一般 n 片示意 · 节点 j 从 0 编号，控制体 CV 从 1 编号",fontproperties=FONT,fontsize=12,color=GRAY)
for x,key,label in [(.045,"k","动力学项"),(.28,"f","摩擦 / 流道段压降"),(.64,"l","局部损失")]:
    fig.add_artist(Rectangle((x,.899),.021,.017,transform=fig.transFigure,facecolor=COL[key],edgecolor="none"))
    fig.text(x+.031,.906,f"{key}  {label}",fontproperties=FONT,fontsize=12,color=INK,va="center")
fig.text(.045,.874,"省略位置：入口歧管 CV n 无 k 项；出口歧管 CV 1 无 k 项（沿用空间编号）。",
         fontproperties=FONT,fontsize=12,color=INK)

def axes(rect,xmax,ymax):
    ax=fig.add_axes(rect);ax.set_xlim(0,xmax);ax.set_ylim(0,ymax);ax.axis("off");return ax
def text(ax,x,y,s,size=11,color=INK,ha="left",va="center"):
    ax.text(x,y,s,fontproperties=FONT,fontsize=size,color=color,ha=ha,va=va,zorder=9)
def line(ax,x1,y1,x2,y2,lw=1.5,color=INK):
    ax.plot([x1,x2],[y1,y2],lw=lw,color=color,zorder=2)
def arrow(ax,x1,y1,x2,y2,color=INK,lw=1.4):
    ax.annotate("",xy=(x2,y2),xytext=(x1,y1),
                arrowprops={"arrowstyle":"->","lw":lw,"color":color},zorder=3)
def node(ax,x,y):
    ax.plot(x,y,"o",ms=7,mfc="white",mec=INK,mew=1.5,zorder=8)
def cv(ax,x,y,w,h):
    ax.add_patch(Rectangle((x,y),w,h,fc=PALE,ec="#bdcbd5",lw=1,ls=(0,(4,3)),zorder=0))
def loss(ax,x,y,key,vertical=False,label=None):
    w,h=(3.8,5.5) if vertical else (5.1,3.8)
    ax.add_patch(Rectangle((x-w/2,y-h/2),w,h,fc=COL[key],ec="white",lw=.5,zorder=5))
    if vertical:
        text(ax,x+4,y,label or key,9.5,INK)
    else:
        text(ax,x,y+5.1,label or key,10,INK,"center")

a=fig.add_axes([.045,.315,.92,.53])
draw_overview(a, "A  全堆压降网络与相邻单片回路")

b=axes([.045,.052,.92,.22],210,80)
text(b,0,77,"B  第 i 片流道：四个整段流阻，首尾两条边分别含入口 / 出口 l 项",15)
left,right,y=18,194,37
hcv=18; wcv=(right-left)/4
line(b,left,y,right,y)
for r in range(1,5):
    x0=left+(r-1)*wcv;mid=x0+wcv/2
    cv(b,x0,y-hcv/2,wcv,hcv)
    text(b,mid,57,rf"$CV_{{c,i,{r}}}$",12,GRAY,"center")
    loss(b,mid,y,"f",label=rf"$f_{r}$")
    label=rf"$l_{{in}}+f_1$" if r==1 else (r"$f_4+l_{out}$" if r==4 else rf"$f_{r}$")
    text(b,mid,8,label,12,INK,"center")
loss(b,left+6,y,"l",label=r"$l_{in}$")
loss(b,right-6,y,"l",label=r"$l_{out}$")
node(b,left,y);node(b,right,y)
text(b,left,20,r"$j_{in,i}$",11,INK,"center")
text(b,right,20,r"$j_{out,i}$",11,INK,"center")
for r in range(1,4):
    x=left+r*wcv
    node(b,x,y)
    text(b,x,20,rf"$j_{{c,i,{r}}}$",11,INK,"center")
for r in range(4):
    x=left+r*wcv
    arrow(b,x+2,y,x+wcv-2,y)

fig.text(.045,.02,"空心点为压力节点，彩色矩形为压降项；每个控制体对应一条整段流阻边。中心代表点在本图省略。",
         fontproperties=FONT,fontsize=11,color=GRAY)
fig.savefig(OUT/"cathode_pressure_network.png",dpi=170,facecolor="white")
fig.savefig(OUT/"cathode_pressure_network.svg",facecolor="white")
plt.close(fig)
print("Generated cathode_pressure_network.png and .svg")
