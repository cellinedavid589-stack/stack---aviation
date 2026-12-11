"""Draw the reviewed network concept. This script does not run the MATLAB model."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle
from matplotlib.font_manager import FontProperties

OUT = Path(__file__).resolve().parent
FONT = FontProperties(fname='C:/Windows/Fonts/msyh.ttc')
plt.rcParams.update({'font.family': 'Microsoft YaHei', 'mathtext.fontset': 'dejavusans',
                     'svg.fonttype': 'path', 'axes.unicode_minus': False})
INK, MUTED, BLUE, GREEN, ORANGE = '#183047', '#526576', '#1976a3', '#288567', '#bd5c25'
PALEBLUE, PALEGREEN = '#e9f4fa', '#eaf5ee'

fig = plt.figure(figsize=(18, 17), facecolor='white')
fig.text(.045, .973, '节点网络：控制体分布与物性映射', fontproperties=FONT, fontsize=24, color=INK)
fig.text(.045, .948, '单侧气体网络示意（阴极 / 阳极分别建立） · 按当前讨论绘制 · 非比例图',
         fontproperties=FONT, fontsize=12, color=MUTED)
fig.text(.045, .929, r'控制体：V、p、T、组分 Y → 密度 ρ、黏度 μ、储气量     |     边：连接关系、几何、压降参数、质量流量 $\dot m$ → 代表流速 u',
         fontproperties=FONT, fontsize=11, color=INK)

def axes(rect, ymax):
    a = fig.add_axes(rect); a.set_xlim(0,180); a.set_ylim(0,ymax); a.axis('off'); return a
def txt(a,x,y,s,size=12,color=INK,ha='left',va='center',**kw):
    return a.text(x,y,s,fontproperties=FONT,fontsize=size,color=color,ha=ha,va=va,**kw)
def line(a,x1,y1,x2,y2,color=INK,lw=1.4,style='-'):
    a.plot([x1,x2],[y1,y2],color=color,lw=lw,ls=style,zorder=3)
def arrow(a,x1,y1,x2,y2,color=INK):
    a.annotate('',xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle='->',lw=1.4,color=color),zorder=4)
def node(a,x,y,boundary=False):
    a.plot(x,y,'o',ms=7,mec=INK,mfc='white' if boundary else INK,mew=1.4,zorder=6)
def box(a,x,y,w,h,face,edge):
    a.add_patch(Rectangle((x,y),w,h,facecolor=face,edgecolor=edge,lw=1.05,ls='--',zorder=1))
def dimension(a,x1,x2,y,label):
    line(a,x1,y,x2,y,MUTED,.8)
    line(a,x1,y-1,x1,y+1,MUTED,.8); line(a,x2,y-1,x2,y+1,MUTED,.8)
    txt(a,(x1+x2)/2,y+2,label,11,MUTED,'center')

a=axes([.045,.505,.92,.415],100)
txt(a,0,98,'A  整体拓扑与控制体',16)
xs=[44,82,142]; ids=['1','2','n']; yy=[67.75,55.25,42.75,30.25]
for y in [84,16]:
    for x0,w in [(25,38),(63,38),(123,19)]:
        box(a,x0,y-5,w,10,PALEBLUE,BLUE)
    line(a,25,y,101,y); line(a,123,y,142,y)
    txt(a,112,y,r'$\cdots$',22,MUTED,'center')
    node(a,25,y,True)
    for x in xs: node(a,x,y)
arrow(a,27,84,37,84); arrow(a,64,84,74,84)
arrow(a,37,16,27,16); arrow(a,74,16,64,16)
txt(a,2,88,r'$B_0^{in}$：给定 $p_{in}$',12)
txt(a,2,80,'边界节点不储气',11,MUTED)
txt(a,34,76.5,r'$e_0$: 给定 $\dot m_{in}$',11,ORANGE,'center')
txt(a,2,20,r'$B_0^{out}$：$p_{out}$ 待求',12)
txt(a,2,11,'边界节点不储气',11,MUTED)
txt(a,0,-5,'入口侧、出口侧各 n+1 个节点（含一个边界点）；出口流量由网络求解。',11,MUTED)
for x,i in zip(xs,ids):
    txt(a,x,92,r'$I_'+i+'$',12,BLUE,'center')
    txt(a,x,8,r'$O_'+i+'$',12,BLUE,'center')
    line(a,x,84,x,16)
    for j,y in enumerate(yy,1):
        box(a,x-8,y-6.25,16,12.5,PALEGREEN,GREEN)
        node(a,x,y)
        txt(a,x-9.5,y,r'$C_{'+i+','+str(j)+'}$',11,GREEN,'right')
        txt(a,x+9.5,y,r'$S_{'+i+'}/4$',10,ORANGE)
    for ya,yb in zip([84]+yy,yy+[16]):
        mid=(ya+yb)/2
        arrow(a,x,mid+1.5,x,mid-1.5)
    txt(a,x,1,'单片 '+i,12,INK,'center')
txt(a,112,49,r'$\cdots$',25,MUTED,'center')
txt(a,160,88,'入口歧管',12,BLUE)
txt(a,160,80,r'$V_1=A_mL$',12)
txt(a,160,73,r'$V_n=A_mL/2$',12)
txt(a,160,58,'每片：',12)
txt(a,160,51,'4 个控制体',12,GREEN)
txt(a,160,44,'5 条流阻边',12)
txt(a,160,34,'控制体内反应',11,ORANGE)
txt(a,160,16,'出口歧管',12,BLUE)
txt(a,160,8,'n 个控制体',11,MUTED)

b=axes([.045,.275,.92,.19],54)
txt(b,0,52,'B  歧管体积：首片左右各 L/2；末片仅保留左半段',16)
for x0,w in [(25,38),(63,38),(123,19)]: box(b,x0,22,w,17,PALEBLUE,BLUE)
line(b,25,30,101,30); line(b,123,30,142,30)
txt(b,112,30,r'$\cdots$',22,MUTED,'center')
for x,i in zip(xs,ids):
    node(b,x,30); line(b,x,30,x,18); arrow(b,x,23,x,18)
    txt(b,x,42,r'$I_'+i+'$',12,BLUE,'center')
node(b,25,30,True)
txt(b,13,30,r'$B_0^{in}$',12,INK,'center')
dimension(b,25,44,14,r'$L/2$'); dimension(b,44,63,14,r'$L/2$')
dimension(b,63,82,14,r'$L/2$'); dimension(b,82,101,14,r'$L/2$')
dimension(b,123,142,14,r'$L/2$')
line(b,142,21,142,40,INK,2.3)
txt(b,149,33,'末端封闭',12)
txt(b,149,25,'无额外盲腔',11,MUTED)
txt(b,25,3,'边界位于首片控制体左边界；阴影区域储气，空心边界点不储气。',12)

c=axes([.045,.04,.92,.20],62)
txt(c,0,60,'C  一条内部边：一个质量流量，两段代表流速',16)
box(c,13,28,55,20,PALEGREEN,GREEN); box(c,68,28,55,20,PALEGREEN,GREEN)
line(c,13,38,123,38); node(c,13,38); node(c,123,38)
line(c,68,26,68,50,MUTED,1,'--')
arrow(c,52,38,62,38)
txt(c,13,52,r'节点 $j$',12,INK,'center')
txt(c,123,52,r'节点 $j+1$',12,INK,'center')
txt(c,68,23,'控制体公共界面',11,MUTED,'center')
txt(c,40.5,44,r'控制体 $j$ 的右半段',12,GREEN,'center')
txt(c,95.5,44,r'控制体 $j+1$ 的左半段',12,GREEN,'center')
txt(c,40.5,32,r'$\rho_j,\ \mu_j,\ A_L$',13,INK,'center')
txt(c,95.5,32,r'$\rho_{j+1},\ \mu_{j+1},\ A_R$',13,INK,'center')
txt(c,137,46,r'边流量：$\dot m_e$',14)
txt(c,137,34,r'$u_L=\dot m_e/(\rho_j A_L)$',14)
txt(c,137,22,r'$u_R=\dot m_e/(\rho_{j+1} A_R)$',14)
txt(c,13,10,r'$p_j-p_{j+1}=f_L(u_L;\rho_j,\mu_j)+f_R(u_R;\rho_{j+1},\mu_{j+1})+\Delta p_{local}$',15)
txt(c,13,1,'源项只进入控制体收支；同一条边不重复扣除反应消耗。',12,ORANGE)

fig.text(.045,.018,'● 压力代表节点    ○ 无储气边界节点    蓝色虚框：歧管控制体    绿色虚框：反应流道控制体',
         fontproperties=FONT,fontsize=11,color=MUTED)
for ext in ['svg','png','pdf']:
    fig.savefig(OUT / ('network_cv_properties.'+ext),dpi=180,facecolor='white')
plt.close(fig)
print('Created network_cv_properties.svg, .png and .pdf')
