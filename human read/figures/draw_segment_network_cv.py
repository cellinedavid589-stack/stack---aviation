"""Draw the segment-storage network proposal; no MATLAB model is executed."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.font_manager import FontProperties

OUT = Path(__file__).resolve().parent
FONT = FontProperties(fname='C:/Windows/Fonts/msyh.ttc')
plt.rcParams.update({'font.family':'Microsoft YaHei', 'mathtext.fontset':'dejavusans',
                     'svg.fonttype':'path', 'axes.unicode_minus':False})
INK, MUTED, BLUE, GREEN, ORANGE = '#183047','#526576','#1976a3','#288567','#bd5c25'
PALEBLUE, PALEGREEN = '#e9f4fa','#eaf5ee'
fig=plt.figure(figsize=(18,17),facecolor='white')
fig.text(.045,.973,'新版节点网络：歧管段储气，连接点分流 / 汇流',fontproperties=FONT,fontsize=23,color=INK)
fig.text(.045,.946,'阴极 / 阳极分别建立 · 以 3 片电池示意，n 片同样扩展 · 非比例图',fontproperties=FONT,fontsize=12,color=MUTED)
fig.text(.045,.927,'圆点 M / C：储气状态代表点     菱形 J：无储气连接点     空心圆 B：无储气外部边界',fontproperties=FONT,fontsize=12,color=INK)

def axes(rect,ymax):
    a=fig.add_axes(rect); a.set_xlim(0,180); a.set_ylim(0,ymax); a.axis('off'); return a
def txt(a,x,y,s,size=12,color=INK,ha='left',va='center'):
    return a.text(x,y,s,fontproperties=FONT,fontsize=size,color=color,ha=ha,va=va)
def line(a,x1,y1,x2,y2,color=INK,lw=1.4,style='-'):
    a.plot([x1,x2],[y1,y2],color=color,lw=lw,ls=style,zorder=3)
def arrow(a,x1,y1,x2,y2,color=INK):
    a.annotate('',xy=(x2,y2),xytext=(x1,y1),arrowprops={'arrowstyle':'->','lw':1.4,'color':color},zorder=4)
def node(a,x,y,kind='storage',color=BLUE):
    marker='D' if kind=='junction' else 'o'
    edge=ORANGE if kind=='junction' else color
    a.plot(x,y,marker,ms=7.5,mec=edge,mfc=color if kind=='storage' else 'white',mew=1.6,zorder=7)
def box(a,x,y,w,h,face=PALEBLUE,edge=BLUE):
    a.add_patch(Rectangle((x,y),w,h,facecolor=face,edgecolor=edge,lw=1.1,ls='--',zorder=1))
def dim(a,x1,x2,y,label):
    line(a,x1,y,x2,y,MUTED,.8)
    line(a,x1,y-1,x1,y+1,MUTED,.8); line(a,x2,y-1,x2,y+1,MUTED,.8)
    txt(a,(x1+x2)/2,y-3,label,11,MUTED,'center')

# A: inlet end segment L; outlet end segment retains the illustrated L/2.
a=axes([.045,.505,.92,.41],100)
txt(a,0,98,'A  全网络：分支位置保留，储气区域移到支路之间',16)
xs=[54,92,130]
cy=[64.5,53.5,42.5,31.5]
for side,y in [('in',82),('out',18)]:
    start=16 if side=='in' else 35
    segments=[(start,54),(54,92),(92,130)]
    for k,(left,right) in enumerate(segments):
        mid=(left+right)/2
        box(a,left,y-5,right-left,10)
        line(a,left,y,right,y)
        node(a,mid,y)
        txt(a,mid,y+(9 if side=='in' else -10),r'$M^{'+side+'}_{'+str(k)+'}$',12,BLUE,'center')
        for xa,xb in [(left,mid),(mid,right)]:
            if side=='in': arrow(a,xa+(xb-xa)*.25,y,xa+(xb-xa)*.65,y)
            else: arrow(a,xa+(xb-xa)*.7,y,xa+(xb-xa)*.3,y)
    node(a,start,y,'boundary',INK)
    for i,x in enumerate(xs,1):
        node(a,x,y,'junction')
        txt(a,x+9,y+(-8 if side=='in' else 8),r'$J^{'+side+'}_{'+str(i)+'}$',12,ORANGE,'left')
    line(a,131.8,y-4,131.8,y+4,INK,2)
txt(a,0,88,r'$B^{in}$',13)
txt(a,0,80,r'给定 $p_{in}$',12)
line(a,16,82,35,82,ORANGE,2)
arrow(a,23,82,28,82,ORANGE)
txt(a,25.5,74,r'$e_0$',11,ORANGE,'center')
txt(a,0,69,r'入口半段边 $e_0$',11,MUTED)
txt(a,0,62,r'给定 $\dot m_{in}$',12,ORANGE)
txt(a,0,23,r'$B^{out}$',13)
txt(a,0,15,r'$p_{out}$ 待求',12)
for i,x in enumerate(xs,1):
    line(a,x,82,x,18)
    for j,y in enumerate(cy,1):
        box(a,x-7,y-5.5,14,11,PALEGREEN,GREEN)
        node(a,x,y,'storage',GREEN)
        txt(a,x-9,y,r'$C_{'+str(i)+','+str(j)+'}$',11,GREEN,'right')
        txt(a,x+9,y,r'$S_{'+str(i)+'}/4$',11,ORANGE)
    for ya,yb in zip([82]+cy,cy+[18]):
        mid=(ya+yb)/2; arrow(a,x,mid+1.5,x,mid-1.5)
    # Restore junction markers over the vertical branch line.
    node(a,x,82,'junction'); node(a,x,18,'junction')
    txt(a,x,1,'单片 '+str(i),12,INK,'center')
txt(a,148,87,'蓝色：歧管储气段',12,BLUE)
txt(a,148,79,r'入口首段：$V_0^{in}=A_mL$',11)
txt(a,148,71,r'出口端段：$V_0^{out}=A_mL/2$',11)
txt(a,148,63,r'支路间段：$V_i=A_mL$',11)
txt(a,148,54,'绿色：单片流道',12,GREEN)
txt(a,148,46,'每片 4 个控制体',12)
txt(a,148,38,'5 条流阻边',12)
txt(a,148,30,'每段承担 1/4 反应量',11,ORANGE)
txt(a,148,18,'末端无额外盲腔',11,MUTED)
txt(a,148,10,'连接点自身不储气',11,ORANGE)
txt(a,0,-5,'入口首段长 L；出口端段沿用 L/2 的图示。歧管间距 L 与单片流道总长 Lc 分别定义。',11,MUTED)

# B: one manifold control volume, two independent port flows and half resistances.
b=axes([.045,.285,.92,.19],76)
txt(b,0,74,'B  一个歧管储气段：同一组物性，两个端口流量',16)
txt(b,0,65,r'整段状态：$V_i,\ p_{M_i},\ T_i,\ Y_i$  →  $\rho_i,\ \mu_i$ 及组分储存量',12)
box(b,24,32,104,23)
line(b,24,43,128,43)
node(b,24,43,'junction'); node(b,76,43); node(b,128,43,'junction')
txt(b,24,59,r'$J_i$',12,ORANGE,'center')
txt(b,76,59,r'$M_i$',12,BLUE,'center')
txt(b,128,59,r'$J_{i+1}$',12,ORANGE,'center')
arrow(b,36,43,51,43); arrow(b,93,43,108,43)
txt(b,50,49,r'$\dot m_{i,L}$',14,INK,'center')
txt(b,102,49,r'$\dot m_{i,R}$',14,INK,'center')
txt(b,50,36,r'左半段：$\rho_i,\mu_i$',12,BLUE,'center')
txt(b,102,36,r'右半段：$\rho_i,\mu_i$',12,BLUE,'center')
dim(b,24,76,27,r'$L/2$'); dim(b,76,128,27,r'$L/2$')
txt(b,138,52,r'$u_{i,L}=\dot m_{i,L}/(\rho_i A_m)$',13)
txt(b,138,40,r'$u_{i,R}=\dot m_{i,R}/(\rho_i A_m)$',13)
txt(b,138,27,'瞬态：两端流量可不同',11,ORANGE)
txt(b,24,12,r'$\mathrm{d}(\rho_iV_i)/\mathrm{d}t=\dot m_{i,L}-\dot m_{i,R}$',16)
txt(b,90,12,r'稳态：$\dot m_{i,L}=\dot m_{i,R}$',13)
txt(b,24,2,r'两条半段边分别求压降：$p_{J_i}-p_{M_i}=f_{i,L}(u_{i,L})$；$p_{M_i}-p_{J_{i+1}}=f_{i,R}(u_{i,R})$',12)

# C: four reactive channel control volumes with five resistance edges.
c=axes([.045,.055,.92,.20],76)
txt(c,0,74,'C  单片流道：四个控制体、五条流阻边',16)
txt(c,0,65,r'单片流道总长 $L_c$；等长示意：每个控制体长 $L_c/4$，状态代表点位于中心。',12)
centers=[31,69,107,145]
for k,x in enumerate(centers,1):
    box(c,x-19,32,38,22,PALEGREEN,GREEN)
    txt(c,x,58,r'$C_{i,'+str(k)+'}$',12,GREEN,'center')
    txt(c,x,49,r'$S_i/4$',12,ORANGE,'center')
    txt(c,x,36,r'$\rho_{i,'+str(k)+r'},\ \mu_{i,'+str(k)+'}$',12,GREEN,'center')
line(c,12,43,164,43)
node(c,12,43,'junction'); node(c,164,43,'junction')
txt(c,7,43,r'$J_i^{in}$',12,ORANGE,'right')
txt(c,169,43,r'$J_i^{out}$',12,ORANGE,'left')
for x in centers: node(c,x,43,'storage',GREEN)
edge_points=[12]+centers+[164]
for k,(xl,xr) in enumerate(zip(edge_points[:-1],edge_points[1:])):
    arrow(c,xl+.27*(xr-xl),43,xl+.65*(xr-xl),43)
    txt(c,(xl+xr)/2,26,r'$e_'+str(k)+r',\ \dot m_'+str(k)+'$',12,INK,'center')
    dim(c,xl,xr,19,r'$L_c/8$' if k in [0,4] else r'$L_c/4$')
txt(c,12,5,'虚框：储气与反应区域；实线：流阻边。每个控制体单独计算物性，反应源项只计入控制体收支。',12)

fig.text(.045,.026,'几何：入口首段 L、支路间距 L；出口端段暂按 L/2；单片四段等长示意；末端无额外盲腔。',fontproperties=FONT,fontsize=11,color=MUTED)
fig.text(.045,.012,'编程规划图 v2.1 · 物性在每个控制体内作均匀近似；压力、密度、储气量并非相互独立的未知量。',fontproperties=FONT,fontsize=11,color=MUTED)
for ext in ['svg','png','pdf']:
    fig.savefig(OUT/('network_segment_cv_properties.'+ext),dpi=180,facecolor='white')
plt.close(fig)
print('Created network_segment_cv_properties.svg, .png and .pdf')
