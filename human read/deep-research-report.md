# PEMFC 电堆系统级瞬态建模与长时间航空任务仿真：模型方程、时间尺度与耦合方法深度调研

## 研究版图与核心判断

围绕“**电堆级流量分配 + 气体瞬态 + 热/电/水耦合 + 分钟至小时任务仿真**”这一交叉点，文献实际上分成几条长期相对独立的发展路线。

第一条是**控制导向的燃料电池系统动态模型**。Pukrushpan 的博士论文是最重要的经典来源之一：供气系统中显式设置压气机惯性、集总歧管 filling dynamics、反应气压力或摩尔分数状态、膜含水状态等；其供气歧管直接由质量库存和理想气体/能量关系建立压力 ODE。换言之，“以气体库存—压力关系给歧管引入类似流容的动态”并不是新的思想。citeturn9view0turn14view0turn14view1 Bao、Ouyang、Yi 随后的控制导向工作同样把气流、压力、湿度及氢气循环的混合动态作为汽车燃料电池系统的重要瞬态过程。citeturn29search0

第二条是**电堆逐片流量分配模型**。Park 与 Li 的非等温 stack model 已经把反应气和冷却液表示成 flow network，并将压力、各支路流量、温度分布和各单片性能耦合；Chen 等以 72-cell CFD 直接解析了进出口歧管和每个单片支路的流量分配；Huang 等进一步以 flow network method 对大型 U/Z 型电堆建立了含局部损失、歧管压力恢复、反应消耗和液水影响的逐片解析模型，并同时用支路流量、总压降和歧管压力分布验证。**但这些工作的流量分配主体是稳态的。** citeturn21search5turn19search9turn19search15

第三条是**空间分辨的单电池动态模型**。Mueller 等的 quasi-3D 模型保留气体组分库存、热容、膜水库存等慢状态，把双电层和电化学反应视为快过程；Loo 等则用一维两相动态模型系统研究 PEMFC 瞬态。它们非常适合回答“什么物理过程应该动态、什么可以准稳态”，但并不解决整个电堆的逐片歧管分配。citeturn5view0turn6view0turn30search1turn30search5

第四条是**航空完整任务的低阶动态系统模型**。DLR 的 Dotzauer 在 2025 年用 Modelica/ThermoFluidStream 建立了 PEMFC 航空动力系统模型，其燃料电池内部加入电极气体体积和反应物浓度状态，流体库本身还可以保留流量惯性；一个 17,000 s、约 4.72 h 的任务只需约 2 s 计算。但模型把整个 stack 作为等效对象，示范任务中的热管理还被理想化为恒定 stack 温度，并未解析逐片流量分配。citeturn28view0turn28view2turn28view3turn27view1 2026 年的后续工作已经继续向区域飞机燃料电池系统控制扩展。citeturn30search0turn30search19

因此，对你们目前的“先例”表述建议做一个很重要的收窄：

> **【调研结论】不能再表述为“此前没有通过流容把 PEMFC 流动系统变成瞬态模型”。** Pukrushpan 等已经明确采用集总气体体积中的质量储存和压力变化描述 manifold filling dynamics，这在数学上就是你们所说流容思想的直接先例。citeturn14view0turn14view1  
> **但在本次检索并能够核实的一手公开文献中，尚未确认有工作同时做到：显式进出口歧管轴向网络 + 多个单片支路 + 每个网络控制体的气体库存/压力动态 + 随时间解析逐片流量重新分配。** 现有文献更像是“动态集总歧管”和“稳态逐片流量网络”两条路线。这个结论只能表述为**本次检索尚未确认直接先例**，不能表述为“此前无人实现”。

从方法论看，你们的工作最准确的定位不是“发明流容”，而是**把控制导向系统模型中的 manifold filling/storage dynamics，与电堆 flow-network 文献中的 cell-to-cell manifold distribution 结合起来**。

| 文献路线 | 气体储存/压力动态 | 明确歧管 | 逐片流量分配 | 热/水动态 | 完整长任务 |
|---|---:|---:|---:|---:|---:|
| Pukrushpan 2003 | 是 | 是，集总供/回气歧管 | 否，等效 stack | 膜水动态；部分热动态 | 否，主要控制瞬态 |
| Park & Li 2006 | 否，稳态网络 | 是 | 是 | 非等温但主要稳态 | 否 |
| Chen et al. 2007 | 否，稳态 CFD | 是 | 72 cells | 否，刻意忽略反应/热质传递 | 否 |
| Mueller et al. 2007 | 是，局部 CV | 单电池通道 | 否，stack cells identical | 是 | 否 |
| Park & Choe 2008 | 动态 | 多电池 stack | **全文证据不足以确认歧管逐片瞬态网络** | 温度和两相水动态 | 否 |
| Huang et al. 2021 | 否，稳态 FNM | 是 | 可到 200 cells | 液水以稳态压降效应进入 | 否 |
| Dotzauer 2025 | 是，电极 volume；还可含流量惯性 | 系统管路 | 否，等效 stack | stack 热容结构存在；示范任务恒温，水简化 | **是，17,000 s** |

上述分类来自各论文的方程和模型边界，而不是仅依据题目关键词。citeturn14view0turn21search5turn19search9turn6view0turn23search0turn19search15turn28view0turn28view3

## 气体瞬态的核心：流容究竟是什么，以及它没有包含什么

气体动态最好从控制体守恒出发，而不是首先从电路类比出发。对一个刚性控制体 $k$，最基本的质量方程是

$$
\frac{dm_k}{dt}
=
\sum \dot m_{k,\mathrm{in}}
-
\sum \dot m_{k,\mathrm{out}}
+
\dot m_{k,\mathrm{src}}
$$

其中反应、跨膜传质和相变都可以进入 $\dot m_{\mathrm{src}}$。**质量守恒本身没有温度项。** 温度是在把质量库存转换成压力时，通过状态方程进入的。

在固定体积、理想气体条件下，

$$
pV=mR_{\rm mix}T .
$$

若 $T$ 和组分保持不变，

$$
m=\frac{pV}{R_{\rm mix}T},
\qquad
\underbrace{\frac{\partial m}{\partial p}}_{C_p^m}
=
\frac{V}{R_{\rm mix}T}.
$$

因此可定义一个“质量—压力流容”

$$
\boxed{C_p^m=\frac{V}{R_{\rm mix}T}}
$$

单位是

$$
[C_p^m]=\mathrm{kg/Pa}.
$$

于是节点方程变成

$$
C_p^m\frac{dp}{dt}
=
\sum \dot m_{\rm in}
-
\sum \dot m_{\rm out}
+
\dot m_{\rm src}.
$$

若以摩尔库存作为状态，则相应有

$$
C_p^n=\frac{V}{R_uT},
\qquad [C_p^n]=\mathrm{mol/Pa}.
$$

**【调研者建议】论文中应明确写出你们的“流容”到底是 $dm/dp$、$dn/dp$，还是其他气动 compliance。** “pneumatic capacitance”“pressure capacitance”“fluid capacitance”在不同领域的定义并不完全统一；直接给定义和单位比只写“流容”更安全。

更一般地，如果温度和组成都在变化，

$$
m=\frac{pV}{R_{\rm mix}T}
$$

微分以后得到

$$
\frac{dp}{dt}
=
\frac{R_{\rm mix}T}{V}\frac{dm}{dt}
+
\frac{p}{T}\frac{dT}{dt}
+
\frac{p}{R_{\rm mix}}\frac{dR_{\rm mix}}{dt}.
$$

因此：

**温度不是通过“修改质量守恒”进入，而是通过 EOS/能量方程改变给定库存对应的压力。**

这件事对你们当前“气体动态 + 传热准稳态”架构尤其重要。如果传热模型在负载阶跃时立即重新计算一个全新的**稳态温度**，那么 EOS 会立刻把这个温度跳变转换成压力跳变；这相当于无意中给气体模型加入了一个“无限快的热过程”。如果真实固体热惯性远慢于气体 filling dynamics，那么快气体瞬态期间更合理的渐近处理通常应当是**冻结前一时刻的温度**，而不是立即采用新工况的稳态温度。这一点与“慢过程可以省略”并不是一回事。

Pukrushpan 的处理很好地说明了这个区别。其供气歧管在论文/学位论文 §2.2 中先使用

$$
W_{\mathrm{sm,out}}
=
k_{\mathrm{sm,out}}
(p_{\mathrm{sm}}-p_{\mathrm{ca}})
\tag{2.19}
$$

和

$$
\frac{dm_{\mathrm{sm}}}{dt}
=
W_{\mathrm{cp}}-W_{\mathrm{sm,out}}
\tag{2.20},
$$

但压力方程并不是简单的固定 $C\,dp/dt=\Delta W$，而是

$$
\frac{dp_{\mathrm{sm}}}{dt}
=
\frac{\gamma R_a}{V_{\mathrm{sm}}}
\left(
W_{\mathrm{cp}}T_{\mathrm{cp,out}}
-
W_{\mathrm{sm,out}}T_{\mathrm{sm}}
\right)
\tag{2.21}.
$$

也就是说，他对供气 manifold 的 filling 过程把气体能量效应保留进了压力方程。相反，回气歧管因为温度变化被判断为较小，采用了近似恒温形式

$$
\frac{dp_{\mathrm{rm}}}{dt}
=
\frac{R_aT_{\mathrm{rm}}}{V_{\mathrm{rm}}}
(W_{\mathrm{ca,out}}-W_{\mathrm{rm,out}})
\tag{2.22}.
$$

回气端到环境的流量再通过亚临界/阻塞喷嘴关系代数计算，见式 (2.23)–(2.24)。这几页是与你们“流容”最直接的经典对应物。citeturn13view1turn14view0turn14view1

因此，**流容是否随压力、温度、组分更新**的答案是：

对于理想气体、固定刚性体积、固定 $T,Y$，

$$
C_p^m=V/(R_{\rm mix}T)
$$

本身并不显式依赖压力；它随温度和混合气体 $R_{\rm mix}$ 变化。若采用真实气体状态方程 $p=p(\rho,T,Y)$，则更一般应写成

$$
C_p^m
=
V\left(\frac{\partial \rho}{\partial p}\right)_{T,Y},
$$

这时可能显式依赖压力。对于快速非等温 filling，最物理的做法不是不断“调一个经验流容”，而是把能量方程和 EOS 一起求解。

如果组分很重要，甚至没有必要把压力本身选作独立库存状态。可以直接使用各组分摩尔数：

$$
\frac{dn_{i,k}}{dt}
=
\sum \dot n_{i,\mathrm{in}}
-
\sum \dot n_{i,\mathrm{out}}
+
\dot n_{i,\mathrm{rxn}}
+
\dot n_{i,\mathrm{phase}}
+
\dot n_{i,\mathrm{mem}},
$$

然后

$$
p_k
=
\frac{R_uT_k}{V_k}\sum_i n_{i,k}.
$$

这样总压力与氧分压、水蒸气分压、氢分压天然守恒一致。Pukrushpan 在其气体混合物部分以理想气体、总摩尔数、分压和相对湿度关系建立了相同的物理闭合，见式 (2.25)–(2.33)。citeturn14view2 Mueller 的模型则直接采用动态 species inventory：

$$
\frac{d(N\mathbf X)}{dt}
=
\dot N_{\rm in}\mathbf X_{\rm in}
-
\dot N_{\rm out}\mathbf X_{\rm out}
+
\sum\mathbf \Phi
\tag{6},
$$

并用理想气体关系

$$
N=\frac{PV}{RT}
\tag{4}
$$

闭合压力、温度和库存。citeturn6view1turn6view2

对于你们的 manifold–cell network，可以把整个问题非常清楚地写成

$$
\mathbf C(\mathbf p,\mathbf T,\mathbf Y)\dot{\mathbf p}
=
\mathbf B\dot{\mathbf m}
+
\mathbf s_{\rm rxn}
+
\mathbf s_{\rm phase},
$$

其中 $\mathbf B$ 是网络 incidence matrix；如果每个歧管段都有体积，那么每个节点都有自己的 storage state。支路流量则有两种本质不同的处理。

**准稳态支路：**

$$
0=
\mathbf B^{T}\mathbf p-
\Delta\mathbf p_{\rm loss}
(\dot{\mathbf m},\rho,\mu,\ldots).
$$

这就是一个典型的 **RC/flow-capacitance DAE**：压力节点有库存动态，流量由当前压差即时代数确定。Pukrushpan 的 manifold filling 基本属于这一类；压气机转速本身另有惯性，但短管中的流体动量不是状态。citeturn13view0turn14view0

**保留流体惯性：**

$$
\mathbf L\,\frac{d\dot{\mathbf m}}{dt}
=
\mathbf B^{T}\mathbf p-
\Delta\mathbf p_{\rm loss}.
$$

DLR 的 ThermoFluidStream 在简单直管中采用的“inertial pressure”正是

$$
\Delta r
=
\frac{d\dot m}{dt}\frac{\Delta s}{A}
\tag{1},
$$

也就是让质量流量本身具有动态。Dotzauer 特别指出，这一状态变量处理还能够降低大系统中非线性代数耦合的强度，提高 Modelica 仿真的鲁棒性。citeturn27view0turn28view0

这带来一个对你们术语很重要的判断：

> **纯“R+C”网络描述的是 manifold filling / pressure equilibration，不是严格意义上的声学压力波传播。**

如果所有支路流量都由瞬时压降代数求得，那么边界压力变化在数学上会立即改变相邻支路流量，各节点压力随后因为库存变化而逐渐响应；它没有有限声速和真正的波反射。若目标是秒级供气和 cell-to-cell redistribution，这往往可能足够；若你们声称解析“压力波传播”、毫秒级阀门冲击或管路共振，则需要流体惯性甚至分布式可压缩连续性—动量方程。**建议论文中将现象称为“manifold filling and pressure-equilibration propagation through the network”，除非已证明需要和实现了声学传播。**

对于逐片反应源，基本法拉第关系为

$$
\dot n_{\mathrm{H_2,rxn}}
=
-\frac{I}{2F},\qquad
\dot n_{\mathrm{O_2,rxn}}
=
-\frac{I}{4F},\qquad
\dot n_{\mathrm{H_2O,gen}}
=
+\frac{I}{2F}.
$$

在串联电堆中，各片总电流相同，但各片的支路流量、局部 $p_{\mathrm O_2}$、湿度和电压可以不同。如果现有一维单电池模型还能给出 $j(x)$，比起把全部耗氧量集中放在一个“出口节点”，更好的守恒耦合是把反应源按轴向控制体内的

$$
\int_{x_a}^{x_b}j(x)\,dx
$$

分配到相应通道 CV。这样逐片不均匀和片内不均匀可以同时进入动态气体库存，而无需把完整 CFD 加进系统模型。

反向流则需要特别处理：不仅 $\dot m$ 可以变号，**输送的组分和焓也必须随真实上游端切换**。如果只把原有正向压降公式允许为负数，而组分仍使用固定“入口”的 $Y_i,T$，网络虽然可能在总质量上看似守恒，却会破坏组分和能量守恒。Pukrushpan 展示的喷嘴关系主要是为规定方向的系统供排气建立，不能直接视为已经解决任意反向流。citeturn13view1turn14view1

## 气、热、电、水应该保留哪些动态

Mueller 等 2007 年的 quasi-3D 模型是本次调研中对“**依据时间尺度决定状态是否动态**”说明得最清楚的论文之一。作者先做数量级时间尺度分析，再规定模型只需要解析约 $10$ ms 以上过程。他们给出的特定模型参数下时间尺度如下；这些数值不是 PEMFC 的普适常数，但作为模型筛选逻辑非常有价值。citeturn6view0

| 过程 | Mueller 等给出的数量级 | 该论文处理 | 对系统模型的含义 |
|---|---:|---|---|
| 双电层充电 | $2\times10^{-7}$ s | 忽略动态 | 对 >ms 任务几乎可代数化 |
| 电化学反应 | $\sim10^{-3}$ s | 准稳态 | Butler–Volmer/极化可代数求 |
| 物种扩散 | $\sim6\times10^{-3}$ s | 保留传质描述 | 接近模型截止尺度 |
| 膜水库存 | $\sim34$ s | **动态** | 秒至分钟不能简单认为瞬时稳态 |
| 膜/MEA 热积累 | $\sim70$ s | **动态** | 负载阶跃后温度明显滞后 |
| 电极相关热过程 | $\sim934$ s | **动态** | 分钟级甚至更慢 |

作者因此忽略双电层和电荷转移动力学，但保留动态 species transport、膜水和能量储存；模型由 35 个空间节点构成，每个节点再包含双极板、气体、GDL、MEA、冷却液等控制体。值得注意的是，实验单电池实际包含若干并联小通道，模型把它们等效为一个流道，而且假设 stack 中各 cell 完全相同，所以它并不是电堆逐片分配模型。citeturn5view0turn6view0

它的热量动态明确采用

$$
\rho VC\frac{dT}{dt}
=
\sum\dot Q
\tag{1}
$$

和针对气体/冷却液控制体的

$$
NC_v\frac{dT}{dt}
=
\sum\dot N_{\rm in}h_{\rm in}
-
\sum\dot N_{\rm out}h_{\rm out}
+
\sum\dot Q
+
\sum\dot Q_{\rm latent}
\tag{2},
$$

所以其“动态温度”是真正由储热形成的状态，而不是每个时间点重新求一个稳态温度场。citeturn6view1 膜水也有显式库存方程，例如式 (11) 的 MEA 水量动态以及随后含水量关系。citeturn6view2

由此可以做出一个对你们项目非常关键的区分：

**“电荷调整很快”只支持把电化学电荷转移准稳态化，并不支持把整个 performance model 的输入—输出关系都认为是瞬时的。** 瞬时极化关系仍然依赖当前 $T$、$p_{\rm O_2}$、$p_{\rm H_2}$、膜含水量和液水状态；其中后几项可能具有从毫秒到数百秒的独立动态。Mueller 的时间尺度表正是一个直接反例。citeturn6view0turn6view2

更重要的是，要把两种“省略动态”的逻辑分开：

**快过程的准稳态近似：**

$$
\tau_{\rm fast}\ll\tau_{\rm resolved},
$$

因此假设这个状态已经跟随当前边界达到平衡。例如双电层、电荷转移。

**慢过程在短窗口内冻结：**

$$
\tau_{\rm resolved}\ll\tau_{\rm slow},
$$

因此假设这个状态在当前短事件中几乎还没有变化。例如一个 0.1 s 气流阶跃期间的 stack bulk temperature。

二者恰好是相反的渐近极限。对于后者，把温度重新计算到“新负载稳态值”并不是冻结慢动态，而是人为令慢动态变成无限快。

逐文献看，状态处理大致如下。这里 **D=动态状态，Q=准稳态代数量，F=冻结/给定，B=外部边界**。

| 核心文献 | 气 | 热 | 电 | 水 |
|---|---|---|---|---|
| Pukrushpan 2003 | **D**：manifold $p,m$、反应气库存/组成；支路流量多为 Q；压气机转速 D | manifold 温度部分由能量/EOS决定；并非完整 stack 温度场 | stack 电压/电化学主要 Q，负载为输入 | **D**：膜湿度等慢状态 |
| Park & Li 2006 | **Q**：稳态 flow network 求逐片流量 | 非等温耦合，但不是 manifold filling 动态 | Q | 主要通过稳态性能关系 |
| Mueller et al. 2007 | **D**：species CV；但忽略流道压降，非逐片 | **D**：固体、气体、冷却液热容 | **Q**：电化学反应；双电层省略 | **D**：气态水、膜水；相变热进入能量 |
| Park & Choe 2008 | 动态 stack 模型 | **D**：温度 | 快电化学部分主要代数 | **D**：明确考虑两相效应 |
| Huang et al. 2021 | **Q**：逐片 FNM | 非研究主体 | 反应消耗 Q | 液水对压降/分配的稳态影响 |
| Dotzauer 2025 | **D**：电极 volume、膜侧反应物浓度；TFS 可含流量惯性 | 模型结构有 stack thermal capacity，但示范航空任务用理想 TMS 固定 stack 温度 | **Q**：Nernst + activation/ohmic/concentration loss | 产品水未完整进入热力学库存；N₂、水反扩散忽略；PEM ASR 暂不随 RH 动态 |

这些处理分别可以从 Pukrushpan 的 manifold equations、Mueller 的控制体方程、Huang 的 flow-network 模型以及 Dotzauer §2.1–2.2 的状态选择直接核实。citeturn14view0turn6view1turn6view2turn19search15turn28view0turn28view1turn28view2

Dotzauer 的一个细节特别值得借鉴。他们最开始试图把 fuel-cell 部件完全写成算术/代数模型，但发现产生较大的非线性方程组、求解不够鲁棒；随后在两个电极各加入一个气体 volume，反而因为增加了物理状态、削弱了瞬时代数耦合，使方程组更容易求解。随后又增加“膜表面反应物浓度”状态，用 Fick 定律计算扩散流量。citeturn28view0 这说明**“增加动态状态必然增加计算困难”并不成立**：合理的库存状态往往会把一个强耦合代数环变成更自然、更稳定的微分—代数系统。

不过该航空模型也恰好说明长任务仿真为什么必须谨慎看待水和热：其 2025 版本明确指出产品水尚未在热力学上完整建模，氮扩散和水反扩散暂时忽略，PEM 的 area-specific resistance 暂时保持常数，作者将 RH 依赖列为后续改进。citeturn28view0turn28view1 因而“能模拟 4.7 h 任务”证明的是**数值可运行性和系统级效率**，不是已经具有完整的 4.7 h 水热预测能力。

## 代表性工作的方程、分辨率、验证与局限

下面把与你们最相关的文献按“能不能直接指导现有模型”而不是按引用量排序。

| 文献 | 模型尺度及歧管/单片分辨率 | 核心状态与方程 | 耦合方式 | 仿真时长与成本 | 验证依据 | 对你们的主要价值与局限 |
|---|---|---|---|---|---|---|
| **Pukrushpan 2003 PhD** | 整个 PEMFC 系统；供气/回气 manifold 为各一个 lumped volume；stack 为等效对象，不逐片 | $m_{\rm sm}$、$p_{\rm sm}$，回气 $p_{\rm rm}$，压气机转速、反应气组成、膜湿度等；§2.2 式(2.19)–(2.24) | ODE 状态 + nozzle/resistance 代数流量；系统控制导向非线性模型 | 面向系统控制瞬态；不是小时任务模型 | 系统模型/控制研究；没有逐片流量分布验证 | **流容思想最直接先例**；但不是 cell-resolved manifold network。citeturn9view0turn13view0turn14view0turn14view1 |
| **Park & Li 2006, JPS 162, 444–459** | 非等温 stack；反应气/冷却液 manifold + 各单片支路，cell performance 分别计算 | pressure/mass-flow distribution + cell temperature/performance | flow network、heat-transfer solver、single-cell model 迭代 | 稳态设计/优化 | 论文针对 stack flow/temperature performance；不是瞬态 filling 验证 | **网络拓扑最接近你们稳态母模型**，但没有气体库存状态。citeturn21search5 |
| **Chen et al. 2007, JPS 173, 249–263** | 72-cell、进出口 manifold、每片等效 porous branch 的 2-D CFD | 连续质量/动量方程；空气为工作介质 | CFD 全局求解 | 设计工况，不适合长任务 | 主要理论/数值研究，作者明确指出逐片流量实验难获取 | 很好的 steady-distribution 高保真基准；刻意忽略电化学、热和质量输运。citeturn19search9 |
| **Mueller et al. 2007, JPS 163, 814–829** | quasi-3D 单个 repeat unit；35 空间节点、约 280 CV；stack cells assumed identical | energy Eqs.(1)–(5)，species Eqs.(6)–(10)，MEA water Eqs.(11)–(12) | 多 CV 动态 + 准稳态电化学 | 面向 Simulink 系统/控制，而不是 CFD；作者主动压缩状态规模 | 极化与局部物理量等对照；动态验证范围有限 | **最好的时间尺度和“哪些状态动态”依据**；不解决 stack manifold distribution。citeturn5view0turn6view0turn6view1turn6view2 |
| **del Real, Arce & Bordons 2007** | 1.2 kW PEMFC、系统/控制导向集总模型 | 理论方程和实验拟合结合 | semi-empirical dynamic model | 控制设计所需快速模型 | 专门进行了系列实验验证 | 说明“低阶系统动态模型”可以通过实验建立可信度；不是逐片模型。citeturn29search1 |
| **Park & Choe 2008, JPS 179, 660–672** | 由小 stack 延伸到 20-cell stack | 温度和 two-phase effects 明确动态考虑 | 动态 multi-cell model | 研究启动和负载瞬态，不是整航时任务 | 文献报告实验比较 | 与“多片 + 水热动态”非常相关；**但本次可获得的一手页面不足以确认其是否以显式 inlet/outlet manifold 网络逐片解析瞬态流量，因此不把它认定为你们方法的直接先例。** citeturn23search0 |
| **Huang et al. 2021, Energy 226, 120427** | U/Z 型大型 stack，可研究 200 cells；显式 inlet/outlet manifold + individual-cell branches | FNM 压降、局部损失、inlet pressure recovery、反应消耗、液水影响 | 稳态 nonlinear flow network + cell relations | 适合大 stack 设计，不是动态任务 | 同时验证 dimensionless branch flows、stack pressure drop、manifold pressure distribution | **你们逐片网络最重要的稳态先例之一**；差的正是 inventory/capacitance dynamics。citeturn19search15 |
| **Dotzauer 2025, DLR/Eng. Proc.** | 航空 PEMFC 系统；H₂ path、air path、TMS、stack；stack 不逐片 | electrode volumes、膜侧浓度；TFS 流量惯性 Eq.(1)；Faraday Eq.(2)，polarization Eqs.(3)–(7) | Modelica DAE；物理状态 + 代数 electrochem + controller | **17,000 s 任务约 2 s CPU** | 极化特性与文献数据做 plausibility check；作者明确称完整 validation 尚待后续 | **长任务计算范式最接近航空需求**，但流量分配和水热细节远低于你们 stack 模型。citeturn28view0turn28view1turn28view2turn28view3 |

从这些工作可以看出，一个非常明显的“模型保真度三角”：

**Pukrushpan**保留了系统气动瞬态，但 stack 空间分辨率低；  
**Park–Li/Huang**保留了逐片空间分配，但气动是稳态；  
**Mueller/Park–Choe**保留了更多电池内部水热动态，但不适于大电堆长任务；  
**Dotzauer**能跑完整航空任务，但必须大幅降低 stack 内部分辨率。citeturn14view0turn19search15turn6view0turn28view3

你们的研究问题恰好处在这个三角形中间：**能否在不走向 CFD 的前提下，同时保留 cell-to-cell manifold distribution 和真正必要的慢状态。**

航空文献也能说明为什么这种折中有实际价值。NASA 的 2021 年 eVTOL PEMFC 技术报告为了整机概念设计，明确采用低保真 phenomenological models、试验数据和 lookup tables，并以设备级 BOP 模型做 sizing/analysis；这类模型非常适合飞机尺寸和重量贸易，却不可能回答单片 starvation history。citeturn26view2turn27view2 DLR 2025 则向动态任务进一步推进，但仍将 stack 空间结构高度集总。citeturn28view3 因而，**“长任务中保留逐片历史”本身就是一个区别于传统整机任务模型的有价值目标。**

## 时间尺度、时间步和耦合算法应如何选择

一个系统模型最容易犯的错误，是把下面四个时间概念混成一个参数：

$$
\tau_{\rm phys}
\neq
\Delta t_{\rm solver}
\neq
\Delta t_{\rm input}
\neq
\Delta t_{\rm coupling}.
$$

其中：

$\tau_{\rm phys}$ 是真实物理时间常数，例如 manifold filling、膜水扩散或 stack thermal capacitance；

$\Delta t_{\rm solver}$ 是积分器为稳定性和误差控制实际采用的步长；

$\Delta t_{\rm input}$ 是飞机 mission profile、电流指令或 altitude 数据的采样间隔；

$\Delta t_{\rm coupling}$ 是流动、热、水、衰退模块互相交换数据的频率。

Mueller 的 $10^{-7}$–$10^3$ s 量级跨度说明 PEMFC 本身就是明显的多时间尺度系统。citeturn6view0 因此，不应因为任务数据每 1 s 给一个点，就认为物理求解步也必须 1 s；反过来，也不应因为气体网络用 1 ms，就每 1 ms 重新迭代一个小时级衰退模型。

对于你们目前的模型，最有意义的特征时间可以直接从线性化 network 得到。以一个节点连接若干线性支路为例：

$$
C\frac{dp}{dt}
=
\sum_jK_j(p_j-p),
$$

其一阶近似时间常数为

$$
\boxed{
\tau_p
\simeq
\frac{C}{\sum_jK_j}
}
$$

或者使用阻力 $R_j=1/K_j$ 写成等效 $RC$ 时间尺度。整个 manifold network 则应在线性化工作点求 Jacobian 的特征值：

$$
\delta\dot{\mathbf x}
=
\mathbf A\,\delta\mathbf x,
\qquad
\tau_i\simeq\frac{1}{|\Re(\lambda_i)|}.
$$

这比用“经验觉得气体很快”来选步长可靠得多，而且能告诉你哪个 manifold mode 控制 cell-to-cell redistribution 的 settling time。

对于耦合，有三种层级。

**显式分区耦合**可以写成：

$$
(T^n,\lambda^n)
\rightarrow
\text{gas}^{n+1}
\rightarrow
\text{electrochem}^{n+1}
\rightarrow
(Q^{n+1},\dot m_{\rm H_2O}^{n+1}).
$$

它计算成本最低。对气体快、热/膜水慢的系统，在一个短 gas substep 内使用上一宏步 $T,\lambda$ 完全可能是正确的“冻结慢状态”近似。但是如果 reaction source 强烈影响当前 pressure/species，而你始终使用上一步的消耗量，则会引入额外的数值延迟。

**同一步内 Picard/Newton 耦合**则反复执行

$$
p,Y
\rightarrow
I,V,\dot n_{\rm rxn}
\rightarrow
p,Y
$$

直到 $n+1$ 时刻的 gas inventory 和 electrochemical consumption 一致。它减少的是 splitting error 和代数不一致。

这里必须强调：

> **把 gas、heat、electrochem 在一个时间步内迭代得更充分，只是在已有方程之间提高数值一致性；如果热模型本来就是稳态代数方程，多迭代一百次也不会产生热容。**

同理，一个没有膜水库存的模型无论耦合多强，都不会自动产生 30 s 的膜水滞后。这是“数值耦合更强”和“增加新物理动态”之间最重要的区别。

**整体隐式 DAE**把

$$
\mathbf F(\dot{\mathbf x},\mathbf x,\mathbf z,u,t)=0
$$

一次求解，其中 $\mathbf x$ 是 inventory/thermal/water states，$\mathbf z$ 是 flow/electrochem algebraic variables。这对刚性很强、相变或流动回路很多的模型更稳健，但如果每片、每轴向段都加入所有水热状态，长任务计算量会迅速上升。Dotzauer 的工作反而说明适当地把物理库存变成状态，可以减少强代数环并帮助 DAE 求解。citeturn28view0

对你们更值得推荐的是**多速率耦合**：

$$
\underbrace{\Delta t_g}_{\text{gas}}
\ll
\underbrace{\Delta t_{T,\lambda}}_{\text{thermal/water}}
\ll
\underbrace{\Delta t_{\rm deg}}_{\text{degradation}}.
$$

在一个 thermal macro-step 内：

1. 固定或缓慢插值 $T,\lambda$；
2. 用多个 gas substeps 求 $p,Y,\dot m$；
3. 每个 gas step 以当前 $p,Y$ 代数求极化、电流和反应源；
4. 积分整个 macro-step 中的

   $$
   \int Q\,dt,\qquad
   \int \dot m_{\rm H_2O}\,dt
   $$

   传给热和水状态；
5. 如果 gas–water/thermal feedback 强，再对 macro-step 做一两次迭代。

这样“慢模块低频更新”并不意味着丢弃其动态，只是用更大的宏时间步积分。

DLR 的航空实例说明这种低阶动态系统可以非常快：17,000 s 的完整任务约 2 s CPU，但他们为此采用了等效 stack、简化水管理和理想温控，因此这个运行时间不能直接外推到逐片模型。citeturn28view3turn27view1

对于寿命尺度，再增加一层外循环往往比把 degradation differential equations 与毫秒气动一起积分更合理。比如一次任务内计算各片的局部历史

$$
T_i(t),\quad RH_i(t),\quad
V_i(t),\quad
\lambda_i(t),\quad
\lambda_{\rm O_2,i}(t),
$$

在任务结束或较长时间段后更新 ECSA、膜电阻、传质参数等 health states，然后运行下一任务。这是一个自然的 mission-to-mission multirate framework。近期 1000 h 单电池耐久试验甚至观察到电流瞬态中的电压 undershoot 和 stabilization characteristics 本身随老化发生变化，这提示“动态时间常数终身固定”也未必成立；不过该来源属于较新的预印本证据，应低于成熟同行评议结果来权衡。citeturn30search23

## 合理性验证：不能只验证平均电压

现有文献对不同物理动态的重要性给出了几类互补证据，但**严格的同一模型“只开/关一个动态状态、其他完全相同”的消融验证并没有你可能预期的那么普遍**。因此最好把“时间尺度理论依据”和“直接误差验证”分开。

Mueller 的工作属于前者：它根据数量级分析保留/省略状态，并给出了非常清楚的时间尺度层次，但不能把这张表直接当作你们几何和航空工况下的误差界。citeturn6view0 Loo 等则用一维两相动态模型专门研究 PEMFC transient response，证明水的重新分布和两相输运属于决定中慢时间响应的物理过程，但同样不是电堆歧管级验证。citeturn30search1turn30search5

另一方面，Pei 等的加载实验很直接地说明了快气体过程不能一概忽略：在单电池 load-up 中，当阴极流量没有同步快速增加时，较大的快速加载更容易发生气体供应不足；提高运行压力可以缓解部分 transient starvation。这是支持“气路动态必须与负载变化速度一起考虑”的实验依据。citeturn29search3

而对 cell-to-cell distribution，Huang 等的工作提供了很值得直接移植的验证思路：他们没有只验证一个 stack pressure drop，而是同时检查了**单片归一化流量、总压降和歧管压力分布**。citeturn19search15 你们的动态模型应当把这个三变量体系再扩展到时间域，而不能只证明“总入口压力阶跃看起来合理”。

建议最低限度的验证体系如下。

| 验证工况 | 主要目的 | 应记录的输出 | 能暴露的错误 |
|---|---|---|---|
| 单容积、单/双阻力无反应阶跃 | 验证流容定义和积分器 | $p(t),\dot m(t)$ | $C$ 单位、符号、时间常数错误 |
| 多节点 manifold、无反应压力/流量阶跃 | 验证动态 redistribution | 每段 $p_k(t)$、每片 $\dot m_i(t)$ | 网络拓扑、flow law、空间离散错误 |
| 稳态工作点零扰动保持 | 检查初始化 | 所有状态及守恒 residual | steady-to-transient 接口不一致 |
| 电流 step/ramp，固定真实 $T,\lambda$ | 隔离 gas dynamics | 最低 O₂ stoich、cell voltages、pressure | reaction source 和 gas inventory 错误 |
| 同一 step：frozen-T vs quasi-steady-T vs dynamic-T | 检查热简化 | $T,p,V,\dot m$ | 将慢热动态误当成瞬时稳态 |
| 湿度/水管理阶跃 | 检查水状态 | RH、dew point、膜含水、voltage | 只靠总压力无法描述的 composition error |
| back-pressure/快速减载 | 验证 reverse flow | 流向、species flux、pressure | 固定上游属性、非守恒反流 |
| 完整航空 mission | 长时累积误差 | 全部片间 extrema + 积分守恒 | 很小的局部误差长期累积 |

其中最简单的单容积单元甚至有解析解。比如

$$
C\frac{dp}{dt}
=
\frac{p_{\rm in}-p}{R_{\rm in}}
-
\frac{p-p_{\rm out}}{R_{\rm out}},
$$

其时间常数为

$$
\tau
=
\frac{C}
{R_{\rm in}^{-1}+R_{\rm out}^{-1}}.
$$

一个没有通过这一测试的复杂电堆模型，没有必要直接跑完整任务。

守恒则应该采用**积分残差**而不是只看瞬时误差。例如总质量：

$$
\varepsilon_m(t)
=
m(t)-m(0)
-
\int_0^t
\left(
\dot m_{\rm in}
-
\dot m_{\rm out}
+
\dot m_{\rm src}
\right)dt.
$$

对每个物种都应有类似

$$
\varepsilon_{m_i}(t),
$$

有动态热模型时还应有总能量 residual；水管理必须把

$$
m_{\rm H_2O,vapor}
+
m_{\rm H_2O,membrane}
+
m_{\rm H_2O,liquid}
$$

作为一个整体检查。长达数小时的 mission 尤其容易把每步很小的非守恒误差积累成明显偏差。

空间和时间收敛也应该分开做。时间步减半回答的是 numerical integration convergence；歧管 CV 数量从 $N$ 增加到 $2N$ 回答的是 manifold spatial discretization；单片内部 1-D 网格细化又是第三个问题。不能只改变一个全局 $\Delta t$ 就称为“网格无关”。

更进一步，**验证平均 stack voltage 对你们的模型是不够的**。原因恰好在于你们模型的独特价值是 cell-to-cell history。两个模型完全可能给出几乎相同的

$$
V_{\rm stack}(t)=\sum_iV_i(t)
$$

和氢耗量，却对某一片得到完全不同的最低氧浓度、RH、温度、最低电压和持续时间。如果今后把模型连接到衰退，真正进入损伤模型的更可能是这些局部历史，而不是平均 stack voltage。Park/Li、Huang 的稳态工作已经说明 manifold maldistribution 会导致单片条件差异；这正是动态模型应继续保留的信息。citeturn21search5turn19search15

## 对你们现有模型的具体判断与建议

**“哪些研究与流容＋歧管流动分配瞬态网络最接近？”**

最接近的不是一篇论文，而是三个互补的文献族。

在**动态机理**上，Pukrushpan 最接近。其 §2.2 的 Eqs. (2.19)–(2.24) 明确用 lumped manifold gas storage 建立压力动态，再以压差/nozzle law 代数计算流量。这与“流阻 + 流容”的基本数学结构高度一致。citeturn14view0turn14view1 差异是他只有等效 supply/return manifold，不沿 stack 方向离散 manifold，也没有各单片支路的 transient redistribution。

在**网络拓扑和逐片分配**上，Park & Li、Huang 等最接近。它们具有显式 manifold、并联 cell branches、局部压损和逐片 performance coupling，但压力和流量本质上是每个工况下的稳态网络解。citeturn21search5turn19search15 你们相当于给这类网络的各个 manifold/CV 节点加入 inventory dynamics。

在**现代航空动态系统建模实现**上，Dotzauer 最接近。它证明了向热流体网络中加入 gas volumes、甚至 mass-flow inertia，可以在 Modelica DAE 中非常高效地运行完整航空任务；但它把 stack 集总，恰恰没有你们的 cell-to-cell resolution。citeturn28view0turn28view3

因此，最稳妥的创新性表述是：

> **本研究以既有 flow-network 电堆流量分配模型为基础，在歧管/流道控制体中引入由气体库存与状态方程产生的压力动态，使各单片流量分配成为随时间演化的状态耦合结果。集总 manifold filling dynamics 在 PEMFC 系统控制模型中已有先例，逐片 flow-network 也已有稳态先例；本次文献检索尚未确认一篇公开一手文献以相同方式将二者结合。**

这个表述既不会错误声称“首次提出流容”，也清楚保留了你们真正可能有价值的结合点。

**“哪些条件下流动瞬态与热电准稳态耦合可能合理？”**

这里需要把“电”与“热”拆开。

对**电化学电荷转移**，如果目标事件明显慢于双电层和 charge-transfer 时间尺度，那么采用当前 $p_i,Y_i,T_i,\lambda_i$ 即时计算 Nernst、电化学损失和 cell voltage 是合理的。Mueller 的具体参数中双电层约 $2\times10^{-7}$ s、电化学反应约 $10^{-3}$ s，而模型目标是 $>10$ ms，所以作者采用准稳态 electrochem。citeturn6view0

对**整个性能模型**，则不能因此认为完全准稳态。如果

$$
\tau_{\rm electrochem}
\ll
\tau_{\rm gas,event}
\ll
\tau_T,\tau_\lambda,
$$

最合理的短时模型实际上是

$$
\text{dynamic gas}
+
\text{quasi-steady electrochem}
+
\textbf{frozen }T,\lambda,
$$

而不是

$$
\text{dynamic gas}
+
\textbf{instantaneous steady thermal/water}.
$$

Mueller 的案例中膜水约几十秒、热过程约几十到数百秒，正好说明这种尺度分离。citeturn6view0

因此，你们当前架构在**亚秒到几秒的气路/流量分配研究**中很有希望成立，但建议检查目前所谓“传热准稳态”究竟意味着什么。如果它意味着负载一变就立即得到新稳态温度，那么从物理渐近角度看可能比简单保持 $T^n$ 更差。

要证明这种耦合合理，至少需要三类证据：

第一，同一 load transient 中测得或高保真模型得到的 $T,\lambda/RH$ 在关注的 gas-settling window 内变化足够小；

第二，开启一个低阶动态 thermal/water reference model 后，关心的指标——例如最低 cell stoichiometry、流量不均匀度、pressure settling、最低 cell voltage——变化小于预先定义的工程容限；

第三，随着任务持续到分钟/小时，上述结论必须重新评估。DLR 能运行 17,000 s 并不意味着其恒温/简化水模型已经证明在 17,000 s 上都物理充分；论文自己也将这些部分列为简化或后续工作。citeturn28view1turn28view3

**“若增加动态，应优先增加哪些状态？”**

优先级应根据目标分两层，而不是统一排序。

对于你们近期的**manifold transient / cell flow redistribution**目标，如果目前节点只有总质量—总压力流容而没有物种库存，第一优先应是**组分库存**。阴极至少考虑

$$
\mathrm O_2,\quad \mathrm N_2,\quad \mathrm{H_2O(v)}
$$

，阳极根据系统结构至少考虑

$$
\mathrm H_2,\quad \mathrm{H_2O(v)}
$$

，如果存在 recirculation 和 crossover，再决定是否增加 $N_2$。原因是总压力一致并不保证氧分压和 RH 正确；而它们直接进入性能和水管理。Pukrushpan 和 Mueller 都采用了远比“仅总压力”更丰富的 reactant inventory 表示。citeturn14view2turn6view2

针对**分钟到小时的航空任务**，下一优先级应非常高地给到**低阶热容**。这通常只需要每片一个、每若干片一个，甚至 stack/bipolar-plate/coolant 各少量状态：

$$
C_T\frac{dT}{dt}
=
\dot Q_{\rm gen}
-
\dot Q_{\rm coolant}
-
\dot Q_{\rm amb}.
$$

与增加上百个 CFD 状态相比，它的计算代价极小，却能消除“温度瞬时跳到稳态”的非物理行为。Mueller 的热动态以及 Dotzauer 明确设置 stack thermal capacity 都支持这种状态选择。citeturn6view1turn28view2

随后应考虑**膜含水量 $\lambda$**。它位于典型的中慢时间尺度，既影响膜电阻，也会连接 RH、water crossover 和 voltage。Pukrushpan 将 membrane humidity 作为系统动态状态，Mueller 也显式求解 MEA water inventory。citeturn9view0turn6view2

只有当高湿、高电流、低温或排水现象确实进入任务边界时，才需要把**液水 saturation / channel liquid inventory / drainage**升级为动态状态。Loo 的两相动态工作和 Park–Choe 的 two-phase stack model 都表明这一层物理确实可能主导部分 transient，但它比一个单一膜水状态代价和参数不确定性都更高。citeturn30search1turn23search0

**流体惯性**建议排在更后面，除非你们的目标明确延伸到毫秒级 pressure oscillation、快速阀动作、长管线或压气机/阀耦合。DLR/TFS 提供了非常直接的流量惯性实现先例。citeturn27view0 对普通秒级 cell flow redistribution，建议先用惯性开/关 A/B 计算证明它是否影响结果，而不是默认必须加入。

**双电层动态**在航空 mission / manifold distribution 任务中通常应该最后考虑。它只有在研究非常快速的 electrical transient、converter interaction 或瞬态电化学诊断时才更可能成为必要状态；Mueller 的尺度分析正是因此将其省略。citeturn6view0

综上，对你们最可能合理的演进路线是：

$$
\boxed{
\text{cell-resolved gas }p,\dot m
\;\rightarrow\;
\text{gas species inventories}
\;\rightarrow\;
\text{low-order thermal capacitance}
\;\rightarrow\;
\text{membrane water}
\;\rightarrow\;
\text{two-phase liquid water}
}
$$

而

$$
\text{fluid inertia},\quad
\text{double layer}
$$

应由目标频率范围决定，而不是因为它们“更动态”就优先加入。

**“有哪些最小对照实验或数值验证方案？”**

最有说服力、而且工作量并不大的方案，是先做一个“物理模块逐级开启”的五级对照矩阵。

第一组只保留**等温、定组分、无反应 RC network**。单容积必须和解析一阶解一致，多节点 manifold 检查网络 eigenmodes。这样独立验证你们真正新加入的 capacitance implementation。

第二组使用一个小型 3–5 片或若干代表性支路网络，在**无电化学反应**下做 inlet-flow step、inlet-pressure step 和 outlet-backpressure step，同时比较：

$$
p_k(t),\quad
\dot m_i(t),\quad
CV_{\dot m}(t).
$$

如果能够得到 transient CFD，则仅用少数工况做高保真基准就很有价值；没有必要用 CFD 跑完整 mission。

第三组加入反应，但人为保持 $T,\lambda$ 固定，做 current step 和 ramp。这样实验/数值上把“气体瞬态”与“水热瞬态”隔离开。Pei 的实验结果提示 ramp rate 本身必须作为实验变量，因为气体 starvation 是否出现取决于负载变化速度，而不只取决于终点电流。citeturn29search3

第四组用完全相同的 gas model 做三个版本：

$$
\text{A: frozen }T
$$

$$
\text{B: instantaneous steady-state }T
$$

$$
\text{C: one-state dynamic thermal model}.
$$

如果 A 和 C 在快速 gas transient 内接近，而 B 出现明显即时温度/压力/电压跳变，就能直接证明“快事件应冻结慢温度，而不是采用新的稳态温度”。随后把时间窗扩展到几十秒、几分钟，A 应逐渐与 C 分离。这会是非常清楚的一张论文图。

膜水也可以做相同的

$$
\text{frozen }\lambda
/
\text{equilibrium }\lambda
/
\text{dynamic }\lambda
$$

三模型比较。

第五组才运行完整航空 mission，并记录的不只是平均量，而是

$$
\min_i \lambda_{{\rm O}_2,i}(t),
$$

$$
\max_i/\min_i\,\dot m_i(t),
$$

$$
\max_iT_i(t)-\min_iT_i(t),
$$

$$
\min_iV_i(t),
$$

以及每片的 cumulative exposure，例如低 stoichiometry、低/高 RH、温度循环和电压循环持续时间。对于长任务，每一级模型同时报告 CPU time 和 conservation residual，才能真正回答“增加这个动态状态的物理收益是否值得计算成本”。

最终，从文献证据和你们模型结构综合判断，**最值得坚持的不是把所有 PEMFC 物理都动态化，而是明确区分三类状态：需要解析的快库存、在快事件中应冻结但在完整任务中必须动态的慢库存、以及可以真正代数化的极快过程。** Pukrushpan 已经证明了 manifold gas storage 的系统建模价值，Park/Li 和 Huang 已经建立了逐片 flow-network 的空间骨架，Mueller 给出了多时间尺度状态筛选的物理依据，而 Dotzauer 则证明高度简化但物理一致的 DAE 可以把完整航空任务做到极低计算成本。citeturn14view0turn21search5turn19search15turn6view0turn28view3

就你们当前工作而言，最需要警惕的反而不是“动态还不够多”，而是两个更具体的问题：**其一，纯 RC manifold network 是否被误称为声学压力传播模型；其二，慢热/水过程如果被省略，究竟是在短时尺度上正确地冻结，还是被错误地瞬时推进到了新稳态。** 这两个问题一旦通过上述最小对照测试处理清楚，你们的“流容 + 歧管逐片分配 + 长任务多速率耦合”路线在物理解释、数值一致性和论文创新性表述上都会更加扎实。