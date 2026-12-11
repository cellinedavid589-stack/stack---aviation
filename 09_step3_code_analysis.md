# 第三阶段瞬态空气流代码解析

## 概述

本文解析第三阶段阴极空气瞬态模型的实现代码。第三阶段的物理结构是把每个单电池双极板流道拆成反应前、反应后两个控制体，并继续复用通用隐式瞬态求解器：

```text
inlet boundary
  -> inlet manifold T
  -> upstream/pre-reaction CV
  -> downstream/post-reaction CV
  -> outlet manifold T
  -> outlet boundary
```

本阶段代码的重点不是完整组分守恒，而是建立反应前后物性接口、三段通道压降、固定流容和 Backward Euler + Picard 导纳线性化求解框架。当前实现中，`rho_pre/rho_post`、`mu_pre/mu_post`、`R_sp_pre/R_sp_post` 已经分开命名，但赋值仍来自统一全局物性或同一个入口湿空气气体常数。

本文涉及的主要源码文件为：

| 文件 | 作用 |
|------|------|
| [../stack/build_air_network_step3.m](../stack/build_air_network_step3.m) | 构造 `4n+2` 节点、`5n` 边的三阶段网络拓扑 |
| [../stack/initialize_air_step3.m](../stack/initialize_air_step3.m) | 从稳态流量分布映射三阶段初始压力、流量和固定流容 |
| [../stack/compute_edge_dP_step3.m](../stack/compute_edge_dP_step3.m) | 计算三阶段每条边的压降 `phi` 和导纳线性化斜率 `dphi_dQ` |
| [../stack/transient_air_step3_implicit.m](../stack/transient_air_step3_implicit.m) | 三阶段包装函数，将专用压降函数传入通用隐式求解器 |
| [../stack/transient_air_implicit.m](../stack/transient_air_implicit.m) | 通用 Backward Euler + Picard 隐式瞬态求解器 |
| [../stack/reconstruct_air_steady_common.m](../stack/reconstruct_air_steady_common.m) | 调用稳态模型并重构通用稳态参考量 |
| [../stack/compute_air_reaction_rates.m](../stack/compute_air_reaction_rates.m) | 计算单片氧气消耗率和水生成率 |
| [../stack/compute_air_mixture_R_sp.m](../stack/compute_air_mixture_R_sp.m) | 计算入口湿空气混合气体常数 |
| [../stack/test_transient_air_step3.m](../stack/test_transient_air_step3.m) | 三阶段验证脚本 |

稳态模型 [../stack/flow_u_air_in.m](../stack/flow_u_air_in.m)、摩擦因子函数、局部损失系数函数和两相流乘子函数在本文中只作为三阶段代码调用的接口说明，不展开其内部推导。

# 第一部分：总体调用流程

## 1.1 三阶段主流程

三阶段测试脚本的执行顺序为：

```text
test_transient_air_step3.m
  |
  |-- 设置全局工况、几何参数和饱和蒸气压
  |
  |-- build_air_network_step3()
  |     |
  |     |-- 生成节点、边、关联矩阵 A
  |     |-- 生成 N_reduced、shared_sink_matrix、reaction_sink_selector
  |     |-- 记录边类型、截面积、长度和索引组
  |
  |-- initialize_air_step3(P_inlet_ca, net)
  |     |
  |     |-- reconstruct_air_steady_common()
  |     |     |
  |     |     |-- flow_u_air_in(P_inlet_ca)
  |     |     |-- compute_air_reaction_rates(i_current)
  |     |
  |     |-- compute_air_mixture_R_sp(P_inlet_ca)
  |     |-- 写入 net.rho_pre/rho_post、mu_pre/mu_post、R_sp_pre/R_sp_post
  |     |-- 生成 net.C_node 和 net.C_reduced
  |     |-- compute_edge_dP_step3(Q_edges_0, net, q_o2, q_h2o)
  |     |-- 逐段重构 P_pre、P_post、P_out_T 和外部出口边界
  |
  |-- transient_air_step3_implicit(...)
        |
        |-- edge_dP_fn = compute_edge_dP_step3
        |-- transient_air_implicit(...)
              |
              |-- 每个时间步使用 Backward Euler
              |-- 每个时间步内部使用 Picard 迭代
              |-- 每次 Picard 迭代计算 phi、dphi_dQ，并解线性压力系统
```

三阶段专用文件只负责拓扑、初始化和边压降。时间推进、边界函数调用、反应速率函数调用、Picard 收敛判据和残差输出都由 [../stack/transient_air_implicit.m](../stack/transient_air_implicit.m) 统一处理。

## 1.2 三阶段与前两阶段的关系

第一阶段和第二阶段已经把隐式求解器抽成通用接口。三阶段继续沿用这一接口，只替换：

| 模块 | 第一/二阶段含义 | 第三阶段含义 |
|------|----------------|--------------|
| 网络节点 | 单流道节点或中点节点 | 反应前 CV 与反应后 CV 两个节点 |
| 通道边 | 一条或上下两条通道边 | 入口段、中间段、出口段三条通道边 |
| 反应 sink | 挂在流道节点或中点节点 | 挂在反应后 CV 方程中 |
| 物性接口 | 通道统一物性 | pre/post 变量分开，当前赋统一值 |
| 流容 | 由 `V_node/(R_sp*T_cell)` 或中点体积给出 | 初始化时生成固定 `C_node/C_reduced` |

因此，三阶段代码不是重写完整瞬态求解器，而是在同一个压力-流量网络格式中增加更细的流道状态划分。

# 第二部分：`build_air_network_step3.m` 网络拓扑

## 2.1 函数接口和全局变量

函数接口为：

```matlab
net = build_air_network_step3()
```

函数读取的全局变量为：

| 全局变量 | 含义 |
|----------|------|
| `n` | 单电池数量 |
| `width_ca` | 阴极流道、进气歧管、排气歧管宽度数组 |
| `height_ca` | 阴极流道、进气歧管、排气歧管高度数组 |
| `nch_gas` | 单片并联气体流道数 |

代码内部固定：

```matlab
Le = 4.3e-3;
Lx = 0.254;
```

其中 `Le` 用作歧管相邻 T 节点间距，`Lx` 用作单片气体流道长度。

几何量计算为：

```text
Ax    = width_x   * height_x
M_in  = width_in  * height_in
M_out = width_out * height_out
nc    = nch_gas
```

其中 `Ax` 是单条双极板气体流道截面积，实际通道边截面积使用 `nc * Ax`。

## 2.2 节点编号

三阶段总节点数为：

```text
n_nodes = 4n + 2
```

节点编号如下：

| 节点范围 | 代码字段 | 物理意义 |
|----------|----------|----------|
| `1` | `boundary_nodes(1)` | 入口压力边界，压力由 `P_inlet_fn(t)` 给定 |
| `2:n+1` | `inlet_T_nodes` | 入口歧管 T 节点，Cell i 的分流节点 |
| `n+2:2n+1` | `pre_nodes` | 反应前上游控制体 `P_pre(i)` |
| `2n+2:3n+1` | `post_nodes` | 反应后下游控制体 `P_post(i)` |
| `3n+2` | `boundary_nodes(2)` | 外部出口压力边界，压力由 `P_outlet_fn(t)` 给定 |
| `3n+3:4n+2` | `outlet_T_nodes` | 单侧出口歧管 T 节点 |

内部未知压力节点为：

```matlab
interior_nodes = [inlet_T_nodes; pre_nodes; post_nodes; outlet_T_nodes];
```

因此内部未知数个数为：

```text
n_interior = 4n
```

边界节点不进入压力未知量，但会通过 `A_bd.' * P_bd` 进入边方程。

## 2.3 边编号和方向

三阶段总边数为：

```text
n_edges = 5n
```

边编号如下：

| 边范围 | 代码字段 | 方向 | 物理意义 |
|--------|----------|------|----------|
| `1:n` | `inlet_edge_indices` | `node i -> node i+1` | 入口歧管段 |
| `n+1:2n` | `ch_entry_edge_indices` | `inlet_T(i) -> pre(i)` | 流道入口段，长度 `Lx/4` |
| `2n+1:3n` | `ch_mid_edge_indices` | `pre(i) -> post(i)` | 反应界面中间段，长度 `Lx/2` |
| `3n+1:4n` | `ch_exit_edge_indices` | `post(i) -> outlet_T(i)` | 流道出口段，长度 `Lx/4` |
| `4n+1:5n` | `outlet_edge_indices` | `outlet_T(i) -> outlet_T(i-1)` 或出口边界 | 单侧出口歧管段 |

出口歧管第一条边为：

```text
outlet_T(1) -> outlet boundary
```

其余出口歧管边为：

```text
outlet_T(i) -> outlet_T(i-1), i = 2, ..., n
```

这使得 `Q_out(i)` 表示从第 `i` 个出口 T 节点向更靠近出口边界方向流动的歧管段质量流量。

## 2.4 关联矩阵 `A`

程序用 `edge_from` 和 `edge_to` 构造稀疏关联矩阵 `A`：

```matlab
rows(idx) = edge_from(e); vals(idx) = -1;
rows(idx) = edge_to(e);   vals(idx) = +1;
```

因此对任一边 `e: from -> to`：

```text
A(from,e) = -1
A(to,e)   = +1
```

节点连续性中的 `A*Q` 表示流入为正、流出为负。边压降方程中使用：

```text
A_int^T P_int + A_bd^T P_bd + phi(Q) = 0
```

对单条边展开为：

```text
-P_from + P_to + phi_e(Q_e) = 0
```

也就是：

```text
P_from - P_to = phi_e(Q_e)
```

这与 `phi` 作为沿边方向压降的定义一致。

## 2.5 共用进气 sink

三阶段仍然只显式建模单侧流道。入口 T 节点除了显式流入 `pre(i)` 的通道流量外，还要扣除另一侧对称通道的等量流量。因此程序构造：

```matlab
shared_sink_matrix = sparse(n_interior, n_edges);
for i = 1:n
    shared_sink_matrix(i, n + i) = 1;
end
N_reduced = A_reduced - shared_sink_matrix;
```

内部节点顺序中，前 `n` 行对应 `inlet_T_nodes`。所以入口 T 节点的连续性实际使用：

```text
N_reduced * Q = A_reduced * Q - Q_entry(i)
```

对第 `i` 个入口 T 节点展开：

```text
C_inT(i) dP_inT(i)/dt
  = Q_in(i) - Q_in(i+1) - 2 Q_entry(i)
```

其中末端没有 `Q_in(n+1)` 项。这个 `2 Q_entry(i)` 保留了共用进气歧管向两侧单电池流道分流的假设。

## 2.6 反应 sink selector

三阶段氧气消耗只作用在反应后控制体：

```matlab
reaction_sink_selector = zeros(n_interior, 1);
reaction_sink_selector(2*n+1:3*n) = 1;
```

内部节点顺序为：

```text
1:n          inlet_T
n+1:2n      pre CV
2n+1:3n     post CV
3n+1:4n     outlet_T
```

所以 `reaction_sink_selector * q_o2` 只在 `post_nodes` 的质量方程中扣除氧气质量流率。

## 2.7 体积、边截面积和边长度

节点体积：

```text
V_inlet_T  = M_in  * Le
V_pre      = 0.5 * nc * Ax * Lx
V_post     = 0.5 * nc * Ax * Lx
V_outlet_T = M_out * Le
```

边截面积：

```text
A_inlet_manifold = M_in
A_channel        = nc * Ax
A_outlet_manifold= M_out
```

边长度：

```text
L_inlet_manifold = Le
L_entry_channel  = Lx/4
L_mid_channel    = Lx/2
L_exit_channel   = Lx/4
L_outlet_manifold= Le
```

`build_air_network_step3` 会把这些量存入 `net`，供初始化、压降函数和求解器复用。

# 第三部分：`initialize_air_step3.m` 初始状态映射

## 3.1 函数接口和输入

函数接口为：

```matlab
[P_nodes_0, Q_edges_0, net, init] = initialize_air_step3(P_inlet_ca, net, options)
```

输入含义：

| 输入 | 含义 |
|------|------|
| `P_inlet_ca` | 阴极入口边界压力 |
| `net` | `build_air_network_step3` 生成的网络结构 |
| `options` | 传给稳态重构函数的可选项 |

输出含义：

| 输出 | 含义 |
|------|------|
| `P_nodes_0` | 三阶段所有节点初始压力 |
| `Q_edges_0` | 三阶段所有边初始质量流量 |
| `net` | 增补物性字段和固定流容后的网络结构 |
| `init` | 记录稳态参考量、初始压降、反应速率和诊断量 |

函数读取的全局变量为：

| 全局变量 | 用途 |
|----------|------|
| `n` | 电池数量 |
| `Mix_dens` | 当前统一混合气密度 |
| `Mix_visc` | 当前统一混合气黏度 |
| `T_cell` | 电池温度，用于流容 `V/(R_sp*T_cell)` |

## 3.2 稳态参考解

初始化第一步调用：

```matlab
steady = reconstruct_air_steady_common(P_inlet_ca, options);
```

该通用函数内部调用稳态共用进气模型：

```matlab
[Q_x, Q_in, delt_P_stack] = flow_u_air_in(P_inlet_ca);
```

并计算单片反应速率：

```matlab
[q_o2, q_h2o, rates] = compute_air_reaction_rates(i_current);
```

稳态出口歧管流量由单片通道出口流量递推得到：

```text
Q_out(n) = Q_x(n) - q_o2
Q_out(i) = Q_out(i+1) + Q_x(i) - q_o2, i = n-1, ..., 1
```

因此 `steady.Q_out(i)` 是第 `i` 个出口歧管段沿出口方向携带的总质量流量。

## 3.3 反应速率公式

[../stack/compute_air_reaction_rates.m](../stack/compute_air_reaction_rates.m) 使用电流密度计算单片反应质量流率：

```text
q_o2  = i_current * A_act * MOL_o2  / (4000 * F)
q_h2o = i_current * A_act * MOL_h2o / (2000 * F)
```

其中：

| 符号 | 代码变量 | 含义 |
|------|----------|------|
| `F` | `F` | 法拉第常数，`96485.3383` |
| `MOL_o2` | `MOL_o2` | 氧气摩尔质量，`32` |
| `MOL_h2o` | `MOL_h2o` | 水摩尔质量，`18.02` |
| `A_act` | `A_act` | 活性面积 |

`q_o2` 用于连续性质量 sink；`q_h2o` 当前不作为质量源加入连续性方程，只作为两相压降修正函数的输入。

## 3.4 湿空气气体常数

初始化调用：

```matlab
[R_sp, mixture_props] = compute_air_mixture_R_sp(P_inlet_ca);
```

程序先计算入口干气分压：

```text
P_g = P_ref - RH_cathode * P_sat_in
```

再计算湿空气平均摩尔质量：

```text
MOL_mix =
  (MOL_air * P_g + MOL_h2o * RH_cathode * P_sat_in) / P_ref
```

最后得到比气体常数：

```text
R_sp = Rg / MOL_mix
```

第三阶段当前使用同一个 `R_sp` 初始化 `R_sp_pre` 和 `R_sp_post`：

```text
R_sp_pre(i)  = R_sp
R_sp_post(i) = R_sp
```

## 3.5 反应前后物性接口

当前三阶段只建立变量接口，赋值仍使用统一全局物性：

```matlab
net.rho_pre  = Mix_dens * ones(n, 1);
net.rho_post = Mix_dens * ones(n, 1);
net.mu_pre   = Mix_visc * ones(n, 1);
net.mu_post  = Mix_visc * ones(n, 1);
net.R_sp_pre = R_sp * ones(n, 1);
net.R_sp_post= R_sp * ones(n, 1);
```

这些字段的意义为：

| 字段 | 含义 |
|------|------|
| `rho_pre` | 反应前控制体和入口侧通道段密度 |
| `rho_post` | 反应后控制体和出口侧通道段密度 |
| `mu_pre` | 反应前黏度 |
| `mu_post` | 反应后黏度 |
| `R_sp_pre` | 反应前混合气比气体常数 |
| `R_sp_post` | 反应后混合气比气体常数 |

后续若加入真实组分守恒，可以只替换这些字段的计算来源，而不用改变三阶段拓扑和边分类。

## 3.6 固定流容 `C_node` 和 `C_reduced`

程序按节点体积和气体常数生成固定流容：

```text
C_inlet_T(i) = V_inlet_T(i) / (R_sp * T_cell)
C_pre(i)     = V_pre(i)     / (R_sp_pre(i) * T_cell)
C_post(i)    = V_post(i)    / (R_sp_post(i) * T_cell)
C_outlet_T(i)= V_outlet_T(i)/ (R_sp * T_cell)
```

代码写入：

```matlab
net.C_node = C_node;
net.C_reduced = C_node(net.interior_nodes);
```

通用求解器优先使用 `net.C_reduced`，所以三阶段时间推进过程中流容固定，不随压力、温度或组分变化更新。

## 3.7 初始边流量映射

稳态流道流量 `steady.Q_x` 映射为三段通道边：

```text
Q_entry(i) = Q_x(i)
Q_mid(i)   = Q_x(i)
Q_exit(i)  = Q_x(i) - q_o2
```

完整边流量向量为：

```matlab
Q_edges_0 = [steady.Q_in; Q_entry; Q_mid; Q_exit; steady.Q_out];
```

对应顺序为：

```text
[入口歧管; 入口段; 中间段; 出口段; 出口歧管]
```

其中 `Q_mid` 是反应前穿过反应界面的质量流量，进入反应后控制体的实际质量流量为：

```text
Q_mid_post(i) = Q_mid(i) - q_o2
```

## 3.8 初始压力重构

程序先用初始流量计算所有边压降：

```matlab
[phi_0, dphi_0, aux_0] = compute_edge_dP_step3(Q_edges_0, net, steady.q_o2, steady.q_h2o);
```

随后逐段重构三阶段压力：

```text
P_boundary_in = P_inlet_ca
P_inlet_T(i)  = steady.P_inlet_T(i)
P_pre(i)      = P_inlet_T(i) - phi_entry(i)
P_post(i)     = P_pre(i)     - phi_mid(i)
P_out_T(i)    = P_post(i)    - phi_exit(i)
P_out_boundary= P_out_T(1)   - phi_out(1)
```

这里 `P_pre` 和 `P_post` 不是把二阶段中点压力等分，而是用三阶段入口段、中间段、出口段压降逐段计算。

外部出口边界继续使用：

```text
P_out_boundary = P_out_T(1) - phi_out(1)
```

而不是直接用稳态模型输出的 `delt_P_stack` 作为边界。`delt_P_stack` 仍保存在 `init.delt_P_stack_ss` 作为稳态模型参考量。

## 3.9 `init` 输出结构

`init` 保存初始化和验证需要的参考量，主要字段包括：

| 字段 | 含义 |
|------|------|
| `Q_x_ss` | 稳态单片通道流量 |
| `Q_in_ss` | 稳态入口歧管流量 |
| `Q_entry_ss` | 三阶段入口段初始流量 |
| `Q_mid_ss` | 三阶段中间段初始流量 |
| `Q_exit_ss` | 三阶段出口段初始流量 |
| `Q_out_ss` | 出口歧管初始流量 |
| `P_inlet_T_ss` | 入口 T 节点初始压力 |
| `P_pre_ss` | 反应前控制体初始压力 |
| `P_post_ss` | 反应后控制体初始压力 |
| `P_out_T_ss` | 出口 T 节点初始压力 |
| `P_out_boundary_ss` | 外部出口边界初始压力 |
| `phi_ss` | 初始边压降 |
| `dphi_ss` | 初始压降导数 |
| `edge_aux_ss` | 压降函数返回的辅助量 |
| `q_o2`、`q_h2o` | 单片反应速率 |
| `C_node` | 全节点固定流容 |

# 第四部分：`compute_edge_dP_step3.m` 压降模型

## 4.1 函数接口

函数接口为：

```matlab
[phi, dphi_dQ, aux] = compute_edge_dP_step3(Q_edges, net, q_o2, q_h2o)
```

输入含义：

| 输入 | 含义 |
|------|------|
| `Q_edges` | `5n` 条边的质量流量向量 |
| `net` | 三阶段网络结构和物性字段 |
| `q_o2` | 单片氧气消耗质量流率 |
| `q_h2o` | 单片水生成质量流率，用于两相压降修正 |

输出含义：

| 输出 | 含义 |
|------|------|
| `phi` | 每条边沿边方向的压降 |
| `dphi_dQ` | 每条边压降对本边流量的局部导数，用于 Picard 导纳 |
| `aux` | 速度、雷诺数、阻力系数、动量项等诊断量 |

若 `q_o2` 或 `q_h2o` 为空，代码把它们设为 `0`。

## 4.2 流量分块

程序将 `Q_edges` 拆成五组：

```text
Q_in    = Q_edges(1:n)
Q_entry = Q_edges(n+1:2n)
Q_mid   = Q_edges(2n+1:3n)
Q_exit  = Q_edges(3n+1:4n)
Q_out   = Q_edges(4n+1:5n)
```

反应后进入 post 控制体的中间流量为：

```text
Q_mid_post = Q_mid - q_o2
```

`Q_exit` 仍是独立未知量。连续性方程会使稳态解满足：

```text
Q_exit(i) = Q_mid(i) - q_o2
```

## 4.3 物性读取和默认值

压降函数通过局部函数 `get_net_vector` 读取 `net` 中的 pre/post 物性：

```text
rho_pre  = net.rho_pre  或 Mix_dens
rho_post = net.rho_post 或 Mix_dens
mu_pre   = net.mu_pre   或 Mix_visc
mu_post  = net.mu_post  或 Mix_visc
```

如果字段不存在或为空，则使用全局 `Mix_dens/Mix_visc`。如果字段是标量，则扩展为 `n` 维列向量。函数还会用 `max(abs(v), eps)` 避免密度或黏度为零。

## 4.4 速度定义

双极板通道使用有效总截面积 `nc * Ax`。代码中：

```text
rho_A_pre  = rho_pre  * (nc * Ax)
rho_A_post = rho_post * (nc * Ax)
```

各类速度为：

```text
u_in(i)         = Q_in(i) / (rho_global * M_in)
u_entry_pre(i)  = Q_entry(i) / (rho_pre(i)  * nc * Ax)
u_mid_pre(i)    = Q_mid(i)   / (rho_pre(i)  * nc * Ax)
u_mid_post(i)   = (Q_mid(i) - q_o2) / (rho_post(i) * nc * Ax)
u_exit_post(i)  = Q_exit(i) / (rho_post(i) * nc * Ax)
u_out(i)        = Q_out(i) / (rho_global * M_out)
```

其中 `u_mid_pre` 和 `u_mid_post` 是三阶段与二阶段最重要的区别。中间边同一条边上同时含有反应前半段和反应后半段。

## 4.5 雷诺数和摩擦因子

水力直径计算为：

```text
DH_x   = 2 * Ax    / (width_x   + height_x)
DH_in  = 2 * M_in  / (width_in  + height_in)
DH_out = 2 * M_out / (width_out + height_out)
```

雷诺数按对应物性计算：

```text
Re_entry    = |u_entry_pre| * rho_pre  * DH_x   / mu_pre
Re_mid_pre  = |u_mid_pre|   * rho_pre  * DH_x   / mu_pre
Re_mid_post = |u_mid_post|  * rho_post * DH_x   / mu_post
Re_exit     = |u_exit_post| * rho_post * DH_x   / mu_post
Re_in       = |u_in|        * rho_global * DH_in  / mu_global
Re_out      = |u_out|       * rho_global * DH_out / mu_global
```

每类雷诺数再调用：

```matlab
calculate_friction_co(Re) * calculate_friction_xiu(Re, aspect)
```

得到圆管 Darcy 摩擦因子和矩形通道修正因子的乘积。

## 4.6 通道两相压降系数

局部函数 `channel_loss_coefficients` 为每个通道段计算：

```text
rx_f = B_coeff * TP_x(1)
rx_l = A_coeff * TP_x(2)
```

其中：

```text
A_coeff = 1703 / 2.7278 * rho
B_coeff = 2728 * 2.7278 / rho
TP_x    = TP_mutiplier(u_tp, f_f, Re, rib_x + width_x, DH_x, q_h2o)
```

`u_tp` 使用 `max(abs(u), 1e-12)`，避免两相乘子在零速度附近出现除零。

三阶段分别计算：

| 变量 | 对应段 |
|------|--------|
| `rx_f_entry`、`rx_l_entry` | 入口段，反应前物性 |
| `rx_f_mid_pre`、`rx_l_mid_pre` | 中间段前半，反应前物性 |
| `rx_f_mid_post`、`rx_l_mid_post` | 中间段后半，反应后物性 |
| `rx_f_exit`、`rx_l_exit` | 出口段，反应后物性 |

## 4.7 歧管局部损失和转弯损失

入口和出口歧管沿程摩擦项：

```text
rmf_in  = f_f_in  * Le / DH_in
rmf_out = f_f_out * Le / DH_out
```

歧管节点局部损失系数：

```text
rml_in(i+1)  = 2 * |calculate_R_s_in(Q_in(i+1)/Q_in(i))|
rml_out(i+1) =     |calculate_R_s_out(Q_out(i+1)/Q_out(i))|
```

通道入口、出口转弯损失系数：

```text
rx_in(i)  = |calculate_R_c_in(x_in)|  * (u_in(i)  / u_entry_pre(i))^2
rx_out(i) = |calculate_R_c_out(x_out)| * (u_out(i) / u_exit_post(i))^2
```

其中 `safe_ratio` 在分母很小时使用默认值 `1.0`，末端第 `n` 段使用 `x = 0`：

```text
rml_in(n)  = 2 * |calculate_R_s_in(0)|
rml_out(n) =     |calculate_R_s_out(0)|
```

## 4.8 入口歧管压降

入口歧管边使用：

```text
K_in(i) = rml_in(i) + rmf_in(i)
```

压降为：

```text
phi_in(i) =
  K_in(i) * Q_in(i) * |Q_in(i)| / (2 * rho_global * M_in^2)
```

导数为：

```text
dphi_in/dQ =
  K_in(i) * |Q_in(i)| / (rho_global * M_in^2)
```

代码使用 `signed_square(Q) = Q * |Q|`，所以当流量反向时压降符号也随流量方向改变。

## 4.9 入口段通道压降

入口段边 `inlet_T -> pre CV` 表示从通道入口到反应前控制体中心，长度为 `Lx/4`，使用反应前物性：

```text
phi_entry(i) =
  0.25 * rx_f_entry(i) * u_entry_pre(i)
  + 0.25 * rx_l_entry(i) * u_entry_pre(i) * |u_entry_pre(i)|
  + 0.5 * rho_pre(i) * rx_in(i)
        * u_entry_pre(i) * |u_entry_pre(i)|
```

导数为：

```text
dphi_entry/dQ =
  [0.25 * rx_f_entry
   + 0.5 * rx_l_entry * |u_entry_pre|
   + rho_pre * rx_in * |u_entry_pre|]
  / [rho_pre * nc * Ax]
```

入口转弯损失 `rx_in` 只放在入口段。

## 4.10 中间段通道压降

中间段边 `pre CV -> post CV` 跨过反应界面，长度为 `Lx/2`。代码把它拆成两个 `Lx/4` 的贡献：

```text
u_mid_pre(i)  = Q_mid(i) / [rho_pre(i) * nc * Ax]
u_mid_post(i) = [Q_mid(i) - q_o2] / [rho_post(i) * nc * Ax]
```

耗散压降为：

```text
phi_mid_loss(i) =
  0.25 * rx_f_mid_pre(i)  * u_mid_pre(i)
  + 0.25 * rx_l_mid_pre(i)  * u_mid_pre(i)  * |u_mid_pre(i)|
  + 0.25 * rx_f_mid_post(i) * u_mid_post(i)
  + 0.25 * rx_l_mid_post(i) * u_mid_post(i) * |u_mid_post(i)|
```

反应界面的动量修正为：

```text
delta_P_mom(i) =
  0.5 * rho_post(i) * u_mid_post(i)^2
  - 0.5 * rho_pre(i)  * u_mid_pre(i)^2
```

总中间段压降为：

```text
phi_mid(i) = phi_mid_loss(i) + delta_P_mom(i)
```

由于 `u_mid_post` 使用 `Q_mid - q_o2`，动量项可以为负，表示反应后动压降低对应的压力恢复项。

## 4.11 中间段导数和冻结仿射修正

中间段导数只包含耗散压降的正导数，不包含 `delta_P_mom` 的导数：

```text
dphi_mid/dQ =
  [0.25 * rx_f_mid_pre
   + 0.5 * rx_l_mid_pre * |u_mid_pre|]
  / [rho_pre * nc * Ax]
  +
  [0.25 * rx_f_mid_post
   + 0.5 * rx_l_mid_post * |u_mid_post|]
  / [rho_post * nc * Ax]
```

这对应旧讨论中确定的“冻结仿射修正”：

```text
phi(Q) ≈ phi_total(Q0) + R_loss(Q0) * (Q - Q0)
```

其中：

```text
phi_total(Q0) = phi_mid_loss(Q0) + delta_P_mom(Q0)
R_loss(Q0)    = d(phi_mid_loss)/dQ at Q0
```

在通用求解器中进一步写成：

```text
G = 1 / R_loss
I0 = Q0 - G * phi_total(Q0)
Q ≈ G * dp + I0
```

这里动量项影响当前 Picard 迭代的压降偏置 `phi_total(Q0)`，但不进入导纳斜率，避免中间边出现负导纳或过大的导纳。

## 4.12 出口段通道压降

出口段边 `post CV -> outlet_T` 表示从反应后控制体中心到流道出口，长度为 `Lx/4`，使用反应后物性：

```text
phi_exit(i) =
  0.25 * rx_f_exit(i) * u_exit_post(i)
  + 0.25 * rx_l_exit(i) * u_exit_post(i) * |u_exit_post(i)|
  + 0.5 * rho_post(i) * rx_out(i)
        * u_exit_post(i) * |u_exit_post(i)|
```

导数为：

```text
dphi_exit/dQ =
  [0.25 * rx_f_exit
   + 0.5 * rx_l_exit * |u_exit_post|
   + rho_post * rx_out * |u_exit_post|]
  / [rho_post * nc * Ax]
```

出口转弯损失 `rx_out` 只放在出口段。

## 4.13 出口歧管压降

出口歧管与入口歧管形式相同：

```text
K_out(i) = rml_out(i) + rmf_out(i)
```

```text
phi_out(i) =
  K_out(i) * Q_out(i) * |Q_out(i)| / (2 * rho_global * M_out^2)
```

```text
dphi_out/dQ =
  K_out(i) * |Q_out(i)| / (rho_global * M_out^2)
```

## 4.14 导数下限

所有边的导数最后都会被限制为：

```matlab
dphi_dQ = max(abs(dphi_dQ), 1e-12);
```

通用求解器还会再用 `R_floor` 做下限处理。这样每条边都能得到有限导纳：

```text
G_edge = 1 / R_edge
```

## 4.15 `aux` 诊断输出

`aux` 保存压降函数内部计算量，主要包括：

| 字段 | 含义 |
|------|------|
| `Q_in/Q_entry/Q_mid/Q_mid_post/Q_exit/Q_out` | 分块后的流量 |
| `u_in/u_entry_pre/u_mid_pre/u_mid_post/u_exit_post/u_out` | 各段速度 |
| `delta_P_mom` | 中间段动量修正 |
| `phi_mid_loss` | 中间段耗散压降 |
| `rho_pre/rho_post/mu_pre/mu_post` | pre/post 物性 |
| `Re_*` | 各段雷诺数 |
| `rmf_in/rmf_out` | 歧管沿程摩擦系数 |
| `rml_in/rml_out` | 歧管局部损失系数 |
| `rx_in/rx_out` | 通道入口/出口转弯损失系数 |
| `rx_f_* / rx_l_*` | 通道两相压降系数 |

这些量主要用于调试和文档验证，不直接进入通用求解器。

# 第五部分：`transient_air_implicit.m` 通用隐式求解器

## 5.1 函数接口

通用求解器接口为：

```matlab
[t_hist, P_hist, Q_hist, info] = transient_air_implicit( ...
    net, P_nodes_0, Q_edges_0, edge_dP_fn, P_inlet_fn, P_outlet_fn, ...
    i_current_fn, dt, t0, t_end, options)
```

三阶段通过包装函数传入：

```matlab
edge_dP_fn = @(Q_edges, net_local, q_o2, q_h2o) ...
    compute_edge_dP_step3(Q_edges, net_local, q_o2, q_h2o);
```

所以通用求解器不需要知道三阶段的边类型，只要求 `edge_dP_fn` 返回 `phi` 和 `dphi_dQ`。

## 5.2 选项和反应速率函数

默认选项为：

| 选项 | 默认值 | 含义 |
|------|--------|------|
| `max_iter` | `30` | 每个时间步最大 Picard 迭代次数 |
| `tol_P` | `1e-6` | 压力迭代收敛阈值 |
| `tol_Q` | `1e-10` | 流量迭代收敛阈值 |
| `relaxation` | `1.0` | Picard 松弛系数 |
| `R_floor` | `1e-12` | 边阻力斜率下限 |
| `verbose` | `false` | 是否打印每步诊断 |

如果 `options.reaction_rate_fn` 存在，求解器使用该函数计算反应速率；否则使用：

```text
reaction_rate_fn(t) = compute_air_reaction_rates(i_current_fn(t))
```

因此测试脚本可以通过自定义 `reaction_rate_fn` 实现 `qO2 off` 场景。

## 5.3 流容优先级

求解器按以下优先级确定内部节点流容：

```matlab
if isfield(net, 'C_reduced') && ~isempty(net.C_reduced)
    C_vec = net.C_reduced(:);
elseif isfield(net, 'C_node') && ~isempty(net.C_node)
    C_vec = net.C_node(interior_nodes);
else
    C_vec = net.V_node(interior_nodes) ./ (R_sp * T_cell);
end
```

三阶段初始化已经写入 `net.C_reduced`，所以求解器直接使用固定流容。

时间离散中使用：

```text
Cdt = C_vec / dt
Cmat = diag(Cdt)
```

## 5.4 控制方程

内部节点压力满足 Backward Euler 质量方程：

```text
C/dt * (P_int^{k+1} - P_int^k)
  = N * Q^{k+1} - reaction_sink
```

其中：

```text
reaction_sink = reaction_sink_selector * q_o2
```

边方程为：

```text
A_int^T P_int + A_bd^T P_bd + phi(Q) = 0
```

这里 `P_bd` 是当前时间步的入口和出口边界压力：

```text
P_bd = [P_inlet_fn(t_next); P_outlet_fn(t_next)]
```

## 5.5 Picard 导纳线性化

在 Picard 当前迭代点 `Q_iter`，压降函数返回：

```text
phi0 = phi(Q_iter)
R_edge = dphi_dQ(Q_iter)
G_edge = 1 / R_edge
```

程序构造：

```text
I0 = Q_iter - G_edge .* phi0
```

边方程近似为：

```text
Q = -G_edge .* (A_int^T P_int + A_bd^T P_bd) + I0
```

写成矩阵形式：

```text
Q = Bq * P_int + bq
```

其中：

```text
Bq = -diag(G_edge) * A_int^T
bq = I0 - G_edge .* (A_bd^T * P_bd)
```

将其代入 Backward Euler 质量方程：

```text
Cdt .* P_int_new - N * Bq * P_int_new
  = Cdt .* P_int_old + N * bq - reaction_sink
```

因此线性系统为：

```text
lhs = Cmat - N * Bq
rhs = Cdt .* P_int_old + N * bq - reaction_sink
P_int_new = lhs \ rhs
Q_new = Bq * P_int_new + bq
```

这是三阶段每个时间步内部真正求解的代数系统。

## 5.6 松弛和收敛判据

如果 `relaxation < 1.0`，程序对 Picard 新解做松弛：

```text
P_int_new = relaxation * P_int_new
            + (1 - relaxation) * P_int_iter

Q_new = relaxation * Q_new
        + (1 - relaxation) * Q_iter
```

收敛误差为：

```text
err_P = max(abs(P_int_new - P_int_iter))
err_Q = max(abs(Q_new - Q_iter))
```

满足：

```text
err_P < tol_P 且 err_Q < tol_Q
```

时停止当前时间步 Picard 迭代。

## 5.7 残差诊断

每个时间步结束后，程序重新计算最终压降：

```matlab
[phi_final, ~] = edge_dP_fn(Q, net, q_o2, q_h2o);
```

质量残差：

```text
continuity_residual =
  Cdt .* (P_new - P_old) - (N * Q - reaction_sink)
```

边方程残差：

```text
edge_residual =
  A_int^T P_int + A_bd^T P_bd + phi_final
```

`info` 中保存：

| 字段 | 含义 |
|------|------|
| `iter_hist` | 每个时间步 Picard 迭代次数 |
| `err_P_hist` | 每步最终压力迭代变化 |
| `err_Q_hist` | 每步最终流量迭代变化 |
| `continuity_residual_inf_hist` | 每步质量方程无穷范数残差 |
| `edge_residual_inf_hist` | 每步边方程无穷范数残差 |
| `max_iter_used` | 最大 Picard 迭代次数 |
| `mean_iter_used` | 平均 Picard 迭代次数 |
| `max_continuity_residual_inf` | 最大质量残差 |
| `max_edge_residual_inf` | 最大边方程残差 |
| `C_vec` | 本次求解实际使用的内部节点流容 |

# 第六部分：`transient_air_step3_implicit.m` 包装层

## 6.1 包装函数作用

三阶段包装函数为：

```matlab
[t_hist, P_hist, Q_hist, info] = transient_air_step3_implicit( ...
    net, P_nodes_0, Q_edges_0, P_inlet_fn, P_outlet_fn, ...
    i_current_fn, dt, t0, t_end, options)
```

它只做两件事：

1. 定义三阶段专用边压降函数句柄：

   ```matlab
   edge_dP_fn = @(Q_edges, net_local, q_o2, q_h2o) ...
       compute_edge_dP_step3(Q_edges, net_local, q_o2, q_h2o);
   ```

2. 调用通用求解器：

   ```matlab
   transient_air_implicit(..., edge_dP_fn, ...)
   ```

因此三阶段求解器的接口与其他阶段保持一致，差异集中在 `net` 和 `compute_edge_dP_step3`。

# 第七部分：`test_transient_air_step3.m` 验证脚本

## 7.1 工况初始化

测试脚本设置：

```text
n = 350
i_current = 10000 A/m2
A_act = 0.034925 m2
P_inlet_ca = 2 * 101325 Pa
RH_cathode = 0.5
Stoich_air_in = 1.8
T_cell = 353.15 K
nch_gas = 115
width_ca = [0.5, 95, 95] * 1e-3
height_ca = [0.4, 40, 25] * 1e-3
```

饱和蒸气压按温度经验式计算：

```text
P_sat_in =
  10^(1.4454e-7*T_c^3 - 9.1837e-5*T_c^2 + 0.02953*T_c - 2.1794)
  * 101325
```

其中：

```text
T_c = T_cell - 273.15
```

## 7.2 求解器选项

三阶段测试使用：

```text
max_iter = 80
tol_P = 1e-5
tol_Q = 1e-10
relaxation = 0.75
dt = 1e-3
t_end = 0.08
```

边界和电流函数为：

```text
P_inlet_fn(t)  = P_inlet_ca
P_outlet_fn(t) = init.P_out_boundary_ss
i_current_fn(t)= i_current
```

## 7.3 Test 1：零扰动恢复

零扰动测试保持入口压力、出口压力和电流不变，检查初始稳态是否能被隐式求解器保持。脚本检查：

```text
max |Q_entry - Q_entry_ss|
max |Q_mid   - Q_mid_ss|
max |Q_exit  - Q_exit_ss|
max |P_pre   - P_pre_ss|
max |P_post  - P_post_ss|
```

并检查三类质量关系：

```text
pre_balance_err  = max |Q_entry - Q_mid|
post_balance_err = max |Q_mid - Q_exit - q_o2|
shared_inlet_err = max |draw_from_inlet - 2 * Q_entry|
```

其中：

```text
draw_from_inlet(i) = Q_in(i) - Q_in(i+1)
draw_from_inlet(n) = Q_in(n)
```

这些检查对应三阶段连续性方程和共用进气 sink。

## 7.4 Test 2：入口压力阶跃

入口压力阶跃函数为：

```text
P_inlet_step_fn(t) =
  P_inlet_ca + 0.02 * 101325 * (t >= 0.02)
```

脚本记录：

```text
Picard max/mean iters
max mass residual
max edge residual
min Q_exit
```

并绘制入口 T 压力、pre/post 控制体压力和通道流量响应。

## 7.5 Test 3：出口压力阶跃

出口压力阶跃函数为：

```text
P_outlet_step_fn(t) =
  init.P_out_boundary_ss - 0.01 * 101325 * (t >= 0.02)
```

脚本同样输出 Picard 迭代次数、质量残差、边残差和最小出口段流量，并绘制出口 T 压力与出口歧管流量响应。

## 7.6 Test 4：关闭氧气消耗

测试脚本通过自定义反应函数关闭 `qO2`：

```matlab
opts_no_o2.reaction_rate_fn = @(t) zero_air_reaction_rates();
```

其中：

```matlab
function [q_o2, q_h2o] = zero_air_reaction_rates()
q_o2 = 0;
q_h2o = 0;
end
```

该测试检查：

```text
max |Q_entry - Q_mid|
max |Q_mid - Q_exit|
```

当 `q_o2 = 0` 时，三段通道在稳态下应趋于同一质量流量。脚本为该场景使用更强松弛：

```text
relaxation = 0.5
max_iter = 120
tol_P = 1e-4
tol_Q = 1e-9
```

## 7.7 绘图输出

测试脚本生成三类图：

1. 零扰动最终分布：
   - `Q_entry/Q_mid/Q_exit`
   - `P_inlet_T`
   - `P_pre/P_post`
   - `P_out_T`

2. 入口压力阶跃响应：
   - cell 1、中间 cell、cell n 的入口 T 压力
   - cell 1 和 cell n 的 pre/post 压力
   - 典型通道边流量

3. 出口压力阶跃响应和求解器诊断：
   - 出口 T 压力
   - 出口歧管流量
   - Picard 迭代次数
   - `err_P/err_Q`
   - 质量残差和边方程残差

# 第八部分：变量和索引汇总

## 8.1 三阶段节点压力

| 变量 | 索引 | 含义 |
|------|------|------|
| `P_nodes(1)` | `1` | 入口边界压力 |
| `P_nodes(net.inlet_T_nodes(i))` | `i+1` | 第 `i` 个入口 T 节点压力 |
| `P_nodes(net.pre_nodes(i))` | `n+1+i` | 第 `i` 个反应前控制体压力 |
| `P_nodes(net.post_nodes(i))` | `2n+1+i` | 第 `i` 个反应后控制体压力 |
| `P_nodes(net.boundary_nodes(2))` | `3n+2` | 出口边界压力 |
| `P_nodes(net.outlet_T_nodes(i))` | `3n+2+i` | 第 `i` 个出口 T 节点压力 |

## 8.2 三阶段边流量

| 变量 | 索引 | 含义 |
|------|------|------|
| `Q_edges(net.inlet_edge_indices(i))` | `i` | 入口歧管第 `i` 段流量 |
| `Q_edges(net.ch_entry_edge_indices(i))` | `n+i` | 通道入口段流量 `Q_entry(i)` |
| `Q_edges(net.ch_mid_edge_indices(i))` | `2n+i` | 中间段反应前流量 `Q_mid(i)` |
| `Q_edges(net.ch_exit_edge_indices(i))` | `3n+i` | 通道出口段流量 `Q_exit(i)` |
| `Q_edges(net.outlet_edge_indices(i))` | `4n+i` | 出口歧管第 `i` 段流量 |

## 8.3 三阶段连续性方程展开

对第 `i` 个 cell，忽略首末歧管边的边界特殊项后，三阶段内部方程可写为：

```text
入口 T：
C_inT(i) dP_inT(i)/dt
  = Q_in(i) - Q_in(i+1) - 2 Q_entry(i)

反应前控制体：
C_pre(i) dP_pre(i)/dt
  = Q_entry(i) - Q_mid(i)

反应后控制体：
C_post(i) dP_post(i)/dt
  = Q_mid(i) - Q_exit(i) - q_o2

出口 T：
C_outT(i) dP_outT(i)/dt
  = Q_exit(i) + Q_out(i+1) - Q_out(i)
```

对于末端或边界节点，`Q_in(i+1)` 或 `Q_out(i+1)` 按实际边连接缺省。

## 8.4 三阶段压降方程组

边压降方程统一写为：

```text
P_from(e) - P_to(e) = phi_e(Q_e)
```

五类边分别为：

```text
P_in_boundary / P_inlet_T 之间：入口歧管压降
P_inlet_T(i) - P_pre(i)：入口段通道压降
P_pre(i) - P_post(i)：中间段通道压降，含动量修正
P_post(i) - P_out_T(i)：出口段通道压降
P_out_T(i) / P_out_boundary 或 P_out_T(i-1) 之间：出口歧管压降
```

# 附录 A：函数调用关系

```text
test_transient_air_step3
  |
  |-- build_air_network_step3
  |
  |-- initialize_air_step3
  |     |
  |     |-- reconstruct_air_steady_common
  |     |     |
  |     |     |-- flow_u_air_in
  |     |     |-- compute_air_reaction_rates
  |     |
  |     |-- compute_air_mixture_R_sp
  |     |-- compute_edge_dP_step3
  |
  |-- transient_air_step3_implicit
        |
        |-- transient_air_implicit
              |
              |-- compute_air_mixture_R_sp
              |-- compute_air_reaction_rates
              |-- compute_edge_dP_step3
                    |
                    |-- calculate_friction_co
                    |-- calculate_friction_xiu
                    |-- calculate_R_s_in
                    |-- calculate_R_s_out
                    |-- calculate_R_c_in
                    |-- calculate_R_c_out
                    |-- TP_mutiplier
```

# 附录 B：本阶段边界和后续扩展接口

## B.1 当前阶段已经固定的实现边界

当前代码固定了以下实现选择：

| 项目 | 当前实现 |
|------|----------|
| 拓扑 | `4n+2` 节点、`5n` 边 |
| 时间推进 | Backward Euler |
| 非线性处理 | Picard 导纳线性化 |
| 反应位置 | `pre CV -> post CV` 界面，连续性中在 post CV 扣 `q_o2` |
| 气相水 | `q_h2o` 不进质量源，只进两相压降接口 |
| 物性 | pre/post 字段分开，当前赋同一全局物性 |
| 流容 | 初始化时固定 `C_node/C_reduced` |
| 动量项 | 参与 `phi`，不参与中间边导纳斜率 |

## B.2 后续组分版本可替换的位置

后续若加入真实组分守恒，最直接的替换位置是：

| 位置 | 当前写法 | 后续可替换内容 |
|------|----------|----------------|
| `initialize_air_step3.m` | `rho_pre/rho_post = Mix_dens` | 根据反应前后 `O2/N2/H2O` 组成计算密度 |
| `initialize_air_step3.m` | `R_sp_pre/R_sp_post = R_sp` | 根据局部混合摩尔质量计算 `R_sp` |
| `compute_edge_dP_step3.m` | 从 `net` 读取固定物性 | 可改为按当前压力和组分更新物性 |
| `transient_air_implicit.m` | 只求压力状态 | 若加入组分储量，需要扩展状态方程，不再只是压力网络 |

当前文档只解释已有代码，不把这些后续扩展写成已实现功能。
