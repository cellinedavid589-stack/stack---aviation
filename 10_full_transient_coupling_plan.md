# 整体瞬态 PEMFC 耦合模型实施方案

## 目标

本文固定整体瞬态模型第一版的实施框架。当前已经完成阴极空气三阶段瞬态子系统和阳极共用排气三阶段瞬态子系统。下一步目标不是一次性建立完整强耦合 DAE，而是先把已有气体瞬态网络、冷却液流动、单电池电化学模型和热模型接成一个可运行的整体瞬态计算流程。

第一版整体模型采用分区耦合：

```text
阴极空气流动：三阶段压力-流量瞬态网络
阳极氢气流动：三阶段压力-流量瞬态网络
冷却液流动：准稳态流阻网络
一维单电池模型：准稳态
热模型：先固定温度或接入现有稳态 Output_T，后续再瞬态化
```

本阶段的核心任务是打通接口、固定变量映射、建立时间推进主循环和验证流程。热容瞬态、冷却液温度输运、膜水含量动态、液水饱和度动态、压缩机/泵/阀动态均后移。

## 第一版固定假设

1. 使用统一全局时间步 `dt_global`。
2. 阴极空气和阳极氢气在每个全局时间步内各推进一次，内部步长等于 `dt_global`。
3. 冷却液流动不引入压力流容，按准稳态流阻网络计算。
4. 一维电化学模型 `Output_V.m` 仍作为准稳态模型使用。
5. 第一小版热模型可固定 `T_mea/T_cell`，用于先验证流动-电化学接口。
6. 第二小版可接入现有稳态 `Output_T.m`，但该温度仍表示瞬时热平衡，不表示真实热惯性。
7. 反应源项由外部电流 `i_current(t)` 统一决定，气体瞬态网络和电化学模型都读取同一电流，不让 `Output_V` 反向改写耗气量。
8. 沿用现有 `global` 数据共享方式，不在第一版重构 `Output_V.m` 和 `Output_T.m` 的内部变量组织。

## 总体求解流程

整体驱动函数建议命名为：

```text
Pemfc_process_transient_v1.m
```

主流程为：

```text
输入工况和时间设置
  |
  |-- 初始化全局几何、物性、工况参数
  |
  |-- 初始化阴极空气三阶段网络
  |     build_air_network_step3
  |     initialize_air_step3
  |
  |-- 初始化阳极氢气三阶段网络
  |     build_hyd_network_out_step3
  |     initialize_hyd_out_step3
  |
  |-- 初始化冷却液准稳态流量
  |     flow_u_coolant_in
  |
  |-- 初始化温度、电压和历史数组
  |
  `-- 时间循环 k = 1 ... n_steps
        |
        |-- 读取 t_{k+1} 的输入工况
        |-- 推进阴极空气瞬态网络
        |-- 推进阳极氢气瞬态网络
        |-- 更新冷却液准稳态分配
        |-- 将流动网络状态映射到 cell 级变量
        |-- 调用一维单电池准稳态模型
        |-- 更新热模型或保持温度固定
        |-- 计算输出指标并保存历史
```

第一版采用显式分区耦合，即同一时间步内不做全局 Picard：

```text
上一时刻温度/物性 -> 流动
新流动状态 -> 电化学
新电化学结果 -> 热模型
```

后续如果温度-物性-流量耦合过强，再加入全局 Picard。

## 输入接口

第一版先支持常值输入，内部统一包装成时间函数。建议驱动函数输入包括：

```matlab
I_test
P_inlet_cathode_test
P_inlet_anode_test
Q_coolant_in_test
RH_cathode_test
RH_anode_test
Stoich_air_in_test
Stoich_hyd_in_test
t_end
dt_global
options
```

其中：

| 输入 | 含义 |
|------|------|
| `I_test` | 电流密度或电流工况，第一版可先沿用旧模型的 `i_current` 赋值方式 |
| `P_inlet_cathode_test` | 阴极入口压力 |
| `P_inlet_anode_test` | 阳极入口压力 |
| `Q_coolant_in_test` | 冷却液入口体积流量，单位沿用旧模型 L/min |
| `RH_cathode_test` | 阴极入口相对湿度 |
| `RH_anode_test` | 阳极入口相对湿度 |
| `Stoich_air_in_test` | 阴极入口化学计量比参考值 |
| `Stoich_hyd_in_test` | 阳极入口化学计量比参考值 |
| `t_end` | 瞬态仿真结束时间 |
| `dt_global` | 全局同步时间步 |
| `options` | 求解器、热模型、输出控制选项 |

后续扩展到阶跃或任意时间序列时，建议支持函数句柄：

```matlab
inputs.i_current_fn(t)
inputs.P_cathode_in_fn(t)
inputs.P_anode_in_fn(t)
inputs.Q_coolant_in_fn(t)
inputs.T_air_in_fn(t)
inputs.T_hyd_in_fn(t)
inputs.T_coolant_in_fn(t)
```

## 状态结构

整体状态建议使用结构体组织，避免主循环中变量散落。

```matlab
state.t

state.air.P_nodes
state.air.Q_edges
state.air.net
state.air.init

state.hyd.P_nodes
state.hyd.Q_edges
state.hyd.net
state.hyd.init

state.coolant.m_cell
state.coolant.m_manifold
state.coolant.delt_P

state.thermal.T_mea
state.thermal.T_cell
state.thermal.T_in_air
state.thermal.T_in_hyd
state.thermal.T_in_coolant

state.elec.V
state.elec.power_gross
state.elec.power_net
```

历史输出建议另设 `hist`：

```matlab
hist.t
hist.V
hist.T_mea
hist.T_cell
hist.air.P_nodes
hist.air.Q_edges
hist.hyd.P_nodes
hist.hyd.Q_edges
hist.coolant.m_cell
hist.metrics
hist.solver
```

若保存全部节点历史内存较大，可通过 `options.save_full_state` 控制：

```text
save_full_state = true  : 保存所有节点和边
save_full_state = false : 只保存关键 cell、最大/最小值和末端状态
```

## 边界条件

### 阴极空气

第一版沿用当前空气瞬态模型边界：

```text
入口边界：给定 P_cathode_in(t)
出口边界：给定 P_cathode_out(t)
```

初始化时：

```text
P_cathode_out(0) = air_init.P_out_boundary_ss
```

如果第一版没有外部背压阀或环境耦合，出口边界可保持初始化外部出口压力不变：

```matlab
P_air_outlet_fn = @(t) air_init.P_out_boundary_ss;
```

### 阳极氢气

第一版沿用阳极共用排气三阶段模型边界：

```text
入口边界：给定 P_anode_in(t)
出口边界：给定 P_anode_out(t)
```

初始化时：

```text
P_anode_out(0) = hyd_init.P_out_boundary_ss
```

暂不加入氢气循环、排氢阀和 purge 动态。

### 冷却液

冷却液流动沿用旧稳态边界：

```text
入口：给定总入口体积流量 Q_coolant_in(t)
出口：压力参考为 0
结果：计算流量分配和所需压降 delt_P_coolant
```

第一版每个全局时间步重新调用：

```matlab
[m_coolant, m_intake_coolant, delt_P_coolant] = flow_u_coolant_in(Q_coolant_in);
```

该处理表示：

```text
冷却液压力-流量关系准稳态
冷却液热输运和热容后续再做瞬态化
```

## 流动到 cell 级变量的映射

### 阴极压力映射

阴极三阶段每片 cell 有：

```text
P_air_pre(i)
P_air_post(i)
```

传给一维单电池模型的代表阴极压力采用：

```text
P_cathode_cell(i) = 0.5 * [P_air_pre(i) + P_air_post(i)]
```

对应 MATLAB 形式：

```matlab
P_cathode_cell = 0.5 * ( ...
    P_air(air_net.pre_nodes) + P_air(air_net.post_nodes));
```

该压力表示反应区平均气相压力。第一版不使用入口 T 压力或出口 T 压力作为反应压力。

### 阳极压力映射

阳极同理：

```text
P_anode_cell(i) = 0.5 * [P_hyd_pre(i) + P_hyd_post(i)]
```

MATLAB 形式：

```matlab
P_anode_cell = 0.5 * ( ...
    P_hyd(hyd_net.pre_nodes) + P_hyd(hyd_net.post_nodes));
```

### 阴极流量映射

阴极三阶段每片 cell 有：

```text
Q_air_entry(i)
Q_air_mid(i)
Q_air_exit(i)
```

热模型和整体输出使用的代表阴极质量流量为：

```text
m_cathode_cell(i) = 0.5 * [Q_air_entry(i) + Q_air_exit(i)]
```

其中：

```matlab
Q_air_entry = Q_air(air_net.ch_entry_edge_indices);
Q_air_exit  = Q_air(air_net.ch_exit_edge_indices);
m_cathode_cell = 0.5 * (Q_air_entry + Q_air_exit);
```

入口流量 `Q_air_entry` 可单独用于入口化学计量比或总进气量计算；平均流量用于单片热交换近似。

### 阳极流量映射

阳极代表质量流量为：

```text
m_anode_cell(i) = 0.5 * [Q_hyd_entry(i) + Q_hyd_exit(i)]
```

其中：

```matlab
Q_hyd_entry = Q_hyd(hyd_net.ch_entry_edge_indices);
Q_hyd_exit  = Q_hyd(hyd_net.ch_exit_edge_indices);
m_anode_cell = 0.5 * (Q_hyd_entry + Q_hyd_exit);
```

### 冷却液流量映射

冷却液沿用旧模型接口。`Output_T.m` 对第 `i` 片 cell 使用：

```matlab
Output_T(i, ...
    m_coolant(i), ...
    m_coolant(i+1), ...
    m_cathode_cell(i), ...
    m_anode_cell(i), ...
    m_intake_coolant(i+1), ...
    m_intake_air(i), ...
    m_intake_hyd(i), ...
    T_intake_coolant(i), ...
    T_intake_air(i), ...
    T_intake_hyd(i), ...
    V(i))
```

第一版需要明确 `m_intake_air` 和 `m_intake_hyd` 的来源：

- 阴极 `m_intake_air` 可由入口歧管边流量或入口 T 分流量重构。
- 阳极 `m_intake_hyd` 可由入口歧管边流量或入口 T 入口段流量重构。
- 为先打通接口，可优先使用现有稳态/瞬态初始化中的歧管流量字段，并在映射函数中集中处理。

## 对现有全局变量的写入

由于 `Output_V.m` 和 `Output_T.m` 当前大量依赖 `global`，整体耦合主循环需要在每个时间步映射后写入相关全局变量。

建议集中写一个辅助函数：

```text
update_global_coupling_variables(mapping, thermal_state, operating_inputs)
```

需要更新的关键量包括：

| 全局变量 | 来源 |
|----------|------|
| `P_in_c` 或阴极压力相关数组 | `P_cathode_cell` |
| `P_in_a` 或阳极压力相关数组 | `P_anode_cell` |
| `m_air` | `m_cathode_cell` 或与旧模型同名变量 |
| `m_hyd` | `m_anode_cell` |
| `m_coolant` | 冷却液准稳态结果 |
| `m_intake_air` | 阴极入口歧管映射 |
| `m_intake_hyd` | 阳极入口歧管映射 |
| `m_intake_coolant` | 冷却液准稳态结果 |
| `T_mea` | 当前热状态 |
| `T_cell` | `mean(T_mea)` 或固定温度 |
| `i_current` | 当前电流工况 |

这里需要在编码前核对 `Output_V.m` 中实际使用的是 `P_in_c/P_in_a`、`P_inlet_air/P_inlet_hyd` 还是其他压力数组，避免只写了新变量但旧模型未读取。

## 单个全局时间步任务

每个时间步从 `t_k` 推进到 `t_{k+1}`：

1. 读取或计算当前输入：

   ```text
   i_current(t_{k+1})
   P_cathode_in(t_{k+1})
   P_anode_in(t_{k+1})
   Q_coolant_in(t_{k+1})
   T_air_in(t_{k+1})
   T_hyd_in(t_{k+1})
   T_coolant_in(t_{k+1})
   ```

2. 推进阴极空气：

   ```matlab
   [~, P_air_step, Q_air_step, info_air] = transient_air_step3_implicit( ...
       air_net, P_air_old, Q_air_old, ...
       P_air_inlet_fn, P_air_outlet_fn, i_current_fn, ...
       dt_global, t_k, t_k + dt_global, air_opts);
   ```

   取末端状态：

   ```matlab
   P_air_new = P_air_step(end, :).';
   Q_air_new = Q_air_step(end, :).';
   ```

3. 推进阳极氢气：

   ```matlab
   [~, P_hyd_step, Q_hyd_step, info_hyd] = transient_hyd_out_step3_implicit( ...
       hyd_net, P_hyd_old, Q_hyd_old, ...
       P_hyd_inlet_fn, P_hyd_outlet_fn, i_current_fn, ...
       dt_global, t_k, t_k + dt_global, hyd_opts);
   ```

4. 更新冷却液准稳态流量：

   ```matlab
   [m_coolant, m_intake_coolant, delt_P_coolant] = ...
       flow_u_coolant_in(Q_coolant_in_current);
   ```

5. 由网络状态生成 cell 级映射：

   ```text
   P_cathode_cell, m_cathode_cell
   P_anode_cell,   m_anode_cell
   coolant mapping
   ```

6. 更新全局变量。

7. 调用一维电化学模型：

   ```matlab
   V_new = Output_V(T_mea_current);
   ```

8. 更新热模型：

   第一小版：

   ```text
   T_mea_new = T_mea_old
   T_cell_new = T_cell_old
   ```

   第二小版：

   ```text
   对每个 cell 调用 Output_T，得到准稳态 T_mea_new
   ```

9. 计算系统输出：

   ```text
   Outpower_gross = sum(V_new) * I 或沿用旧模型功率定义
   compressor power
   pump power
   net power
   voltage CV
   max temperature
   min stoich
   residual diagnostics
   ```

10. 保存历史并更新 `state`。

## 电化学模型接入边界

`Output_V.m` 第一版保持准稳态，输入仍是：

```matlab
V = Output_V(T_mea)
```

但调用前必须保证相关全局量已经被更新到当前时刻：

```text
压力：来自 pre/post 平均压力
入口湿度：来自当前工况
温度：来自当前热状态
电流：来自当前输入
化学计量比：来自当前流量映射
```

第一版不加入以下动态项：

```text
双电层电容
膜水含量动态
液态水饱和度动态
气体组分储量动态
```

这些仍由 `Output_V.m` 在每个时间步内准稳态迭代求解。

## 热模型接入边界

### 第一小版：固定温度

固定温度用于最早期接口验证：

```text
T_mea(i,t) = T_cell_initial
```

优点是能排除热反馈干扰，优先检查流动网络、电化学模型和数据映射。

### 第二小版：现有稳态热模型

接入现有 `Output_T.m`：

```text
当前流量 + 当前电压 + 当前入口温度 -> 当前稳态 T_mea
```

该阶段能恢复旧 `Pemfc_process.m` 中热-电-流耦合的基本逻辑，但温度响应仍没有热惯性。

### 第三小版：瞬态热容模型

后续将 `Output_T.m` 的稳态热阻平衡改造成：

```text
C_th(i) * [T_mea_new(i) - T_mea_old(i)] / dt =
    Q_gen(i)
  - Q_coolant(i)
  - Q_air(i)
  - Q_hyd(i)
  - Q_loss(i)
```

其中：

```text
C_th = 固体结构热容 + 局部液体热容 + 可选气体热容
```

冷却液温度输运后续可进一步写成：

```text
rho_coolant * V_coolant * cp * dT_coolant/dt =
    m_in * cp * T_in
  - m_out * cp * T_out
  + 从固体传入的热
```

该部分不纳入第一版整体接口打通任务。

## 建议新增文件

第一版整体耦合建议新增：

```text
Pemfc_process_transient_v1.m
test_pemfc_transient_coupling_v1.m
map_air_step3_to_cell.m
map_hyd_out_step3_to_cell.m
update_transient_global_variables.m
initialize_pemfc_transient_v1.m
step_pemfc_transient_v1.m
```

其中：

| 文件 | 作用 |
|------|------|
| `initialize_pemfc_transient_v1.m` | 统一初始化全局变量、三路流动状态、温度、电压、历史结构 |
| `map_air_step3_to_cell.m` | 阴极网络状态到 cell 级压力/流量映射 |
| `map_hyd_out_step3_to_cell.m` | 阳极网络状态到 cell 级压力/流量映射 |
| `update_transient_global_variables.m` | 把映射结果写回 `Output_V/Output_T` 所需的 global |
| `step_pemfc_transient_v1.m` | 执行一个全局时间步 |
| `Pemfc_process_transient_v1.m` | 用户入口函数和主循环 |
| `test_pemfc_transient_coupling_v1.m` | 整体耦合验证脚本 |

如果希望第一版文件数量更少，也可以先只新增主函数、两个映射函数和测试脚本；但建议保持 `step` 和 `initialize` 分离，便于后续加入全局 Picard 和热瞬态。

## 验证顺序

### Test 1：零扰动保持

固定入口压力、出口压力、电流、冷却液流量和温度，运行短时间：

```text
检查空气质量残差
检查氢气质量残差
检查 Q_air_exit ≈ Q_air_mid - qO2
检查 Q_hyd_exit ≈ Q_hyd_mid - qH2
检查温度固定或准稳态温度无异常跳变
```

### Test 2：电流阶跃

在 `t_step` 后改变电流：

```text
i_current = i0 -> i1
```

检查：

```text
qO2/qH2 随电流变化
阴极/阳极出口段流量响应
电压响应
局部化学计量比不为负
```

### Test 3：阴极入口压力阶跃

检查：

```text
空气入口歧管压力传播
空气通道流量变化
电压随阴极供氧变化
```

### Test 4：阳极入口压力阶跃

检查：

```text
氢气入口歧管压力传播
共用出口歧管质量平衡
阳极压力映射是否进入 Output_V
```

### Test 5：冷却液流量阶跃

第一版固定温度时只检查冷却液流量分配和压降更新；接入稳态热模型后再检查：

```text
冷却液流量增大 -> 稳态 T_mea 降低
冷却液流量减小 -> 稳态 T_mea 升高
```

### Test 6：与旧稳态模型对比

使用与 `Pemfc_process.m` 相同常值工况。若热模型接入稳态 `Output_T`，在长时间或零扰动下比较：

```text
平均电压
CV_V
T_max
Outpower_net
Q_cathode_in
空气/氢气/冷却液压降
```

由于新气体模型采用三阶段压降拆分和修正后的阳极出口处理，允许与旧稳态模型存在小差异，但应记录差异来源。

### Test 7：时间步敏感性

至少比较两个全局时间步：

```text
dt_global
dt_global / 2
```

检查关键输出曲线是否趋势一致：

```text
V(t)
Q_air_exit(t)
Q_hyd_exit(t)
T_mea(t)
```

## 后续扩展路线

第一版稳定后，再按以下顺序扩展：

1. 接入现有稳态热模型，恢复热-电-流准稳态耦合。
2. 将热模型改为瞬态热容模型。
3. 加入冷却液温度输运。
4. 引入全局 Picard 耦合：

   ```text
   同一时间步内反复：
   flow -> electrochem -> thermal -> property update
   ```

5. 加入阴极/阳极真实组分守恒，替换当前 pre/post 固定物性接口。
6. 加入压缩机、背压阀、氢气供给阀、排氢和水泵动态模型。
7. 再考虑 `Output_V.m` 内部膜水含量、液水饱和度、双电层等慢变量瞬态。

## 编码前需要再次核对的细节

编码前需要逐项核对：

1. `Output_V.m` 实际读取的阴极/阳极压力全局变量名称。
2. `Output_V.m` 实际读取的化学计量比或入口浓度变量名称。
3. `Output_T.m` 对 `m_cathode_total`、`m_anode_total`、`m_*_manifold` 的单位和物理含义。
4. 阴极总进气量 `Q_cathode_in` 在整体模型中是否仍按旧代码 `4*sum(m_air)` 计算，还是改用入口边界流量直接计算。
5. 阳极共用出口模型的 `m_intake_hyd` 应该用入口歧管边流量还是入口 T 到通道入口段流量。
6. 冷却液 `m_coolant(i+1)` 在 `Output_T` 中的索引是否要求 `n_coolant = n + 1` 形式。
7. `T_intake_air/T_intake_hyd/T_intake_coolant` 的沿堆更新逻辑是否从 `Pemfc_process.m` 抽成独立函数。

这些细节确定后即可开始编码第一版整体瞬态耦合骨架。
