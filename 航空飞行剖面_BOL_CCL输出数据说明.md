# 航空飞行剖面 BOL 仿真与 CCL 输出数据说明

## 1. 文档范围

本文说明当前航空飞行剖面测试脚本生成的阴极催化层（CCL）输入数据、全堆功率数据、文件结构和使用约定。

当前脚本只运行一次不考虑 ECSA 衰退的初始寿命状态（BOL）飞行任务，用于：

1. 生成所选多片单体的 CCL 退化驱动数据，用于并行衰退仿真。
2. 保存同一次任务的全堆电压、功率和流动边界数据。
3. 为后续独立开展的 CCL 衰退计算和退化后性能重算提供基准。

当前脚本不执行 CCL 状态积分，不在 20 min 任务内更新 ECSA，也不计算退化后功率曲线。

涉及的主要程序为：

- [`test_pemfc_transient_aviation_profile_v1.m`](test_pemfc_transient_aviation_profile_v1.m)：20 min BOL 飞行剖面入口脚本。
- [`test_pemfc_transient_aviation_profile_all_ccl_cells_v1.m`](test_pemfc_transient_aviation_profile_all_ccl_cells_v1.m)：350片单体CCL数据输出入口脚本。
- [`run_pemfc_transient_aviation_profile_v1.m`](run_pemfc_transient_aviation_profile_v1.m)：工况函数、瞬态求解、表格整理、检查和文件保存。
- [`Pemfc_process_transient_v1.m`](Pemfc_process_transient_v1.m)：瞬态时间步循环和历史记录。
- [`Output_V.m`](Output_V.m)：电压损失、CCL 层平均状态和局部气体浓度计算。

## 2. 脚本运行方法

在 MATLAB 中进入 `stack - aviation` 目录并运行：

```matlab
test_pemfc_transient_aviation_profile_v1
```

若要输出350片单体逐时刻的CCL数据，运行：

```matlab
test_pemfc_transient_aviation_profile_all_ccl_cells_v1
```

入口脚本开头统一设置总仿真时间和全局时间步：

```matlab
SIMULATION_END_TIME_S = 20 * 60;
SIMULATION_TIME_STEP_S = 1.0;
```

因此，默认时间序列为：

```text
t = 0, 1, 2, ..., 1200 s
```

总计 `1201` 个时间点。程序每隔 `10 s` 仿真时间使用 `fprintf` 输出一次进度，包括当前时间、完成百分比、时间步、电堆电压和净功率。进度打印不改变保存数据。

## 3. 当前航空飞行剖面

### 3.1 固定运行条件

| 参数 | 当前数值 | 单位/说明 |
|---|---:|---|
| 单体数量 | 350 | 片 |
| CCL 输出单体 | `[1 40 80 120 160 175 220 265 310 350]` | 初期10片并行衰退样本；可通过 `cfg.ccl_cell_ids` 扩展到全堆 |
| 阴极入口温度 | 348.15 | K，即 75 °C |
| 阳极入口温度 | 348.15 | K，即 75 °C |
| 冷却液入口温度 | 348.15 | K，即 75 °C |
| 电堆初始温度 | 353.15 | K，即 80 °C |
| 阴极入口相对湿度 | 1.0 | 饱和 |
| 阳极入口相对湿度 | 1.0 | 饱和 |
| 阴极目标过量比 | 1.6 | 空气侧 |
| 阳极目标过量比 | 1.6 | 氢气侧 |
| 冷却液体积流量 | 900 | L/min，恒定并启用网络缓存 |
| 气体边界模式 | mixed | 给定入口压力和目标入口流量，求解出口压力 |
| 压力基准 | absolute | 所有入口压力均为绝对压力 |
| 压气机 | 关闭 | `P_compressor_W=0` |
| EIS | 不启用 | 当前任务不含 EIS 段 |
| ECSA 衰退 | 不启用 | 350 片单体的 ECSA 因子均为 1 |

### 3.2 分阶段工况

| 时间范围 | `flight_phase` | 电流密度 | 阳极入口压力 | 阴极入口压力 |
|---|---|---|---|---|
| `0 ≤ t < 180 s` | `ground_prepare` | 1.0 A/cm² | 270 kPa | 250 kPa |
| `180 ≤ t < 210 s` | `takeoff_ramp` | 以 1 A/cm²/min 从 1.0 线性升至 1.5 A/cm² | 270 kPa | 250 kPa |
| `210 ≤ t < 240 s` | `takeoff_hold` | 1.5 A/cm² | 270 kPa | 250 kPa |
| `240 ≤ t < 960 s` | `climb` | 以 0.05 A/cm²/min 从 1.5 线性降至 0.9 A/cm² | 以 5 kPa/min 降至 210 kPa | 以 5 kPa/min 降至 190 kPa |
| `960 ≤ t ≤ 1200 s` | `cruise` | 0.9 A/cm² | 210 kPa | 190 kPa |

各阶段切换时间均位于 1 s 时间网格上，不需要额外插值得到阶段端点。

## 4. 总体调用和数据流

```text
入口脚本设置 t_end、dt 和保存选项
  -> 构造电流密度、阴极压力和阳极压力随时间的函数
  -> 瞬态流动网络按 mixed 边界求解
  -> 恒定冷却网络复用初始化缓存
  -> Output_V 计算预测电压
  -> Output_T 更新 MEA 温度
  -> Output_V 使用更新温度进行最终校正
  -> 从最终校正状态提取 CCL 层平均变量
  -> 将 cfg.ccl_cell_ids 指定单体的 CCL 数据写入 hist.ccl
  -> 整理 stack_table 和 ccl_table
  -> 保存 MAT、全堆 CSV 和 CCL CSV
```

CCL 时间历史来自每个时间步的最终电化学校正结果，不使用热更新之前的预测器结果。

## 5. CCL 数据文件

### 5.1 文件粒度

默认 CCL 文件名后缀为：

```text
_ccl_cells.csv
```

每行表示“一个任务、一个时间点、一片单体”，主键粒度为
`mission_id + t_s + cell_id`。默认 20 min、1 s 时间步、10片样本下共有：

```text
1201 × 10 = 12010 行
```

同一时间点的10行按照 `cfg.ccl_cell_ids` 中的编号顺序排列。

全堆输出模式设置：

```matlab
cfg.ccl_cell_ids = 1:350;
```

此时 `hist.ccl` 的每个逐单体字段均为 `1201 × 350` 矩阵，长表共有：

```text
1201 × 350 = 420350 行
```

建议下游MATLAB并行衰退程序加载一次MAT文件，然后按列分配单体；不要由350个并行工作进程重复读取整份CSV。长表CSV主要用于跨软件交换和抽查。

### 5.2 字段总表

| 字段名 | 单位 | 代码定义/用途 |
|---|---:|---|
| `mission_id` | - | 当前为 `aviation_BOL_v1` |
| `t_s` | s | 相对本次任务开始的时间 |
| `flight_phase` | - | 当前飞行阶段 |
| `cell_id` | - | 当前行对应的单体编号 |
| `i_current_A_cm2` | A/cm² | 外部电流密度指令 |
| `V_cell_V` | V | 当前 `cell_id` 对应的单体工作电压 |
| `V_ccl_rhe_V` | V vs. RHE | 重构的 CCL 层平均阴极局部电位 |
| `eta_ohm_V` | V | 单体欧姆损失，按正损失量保存 |
| `eta_a_V` | V | 阳极活化损失，按正损失量保存 |
| `eta_c_V` | V | 阴极活化损失，按正损失量保存 |
| `E_thermo_V` | V | 局部热力学电压 |
| `V_ccl_identity_residual_V` | V | 两种 CCL 电位重构表达式的数值差 |
| `T_ccl_K` | K | CCL 层平均温度 |
| `RH_ccl_frac` | 0–1 | 截断到 `[0,1]` 的 CCL 层平均相对湿度，作为第一版 CCL 输入 |
| `RH_ccl_unclipped_frac` | - | 未截断的 CCL 层平均相对湿度诊断值 |
| `pO2_ccl_Pa` | Pa | CCL 层平均氧分压 |
| `pH2_acl_Pa` | Pa | ACL 层平均氢分压，用于 Pt²⁺膜侧边界 |
| `C_O2_ccl_mol_m3` | mol/m³ | CCL 层平均氧浓度 |
| `C_H2_acl_mol_m3` | mol/m³ | ACL 层平均氢浓度 |
| `lambda_ccl` | - | CCL 离聚物层平均含水量 |
| `s_ccl` | 0–1 | CCL 孔隙内液态水饱和度 |
| `ECSA_factor_cell` | - | 本次 BOL 任务固定为 1 |

### 5.3 第一阶段 CCL 直接输入

当前第一阶段 CCL 计算使用的主要时间序列为：

```text
t_s
V_ccl_rhe_V
T_ccl_K
RH_ccl_frac
pO2_ccl_Pa
pH2_acl_Pa
```

其中 `pO2_ccl_Pa` 和 `pH2_acl_Pa` 用于随飞行工况更新 Pt²⁺输运边界。`lambda_ccl`、`s_ccl`、氧浓度和氢浓度同时保存，作为水状态、局部传质和后续模型扩展的诊断数据。

## 6. CCL 变量的空间定义和公式

### 6.1 CCL 局部电位

程序不直接求解 CCL 固相电势和离聚物相电势之差，而是按已确认的方式重构：

$$
V_{\mathrm{CCL}}
=V_{\mathrm{cell}}+\eta_{\mathrm{ohm}}+\eta_a
$$

代码中的单体电压满足：

$$
V_{\mathrm{cell}}
=E_{\mathrm{thermo}}
-\eta_{\mathrm{ohm}}
-\eta_a
-\eta_c
$$

因此也有：

$$
V_{\mathrm{CCL}}
=E_{\mathrm{thermo}}-\eta_c
$$

`V_ccl_identity_residual_V` 保存这两种表达式的差：

$$
r_{V,\mathrm{CCL}}
=\left(V_{\mathrm{cell}}+\eta_{\mathrm{ohm}}+\eta_a\right)
-\left(E_{\mathrm{thermo}}-\eta_c\right)
$$

### 6.2 CCL 层平均温度

`T_all` 的相关界面索引为：

- `T_all(:,2)`：CMPL–CCL 界面温度。
- `T_all(:,3)`：CCL–PEM 界面温度。

CCL 层平均温度定义为：

$$
T_{\mathrm{CCL}}
=\frac{T_{\mathrm{CMPL-CCL}}+T_{\mathrm{CCL-PEM}}}{2}
$$

即：

```matlab
T_ccl = 0.5 * (T_all(:,2) + T_all(:,3));
```

### 6.3 CCL 层平均相对湿度

`C_vap(:,4)` 是 `Get_C_vap` 已计算的 CCL 层平均水蒸气浓度。程序先按 CCL 层平均温度计算饱和蒸气压：

$$
P_{\mathrm{sat}}(T)
=10^{\left[
1.4454\times10^{-7}T_C^3
-9.1837\times10^{-5}T_C^2
+0.02953T_C
-2.1794
\right]}P_0
$$

其中 $T_C=T_{\mathrm{CCL}}-273.15$，$P_0=101325\ \mathrm{Pa}$。

未截断相对湿度为：

$$
RH_{\mathrm{CCL,raw}}
=\frac{C_{\mathrm{vap,CCL}}RT_{\mathrm{CCL}}}
{P_{\mathrm{sat}}(T_{\mathrm{CCL}})}
$$

第一版 CCL 输入采用：

$$
RH_{\mathrm{CCL}}
=\min\left(\max\left(RH_{\mathrm{CCL,raw}},0\right),1\right)
$$

未截断值仍保存为 `RH_ccl_unclipped_frac`，并同时保存 `s_ccl` 反映液态水状态。

### 6.4 CCL 氧分压

CCL 层平均氧浓度取 CCL 两侧浓度节点的平均：

$$
C_{O_2,\mathrm{CCL}}
=\frac{C_{O_2,3}+C_{O_2,4}}{2}
$$

氧分压为：

$$
p_{O_2,\mathrm{CCL}}
=C_{O_2,\mathrm{CCL}}RT_{\mathrm{CCL}}
$$

### 6.5 ACL 氢分压

ACL 层平均氢浓度取 ACL 两侧浓度节点的平均：

$$
C_{H_2,\mathrm{ACL}}
=\frac{C_{H_2,3}+C_{H_2,4}}{2}
$$

ACL 层平均温度使用：

$$
T_{\mathrm{ACL}}
=\frac{T_{\mathrm{ACL-PEM}}+T_{\mathrm{AMPL-ACL}}}{2}
$$

氢分压为：

$$
p_{H_2,\mathrm{ACL}}
=C_{H_2,\mathrm{ACL}}RT_{\mathrm{ACL}}
$$

### 6.6 含水量和液态水饱和度

程序保存：

```matlab
lambda_ccl = lamda(:,1);
s_ccl = s_c(:,3);
```

其中 `lamda(:,1)` 对应 CCL 离聚物层平均含水量，`s_c(:,3)` 对应 CCL 孔隙内液态水饱和度。

## 7. ECSA 接口状态

性能模型已经预留逐单体 ECSA 向量接口：

```text
ECSA_factor_cell: 350 × 1
```

阴极交换电流项按以下方式修正：

$$
j_{0,c,i}
=120\exp\left[-7900\left(\frac{1}{T_i}-\frac{1}{353.15}\right)\right]
f_{\mathrm{ECSA},i}
$$

当前 BOL 航空脚本强制：

$$
f_{\mathrm{ECSA},i}=1,\qquad i=1,2,\ldots,350
$$

因此当前生成的飞行数据不包含 ECSA 衰退影响。该向量接口供后续独立性能衰退分析使用，本脚本不调用退化结果。

## 8. 全堆功率和边界数据文件

全堆文件名后缀为：

```text
_stack.csv
```

每行表示一个任务时间点。字段按用途分为以下几组。

### 8.1 任务与输入边界

```text
mission_id
t_s
flight_phase
i_current_A_cm2
P_inlet_air_Pa
P_inlet_h2_Pa
T_inlet_air_K
T_inlet_h2_K
RH_in_air_frac
RH_in_h2_frac
stoich_air_target
stoich_h2_target
Q_coolant_L_min
```

### 8.2 电压与功率

```text
V_stack_V
I_cell_A
I_system_A
P_stack_W
P_coolant_pump_W
P_compressor_W
P_net_W
V_cell_mean_V
V_cell_min_V
V_cell_max_V
CV_V_pct
T_mea_mean_K
T_mea_max_K
```

代码中的功率关系为：

$$
V_{\mathrm{stack}}=\sum_{i=1}^{350}V_i
$$

$$
I_{\mathrm{cell}}=jA_{\mathrm{act}}
$$

$$
I_{\mathrm{system}}=4I_{\mathrm{cell}}
$$

$$
P_{\mathrm{stack}}
=V_{\mathrm{stack}}I_{\mathrm{system}}
=4jA_{\mathrm{act}}\sum_{i=1}^{350}V_i
$$

压气机关闭，因此：

```text
P_compressor_W = 0
```

净功率仍扣除冷却泵功率。

### 8.3 混合边界诊断

```text
m_air_target_kg_s
m_air_actual_kg_s
stoich_air_boundary_target
stoich_air_boundary_actual
P_outlet_air_Pa
m_h2_target_kg_s
m_h2_actual_kg_s
stoich_h2_boundary_target
stoich_h2_boundary_actual
P_outlet_h2_Pa
```

这些字段用于检查目标入口流量是否实现，以及记录由混合边界流动网络求解得到的阴、阳极出口压力。

## 9. MAT 文件内容

默认 MAT 文件包含：

| 变量 | 内容 |
|---|---|
| `cfg` | 仿真时间、边界条件、保存设置和数据定义元信息 |
| `state` | 1200 s 时刻的完整瞬态状态 |
| `hist` | 原有全部瞬态历史字段以及新增的 `hist.ccl` |
| `stack_table` | 与 `_stack.csv` 一致的全堆时间表 |
| `ccl_table` | 与 `_ccl_cells.csv` 一致的多单体 CCL 长表 |
| `summary` | 任务能量、最低电压、最大 CV、CCL 重构残差和最低局部分压等摘要 |

入口脚本当前设置：

```matlab
cfg.save_full_history = true;
cfg.save_full_network_state = true;
```

因此原有单体电压、MEA 温度、气体压力/流量、冷却液分配、边界诊断、求解器信息、时间统计、诊断信息以及完整网络节点/边历史均保留。完整 20 min MAT 文件的数据量会明显大于两个 CSV 文件。

## 10. 周期首尾拼接约定

当前元信息明确记录：

```text
cycle_repeat_mode = direct_end_to_start_concatenation
```

CCL 模型重复任务时，直接将 1200 s 任务末端与下一次任务的 0 s 起点拼接，不设置允许阈值，不增加停机、下降、着陆或过渡段。

当前首尾边界分别为：

| 位置 | 电流密度 | 阳极入口压力 | 阴极入口压力 |
|---|---:|---:|---:|
| 周期起点 | 1.0 A/cm² | 270 kPa | 250 kPa |
| 周期终点 | 0.9 A/cm² | 210 kPa | 190 kPa |

该首尾差异按当前约定保留，后续版本再单独修改周期过渡过程。

## 11. 数据检查

航空脚本在保存前执行以下检查：

1. 最终时间必须等于配置的 `t_end_s`。
2. CCL 历史的单体编号及顺序必须与 `cfg.ccl_cell_ids` 一致。
3. CCL 长表行数必须等于时间点数乘以所选单体数，每个时间点必须包含全部所选单体。
4. 本次 BOL 运行的全部 ECSA 因子必须等于 1。
5. CCL 数值必须为实数和有限数。
6. `RH_ccl_frac` 必须位于 `[0,1]`。
7. `pO2_ccl_Pa` 和 `pH2_acl_Pa` 必须保持为正。
8. `V_ccl_identity_residual_V` 的最大绝对值不得超过 `1e-10 V`。
9. 电堆总功率和净功率必须为有限数。

当前已完成的开发验证包括：

- 混合边界回归。
- 1 s 时间步短时动态运行。
- 每 10 s 进度输出。
- 飞行阶段端点工况检查。
- MAT、全堆 CSV 和 CCL CSV 保存流程。
- CCL 电位重构恒等式检查。
- 逐单体 ECSA 向量接口检查。
- 恒定 900 L/min 冷却网络缓存复用检查。

完整 20 min、350 片正式数据文件需要在运行入口脚本后生成。

## 12. 输出目录和文件命名

默认输出目录为：

```text
stack - aviation/aviation_profile_results/
```

文件名包含任务类型、总仿真秒数、时间步和时间戳，例如：

```text
aviation_BOL_1200s_dt_1_YYYYMMDD_HHMMSS.mat
aviation_BOL_1200s_dt_1_YYYYMMDD_HHMMSS_stack.csv
aviation_BOL_1200s_dt_1_YYYYMMDD_HHMMSS_ccl_cells.csv
```

其中 MAT 文件保留完整状态和历史，两个 CSV 分别用于全堆功率/边界分析和所选多片单体的 CCL 并行退化模型输入。
