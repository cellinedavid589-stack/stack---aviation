# `stack/` 代码关系地图：当前瞬态版与 `stack_v00/` 稳态基线

## 1. 文档目标、范围与判定口径

本文档基于当前磁盘源码重新建立 [`stack/`](../stack/) 与只读稳态基线 [`stack_v00/`](../stack_v00/) 的文件来源、调用关系、状态接口和后续命名方案。主要描述对象是 [`Pemfc_process_transient_v1.m`](../stack/Pemfc_process_transient_v1.m) 所组织的当前瞬态整体耦合版本；[`stack_v00/Pemfc_process.m`](../stack_v00/Pemfc_process.m) 只用于追踪稳态原理和代码来源。

本次分析范围与约束：

- 只分析 `stack/`、`stack_v00/` 和本文件；没有分析 `longtime test code/`、`normal newest code/`。
- 没有运行 MATLAB 仿真或长时间测试。
- `stack_v00/` 始终按只读基线处理。
- 旧文档只保留经当前源码复核后仍成立的结构；例如旧稿中的 `thermal_electric_coupling`、`picard_fixed_flow` 和若干当前不存在的测试文件均已删除。
- 当前 `AGENTS.md` 中的 `HZX_stack/` 是旧路径描述，不作为本次事实来源。

为区分证据强度，正文使用以下措辞：

- **代码明确实现**：可由函数签名、赋值、索引或调用语句直接确认。
- **根据代码推断**：由矩阵、公式或变量对应关系推得，但源码没有同名说明。
- **尚待确认**：代码能暴露接口或依赖，但不足以确认设计意图或仓库外用途。

文件关系分类采用：

| 分类 | 本文含义 |
|---|---|
| `UNCHANGED` | 与 `stack_v00/` 同名文件在归一化换行和 BOM 后内容相同；调用状态另列。 |
| `MODIFIED_PHYSICS` | 压降、局部阻力、动量项或其他物理关系相对稳态基线有实质修改。 |
| `MODIFIED_NUMERICS` | 求解、迭代、离散、缓存或收敛控制有实质修改。 |
| `TRANSIENT_NEW` | `stack/` 为当前瞬态版本新增的模块。 |
| `ADAPTER` | 在旧稳态/global 接口与新 network/state 之间转换。 |
| `EXPERIMENTAL` | Step1、Step2、RK4 或独立探索/诊断链，不在当前生产入口闭包。 |
| `OBSOLETE` | 当前目录静态搜索无生产或测试调用；不等于已获准删除。 |
| `UNKNOWN` | 仅凭本仓库不能确认是否由外部工具调用。 |

## 2. 版本结论摘要

代码盘点结果：

| 目录 | `.m` | `.mat` | 合计 | 角色 |
|---|---:|---:|---:|---|
| [`stack/`](../stack/) | 78 | 3 | 81 | 当前代码集合；瞬态生产主线、稳态遗留、实验和验证并存。 |
| [`stack_v00/`](../stack_v00/) | 31 | 3 | 34 | 原始稳态基线；其全部文件在 `stack/` 中均有同名对应。 |

归一化换行/BOM 后，31 个同名 `.m` 中有 28 个内容完全一致；3 个 `.mat` 的 SHA-256 完全一致。只有以下 3 个同名 `.m` 存在实质差异：

| 文件 | 分类 | 已确认变化 |
|---|---|---|
| [`flow_u_air_in.m`](../stack/flow_u_air_in.m) | `MODIFIED_PHYSICS` | 封闭末端由三点外推改为 `x=0` 阻力关联并补齐末段摩擦/支路项；通道动量项、闭环残差和相应系数符号修改。 |
| [`flow_u_hyd_out.m`](../stack/flow_u_hyd_out.m) | `MODIFIED_PHYSICS`，兼有数值变化 | 共用排气末端、动量项和闭环系数修改；内部收敛阈值 `e_limit` 从 `1e-6` 改为 `1e-4`。 |
| [`Output_V.m`](../stack/Output_V.m) | `MODIFIED_NUMERICS` | 新增 `legacy/cached_fast`、warm-start、饱和度界面缓存、缓存签名、可配置迭代参数和分阶段计时；函数签名保持不变。 |

因此，`stack/Pemfc_process.m` 等入口文件虽然自身为 `UNCHANGED`，在 `stack/` 中运行时仍会解析到上述修改后的依赖，不能据此认定整条稳态执行行为与 `stack_v00/` 完全相同。

## 3. 文件分类总表

### 3.1 `stack/` 当前文件分类

下表按当前瞬态生产入口的静态可达性分类。“生产”包括默认开启的条件路径；关闭相应 option 时可以跳过热、电、后处理或压缩机分支。

| 类别 | 文件 | 当前状态 |
|---|---|---|
| 瞬态入口与耦合 | [`Pemfc_process_transient_v1.m`](../stack/Pemfc_process_transient_v1.m)、[`initialize_pemfc_transient_v1.m`](../stack/initialize_pemfc_transient_v1.m)、[`step_pemfc_transient_v1.m`](../stack/step_pemfc_transient_v1.m) | 生产主线。 |
| Step3 拓扑 | [`build_air_network_step3.m`](../stack/build_air_network_step3.m)、[`build_hyd_network_out_step3.m`](../stack/build_hyd_network_out_step3.m) | 生产主线。 |
| 稳态初值到网络 | [`reconstruct_air_steady_common.m`](../stack/reconstruct_air_steady_common.m)、[`reconstruct_hyd_out_steady_common.m`](../stack/reconstruct_hyd_out_steady_common.m)、[`initialize_air_step3.m`](../stack/initialize_air_step3.m)、[`initialize_hyd_out_step3.m`](../stack/initialize_hyd_out_step3.m) | 生产主线，`ADAPTER`。 |
| 隐式气体求解 | [`transient_air_implicit.m`](../stack/transient_air_implicit.m)、[`transient_air_step3_implicit.m`](../stack/transient_air_step3_implicit.m)、[`transient_hyd_out_step3_implicit.m`](../stack/transient_hyd_out_step3_implicit.m) | 生产主线；前者实际为空气/氢气共用求解器。 |
| Step3 压降、反应和物性 | [`compute_edge_dP_step3.m`](../stack/compute_edge_dP_step3.m)、[`compute_edge_dP_hyd_out_step3.m`](../stack/compute_edge_dP_hyd_out_step3.m)、[`compute_air_reaction_rates.m`](../stack/compute_air_reaction_rates.m)、[`compute_hyd_reaction_rates.m`](../stack/compute_hyd_reaction_rates.m)、[`compute_air_mixture_R_sp.m`](../stack/compute_air_mixture_R_sp.m)、[`compute_hyd_mixture_R_sp.m`](../stack/compute_hyd_mixture_R_sp.m) | 生产主线。 |
| cell 映射与 global 桥 | [`map_air_step3_to_cell.m`](../stack/map_air_step3_to_cell.m)、[`map_hyd_out_step3_to_cell.m`](../stack/map_hyd_out_step3_to_cell.m)、[`update_transient_global_variables.m`](../stack/update_transient_global_variables.m) | 生产主线，`ADAPTER`。 |
| 稳态初值/准稳态复用 | [`flow_u_air_in.m`](../stack/flow_u_air_in.m)、[`flow_u_hyd_out.m`](../stack/flow_u_hyd_out.m)、[`flow_u_coolant_in.m`](../stack/flow_u_coolant_in.m) | 前两者仅用于气体初值；冷却液初始化和每步均调用。 |
| 热、电、最终后处理 | [`Output_T.m`](../stack/Output_T.m)、[`Output_V.m`](../stack/Output_V.m)、[`Post_Output_V.m`](../stack/Post_Output_V.m) | 生产条件路径；默认均启用。 |
| 阻力和物性叶函数 | [`calculate_friction_co.m`](../stack/calculate_friction_co.m)、[`calculate_friction_xiu.m`](../stack/calculate_friction_xiu.m)、[`calculate_R_c_in.m`](../stack/calculate_R_c_in.m)、[`calculate_R_c_out.m`](../stack/calculate_R_c_out.m)、[`calculate_R_s_in.m`](../stack/calculate_R_s_in.m)、[`calculate_R_s_out.m`](../stack/calculate_R_s_out.m)、[`TP_mutiplier.m`](../stack/TP_mutiplier.m)、[`physical_par_weg.m`](../stack/physical_par_weg.m)、[`calculate_air_parameter.m`](../stack/calculate_air_parameter.m)、[`calculate_hyd_parameter.m`](../stack/calculate_hyd_parameter.m)、[`viscosity.m`](../stack/viscosity.m) | 生产主线依赖。 |
| 环境和压缩机 | [`enviroment_ac.m`](../stack/enviroment_ac.m)、[`evaluateCompressor.m`](../stack/evaluateCompressor.m)、[`compressorModelData.mat`](../stack/compressorModelData.mat) | `enable_compressor=true` 时生产调用/首次条件加载。 |
| 稳态遗留入口/流程 | [`Pemfc_process.m`](../stack/Pemfc_process.m)、[`Pemfc_process_V2.m`](../stack/Pemfc_process_V2.m)、[`Pre_process.m`](../stack/Pre_process.m)、[`Post_process.m`](../stack/Post_process.m) | 不由当前瞬态入口调用。 |
| 稳态替代拓扑/外部工具候选 | [`flow_u_air_out.m`](../stack/flow_u_air_out.m)、[`flow_u_hyd_in.m`](../stack/flow_u_hyd_in.m)、[`Crossover.m`](../stack/Crossover.m)、[`diff_u.m`](../stack/diff_u.m)、[`diff_un.m`](../stack/diff_un.m) | 本目录无生产调用；外部用途部分待确认。 |
| RK4/早期实验链 | [`build_air_network.m`](../stack/build_air_network.m)、[`initialize_air_transient.m`](../stack/initialize_air_transient.m)、[`compute_edge_dP.m`](../stack/compute_edge_dP.m)、[`compute_residual.m`](../stack/compute_residual.m)、[`build_jacobian_pattern.m`](../stack/build_jacobian_pattern.m)、[`solve_Q_from_P.m`](../stack/solve_Q_from_P.m)、[`transient_air_RK4.m`](../stack/transient_air_RK4.m) | `EXPERIMENTAL`，仅早期测试链调用。 |
| Step1/Step2 实验链 | [`build_air_network_step1.m`](../stack/build_air_network_step1.m)、[`initialize_air_step1.m`](../stack/initialize_air_step1.m)、[`compute_edge_dP_step1.m`](../stack/compute_edge_dP_step1.m)、[`transient_air_step1_implicit.m`](../stack/transient_air_step1_implicit.m)、[`build_air_network_step2.m`](../stack/build_air_network_step2.m)、[`initialize_air_step2.m`](../stack/initialize_air_step2.m)、[`compute_edge_dP_step2.m`](../stack/compute_edge_dP_step2.m)、[`transient_air_step2_implicit.m`](../stack/transient_air_step2_implicit.m) | `EXPERIMENTAL`。 |
| 测试/诊断 | [`test_transient_air.m`](../stack/test_transient_air.m)、[`test_transient_air_step1.m`](../stack/test_transient_air_step1.m)、[`test_transient_air_step2.m`](../stack/test_transient_air_step2.m)、[`test_transient_air_step3.m`](../stack/test_transient_air_step3.m)、[`test_transient_hyd_out_step3.m`](../stack/test_transient_hyd_out_step3.m)、[`test_pemfc_transient_coupling_v1.m`](../stack/test_pemfc_transient_coupling_v1.m)、[`test_pemfc_transient_zero_fixed_point_v1.m`](../stack/test_pemfc_transient_zero_fixed_point_v1.m)、[`test_pemfc_transient_anode_pressure_step_v1.m`](../stack/test_pemfc_transient_anode_pressure_step_v1.m)、[`solve_steady_air_in.m`](../stack/solve_steady_air_in.m) | 不由生产入口调用；本阶段未运行。 |
| 绘图 | [`plot_pemfc_fixed_point_results_v1.m`](../stack/plot_pemfc_fixed_point_results_v1.m)、[`plot_pemfc_anode_pressure_step_results_v1.m`](../stack/plot_pemfc_anode_pressure_step_results_v1.m) | 由相应测试脚本调用。 |
| 分析/离线建模 | [`Basic_current_density.m`](../stack/Basic_current_density.m)、[`uniformity_analysis.m`](../stack/uniformity_analysis.m)、[`parameter_AC.m`](../stack/parameter_AC.m) | 稳态批处理、分析或压缩机曲面构建。 |
| 非生产数据 | [`compressorData.mat`](../stack/compressorData.mat)、[`compressorModelData_portable.mat`](../stack/compressorModelData_portable.mat) | 当前瞬态闭包未读取；仓库外用途待确认。 |

### 3.2 `stack_v00/` 稳态文件分类

| 类别 | 文件 | 相对 `Pemfc_process.m` |
|---|---|---|
| 稳态主入口 | [`Pemfc_process.m`](../stack_v00/Pemfc_process.m) | 根入口。 |
| 稳态流动 | [`flow_u_air_in.m`](../stack_v00/flow_u_air_in.m)、[`flow_u_hyd_out.m`](../stack_v00/flow_u_hyd_out.m)、[`flow_u_coolant_in.m`](../stack_v00/flow_u_coolant_in.m) | 生产调用。 |
| 热、电、详细后处理 | [`Output_T.m`](../stack_v00/Output_T.m)、[`Output_V.m`](../stack_v00/Output_V.m)、[`Post_Output_V.m`](../stack_v00/Post_Output_V.m) | 生产调用。 |
| 阻力/物性 | [`physical_par_weg.m`](../stack_v00/physical_par_weg.m)、[`calculate_air_parameter.m`](../stack_v00/calculate_air_parameter.m)、[`calculate_hyd_parameter.m`](../stack_v00/calculate_hyd_parameter.m)、[`viscosity.m`](../stack_v00/viscosity.m)、[`calculate_friction_co.m`](../stack_v00/calculate_friction_co.m)、[`calculate_friction_xiu.m`](../stack_v00/calculate_friction_xiu.m)、[`calculate_R_c_in.m`](../stack_v00/calculate_R_c_in.m)、[`calculate_R_c_out.m`](../stack_v00/calculate_R_c_out.m)、[`calculate_R_s_in.m`](../stack_v00/calculate_R_s_in.m)、[`calculate_R_s_out.m`](../stack_v00/calculate_R_s_out.m)、[`TP_mutiplier.m`](../stack_v00/TP_mutiplier.m) | 生产依赖。 |
| 环境/压缩机 | [`enviroment_ac.m`](../stack_v00/enviroment_ac.m)、[`evaluateCompressor.m`](../stack_v00/evaluateCompressor.m)、[`compressorModelData.mat`](../stack_v00/compressorModelData.mat) | 生产条件加载。 |
| 其他入口/流程 | [`Pemfc_process_V2.m`](../stack_v00/Pemfc_process_V2.m)、[`Pre_process.m`](../stack_v00/Pre_process.m)、[`Post_process.m`](../stack_v00/Post_process.m) | 不由 V1 主入口调用。 |
| 替代歧管 | [`flow_u_air_out.m`](../stack_v00/flow_u_air_out.m)、[`flow_u_hyd_in.m`](../stack_v00/flow_u_hyd_in.m) | 本目录无调用者。 |
| 分析/优化 | [`Basic_current_density.m`](../stack_v00/Basic_current_density.m)、[`uniformity_analysis.m`](../stack_v00/uniformity_analysis.m)、[`Crossover.m`](../stack_v00/Crossover.m) | 手工脚本或外部优化候选。 |
| 旧工具 | [`diff_u.m`](../stack_v00/diff_u.m)、[`diff_un.m`](../stack_v00/diff_un.m) | 本目录静态搜索只命中定义，`OBSOLETE` 候选。 |
| 压缩机离线建模/数据 | [`parameter_AC.m`](../stack_v00/parameter_AC.m)、[`compressorData.mat`](../stack_v00/compressorData.mat)、[`compressorModelData_portable.mat`](../stack_v00/compressorModelData_portable.mat) | 当前 V1 主入口不读取。 |

## 4. 两条实际主流程

### 4.1 当前瞬态主流程

```mermaid
flowchart TD
    A["Pemfc_process_transient_v1<br/>压力输入按 Pa"] --> B["build_inputs<br/>常数或函数句柄"]
    B --> C["initialize_pemfc_transient_v1"]
    C --> D1["空气 Step3：build → steady reconstruct → initialize"]
    C --> D2["氢气 Step3：build → steady reconstruct → initialize"]
    C --> D3["冷却液 flow_u_coolant_in<br/>准稳态"]
    D1 --> E["map air/hyd to cell"]
    D2 --> E
    D3 --> E
    E --> F["update_transient_global_variables"]
    F --> G["可选初始 Output_V"]
    G --> H["state/hist @ t=0"]
    H --> I["循环 round(t_end/dt_global) 次"]
    I --> J["step_pemfc_transient_v1"]
    J --> K1["空气后向欧拉/Picard"]
    J --> K2["氢气后向欧拉/Picard"]
    J --> K3["冷却液重新稳态分配"]
    K1 --> L["cell 映射 + global 桥"]
    K2 --> L
    K3 --> L
    L --> M["默认：Output_V → Output_T×n → Output_V"]
    M --> N["metrics + 可选压缩机"]
    N --> O["append_history"]
    O --> I
    I --> P["可选最终 Post_Output_V"]
    P --> Q["兼容指标 + state + hist"]
```

入口源码锚点：[`Pemfc_process_transient_v1.m`](../stack/Pemfc_process_transient_v1.m) 23–48 行；初始化锚点：[`initialize_pemfc_transient_v1.m`](../stack/initialize_pemfc_transient_v1.m) 89–177 行；单步锚点：[`step_pemfc_transient_v1.m`](../stack/step_pemfc_transient_v1.m) 13–141 行。

### 4.2 `stack_v00/` 原始稳态主流程

```mermaid
flowchart TD
    A["stack_v00/Pemfc_process<br/>阴极压力输入按 atm"] --> B["设置几何、工况和 globals"]
    B --> C1["flow_u_air_in"]
    B --> C2["flow_u_hyd_out"]
    B --> C3["flow_u_coolant_in"]
    C1 --> D["热-电-流固定点循环"]
    C2 --> D
    C3 --> D
    D --> E["按 i=1:n 调 Output_T"]
    E --> F["Output_V(T_mea)"]
    F --> G["更新 T_cell、P_sat_in"]
    G --> C1
    G --> C2
    G --> C3
    F --> H["收敛后再次 Output_T×n"]
    H --> I["Post_Output_V"]
    I --> J["enviroment_ac → evaluateCompressor"]
    J --> K["指标计算并保存 sensitivity_data_8000/*.mat"]
```

代码明确顺序：

1. `n=350`、`n_coolant=351`；`P_inlet_cathode_test*101325` 转为 Pa，阳极入口取阴极入口加 `10000 Pa`。
2. 首次求三路稳态分配。
3. 固定点循环依次执行 `V=V_new → Output_T×n → Output_V → 更新 T_cell/P_sat_in → 重算三路流量`。
4. V1 循环条件是 `max_error_V >= 8e-5 || times <= 10`，故至少执行 11 次，源码没有外层最大迭代上限。
5. 收敛后再做完整温升重构、`Post_Output_V`、指标和磁盘保存。

证据见 [`stack_v00/Pemfc_process.m`](../stack_v00/Pemfc_process.m) 18–44、64–116、119–230 行。

## 5. `stack/`—`stack_v00/` 文件对应矩阵

“调用状态”专指 [`Pemfc_process_transient_v1.m`](../stack/Pemfc_process_transient_v1.m) 的生产闭包；“非生产”不表示可删除。

### 5.1 两版同名的 34 个文件

| 当前文件 | 稳态来源 | 分类 | 主要变化/职责 | 当前调用状态 |
|---|---|---|---|---|
| [`Basic_current_density.m`](../stack/Basic_current_density.m) | [`同名`](../stack_v00/Basic_current_density.m) | `UNCHANGED` | 稳态电流工况批处理。 | 非生产，手工脚本。 |
| [`calculate_air_parameter.m`](../stack/calculate_air_parameter.m) | [`同名`](../stack_v00/calculate_air_parameter.m) | `UNCHANGED` | 空气物性选择器。 | 生产：`Output_T`。 |
| [`calculate_friction_co.m`](../stack/calculate_friction_co.m) | [`同名`](../stack_v00/calculate_friction_co.m) | `UNCHANGED` | 基础摩擦因子。 | 生产，多处压降调用。 |
| [`calculate_friction_xiu.m`](../stack/calculate_friction_xiu.m) | [`同名`](../stack_v00/calculate_friction_xiu.m) | `UNCHANGED` | 矩形通道修正。 | 生产，多处压降调用。 |
| [`calculate_hyd_parameter.m`](../stack/calculate_hyd_parameter.m) | [`同名`](../stack_v00/calculate_hyd_parameter.m) | `UNCHANGED` | 氢气物性选择器。 | 生产：`Output_T`。 |
| [`calculate_R_c_in.m`](../stack/calculate_R_c_in.m) | [`同名`](../stack_v00/calculate_R_c_in.m) | `UNCHANGED` | 入口支路 T 形局部阻力；读 `ratio_S_xin` global。 | 生产，高扇出。 |
| [`calculate_R_c_out.m`](../stack/calculate_R_c_out.m) | [`同名`](../stack_v00/calculate_R_c_out.m) | `UNCHANGED` | 出口支路 T 形局部阻力；读 `ratio_S_xout` global。 | 生产，高扇出。 |
| [`calculate_R_s_in.m`](../stack/calculate_R_s_in.m) | [`同名`](../stack_v00/calculate_R_s_in.m) | `UNCHANGED` | 入口歧管直通阻力。 | 生产，高扇出。 |
| [`calculate_R_s_out.m`](../stack/calculate_R_s_out.m) | [`同名`](../stack_v00/calculate_R_s_out.m) | `UNCHANGED` | 出口歧管直通阻力；读 `ratio_S_xout` global。 | 生产，高扇出。 |
| [`compressorData.mat`](../stack/compressorData.mat) | [`同名`](../stack_v00/compressorData.mat) | `UNCHANGED` | 原始/离线压缩机数据候选。 | 非生产，当前代码未读取。 |
| [`compressorModelData.mat`](../stack/compressorModelData.mat) | [`同名`](../stack_v00/compressorModelData.mat) | `UNCHANGED` | 压缩机插值模型。 | 条件生产：首次 `evaluateCompressor` 加载。 |
| [`compressorModelData_portable.mat`](../stack/compressorModelData_portable.mat) | [`同名`](../stack_v00/compressorModelData_portable.mat) | `UNCHANGED` | 便携数据变体。 | 非生产，当前代码未读取。 |
| [`Crossover.m`](../stack/Crossover.m) | [`同名`](../stack_v00/Crossover.m) | `UNCHANGED` / `UNKNOWN` | NSGA-II 交叉算子。 | 本目录无调用；外部优化用途待确认。 |
| [`diff_u.m`](../stack/diff_u.m) | [`同名`](../stack_v00/diff_u.m) | `UNCHANGED` / `OBSOLETE` | 旧速度方程导数工具。 | 本目录只命中定义。 |
| [`diff_un.m`](../stack/diff_un.m) | [`同名`](../stack_v00/diff_un.m) | `UNCHANGED` / `OBSOLETE` | 旧末端速度方程导数工具。 | 本目录只命中定义。 |
| [`enviroment_ac.m`](../stack/enviroment_ac.m) | [`同名`](../stack_v00/enviroment_ac.m) | `UNCHANGED` | 海拔大气与压缩机功率。 | 条件生产。 |
| [`evaluateCompressor.m`](../stack/evaluateCompressor.m) | [`同名`](../stack_v00/evaluateCompressor.m) | `UNCHANGED` | 压缩机图插值和工作区判断。 | 条件生产。 |
| [`flow_u_air_in.m`](../stack/flow_u_air_in.m) | [`同名`](../stack_v00/flow_u_air_in.m) | `MODIFIED_PHYSICS` | 封闭端、动量符号、闭环和系数修改。 | 生产：仅空气初值重构。 |
| [`flow_u_air_out.m`](../stack/flow_u_air_out.m) | [`同名`](../stack_v00/flow_u_air_out.m) | `UNCHANGED` | 阴极共用排气替代拓扑。 | 非生产；本目录无调用。 |
| [`flow_u_coolant_in.m`](../stack/flow_u_coolant_in.m) | [`同名`](../stack_v00/flow_u_coolant_in.m) | `UNCHANGED` | 冷却液稳态分配。 | 生产：初始化和每个时间步。 |
| [`flow_u_hyd_in.m`](../stack/flow_u_hyd_in.m) | [`同名`](../stack_v00/flow_u_hyd_in.m) | `UNCHANGED` | 阳极共用进气替代拓扑。 | 非生产；本目录无调用。 |
| [`flow_u_hyd_out.m`](../stack/flow_u_hyd_out.m) | [`同名`](../stack_v00/flow_u_hyd_out.m) | `MODIFIED_PHYSICS` | 封闭端/动量/闭环修改，并将 `e_limit` 放宽至 `1e-4`。 | 生产：仅氢气初值重构。 |
| [`Output_T.m`](../stack/Output_T.m) | [`同名`](../stack_v00/Output_T.m) | `UNCHANGED` | 单 cell 代数热阻网络。 | 默认生产：每步 `n` 次。 |
| [`Output_V.m`](../stack/Output_V.m) | [`同名`](../stack_v00/Output_V.m) | `MODIFIED_NUMERICS` | 新增缓存、快速模式、计时和可配迭代。 | 条件生产：初始化及每步。 |
| [`parameter_AC.m`](../stack/parameter_AC.m) | [`同名`](../stack_v00/parameter_AC.m) | `UNCHANGED` | 压缩机曲面离线构建/绘图；保存语句已注释。 | 非生产。 |
| [`Pemfc_process.m`](../stack/Pemfc_process.m) | [`同名`](../stack_v00/Pemfc_process.m) | `UNCHANGED` | V1 稳态入口自身未改；依赖解析已不同。 | 非瞬态生产。 |
| [`Pemfc_process_V2.m`](../stack/Pemfc_process_V2.m) | [`同名`](../stack_v00/Pemfc_process_V2.m) | `UNCHANGED` | 海拔/优化稳态入口。 | 非瞬态生产。 |
| [`physical_par_weg.m`](../stack/physical_par_weg.m) | [`同名`](../stack_v00/physical_par_weg.m) | `UNCHANGED` | 冷却液物性。 | 生产。 |
| [`Post_Output_V.m`](../stack/Post_Output_V.m) | [`同名`](../stack_v00/Post_Output_V.m) | `UNCHANGED` | 详细电化学/水热后处理，仍为旧冷启动迭代。 | 条件生产：时间循环结束后一次。 |
| [`Post_process.m`](../stack/Post_process.m) | [`同名`](../stack_v00/Post_process.m) | `UNCHANGED` | 依赖已有 globals 的稳态后处理。 | 非生产。 |
| [`Pre_process.m`](../stack/Pre_process.m) | [`同名`](../stack_v00/Pre_process.m) | `UNCHANGED` | 稳态初始化与固定点求解入口。 | 非生产。 |
| [`TP_mutiplier.m`](../stack/TP_mutiplier.m) | [`同名`](../stack_v00/TP_mutiplier.m) | `UNCHANGED` | 空气两相压降乘子。 | 生产。 |
| [`uniformity_analysis.m`](../stack/uniformity_analysis.m) | [`同名`](../stack_v00/uniformity_analysis.m) | `UNCHANGED` | 稳态均匀性分析。 | 非生产。 |
| [`viscosity.m`](../stack/viscosity.m) | [`同名`](../stack_v00/viscosity.m) | `UNCHANGED` | 气体黏度关联。 | 生产：氢气稳态初值。 |

### 5.2 `stack/` 新增且进入当前生产主线的 21 个文件

| 当前文件 | 稳态来源 | 分类 | 主要变化/职责 | 当前调用状态 |
|---|---|---|---|---|
| [`build_air_network_step3.m`](../stack/build_air_network_step3.m) | 基于 [`flow_u_air_in.m`](../stack_v00/flow_u_air_in.m) 拓扑 | `TRANSIENT_NEW` | 空气 `4n+2` 节点、`5n` 边 split-CV。 | 生产初始化。 |
| [`build_hyd_network_out_step3.m`](../stack/build_hyd_network_out_step3.m) | 基于 [`flow_u_hyd_out.m`](../stack_v00/flow_u_hyd_out.m) 拓扑 | `TRANSIENT_NEW` | 阳极共用排气 split-CV。 | 生产初始化。 |
| [`compute_air_mixture_R_sp.m`](../stack/compute_air_mixture_R_sp.m) | 无同名；湿空气公式来自稳态流动 | `TRANSIENT_NEW` | 为气体储存项计算比气体常数。 | 生产。 |
| [`compute_air_reaction_rates.m`](../stack/compute_air_reaction_rates.m) | [`flow_u_air_in.m`](../stack_v00/flow_u_air_in.m) 119–120 行公式 | `TRANSIENT_NEW` | 抽取单 cell `q_o2/q_h2o`。 | 生产，多调用者。 |
| [`compute_edge_dP_hyd_out_step3.m`](../stack/compute_edge_dP_hyd_out_step3.m) | [`flow_u_hyd_out.m`](../stack_v00/flow_u_hyd_out.m) 关联式 | `MODIFIED_PHYSICS` | 5n 边分段、反应界面动量和共用排气阻力。 | 生产。 |
| [`compute_edge_dP_step3.m`](../stack/compute_edge_dP_step3.m) | [`flow_u_air_in.m`](../stack_v00/flow_u_air_in.m) 关联式 | `MODIFIED_PHYSICS` | 5n 边分段、前后反应状态、两相压降和动量项。 | 生产。 |
| [`compute_hyd_mixture_R_sp.m`](../stack/compute_hyd_mixture_R_sp.m) | 无同名；湿氢公式来自稳态流动 | `TRANSIENT_NEW` | 氢侧比气体常数。 | 生产。 |
| [`compute_hyd_reaction_rates.m`](../stack/compute_hyd_reaction_rates.m) | [`flow_u_hyd_out.m`](../stack_v00/flow_u_hyd_out.m) 117 行公式 | `TRANSIENT_NEW` | 抽取单 cell `q_h2`。 | 生产，多调用者。 |
| [`initialize_air_step3.m`](../stack/initialize_air_step3.m) | 稳态空气分配 | `ADAPTER` | `steady struct → P_nodes/Q_edges/net/init`。 | 生产初始化。 |
| [`initialize_hyd_out_step3.m`](../stack/initialize_hyd_out_step3.m) | 稳态氢气分配 | `ADAPTER` | `steady struct → P_nodes/Q_edges/net/init`。 | 生产初始化。 |
| [`initialize_pemfc_transient_v1.m`](../stack/initialize_pemfc_transient_v1.m) | [`Pemfc_process.m`](../stack_v00/Pemfc_process.m)、[`Pre_process.m`](../stack_v00/Pre_process.m) | `TRANSIENT_NEW` | 建立 globals、网络、state、hist 和初始电压。 | 生产。 |
| [`map_air_step3_to_cell.m`](../stack/map_air_step3_to_cell.m) | 无独立稳态文件 | `ADAPTER` | 空气节点/边映射到 cell 量。 | 生产。 |
| [`map_hyd_out_step3_to_cell.m`](../stack/map_hyd_out_step3_to_cell.m) | 无独立稳态文件 | `ADAPTER` | 氢气节点/边映射到 cell 量。 | 生产。 |
| [`Pemfc_process_transient_v1.m`](../stack/Pemfc_process_transient_v1.m) | [`Pemfc_process.m`](../stack_v00/Pemfc_process.m) 流程来源 | `TRANSIENT_NEW` | 函数句柄边界、时间循环、内存历史和兼容输出。 | 生产根入口。 |
| [`reconstruct_air_steady_common.m`](../stack/reconstruct_air_steady_common.m) | [`flow_u_air_in.m`](../stack_v00/flow_u_air_in.m) | `ADAPTER` | 旧 global 稳态输出转为公共 `steady` 结构并重构单侧出口流。 | 生产初始化。 |
| [`reconstruct_hyd_out_steady_common.m`](../stack/reconstruct_hyd_out_steady_common.m) | [`flow_u_hyd_out.m`](../stack_v00/flow_u_hyd_out.m) | `ADAPTER` | 旧稳态输出转结构并重构双侧公共排气。 | 生产初始化。 |
| [`step_pemfc_transient_v1.m`](../stack/step_pemfc_transient_v1.m) | [`Pemfc_process.m`](../stack_v00/Pemfc_process.m) 固定点流程来源 | `TRANSIENT_NEW` | 单时间步气体瞬态、冷却准稳态和一次 V–T–V 校正。 | 生产。 |
| [`transient_air_implicit.m`](../stack/transient_air_implicit.m) | 替代稳态流动内部迭代 | `MODIFIED_NUMERICS` | 通用后向欧拉/Picard 气体网络求解。 | 生产，空气/氢气共用。 |
| [`transient_air_step3_implicit.m`](../stack/transient_air_step3_implicit.m) | 无同名 | `TRANSIENT_NEW` | 空气压降函数包装。 | 生产。 |
| [`transient_hyd_out_step3_implicit.m`](../stack/transient_hyd_out_step3_implicit.m) | 无同名 | `TRANSIENT_NEW` | 氢侧反应/物性/压降包装。 | 生产。 |
| [`update_transient_global_variables.m`](../stack/update_transient_global_variables.m) | 旧模型 global 契约 | `ADAPTER` | `mapping + thermal + operating → legacy globals`。 | 生产。 |

### 5.3 `stack/` 新增但不在当前生产入口闭包的 26 个文件

| 当前文件 | 稳态来源 | 分类 | 主要变化/职责 | 当前调用状态 |
|---|---|---|---|---|
| [`build_air_network.m`](../stack/build_air_network.m) | 稳态空气拓扑 | `EXPERIMENTAL` | 早期 `3n+2` 节点、`4n` 边网络。 | 仅 `test_transient_air`。 |
| [`build_air_network_step1.m`](../stack/build_air_network_step1.m) | 稳态空气拓扑 | `EXPERIMENTAL` | Step1 `2n+2` 节点网络。 | Step1 测试。 |
| [`build_air_network_step2.m`](../stack/build_air_network_step2.m) | 稳态空气拓扑 | `EXPERIMENTAL` | Step2 `3n+2` 中点网络。 | Step2 测试。 |
| [`build_jacobian_pattern.m`](../stack/build_jacobian_pattern.m) | 无同名 | `EXPERIMENTAL` | RK4 代数流量 Newton 的稀疏模式。 | `solve_Q_from_P`。 |
| [`compute_edge_dP.m`](../stack/compute_edge_dP.m) | 稳态空气压降 | `EXPERIMENTAL` | 早期 4n 边压降。 | RK4 链。 |
| [`compute_edge_dP_step1.m`](../stack/compute_edge_dP_step1.m) | 稳态空气压降 | `EXPERIMENTAL` | Step1 压降。 | Step1 测试链。 |
| [`compute_edge_dP_step2.m`](../stack/compute_edge_dP_step2.m) | 稳态空气压降 | `EXPERIMENTAL` | Step2 压降。 | Step2 测试链。 |
| [`compute_residual.m`](../stack/compute_residual.m) | 无同名 | `EXPERIMENTAL` | RK4 代数边方程残差。 | `solve_Q_from_P`。 |
| [`initialize_air_step1.m`](../stack/initialize_air_step1.m) | 稳态空气分配 | `EXPERIMENTAL` | Step1 初值映射。 | Step1 测试。 |
| [`initialize_air_step2.m`](../stack/initialize_air_step2.m) | 稳态空气分配 | `EXPERIMENTAL` | Step2 初值映射。 | Step2 测试。 |
| [`initialize_air_transient.m`](../stack/initialize_air_transient.m) | 稳态空气分配 | `EXPERIMENTAL` | 早期 RK4 初值映射。 | `test_transient_air`。 |
| [`plot_pemfc_anode_pressure_step_results_v1.m`](../stack/plot_pemfc_anode_pressure_step_results_v1.m) | 无同名 | `TRANSIENT_NEW` | 阳极压力阶跃绘图。 | 相应测试调用。 |
| [`plot_pemfc_fixed_point_results_v1.m`](../stack/plot_pemfc_fixed_point_results_v1.m) | 无同名 | `TRANSIENT_NEW` | 零扰动/固定点绘图。 | 相应测试调用。 |
| [`solve_Q_from_P.m`](../stack/solve_Q_from_P.m) | 无同名 | `EXPERIMENTAL` | RK4 子步的稀疏 Newton+Armijo。 | RK4 链。 |
| [`solve_steady_air_in.m`](../stack/solve_steady_air_in.m) | [`flow_u_air_in.m`](../stack_v00/flow_u_air_in.m) | `EXPERIMENTAL` | 独立稳态求解/绘图脚本。 | 手工诊断。 |
| [`test_pemfc_transient_anode_pressure_step_v1.m`](../stack/test_pemfc_transient_anode_pressure_step_v1.m) | 无同名 | `TRANSIENT_NEW` | 当前整堆阳极入口压力阶跃验证。 | 测试，不在生产闭包。 |
| [`test_pemfc_transient_coupling_v1.m`](../stack/test_pemfc_transient_coupling_v1.m) | 无同名 | `TRANSIENT_NEW` | 当前整堆耦合验证和计时。 | 测试。 |
| [`test_pemfc_transient_zero_fixed_point_v1.m`](../stack/test_pemfc_transient_zero_fixed_point_v1.m) | 无同名 | `TRANSIENT_NEW` | 零扰动保持验证。 | 测试。 |
| [`test_transient_air.m`](../stack/test_transient_air.m) | 无同名 | `EXPERIMENTAL` | 早期 RK4 空气网络测试。 | 测试。 |
| [`test_transient_air_step1.m`](../stack/test_transient_air_step1.m) | 无同名 | `EXPERIMENTAL` | Step1 测试。 | 测试。 |
| [`test_transient_air_step2.m`](../stack/test_transient_air_step2.m) | 无同名 | `EXPERIMENTAL` | Step2 测试。 | 测试。 |
| [`test_transient_air_step3.m`](../stack/test_transient_air_step3.m) | 无同名 | `TRANSIENT_NEW` | 生产空气 Step3 子系统测试。 | 测试。 |
| [`test_transient_hyd_out_step3.m`](../stack/test_transient_hyd_out_step3.m) | 无同名 | `TRANSIENT_NEW` | 生产氢侧 Step3 子系统测试。 | 测试。 |
| [`transient_air_RK4.m`](../stack/transient_air_RK4.m) | 无同名 | `EXPERIMENTAL` | 显式 RK4+每子步代数流量求解。 | 早期测试链。 |
| [`transient_air_step1_implicit.m`](../stack/transient_air_step1_implicit.m) | 无同名 | `EXPERIMENTAL` | Step1 通用求解器包装。 | Step1 测试。 |
| [`transient_air_step2_implicit.m`](../stack/transient_air_step2_implicit.m) | 无同名 | `EXPERIMENTAL` | Step2 通用求解器包装。 | Step2 测试。 |

## 6. 瞬态初始化流程与 `state` 初值

### 6.1 输入封装与默认值

[`Pemfc_process_transient_v1.m`](../stack/Pemfc_process_transient_v1.m) 的压力契约明确为 Pa，与稳态入口的 atm 契约不同。标量输入经 `make_fn` 变为常值函数；原本就是函数句柄时直接保留。

| `inputs` 字段 | 来源 | 单位/语义 |
|---|---|---|
| `i_current_fn` | `I_test` | A/m²；常数或 `@(t)`。 |
| `P_cathode_in_fn` | 入口参数或 `options.P_cathode_in_fn` | Pa。 |
| `P_anode_in_fn` | 入口参数或 `options.P_anode_in_fn` | Pa；不再由阴极压力加 `10000 Pa` 推导。 |
| `Q_coolant_in_fn` | 入口参数或 `options.Q_coolant_in_fn` | 实现按 L/min 使用。 |
| `RH_cathode_fn`、`RH_anode_fn` | 入口参数或 option 覆盖 | 相对湿度，无量纲。 |
| `Stoich_air_in`、`Stoich_hyd_in` | 入口参数 | 仅作为初始稳态分配条件，不是时间函数。 |
| `T_air_in`、`T_hyd_in`、`T_coolant_in` | options，默认 `348.15 K` | 当前均为常数。 |
| `dt_global`、`t_end` | 入口参数 | s。 |

默认 option 由 [`initialize_pemfc_transient_v1.m`](../stack/initialize_pemfc_transient_v1.m) 180–197 行设置：

| option | 默认值 | 作用 |
|---|---:|---|
| `n` | `350` | cell 数；通过通用 `get_option` 读取。 |
| `A_act` | `0.034925 m²` | 单 cell 活性面积。 |
| `enable_electrochem` | `true` | 是否调用 `Output_V`。 |
| `enable_compressor` | `true` | 是否计算空压机功。 |
| `enable_post_output` | `true` | 结束时是否调用 `Post_Output_V`。 |
| `save_full_state` | `true` | `hist` 是否保存完整网络节点/边。 |
| `altitude` | `0 m` | 压缩机环境高度。 |
| `thermal_model` | `'steady_output_t'` | 另一个唯一合法值为 `'fixed'`。 |
| `output_v_mode` | `'legacy'` | 另一个唯一合法值为 `'cached_fast'`。 |
| 空气 solver | `max_iter=80, tol_P=1e-5, tol_Q=1e-10, relaxation=0.75` | 绝对容差。 |
| 氢气 solver | `max_iter=80, tol_P=1e-2, tol_Q=1e-9, relaxation=1.0` | 绝对容差。 |

当前源码没有旧稿所述的 `thermal_electric_coupling` 或时间步内热电 Picard option。

### 6.2 `t=0` 的准确执行顺序

代码明确实现如下：

1. 补齐 options，清空 `Output_V_cache`，设置 `Output_V_options.mode` 和计时 globals。
2. 建立几何/工况 globals；默认 `n=350`、`n_coolant=n+1`。
3. 在 `t=0` 采样电流、两侧入口压力、冷却流量和 RH；初始化 `T_mea=T_initial`、`V=V_initial`。
4. 建立空气 Step3 拓扑；[`reconstruct_air_steady_common.m`](../stack/reconstruct_air_steady_common.m) 调用修改后的 `flow_u_air_in`，再由 [`initialize_air_step3.m`](../stack/initialize_air_step3.m) 重构网络初值。
5. 在氢气稳态调用覆盖公共 `Mix_*` 前，保存空气 `Mix_dens/Mix_visc`。
6. 建立氢气 Step3 拓扑；调用修改后的 `flow_u_hyd_out` 并重构网络初值，再保存氢侧混合物性。
7. 调用 `flow_u_coolant_in` 建立冷却液准稳态初值。
8. 未提供出口函数时，将 `P_air_outlet_fn`、`P_hyd_outlet_fn` 固定为各自 `t=0` 重构得到的 `P_out_boundary_ss`。
9. 组装 `state`，映射两侧网络到 cell，写回 legacy globals。
10. `enable_electrochem=true` 时用初始 `T_mea` 调一次 `Output_V`；初始化 `hist`。

空气初始边流量为

$$
Q_{entry}=Q_x^{ss},\quad
Q_{mid}=Q_x^{ss},\quad
Q_{exit}=Q_x^{ss}-q_{O_2},
$$

氢气将 `q_o2` 换为 `q_h2`。空气单侧出口流按 $Q_x-q_{O_2}$ 反向累计；氢气公共排气按 $2(Q_x-q_{H_2})$ 反向累计。证据为两个 `reconstruct_*` 文件 24–40 行及两个 Step3 初始化器 28–47 行。

初始压力不是直接复制旧稳态总压降，而是用当前 Step3 的 `phi_0` 逐段构造：

$$
P_{pre}=P_{inlet,T}-\phi_{entry},\quad
P_{post}=P_{pre}-\phi_{mid},\quad
P_{out,T}=P_{post}-\phi_{exit}.
$$

### 6.3 `state` 初始结构

| 字段 | 子字段/尺寸 | 内容 |
|---|---|---|
| `state.t`, `dt`, `t_end` | 标量 | 当前时间、全局步长、请求结束时间。 |
| `state.inputs` | 上述函数句柄和常量 | 外部边界契约。 |
| `state.options` | solver/thermal/electrochem 等 | 已补齐默认值。 |
| `state.air` | `P_nodes(4n+2)`, `Q_edges(5n)`, `net`, `init`, `mix_dens`, `mix_visc` | 空气当前网络状态与初始化诊断。 |
| `state.hyd` | 同上 | 氢气当前网络状态与初始化诊断。 |
| `state.coolant` | `m_cell(n+1)`, `m_manifold(n+1)`, `delt_P`, `Q_inlet` | 每步重构的冷却液准稳态。 |
| `state.thermal` | `T_mea(n)`, `T_cell`, 三个 `T_in_*`, 三个 `T_intake_*(n+1)` | 当前代数热状态。 |
| `state.mapping` | `air`, `hyd`, `coolant` | 网络到 cell 的接口量；桥接后附加 stoich/反应字段。 |
| `state.elec` | `V(n)`, `power_gross`, `power_net` | 初始电压与初始功率字段。 |
| `state.metrics` | 初始化后由主入口填充 | 当前兼容指标和诊断。 |
| `state.timing.init` | struct | 初始化各阶段计时。 |
| `state.solver` | 首个时间步后才出现 | `air`、`hyd` 求解诊断。 |
| `state.post` | 最终后处理启用时才出现 | 只保存 `S_matrix`、`Lamda_matrix`。 |

代码明确：`state.elec.power_gross/power_net` 只在初始化器 168–170 行赋值，且初始化时 `power_net=power_gross`，未扣泵或压缩机功；时间步只更新 `state.elec.V`。随时间更新的净功率应读取 `state.metrics.Outpower_net`，这是后续字段重命名时需要保护的语义边界。

## 7. 单个全局时间步的准确顺序

默认 `thermal_model='steady_output_t'` 时，[`step_pemfc_transient_v1.m`](../stack/step_pemfc_transient_v1.m) 的执行顺序为：

```mermaid
sequenceDiagram
    participant S as state(t_old)
    participant A as air implicit
    participant H as hyd implicit
    participant C as coolant steady
    participant G as global bridge
    participant V as Output_V
    participant T as Output_T × n
    S->>S: 在 t_new=t_old+dt 采样边界
    S->>A: 切换为空气初始物性，后向欧拉一步
    S->>H: 切换为氢气初始物性，后向欧拉一步
    S->>C: 更新入口冷却液物性并重做稳态分配
    S->>S: map air/hyd network to cells
    S->>G: 旧 thermal + 新 mapping + operating
    G->>V: 预测 V_for_heat
    V->>T: 按 cell 1→n 计算新 T_mea/入口歧管温升
    T->>G: 新 thermal + 同一 mapping + operating
    G->>V: 校正最终 V
    V->>S: metrics、solver、timing、t=t_new
```

逐项展开：

1. `t_new=state.t+state.dt`，所有函数句柄边界均在 `t_new` 采样。
2. 立即写 `i_current`、`RH_cathode`、`RH_anode` globals。
3. 将 `Mix_dens/Mix_visc` 切为空气初始化值，调用空气 Step3 包装器。生产入口每次只要求推进一个 `dt`，故通用 solver 本次通常只有一个内部时间步，返回两行历史。
4. 切换为氢气初始化值，用同一通用 solver 推进一步。
5. 取两侧 `P_hist/Q_hist` 最后一行写回 `state.air/hyd`。
6. 用固定入口冷却温度更新 `coolant_visc/dens`，调用 `flow_u_coolant_in(operating.Q_coolant_in)`。
7. 重新映射两侧网络。
8. 第一次 global 桥接后，若启用电化学，以旧温度调用 `Output_V` 得 `V_for_heat`。
9. 热扫每步都将三条 `T_intake_*` 从固定入口温度重新初始化，再按 `i=1:n` 调 `Output_T`；上一时间步的歧管温度分布不作为本步初猜。
10. 第二次 global 桥接写入新 `T_mea`，再调用 `Output_V` 得校正电压。
11. 更新电压、平均 `T_cell`、metrics、solver info、计时和 `state.t`。

`thermal_model='fixed'` 时跳过 `Output_T`，把三条歧管温度数组重置为固定入口温度，只桥接一次并调用一次 `Output_V`。

因此当前实现的时间性质是：空气/氢气网络有储气时间项；冷却液每步准稳态；`Output_T` 无热容离散，只做一次代数温度校正；`Output_V` 每次调用执行自身稳态定点迭代。时间步内不存在完整热—电—流 Picard 收敛循环。

主入口用 `n_steps=round(t_end/dt_global)`；若二者比值不是整数，最终 `state.t=n_steps*dt_global` 不保证等于请求的 `t_end`。

## 8. Step3 空气和氢气网络

### 8.1 节点、边与索引方向

空气和氢气使用同一编号：

| 范围 | 数量 | 物理含义 |
|---|---:|---|
| 节点 `1` | 1 | 入口 Dirichlet 压力边界。 |
| 节点 `2:n+1` | `n` | 入口歧管 T 节点，cell `i` 对应节点 `i+1`。 |
| 节点 `n+2:2n+1` | `n` | `pre_nodes`，反应前通道控制容积。 |
| 节点 `2n+2:3n+1` | `n` | `post_nodes`，反应后通道控制容积。 |
| 节点 `3n+2` | 1 | 出口 Dirichlet 压力边界。 |
| 节点 `3n+3:4n+2` | `n` | 出口歧管 T 节点。 |
| 边 `1:n` | `n` | 入口歧管，`node i → node i+1`。 |
| 边 `n+1:2n` | `n` | `inlet_T(i) → pre(i)`，记 `Q_entry`。 |
| 边 `2n+1:3n` | `n` | `pre(i) → post(i)`，记 `Q_mid`。 |
| 边 `3n+1:4n` | `n` | `post(i) → outlet_T(i)`，记 `Q_exit`。 |
| 边 `4n+1:5n` | `n` | `outlet_T(i) → outlet_T(i-1)`；`i=1` 直接到出口边界。 |

因此 cell 索引 `1→n` 沿入口歧管正方向增加；出口歧管流动从 cell `n→1` 返回出口边界，形成 U 型方向。cell 1 靠近入口和出口两个外部边界。

### 8.2 控制容积和几何

| 节点/边组 | 体积或长度 |
|---|---|
| 入口 T 节点 | `M_in*Le` |
| pre/post CV | 各 `0.5*nc*Ax*Lx` |
| 出口 T 节点 | `M_out*Le` |
| 两个压力边界 | 体积 0 |
| 五类边长度 | `Le`, `Lx/4`, `Lx/2`, `Lx/4`, `Le` |

当前默认 `Le=4.3e-3 m`、`Lx=0.254 m`。关联矩阵约定 `edge_from=-1`、`edge_to=+1`，故边压降方程中的 $A^TP=P_{to}-P_{from}$。

### 8.3 空气/氢气的镜像支路与反应位置

空气构建器定义

$$
N_{air}=A_{reduced}-S_{shared},
$$

其中 `shared_sink_matrix(i,n+i)=1`，在每个入口 T 方程中除显式 `Q_entry` 外再扣除一条相同镜像支路。代码注释将其描述为 common inlet 和 single-side outlet。

氢气构建器定义

$$
N_{hyd}=A_{reduced}+S_{mirror},
$$

其中出口 T 方程额外加入一条相同 `Q_exit`，表达 common exhaust 收集镜像侧出流。

两者均令 `reaction_sink_selector(2*n+1:3*n)=1`。这里的索引是 `interior_nodes=[inlet_T;pre;post;outlet_T]` 中第三组 `post` 行，因此反应质量 sink 明确放在 post-CV，而不是 pre-CV 或 T 节点。

由矩阵直接推得各控制容积的右端 $NQ-sq_r$：

| CV | 空气 | 氢气 |
|---|---|---|
| inlet T(i) | `Q_in(i)-Q_in(i+1)-2*Q_entry(i)` | `Q_in(i)-Q_in(i+1)-Q_entry(i)` |
| pre(i) | `Q_entry(i)-Q_mid(i)` | 同左 |
| post(i) | `Q_mid(i)-Q_exit(i)-q_o2` | `Q_mid(i)-Q_exit(i)-q_h2` |
| outlet T(i) | `Q_exit(i)+Q_out(i+1)-Q_out(i)` | `2*Q_exit(i)+Q_out(i+1)-Q_out(i)` |

表中的不存在末端歧管下一段流量按 0 理解。反应速率是单 cell 质量率：

$$
q_{O_2}=\frac{i_{current}A_{act}\,32}{4000F},\qquad
q_{H_2O}=\frac{i_{current}A_{act}\,18.02}{2000F},\qquad
q_{H_2}=\frac{i_{current}A_{act}\,2}{2000F}.
$$

空气侧 `q_h2o` 只传入两相压降关联式，不作为连续性质量源；氢侧返回 `q_h2o=0`。

## 9. 通用隐式流动求解器

### 9.1 控制方程与边界条件

[`transient_air_implicit.m`](../stack/transient_air_implicit.m) 虽沿用 `air` 名称，实际由空气和氢气包装器共同调用。

内部节点连续性采用后向欧拉：

$$
\frac{C}{\Delta t}\left(P_I^{n+1}-P_I^n\right)
=NQ^{n+1}-s q_r,
$$

边方程为

$$
A_I^TP_I^{n+1}+A_B^TP_B^{n+1}+\phi(Q^{n+1})=0.
$$

流容来自理想气体质量 $m=PV/(R_{sp}T)$：

$$
C_j=\frac{V_j}{R_{sp}T_{cell}}\quad [\mathrm{kg/Pa}].
$$

生产 Step3 初始化器已写入 `net.C_reduced`，所以 solver 优先采用该固定向量；运行时重新计算的 `R_sp` 主要进入 `info`，不会改写已有 `C_reduced`。

每个内部时间步在 `t_next` 施加两个 Dirichlet 边界：

```matlab
P_bd = [P_inlet_fn(t_next); P_outlet_fn(t_next)];
```

默认出口是初始化稳态出口压力的常值函数，除非调用者显式提供 `options.P_air_outlet_fn` 或 `options.P_hyd_outlet_fn`。

### 9.2 Picard 线性化

在第 `k` 次迭代，代码计算当前压降及斜率，并使用正阻力下限：

$$
R_e^k=\max\left(\left|\frac{\partial\phi_e}{\partial Q_e}\right|,R_{floor}\right),
\qquad G_e^k=\frac{1}{R_e^k}.
$$

令

$$
I_0^k=Q^k-G^k\phi(Q^k),
$$

则局部边关系写为

$$
Q^{k+1}=B_QP_I^{k+1}+b_Q,
$$

$$
B_Q=-G A_I^T,\qquad
b_Q=I_0-GA_B^TP_B.
$$

代入连续性后求解：

$$
\left(\frac C{\Delta t}-NB_Q\right)P_I^{k+1}
=\frac C{\Delta t}P_I^n+Nb_Q-sq_r.
$$

随后由 `Q_new=Bq*P_int_new+bq` 恢复全部边流量。若 `relaxation<1`，压力和流量同时线性松弛。

### 9.3 收敛与诊断

收敛条件是两个绝对增量同时满足：

$$
\|P_I^{k+1}-P_I^k\|_\infty<tol_P,
\qquad
\|Q^{k+1}-Q^k\|_\infty<tol_Q.
$$

最终残差定义为

$$
r_{mass}=\frac C{\Delta t}(P_I^{n+1}-P_I^n)-(NQ-sq_r),
$$

$$
r_{edge}=A_I^TP_I+A_B^TP_B+\phi(Q).
$$

`info` 保存 `iter_hist`、`err_P_hist`、`err_Q_hist`、两类残差无穷范数、最大/平均迭代数、`R_sp`、混合物性、`C_vec` 和时间范围。源码没有独立的 `converged` 布尔值；达到 `max_iter` 后会接受当前迭代值，也没有自动 warning，调用者需结合 `iter_hist/err_*` 判断。

### 9.4 Step3 边压降

五类边的共同结构为：

- 歧管边：

  $$
  \phi=K\frac{Q|Q|}{2\rho M^2}.
  $$

- entry/exit 通道段：

  $$
  \phi=\frac14 r_fu+\frac14 r_lu|u|+
  \frac12\rho r_{local}u|u|.
  $$

- middle 反应界面：

  $$
  \phi_{mid}=\phi_{loss,pre}+\phi_{loss,post}
  +\frac12\rho_{post}u_{post}^2-
  \frac12\rho_{pre}u_{pre}^2,
  $$

  其中 `u_mid_post` 用 `Q_mid-q_reactant` 计算。动量项在 Picard 中作为仿射压力修正冻结，只有耗散损失进入 `dphi_dQ`。

空气通道使用 `TP_mutiplier` 两相关联式；氢侧使用 `hyd_channel_loss_coefficients` 的单相湿氢经验系数。两个 Step3 文件都将整通道经验关联按 `Lx/4–Lx/2–Lx/4` 拆分；空气文件注释明确说明 `rx_l` 的长度拆分仍是近似。

## 10. 网络状态到 cell 级变量的映射

两个 `map_*_step3_to_cell` 的代码逻辑相同：

| mapping 字段 | 公式/索引 | 尺寸 | 单位与用途 |
|---|---|---:|---|
| `Q_entry` | `Q_edges(ch_entry_edge_indices)` | `n×1` | kg/s，反应前供给；用于 stoich。 |
| `Q_mid` | `Q_edges(ch_mid_edge_indices)` | `n×1` | kg/s，反应界面前的边流量。 |
| `Q_exit` | `Q_edges(ch_exit_edge_indices)` | `n×1` | kg/s，反应后出流。 |
| `P_pre`, `P_post` | 对应节点压力 | `n×1` | Pa。 |
| `P_cell` | `0.5*(P_pre+P_post)` | `n×1` | Pa；写入 legacy `P_inlet_air/hyd`。 |
| `m_cell` | `0.5*(Q_entry+Q_exit)` | `n×1` | kg/s；显式传给 `Output_T`。 |
| `Q_inlet` | 入口歧管边 | `n×1` | kg/s；写入 `m_intake_*`，空气首项还用于总流量指标。 |
| `Q_outlet` | 出口歧管边 | `n×1` | kg/s，当前主要用于诊断。 |
| `P_inlet_T`, `P_outlet_T` | 两组 T 节点 | `n×1` | Pa，诊断字段。 |

桥接后又附加：空气 `Y_O2`、`Stoich`、`q_o2`；氢气 `Y_H2`、`Stoich`、`q_h2`。化学计量比按反应前流量计算：

$$
Stoich_{air,i}=\frac{Y_{O_2}Q_{entry,i}}{q_{O_2}},\qquad
Stoich_{hyd,i}=\frac{Y_{H_2}Q_{entry,i}}{q_{H_2}}.
$$

质量分数 `Y_O2/Y_H2` 使用当前外部入口总压力、当前 RH 和按平均 `T_cell` 计算的 `P_sat_in`；不是逐 cell 压力。零反应率时 stoich 设为 `Inf`。

重要语义变化：当前瞬态流程中的 global `P_inlet_air/P_inlet_hyd` 实际承载 `P_cell=(P_pre+P_post)/2`，不再是旧稳态代码中的入口歧管 T 节点压力。后续重命名或兼容包装不能按旧变量名机械推断含义。

## 11. `update_transient_global_variables` 的写入与读取方

[`update_transient_global_variables.m`](../stack/update_transient_global_variables.m) 是新 `state/network` 与旧热电模型之间的事实接口。下表区分“写入 global”和“当前生产路径是否真的通过 global 读取”。

| 写入 global | 来源/变换 | 当前读取方与接口事实 |
|---|---|---|
| `i_current` | `operating.i_current` | `Output_T` 热源；`Output_V`、`Post_Output_V` 电化学/水热公式。 |
| `RH_cathode`, `RH_anode` | 当前函数句柄值 | `Output_V`、`Post_Output_V` 浓度边界；混合气体函数也读取。 |
| `T_mea` | `thermal_state.T_mea(:)` | `step_pemfc_transient_v1` 随后把该 global 作为显式参数传给 `Output_V`。 |
| `T_cell` | `mean(T_mea)` | 通用 solver 在 net 未提供 C 时的 fallback；旧稳态气体物性读取。生产 Step3 已有固定 `C_reduced`。 |
| `P_sat_in` | 按平均 `T_cell` 计算 | `Output_T` 湿气物性；两侧混合气体常数函数；桥接函数自身的质量分数。 |
| `P_inlet_air`, `P_inlet_hyd` | `mapping.*.P_cell`，Pa | `Output_T`、`Output_V`、`Post_Output_V`。变量名保留旧语义，值已是 cell 平均通道压力。 |
| `P_in_c`, `P_in_a` | `P_inlet_*/101325` | `Output_V/Post_Output_V` 的局部函数读取；但两者顶层会先再次从 `P_inlet_*` 重写。 |
| `Stoich_air`, `Stoich_hyd` | `Y*Q_entry/q_consume` | `Output_V`、`Post_Output_V`，亦进入 `Output_V` 缓存签名。 |
| `m_air`, `m_hyd` | `mapping.*.m_cell` | 当前瞬态 `Output_T` 使用显式 state 参数，不通过这些 globals 读。写入主要维持 legacy 镜像。 |
| `m_coolant` | `mapping.coolant.m_cell` | 同上，当前热扫显式传参。 |
| `m_intake_air`, `m_intake_hyd` | `mapping.*.Q_inlet` | 当前热扫显式传参；无当前生产 global reader。 |
| `m_intake_coolant` | `mapping.coolant.m_manifold` | 当前热扫显式传参；无当前生产 global reader。 |
| `T_intake_air`, `T_intake_hyd`, `T_intake_coolant` | `thermal_state.T_intake_*` | 当前热扫使用 `state.thermal` 局部数组，`Output_T` 不读这些 globals。 |

桥接函数还把 `Y_O2/Y_H2`、`Stoich` 和单 cell 反应率写回 `mapping`，但它们不是 global。

## 12. `Output_T`、`Output_V`、`Post_Output_V` 的接口边界

### 12.1 `Output_T`

[`Output_T.m`](../stack/Output_T.m) 与 `stack_v00` 完全相同。瞬态路径逐 cell 显式传入：两条相邻冷却通道质量流量、空气/氢气 cell 平均流量、三条入口歧管流量、三条入口温度和预测电压。它通过 global 读取 `i_current/A_act`、几何、冷却物性、`P_sat_in` 和两侧 cell 压力。

返回固定为 `11×1`：

| 索引 | 代码含义 | 当前瞬态是否消费 |
|---|---|---|
| `1` | 当前 cell 的 `T_mea`，K | 是。 |
| `2:5` | 冷却通道 1、冷却通道 2、阳极通道、阴极通道温升 | 否；稳态最终重构使用。 |
| `6:8` | 入口歧管温升，顺序 coolant/anode/cathode | 是，用于 `i→i+1`。 |
| `9:11` | 出口歧管温升，同序 | 否；稳态最终重构使用。 |

当前 `steady_output_t` 名称与行为一致：每个全局步只求代数热平衡，没有热容时间项。

### 12.2 `Output_V`

[`Output_V.m`](../stack/Output_V.m) 的唯一显式输入是 `T_mea(n×1)`，唯一返回是 `V(n×1)`；压力、RH、stoich、电流和 `n` 均来自 global。

- `legacy` 是当前默认：无跨调用状态复用，保留冷启动的 `min_iter=500`、`max_iter=10000` 和分段 lambda 容差。
- `cached_fast` 必须显式选择：缓存内部 `s_a/s_c/Pl_all/C_vap/lamda/lamda_all/T_all`，默认 warm `min_iter=3`、`max_iter=300`、`counter_offset=3000`，并按电流、压力、stoich、RH 和尺寸签名判断能否复用。
- `Output_V_timing.last_call` 供初始化器/单步函数读取消耗时间、迭代和缓存命中诊断。

物理层内函数仍集中在同一文件。与 v00 的主要关系是数值迭代和缓存策略变化，而不是一个新的网络流动模型。

### 12.3 `Post_Output_V`

[`Post_Output_V.m`](../stack/Post_Output_V.m) 与 v00 完全相同，不读取 `Output_V_options/Output_V_cache`；它在全局时间循环结束后独立冷启动并重新求详细分布。

| 返回 | 代码实际结构 | 当前瞬态入口处理 |
|---|---|---|
| `V_matrix` | `n×6`：`V, Ohmic_loss, V_eta_c, V_eta_a, R_s, R_m` | 丢弃，不覆盖 `state.elec.V`。 |
| `S_matrix` | `n×8=[s_c,s_a]` | 保存到 `state.post`，用第 4 列算 `S_max`。 |
| `lamda` | `n×3` | 保存到 `state.post.Lamda_matrix`，用第 3 列算 `Lamda_min`。 |
| `C_matrix` | 由氧/氢浓度数组拼接 | 当前入口丢弃；列名/列数见待确认问题。 |
| `C_vap` | `n×8` | 丢弃。 |
| `T_all` | `n×6` | 丢弃。 |

最终后处理只更新 `state.metrics` 和 `hist.metrics(end)`；它不反馈任何下一时间步，也不把详细矩阵写入 `hist`。

## 13. 主要结构字段和关键数组

### 13.1 `net`

| 字段组 | 字段 | 尺寸/含义 |
|---|---|---|
| 规模 | `n_nodes`, `n_edges`, `n_interior` | `4n+2`, `5n`, `4n`。 |
| 拓扑 | `A`, `A_reduced`, `N_reduced` | `(4n+2)×5n`, `4n×5n`, `4n×5n` 稀疏矩阵。 |
| 空气镜像 | `shared_sink_matrix` | `4n×5n`，入口 T 额外 sink。 |
| 氢气镜像 | `mirror_source_matrix` | `4n×5n`，出口 T 额外 source。 |
| 反应 | `reaction_sink_selector` | `4n×1`，仅 post-CV 为 1。 |
| 容积/流容 | `V_node`, `C_node`, `C_reduced` | m³、kg/Pa；C 在初始化固定。 |
| 节点索引 | `boundary_nodes`, `interior_nodes`, `inlet_T_nodes`, `pre_nodes`, `post_nodes`, `outlet_T_nodes` | 见第 8 节。 |
| 边索引 | `edge_from/to`, `edge_type`, 五组 `*_edge_indices` | 每组 `n×1`。 |
| 边几何 | `edge_area`, `edge_length` | m²、m。 |
| 气体属性 | `rho_pre/post`, `mu_pre/post`, `R_sp_pre/post` | 初始化时 `n×1`；时间步不更新。 |
| 稳态诊断 | `P_pre_ss`, `P_post_ss`, `P_out_T_ss`, `P_out_boundary_ss`, `delt_P_*_ss` | 初始化参考量。 |

### 13.2 `init`、`mapping`、`solver`、`thermal`

| 结构 | 主要字段 | 说明 |
|---|---|---|
| `state.air.init` / `hyd.init` | `Q_x_ss`, `Q_in_ss`, `Q_entry/mid/exit/out_ss`, `Q_edges_ss`, `P_*_ss`, `phi_ss`, `dphi_ss`, `edge_aux_ss`, 反应率、`R_sp`, `mixture_props`, `C_node`, `steady_output` | `steady_output` 是 `evalc` 捕获的旧稳态输出文本。 |
| `state.mapping.air/hyd` | `P_cell`, `m_cell`, `Q_entry/mid/exit/inlet/outlet`, `P_pre/post/inlet_T/outlet_T`, `Y_*`, `Stoich`, `q_*` | cell 级接口。 |
| `state.solver.air/hyd` | `iter_hist`, `err_*`, 两类 residual、迭代汇总、`R_sp`, `mixture_props`, `C_vec`, `dt/t0/t_end` | 每个全局步的求解诊断；无 `converged`。 |
| `state.thermal` | `T_mea`, `T_cell`, `T_in_*`, `T_intake_*` | `T_intake_*` 每个热步重建。 |

### 13.3 `hist`

令 `N_t=round(t_end/dt_global)+1`：

| 字段 | 尺寸 | 保存条件/语义 |
|---|---:|---|
| `t` | `N_t×1` | 时间。 |
| `V`, `T_mea` | `N_t×n` | 电压 V、温度 K。 |
| `T_cell` | `N_t×1` | 平均温度 K。 |
| `metrics` | `1×N_t` struct | t=0 指标和每步指标；最终一项可能被后处理更新。 |
| `air/hyd.P_nodes` | `N_t×(4n+2)` | 仅 `save_full_state=true`。 |
| `air/hyd.Q_edges` | `N_t×5n` | 仅 `save_full_state=true`。 |
| `air/hyd.P_cell/Q_entry/Q_exit` | `N_t×n` | 始终保存。 |
| `coolant.m_cell` | `N_t×(n+1)` | 始终保存。 |
| `solver(row).air/hyd` | struct array | 从时间行 2 起写入；t=0 没有 solver 结果。 |
| `timing_init` | struct | 初始化计时。 |
| `timing_step{k}` | cell array | 第 k 个全局步的计时。 |

当前生产入口没有 `save(...)`；“结果历史保存”指内存中的返回值 `hist`。磁盘保存只存在于稳态入口和测试/诊断脚本，不属于当前瞬态主入口行为。

### 13.4 维度、单位和索引总表

默认 `n=350`、`n_coolant=351`：

| 量 | 通用尺寸 | 默认尺寸 | 单位/物理含义 |
|---|---:|---:|---|
| `P_nodes` | `(4n+2)×1` | `1402×1` | Pa，完整网络节点压力。 |
| `Q_edges` | `5n×1` | `1750×1` | kg/s，按边正方向的质量流量。 |
| `A` | `(4n+2)×5n` | `1402×1750` | 无量纲稀疏关联矩阵。 |
| `A_reduced`, `N_reduced` | `4n×5n` | `1400×1750` | 内部节点连续性矩阵。 |
| `V_node` | `(4n+2)×1` | `1402×1` | m³。 |
| `C_node` | `(4n+2)×1` | `1402×1` | kg/Pa。 |
| `P_cell`, `P_pre/post` | `n×1` | `350×1` | Pa。 |
| 各 cell `Q`/`m_cell` | `n×1` | `350×1` | kg/s。 |
| coolant `m_cell/m_manifold` | `(n+1)×1` | `351×1` | kg/s。 |
| `T_mea`, `T_intake_*` | `n` 或 `n+1` | `350` 或 `351` | K。 |
| `V` | `n×1` | `350×1` | V/cell。 |
| `Stoich` | `n×1` | `350×1` | 无量纲。 |
| `q_o2/q_h2/q_h2o` | 标量 | 标量 | kg/s/cell。 |
| `rho`, `mu`, `R_sp` | 标量或 `n×1` | — | kg/m³、kg/(m·s)、J/(kg·K)。 |
| `phi`, `edge_residual` | `5n×1` | `1750×1` | Pa。 |
| `continuity_residual` | `4n×1` | `1400×1` | kg/s。 |
| `err_P`, `err_Q` | 标量/每步 | — | Pa、kg/s。 |
| `Q_coolant_in` | 标量 | — | 实现按 L/min；函数头注释与实现不一致。 |
| `Q_cathode_in` | 标量 | — | kg/s；送入压缩机前乘 1000 转 g/s。 |
| `P_in_c`, `P_in_a` | `n×1` | `350×1` | 相对 1 atm 的无量纲压力。 |

### 13.5 `metrics`

| 字段 | 当前计算 | 单位/说明 |
|---|---|---|
| `CV_V` | `sqrt(sum(((mean(V)-V)/mean(V)).^2)/n)*100` | %。 |
| `T_max` | `max(T_mea)-273.15` | °C。 |
| `Q_cathode_in` | `2*mapping.air.Q_inlet(1)` | kg/s；倍率的系统含义待确认。 |
| `Outpower_all` | `4*i_current*A_act*sum(V)` | W。 |
| `power_pump` | `2/coolant_dens*delt_P_coolant/0.7*4` | W。 |
| `power_ac`, `eff_ac` | `enviroment_ac` | W、无量纲；压缩机关闭时为 `0/NaN`。 |
| `Outpower_net` | `Outpower_all-power_pump-power_ac` | W。 |
| `S_max`, `Lamda_min` | 时间循环内先为 `NaN`；最终可由 `Post_Output_V` 更新 | 无量纲。 |
| `min_Stoich_air/hyd` | cell stoich 最小值 | 无量纲。 |
| `air_mass_residual`, `hyd_mass_residual` | `max(abs(Q_mid-Q_exit-q_reactant))` | kg/s；不含储存项，不等同 solver 完整连续性残差。 |

## 14. 当前生产主线与未调用清单

### 14.1 生产闭包：40 个 `.m` 加 1 个条件数据文件

以下是从当前入口静态追踪得到的完整 `.m` 闭包：

- 入口/耦合：[`Pemfc_process_transient_v1.m`](../stack/Pemfc_process_transient_v1.m)、[`initialize_pemfc_transient_v1.m`](../stack/initialize_pemfc_transient_v1.m)、[`step_pemfc_transient_v1.m`](../stack/step_pemfc_transient_v1.m)、[`update_transient_global_variables.m`](../stack/update_transient_global_variables.m)、[`map_air_step3_to_cell.m`](../stack/map_air_step3_to_cell.m)、[`map_hyd_out_step3_to_cell.m`](../stack/map_hyd_out_step3_to_cell.m)。
- Step3 网络/求解：[`build_air_network_step3.m`](../stack/build_air_network_step3.m)、[`build_hyd_network_out_step3.m`](../stack/build_hyd_network_out_step3.m)、[`initialize_air_step3.m`](../stack/initialize_air_step3.m)、[`initialize_hyd_out_step3.m`](../stack/initialize_hyd_out_step3.m)、[`transient_air_step3_implicit.m`](../stack/transient_air_step3_implicit.m)、[`transient_hyd_out_step3_implicit.m`](../stack/transient_hyd_out_step3_implicit.m)、[`transient_air_implicit.m`](../stack/transient_air_implicit.m)、[`compute_edge_dP_step3.m`](../stack/compute_edge_dP_step3.m)、[`compute_edge_dP_hyd_out_step3.m`](../stack/compute_edge_dP_hyd_out_step3.m)、[`compute_air_reaction_rates.m`](../stack/compute_air_reaction_rates.m)、[`compute_hyd_reaction_rates.m`](../stack/compute_hyd_reaction_rates.m)、[`compute_air_mixture_R_sp.m`](../stack/compute_air_mixture_R_sp.m)、[`compute_hyd_mixture_R_sp.m`](../stack/compute_hyd_mixture_R_sp.m)。
- 稳态初值/冷却：[`reconstruct_air_steady_common.m`](../stack/reconstruct_air_steady_common.m)、[`reconstruct_hyd_out_steady_common.m`](../stack/reconstruct_hyd_out_steady_common.m)、[`flow_u_air_in.m`](../stack/flow_u_air_in.m)、[`flow_u_hyd_out.m`](../stack/flow_u_hyd_out.m)、[`flow_u_coolant_in.m`](../stack/flow_u_coolant_in.m)。
- 阻力/物性：[`calculate_friction_co.m`](../stack/calculate_friction_co.m)、[`calculate_friction_xiu.m`](../stack/calculate_friction_xiu.m)、[`calculate_R_c_in.m`](../stack/calculate_R_c_in.m)、[`calculate_R_c_out.m`](../stack/calculate_R_c_out.m)、[`calculate_R_s_in.m`](../stack/calculate_R_s_in.m)、[`calculate_R_s_out.m`](../stack/calculate_R_s_out.m)、[`TP_mutiplier.m`](../stack/TP_mutiplier.m)、[`physical_par_weg.m`](../stack/physical_par_weg.m)、[`calculate_air_parameter.m`](../stack/calculate_air_parameter.m)、[`calculate_hyd_parameter.m`](../stack/calculate_hyd_parameter.m)、[`viscosity.m`](../stack/viscosity.m)。
- 热电/辅机：[`Output_T.m`](../stack/Output_T.m)、[`Output_V.m`](../stack/Output_V.m)、[`Post_Output_V.m`](../stack/Post_Output_V.m)、[`enviroment_ac.m`](../stack/enviroment_ac.m)、[`evaluateCompressor.m`](../stack/evaluateCompressor.m)。
- 条件数据：[`compressorModelData.mat`](../stack/compressorModelData.mat)。只有 `enable_compressor=true` 且压缩机模型 globals 尚未加载时才读取。

条件说明：`Output_T` 仅默认 `thermal_model='steady_output_t'` 路径；`Output_V` 受 `enable_electrochem` 控制；`Post_Output_V` 需同时启用 post 和 electrochem；环境/压缩机受 `enable_compressor` 控制。

### 14.2 不在当前生产入口闭包的完整 40 文件

- 稳态入口/后处理/分析：[`Basic_current_density.m`](../stack/Basic_current_density.m)、[`Pemfc_process.m`](../stack/Pemfc_process.m)、[`Pemfc_process_V2.m`](../stack/Pemfc_process_V2.m)、[`Pre_process.m`](../stack/Pre_process.m)、[`Post_process.m`](../stack/Post_process.m)、[`uniformity_analysis.m`](../stack/uniformity_analysis.m)、[`parameter_AC.m`](../stack/parameter_AC.m)、[`Crossover.m`](../stack/Crossover.m)。
- 稳态替代/旧工具：[`flow_u_air_out.m`](../stack/flow_u_air_out.m)、[`flow_u_hyd_in.m`](../stack/flow_u_hyd_in.m)、[`diff_u.m`](../stack/diff_u.m)、[`diff_un.m`](../stack/diff_un.m)、[`solve_steady_air_in.m`](../stack/solve_steady_air_in.m)。
- RK4/早期通用链：[`build_air_network.m`](../stack/build_air_network.m)、[`initialize_air_transient.m`](../stack/initialize_air_transient.m)、[`compute_edge_dP.m`](../stack/compute_edge_dP.m)、[`compute_residual.m`](../stack/compute_residual.m)、[`build_jacobian_pattern.m`](../stack/build_jacobian_pattern.m)、[`solve_Q_from_P.m`](../stack/solve_Q_from_P.m)、[`transient_air_RK4.m`](../stack/transient_air_RK4.m)。
- Step1/Step2：[`build_air_network_step1.m`](../stack/build_air_network_step1.m)、[`initialize_air_step1.m`](../stack/initialize_air_step1.m)、[`compute_edge_dP_step1.m`](../stack/compute_edge_dP_step1.m)、[`transient_air_step1_implicit.m`](../stack/transient_air_step1_implicit.m)、[`build_air_network_step2.m`](../stack/build_air_network_step2.m)、[`initialize_air_step2.m`](../stack/initialize_air_step2.m)、[`compute_edge_dP_step2.m`](../stack/compute_edge_dP_step2.m)、[`transient_air_step2_implicit.m`](../stack/transient_air_step2_implicit.m)。
- 测试：[`test_transient_air.m`](../stack/test_transient_air.m)、[`test_transient_air_step1.m`](../stack/test_transient_air_step1.m)、[`test_transient_air_step2.m`](../stack/test_transient_air_step2.m)、[`test_transient_air_step3.m`](../stack/test_transient_air_step3.m)、[`test_transient_hyd_out_step3.m`](../stack/test_transient_hyd_out_step3.m)、[`test_pemfc_transient_coupling_v1.m`](../stack/test_pemfc_transient_coupling_v1.m)、[`test_pemfc_transient_zero_fixed_point_v1.m`](../stack/test_pemfc_transient_zero_fixed_point_v1.m)、[`test_pemfc_transient_anode_pressure_step_v1.m`](../stack/test_pemfc_transient_anode_pressure_step_v1.m)。
- 绘图：[`plot_pemfc_fixed_point_results_v1.m`](../stack/plot_pemfc_fixed_point_results_v1.m)、[`plot_pemfc_anode_pressure_step_results_v1.m`](../stack/plot_pemfc_anode_pressure_step_results_v1.m)。
- 数据：[`compressorData.mat`](../stack/compressorData.mat)、[`compressorModelData_portable.mat`](../stack/compressorModelData_portable.mat)。

## 15. 已确认修改、实现假设与待确认问题

### 15.1 已确认修改

1. [`flow_u_air_in.m`](../stack/flow_u_air_in.m) 相对 v00 的实质 diff 位于当前约 189–207、245、261–269 行：封闭端 `x=0`、末端项补齐、动量方向及闭环/Jacobian 系数修改。
2. [`flow_u_hyd_out.m`](../stack/flow_u_hyd_out.m) 当前约 29、185–196、234、250–258 行：除同类物理修改外，`e_limit` 从 `1e-6` 放宽至 `1e-4`。
3. [`Output_V.m`](../stack/Output_V.m) 新增缓存和计时 globals、两种 mode、warm-start 签名、界面饱和度缓存及可配迭代参数；`Post_Output_V.m` 没有同步这些机制。
4. Step3 生产网络是新 `4n+2/5n` split-CV；Step1、Step2 和 RK4 都不在当前生产闭包。
5. 当前气体是瞬态，冷却和热模型是每步准稳态/代数更新；这是代码实现边界，不是对数值物理正确性的评价。

### 15.2 代码明确的高风险依赖

| 风险 | 源码事实 | 重命名/后续整理影响 |
|---|---|---|
| `ratio_S_*` 调用顺序 global | `calculate_R_c_in` 读 `ratio_S_xin`；`calculate_R_c_out`、`calculate_R_s_out` 读 `ratio_S_xout`。空气 Step3 压降调用这些函数却不设置这两个 global；氢侧压降会设置。`flow_u_coolant_in` 也调用它们，但只设置 `ratio_S_x/ratio_S_out`。 | 不能把叶函数当纯函数机械移动；应先显式化参数并验证空气/氢气/冷却调用顺序。 |
| 空气 `water_visc` 未进入 state | `TP_mutiplier` 读 global `water_visc`；它只在初始 `flow_u_air_in` 按初始 `T_cell` 写入。 | 拆分物性模块时必须保留或显式传递这条隐式依赖。 |
| 气体物性/气容冻结 | `mix_dens/mix_visc`、`net.rho/mu`、`C_reduced` 初始化后不随压力、温度或 RH 更新时间推进。 | 后续若改字段或物性更新，属于物理/数值变更，不能混入纯重命名批次。 |
| `evalc` 字符串调用 | 两个 `reconstruct_*` 用字符串形式调用 `flow_u_air_in`/`flow_u_hyd_out`。 | 机械函数名搜索必须覆盖字符串，或先保留旧名 wrapper。 |
| 裸数据文件名 | `evaluateCompressor` 调 `load('compressorModelData.mat')`。 | 移动/重命名文件会受当前目录和 MATLAB path 影响。 |
| 同名目录遮蔽 | `stack/` 与 `stack_v00/` 有 34 个同名文件；瞬态入口又执行 `addpath(stack_dir)`。 | 两目录同时上 path 时具体解析取决于 path 顺序；基线目录应保持只读且不与生产路径混用。 |
| global 是热电事实接口 | `Output_T/V/Post_Output_V` 广泛读取 globals，且 `P_inlet_*` 已改变语义。 | 高影响文件需要兼容包装；不能只改文件名而忽略 global 契约。 |
| 保存结果字段依赖 | 测试和 plot 脚本按 `state/hist/summary` 字段名读取 `.mat`。 | 本阶段只建议改文件名，不应同时改结构字段。 |

### 15.3 尚待人工确认

1. 空气 Step3 在时间步中通常会读到氢侧留下的 `ratio_S_xin/xout`，冷却液也依赖此前气体 global；这是否为设计意图。
2. `cached_fast` 是否已经被认可为正式生产模式；当前默认仍是 `legacy`。
3. `flow_u_hyd_out` 将 `e_limit` 放宽至 `1e-4` 是否为有意的生产设定。
4. 冻结气体密度、黏度、气容以及默认固定出口压力，是否是 v1 的明确近似边界。
5. `Q_coolant_in` 函数头称 kg/s，但实现执行 `/60000*density`；调用方按 L/min 传入，接口注释需要统一。
6. 稳态 `Q_cathode_in=4*sum(m_air)` 与瞬态 `2*Q_inlet(1)`、总功率乘 4 所代表的四模块/双侧物理倍率；代码关系明确，系统级含义未在本仓库说明。
7. `metrics.air/hyd_mass_residual=Q_mid-Q_exit-q` 不含储存项；瞬态时它更接近 post-CV 的积累量，而不是 solver 的完整连续性残差。诊断名称是否需要调整。
8. `state.elec.power_gross/power_net` 是否应随时间更新；当前只在 t=0 写入。
9. `Post_Output_V` 顶层声明/拼接 `C_O2_acl`，但阴极浓度函数写的是 `C_O2_ccl`；`C_matrix` 的列定义需人工确认。稳态驱动注释还把实际 `n×6` 的 `V_matrix` 写成 4 列。
10. `flow_u_air_out`、`flow_u_hyd_in`、`Crossover`、两个未使用压缩机数据文件是否由仓库外流程调用；确认前不能删除。
11. Step1、Step2、RK4 是保留作方法对照、归档，还是正式标记 obsolete。
12. solver 达到 `max_iter` 后无 warning 且仍接受当前值，是否需要由上层强制判定失败。
13. 非生产 [`Post_process.m`](../stack/Post_process.m) 93–94 行把 `CV_V` 与赋值号拆成两行；在确认外部用途前，应先人工判断该文件是否仍要求可直接执行。

## 16. 第二阶段文件重命名建议（本阶段不执行）

命名遵循“职责前缀 + 对象 + 动作”的英文 `snake_case`。批次含义：

- **B1**：调用面较小的新内部模块，建议第一批。
- **B2**：生产物理/数值核心，需回归保护。
- **B3**：稳态重构、global 桥和耦合层，高风险。
- **B4**：外部入口及旧热电模型，必须后置并保留兼容 wrapper。
- **EXP**：先决定保留/归档，再命名。
- **HOLD**：存在仓库外调用或人工工作流的不确定性，确认用途前不改名。

### 16.1 建议第一批：8 个边界清晰的新内部模块

| 旧名称 | 建议名称 | 职责 | 当前调用者 | 风险 | 批次 |
|---|---|---|---|---|---|
| `build_air_network_step3.m` | `net_air_step3_build.m` | 空气 Step3 拓扑 | `initialize_pemfc_transient_v1`, `test_transient_air_step3` | 中：节点/边字段契约不能改 | B1 |
| `build_hyd_network_out_step3.m` | `net_hyd_common_exhaust_step3_build.m` | 氢侧公共排气拓扑 | 初始化器、氢侧 Step3 测试 | 中 | B1 |
| `compute_air_mixture_R_sp.m` | `prop_humid_air_gas_constant_compute.m` | 湿空气比气体常数 | `initialize_air_step3`, 通用 solver 默认句柄 | 低 | B1 |
| `compute_hyd_mixture_R_sp.m` | `prop_humid_hydrogen_gas_constant_compute.m` | 湿氢比气体常数 | 氢侧初始化/solver 句柄 | 低 | B1 |
| `compute_air_reaction_rates.m` | `rxn_air_mass_rates_compute.m` | `q_o2/q_h2o` | 空气重构、通用 solver、global 桥 | 中 | B1 |
| `compute_hyd_reaction_rates.m` | `rxn_hydrogen_mass_rates_compute.m` | `q_h2` | 氢侧重构/包装、global 桥 | 中 | B1 |
| `map_air_step3_to_cell.m` | `transient_air_cells_step3_map.m` | 空气 network→cell | 初始化器、单步函数 | 中：字段语义必须保持 | B1 |
| `map_hyd_out_step3_to_cell.m` | `transient_hydrogen_cells_step3_map.m` | 氢气 network→cell | 初始化器、单步函数 | 中 | B1 |

第一批只改函数文件名、首函数名和全部静态调用；不改 `net/mapping/state` 字段，不改公式，不移动目录。若需要保持旧测试脚本短期可用，可为旧名称保留一行转发 wrapper。

### 16.2 后续生产模块

| 旧名称 | 建议名称 | 职责 | 当前调用者 | 风险 | 批次 |
|---|---|---|---|---|---|
| `compute_edge_dP_step3.m` | `dp_air_edges_step3_compute.m` | 空气 Step3 边压降 | 空气初始化、空气 wrapper | 高：物理核心/global | B2 |
| `compute_edge_dP_hyd_out_step3.m` | `dp_hydrogen_common_exhaust_edges_step3_compute.m` | 氢侧边压降 | 氢侧初始化/wrapper | 高 | B2 |
| `transient_air_implicit.m` | `transient_gas_network_implicit_solve.m` | 通用后向欧拉/Picard | Step1/2/3 和氢侧 wrapper | 高：高扇出数值核心 | B2 |
| `transient_air_step3_implicit.m` | `transient_air_step3_solve.m` | 空气生产 wrapper | 单步、子系统测试 | 高 | B2 |
| `transient_hyd_out_step3_implicit.m` | `transient_hydrogen_common_exhaust_step3_solve.m` | 氢气生产 wrapper | 单步、子系统测试 | 高 | B2 |
| `calculate_friction_co.m` | `loss_friction_factor_calculate.m` | 基础摩擦因子 | 5 个稳态 flow、多代 dp | 高扇出 | B2 |
| `calculate_friction_xiu.m` | `loss_rectangular_channel_correction_calculate.m` | 截面修正 | 多代 dp/气体 flow | 高扇出 | B2 |
| `calculate_R_c_in.m` | `loss_tee_inlet_branch_calculate.m` | 入口支路阻力 | 多代 dp/flow | 高：隐式 global | B2 |
| `calculate_R_c_out.m` | `loss_tee_outlet_branch_calculate.m` | 出口支路阻力 | 多代 dp/flow | 高：隐式 global | B2 |
| `calculate_R_s_in.m` | `loss_tee_inlet_run_calculate.m` | 入口直通阻力 | 多代 dp/flow | 中高 | B2 |
| `calculate_R_s_out.m` | `loss_tee_outlet_run_calculate.m` | 出口直通阻力 | 多代 dp/flow | 高：隐式 global | B2 |
| `TP_mutiplier.m` | `loss_two_phase_multiplier_calculate.m` | 两相乘子 | 空气稳态/瞬态 dp | 高：拼写修正且有 globals | B2 |
| `calculate_air_parameter.m` | `prop_air_value_compute.m` | 空气物性 | `Output_T` | 中 | B2 |
| `calculate_hyd_parameter.m` | `prop_hydrogen_value_compute.m` | 氢气物性 | `Output_T` | 中 | B2 |
| `physical_par_weg.m` | `prop_coolant_value_compute.m` | 冷却液物性 | 初始化、单步、`Output_T` | 中高 | B2 |
| `viscosity.m` | `prop_gas_viscosity_compute.m` | 气体黏度 | 氢气稳态流动 | 中；接口用数字选择物种 | B2 |
| `reconstruct_air_steady_common.m` | `steady_air_common_inlet_reconstruct.m` | 空气稳态重构 | 三个空气初始化器 | 中：含 `evalc` | B3 |
| `reconstruct_hyd_out_steady_common.m` | `steady_hydrogen_common_exhaust_reconstruct.m` | 氢侧稳态重构 | 氢侧初始化器 | 中：含 `evalc` | B3 |
| `initialize_air_step3.m` | `transient_air_step3_initialize.m` | 空气网络初值 | 整堆初始化、测试 | 中高 | B3 |
| `initialize_hyd_out_step3.m` | `transient_hydrogen_common_exhaust_step3_initialize.m` | 氢网络初值 | 整堆初始化、测试 | 中高 | B3 |
| `update_transient_global_variables.m` | `coupling_legacy_globals_update.m` | state→legacy globals | 初始化、单步 | 极高：事实接口 | B3 |
| `flow_u_air_in.m` | `steady_air_common_inlet_solve.m` | 稳态空气分配 | 稳态入口、重构、诊断 | 高：公式/global/字符串调用 | B3 |
| `flow_u_hyd_out.m` | `steady_hydrogen_common_exhaust_solve.m` | 稳态氢气分配 | 稳态入口、重构 | 高 | B3 |
| `flow_u_coolant_in.m` | `steady_coolant_common_inlet_solve.m` | 冷却液分配 | 初始化、每步、稳态入口 | 高 | B3 |
| `enviroment_ac.m` | `coupling_air_compressor_power_evaluate.m` | 环境与压缩机功 | 稳态/瞬态指标 | 中高 | B3 |
| `evaluateCompressor.m` | `prop_compressor_map_interpolate.m` | 压缩机图插值 | 环境模型 | 中高：硬编码 MAT 名 | B3 |
| `initialize_pemfc_transient_v1.m` | `transient_pemfc_v1_initialize.m` | 整堆初始化 | 主入口、耦合测试 | 高；保留旧 wrapper | B3 |
| `step_pemfc_transient_v1.m` | `transient_pemfc_v1_advance.m` | 单全局时间步 | 主入口、耦合测试 | 高；保留旧 wrapper | B3 |

### 16.3 高影响入口与实验链

| 旧名称 | 建议名称 | 职责 | 调用者 | 风险 | 批次 |
|---|---|---|---|---|---|
| `Pemfc_process_transient_v1.m` | `transient_pemfc_v1_run.m` | 外部瞬态入口 | 测试和用户脚本 | 极高；旧名长期 wrapper | B4 |
| `Output_T.m` | `coupling_cell_thermal_solve.m` | 旧热模型 | 稳态入口、瞬态单步 | 极高；保留 wrapper | B4 |
| `Output_V.m` | `coupling_stack_voltage_solve.m` | 旧电化学电压 | 多入口 | 极高；缓存 globals | B4 |
| `Post_Output_V.m` | `coupling_electrochem_postprocess.m` | 详细后处理 | 稳态/瞬态入口 | 极高；保留 wrapper | B4 |
| `Pemfc_process.m` | `steady_pemfc_run.m` | 稳态 V1 入口 | 批处理/用户脚本 | 极高；保留 wrapper | B4 |
| `Pemfc_process_V2.m` | `steady_pemfc_altitude_run.m` | 海拔优化入口 | 外部优化候选 | 极高；保留 wrapper | B4 |
| `Pre_process.m` | `steady_pemfc_preprocess.m` | 稳态初始化入口 | 外部脚本候选 | 高；保留 wrapper | B4 |
| `Post_process.m` | `steady_results_postprocess.m` | 稳态后处理 | `Basic_current_density` | 高；先确认可执行状态 | B4 |
| `build_air_network_step1/2.m` | `net_air_step1/2_build.m` | 早期拓扑 | 各自测试 | 中；先确认保留 | EXP |
| `compute_edge_dP_step1/2.m` | `dp_air_edges_step1/2_compute.m` | 早期压降 | 各自初始化/wrapper | 中高；先确认保留 | EXP |
| `initialize_air_step1/2.m` | `transient_air_step1/2_initialize.m` | 早期初值 | 各自测试 | 中 | EXP |
| `transient_air_step1/2_implicit.m` | `transient_air_step1/2_solve.m` | 早期隐式 wrapper | 各自测试 | 中 | EXP |
| `transient_air_RK4.m` | `transient_air_network_rk4_integrate.m` | 早期 RK4 | `test_transient_air` | 中高 | EXP |
| `build_air_network.m` | `net_air_rk4_build.m` | RK4 拓扑 | `test_transient_air` | 中 | EXP |
| `initialize_air_transient.m` | `transient_air_rk4_initialize.m` | RK4 初值映射 | `test_transient_air` | 中 | EXP |
| `compute_edge_dP.m` | `dp_air_edges_rk4_compute.m` | RK4 早期边压降 | `compute_residual` | 高 | EXP |
| `compute_residual.m` | `dp_air_edges_rk4_residual_compute.m` | RK4 边方程残差 | `solve_Q_from_P` | 中 | EXP |
| `build_jacobian_pattern.m` | `transient_air_rk4_jacobian_pattern_build.m` | RK4 Newton 稀疏模式 | `solve_Q_from_P` | 中 | EXP |
| `solve_Q_from_P.m` | `transient_air_edge_flow_newton_solve.m` | RK4 代数流量 | RK4 | 高 | EXP |
| `flow_u_air_out.m` | `steady_air_common_exhaust_solve.m` | 阴极替代歧管 | 本目录无调用 | 高：外部用途待确认 | HOLD |
| `flow_u_hyd_in.m` | `steady_hydrogen_common_inlet_solve.m` | 阳极替代歧管 | 本目录无调用 | 高：外部用途待确认 | HOLD |
| `parameter_AC.m` | `prop_compressor_map_build.m` | 压缩机离线建模 | 手工脚本 | 中：数据工作流待确认 | HOLD |
| `Basic_current_density.m` | `test_steady_current_sweep.m` | 稳态电流批处理 | 手工脚本 | 中 | HOLD |
| `uniformity_analysis.m` | `test_stack_uniformity_analyze.m` | 均匀性分析 | 手工脚本 | 中 | HOLD |

`test_*` 和 `plot_*` 已满足职责前缀，不建议为了形式统一优先改名。`Crossover.m`、`diff_u.m`、`diff_un.m` 及未用数据文件应先确认仓库外用途或归档决定。

## 17. 本阶段结论

当前生产主线不是对 `stack_v00/` 稳态驱动的简单时间循环包装，而是：以修改后的稳态空气/氢气分配生成 `t=0`，将两侧流动改为 Step3 可压缩网络和通用后向欧拉/Picard，继续用准稳态冷却液，并通过一个集中 global 桥复用未改的 `Output_T`、已扩展数值策略的 `Output_V` 和未改的 `Post_Output_V`。

第二阶段若启动重命名，建议只从第 16.1 节的 8 个 B1 内部模块开始；本阶段不执行任何重命名、移动或 MATLAB 源码修改。
