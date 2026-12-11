# 航空工况与 CCL 衰退的分批耦合和中间数据方案

## 1. 分析范围

本文只依据航空工况主程序、瞬态求解器的 ECSA 接口以及当前航空输出数据结构。本次不读取、不解释 CCL 衰退程序内部文件，CCL 模型仅作为一个具有标准输入、输出和可恢复内部状态的外部求解器。

本方案中建议将用户所说的“循环数 10”命名为：

```text
coupling_interval_missions = 10
```

它表示“每使用当前航空数据连续计算 10 个退化 mission，再更新一次航空工况数据”，不表示总退化 mission 数。总 mission 数应使用另一个参数：

```text
total_degradation_missions
```

## 2. 当前航空主程序调用链

全 350 片的 BOL 航空入口是 [`test_pemfc_transient_aviation_profile_all_ccl_cells_v1.m`](test_pemfc_transient_aviation_profile_all_ccl_cells_v1.m)，调用链为：

```text
test_pemfc_transient_aviation_profile_all_ccl_cells_v1.m
  -> run_pemfc_transient_aviation_profile_v1(cfg)
       -> build_profile(cfg)
       -> build_solver_options(cfg,profile)
       -> Pemfc_process_transient_v1(...,options)
            -> initialize_pemfc_transient_v1(inputs,options)
            -> step_pemfc_transient_v1(state) × 1200
            -> append_history
       -> build_output_tables
       -> validate_outputs
       -> save_outputs
```

[`Pemfc_process_transient_v1.m`](Pemfc_process_transient_v1.m) 的每次调用都会重新执行 `initialize_pemfc_transient_v1`，即按当前设定重新建立任务起点的气体流场、冷却流场、温度和电压。当前航空入口没有将上一次航空任务的末状态热启动到下一次任务。

## 3. 当前两个模型的数据传输方式

### 3.1 航空模型向 CCL 衰退模型

当前是通过 MAT/CSV 文件单向传输，不是函数内存直连。航空模型生成一次 20 min 任务的 1201 个时间点，对 350 片单体保存 `hist.ccl` 和 `ccl_table`。

核心驱动量为：

| 字段 | 维度 | 作用 |
|---|---:|---|
| `t_s` | `1201×1` | 单次航空 mission 的时间网格 |
| `cell_ids` | `1×350` | 空间列与单体编号的对应关系 |
| `V_ccl_rhe_V` | `1201×350` | CCL 局部电位，由 `V_cell + eta_ohm + eta_a` 重构 |
| `T_ccl_K` | `1201×350` | CCL 层平均温度 |
| `RH_ccl_frac` | `1201×350` | CCL 层平均相对湿度 |
| `pO2_ccl_Pa` | `1201×350` | CCL 局部氧分压 |
| `pH2_acl_Pa` | `1201×350` | ACL 局部氢分压 |
| `lambda_ccl` | `1201×350` | CCL 层平均膜态含水量 |
| `s_ccl` | `1201×350` | CCL 液态水饱和度 |
| `V_cell_V`、`eta_ohm_V`、`eta_a_V`、`eta_c_V`、`E_thermo_V` | `1201×350` | 电压分解和一致性诊断 |
| `i_current_A_cm2` | `1201×1` | 航空 mission 负载边界 |

当前周期重复约定是 `direct_end_to_start_concatenation`。CCL 模型使用同一次航空时间序列重复 mission 时，保留 1200 s 末端到下一个 0 s 起点的直接拼接。

### 3.2 CCL 衰退模型向航空模型

当前 CCL 结果不会回传给 `run_pemfc_transient_aviation_profile_v1`重新运行完整流动、热和电化学模型。现有链路是：

```text
航空 BOL MAT/CSV
  -> 外部 CCL 衰退
  -> parallel_run.mat / mission_summary
  -> plot_aviation_stack350_ecsa_performance_v1
  -> 冻结 BOL 流动、温度和水状态的离线电压映射
```

因此，现有的性能映射是后处理，不是新一轮航空工况求解。

## 4. 当前主程序中的 ECSA 接口和断点

### 4.1 底层求解器已具备逐片接口

[`initialize_pemfc_transient_v1.m`](initialize_pemfc_transient_v1.m) 支持：

```matlab
options.ECSA_factor_cell
```

该值可以是标量，也可以是与单体数相同的向量。对 350 片电堆，标准回传形式为：

```text
ECSA_factor_cell: 350×1
```

[`Output_V.m`](Output_V.m) 在阴极交换电流项中逐片使用该因子：

$$
j_{0,c,i}
=120\exp\left[-7900\left(\frac{1}{T_i}-\frac{1}{353.15}\right)\right]
f_{\mathrm{ECSA},i}
$$

因此，将衰退后 ECSA 向量传入底层求解器后，新的活化损失会进入完整热电校正流程，从而更新新一轮的电压、发热、温度和 CCL 驱动数据。

### 4.2 当前航空包装函数强制 BOL

[`run_pemfc_transient_aviation_profile_v1.m`](run_pemfc_transient_aviation_profile_v1.m) 当前在 `build_solver_options` 中固定：

```matlab
options.ECSA_factor_cell = ones(cfg.n_cell,1);
```

且 `validate_outputs` 要求 `state.elec.ECSA_factor_cell` 和 CCL 长表中所有 ECSA 因子都必须为 1。这两处使当前航空主函数只能生成 BOL 数据。

要建立分批耦合，航空包装层需要在后续实现阶段：

1. 在 `cfg` 中增加 `ECSA_factor_cell`，默认为全1。
2. 将该向量原样传入 `options.ECSA_factor_cell`。
3. 将“必须全1”检查改为“必须与本次输入向量一致，且所有值为正、实数、有限数”。
4. 在 `summary`、文件名和任务元数据中记录当前已完成 mission 数和 ECSA 范围。

## 5. 建议的分批耦合时序

将第 $k$ 个耦合点的逐片 ECSA 向量记为 $\mathbf f^{(k)}$，将使用该 ECSA 运行得到的航空驱动数据记为 $\mathcal A^{(k)}$。对 `coupling_interval_missions = 10`：

```text
ECSA at mission 0: f^(0) = ones(350,1)
  -> 运行航空模型，得到 A^(0)
  -> CCL 使用 A^(0) 连续计算 mission 1...10
  -> 得到 f^(10) 和连续的 CCL 内部状态
  -> 用 f^(10) 重新运行航空模型，得到 A^(10)
  -> CCL 使用 A^(10) 连续计算 mission 11...20
  -> 得到 f^(20)
  -> 继续下一批
```

如果总退化 mission 数为 40，则航空模型在以下耦合点运行：

```text
mission = 0, 10, 20, 30, 40
```

即 CCL 仍计算 40 个 mission，但完整航空模型只运行 5 次。最后 mission 40 后仍要再运行一次航空模型，用于得到最终衰退性能。

当 `coupling_interval_missions = 1` 时，每完成一个 CCL mission 就更新一次航空模型，是当前方案中最强的更新频率。`10` 则是一个以计算时间换取耦合精度的分批弱耦合设定。

### 5.1 航空任务起点约定

按当前主程序的实际行为，每个耦合点的航空任务都从预设的 80 °C 电堆初始温度和初始稳态流场重新开始，只有 ECSA 向量来自上一批 CCL 结果。

如果后续希望把上一次航空任务的 1200 s 末状态作为下一次航空任务的起点，则需要另外定义流场、温度和水状态的跨 mission 热启动协议；当前主程序不执行这种跨 mission 热启动。

## 6. 中间数据总体原则

1. 模型之间的主交换格式使用 MAT v7.3，保留数组维度并减少 420350 行 CSV 的解析开销。
2. CSV 只保存运行索引、逐 mission 和逐片摘要，用于快速检查和绘图。
3. 航空模型只解析 CCL 回传文件中的 `ECSA_factor_cell_after`，不解析 CCL 内部颗粒、Pt²⁺ 或覆盖率状态。
4. CCL 模型的完整内部状态必须跨批次保留；不能在每 10 个 mission 更新航空数据时只保留 ECSA 而重置其余衰退状态。
5. 每个批次文件只写一次并保留，`checkpoint_latest.mat` 可原子替换，用于断点恢复。
6. 所有文件记录 `schema_version`、`run_id`、已完成 mission 数、单体顺序、时间网格、单位和源文件相对路径。

## 7. 航空模型向 CCL 模型的交换文件

建议文件名：

```text
aviation_exchange_at_mission_0000.mat
aviation_exchange_at_mission_0010.mat
aviation_exchange_at_mission_0020.mat
...
```

建议文件顶层变量为 `aviation_exchange`，结构如下。

### 7.1 元数据

```text
aviation_exchange.meta.schema_version
aviation_exchange.meta.run_id
aviation_exchange.meta.coupling_point_mission
aviation_exchange.meta.coupling_interval_missions
aviation_exchange.meta.total_degradation_missions
aviation_exchange.meta.cycle_repeat_mode
aviation_exchange.meta.created_at
aviation_exchange.meta.source_ecsa_feedback_file
aviation_exchange.meta.n_cell
aviation_exchange.meta.n_time
aviation_exchange.meta.dt_s
```

### 7.2 当前 ECSA 输入

```text
aviation_exchange.cell_ids                   1×350
aviation_exchange.ECSA_factor_cell_in       350×1
```

`ECSA_factor_cell_in(i)` 必须对应 `cell_ids(i)`，不依赖文件内部的隐式排序。

### 7.3 CCL 驱动数据

优先直接保存现有 `hist.ccl`的矩阵形式：

```text
aviation_exchange.t_s                      1201×1
aviation_exchange.flight_phase             1201×1
aviation_exchange.i_current_A_cm2          1201×1
aviation_exchange.ccl.cell_ids             1×350
aviation_exchange.ccl.V_cell_V             1201×350
aviation_exchange.ccl.V_ccl_rhe_V          1201×350
aviation_exchange.ccl.eta_ohm_V            1201×350
aviation_exchange.ccl.eta_a_V              1201×350
aviation_exchange.ccl.eta_c_V              1201×350
aviation_exchange.ccl.E_thermo_V           1201×350
aviation_exchange.ccl.T_ccl_K              1201×350
aviation_exchange.ccl.RH_ccl_frac          1201×350
aviation_exchange.ccl.pO2_ccl_Pa           1201×350
aviation_exchange.ccl.pH2_acl_Pa           1201×350
aviation_exchange.ccl.lambda_ccl           1201×350
aviation_exchange.ccl.s_ccl                1201×350
```

当前已经保留的 `RH_ccl_unclipped_frac`、局部浓度和电压重构残差也应保留在 `aviation_exchange.ccl`中，避免为后续诊断重新运行航空模型。

### 7.4 性能和边界摘要

```text
aviation_exchange.stack_table
aviation_exchange.summary
```

`stack_table` 可保留现有的全堆功率、电压、`CV_V`、目标/实际入口流量、目标/实际过量比和求解出口压力。它不是 CCL 状态积分的必需数组，但是判断每个耦合点的航空性能和边界是否异常的主要依据。

## 8. CCL 模型向航空模型的回传文件

建议文件名：

```text
ccl_feedback_after_mission_0010.mat
ccl_feedback_after_mission_0020.mat
...
```

建议顶层变量为 `ccl_feedback`，航空模型只需依赖其中的通用字段。

### 8.1 航空模型必需字段

```text
ccl_feedback.meta.schema_version
ccl_feedback.meta.run_id
ccl_feedback.meta.batch_index
ccl_feedback.meta.start_mission
ccl_feedback.meta.end_mission
ccl_feedback.meta.n_missions_in_batch
ccl_feedback.meta.source_aviation_exchange_file
ccl_feedback.cell_ids                       1×350
ccl_feedback.ECSA_factor_cell_before       350×1
ccl_feedback.ECSA_factor_cell_after        350×1
ccl_feedback.delta_ECSA_batch              350×1
```

其中：

$$
\Delta f_i^{\mathrm{batch}}
=f_{i,\mathrm{after}}-f_{i,\mathrm{before}}
$$

下一次航空运行仅取：

```text
cfg.ECSA_factor_cell = ccl_feedback.ECSA_factor_cell_after;
```

### 8.2 建议保留的分析字段

```text
ccl_feedback.cell_summary
ccl_feedback.mission_summary
ccl_feedback.Pt_mass_retention_cell
ccl_feedback.active_fraction_cell
ccl_feedback.mean_particle_diameter_cell
ccl_feedback.min_particle_diameter_cell
ccl_feedback.mass_balance_error_cell
```

这些字段用于记录逐片衰退和不均匀性，不参与航空求解器的直接输入。

### 8.3 CCL 内部状态

由于本次不解析 CCL 模型内部代码，不在交换协议中拆分其颗粒、浓度或覆盖率数组。建议由 CCL 模型将完整可恢复状态保存为独立文件：

```text
ccl_state_checkpoint_mission_0010.mat
```

`ccl_feedback` 中只保存相对路径和文件校验值：

```text
ccl_feedback.ccl_state_checkpoint_file
ccl_feedback.ccl_state_checkpoint_hash
```

下一批 CCL 计算必须同时读取新的 `aviation_exchange` 和上一批完整 CCL 状态，而不是用 `ECSA_factor_cell_after` 重新初始化 CCL 模型。

## 9. 文件目录结构

建议每次耦合研究使用唯一 `run_id`：

```text
coupled_runs/
  aviation_ccl_<run_id>/
    run_manifest.mat
    coupling_history.csv
    checkpoint_latest.mat
    coupling_points/
      mission_0000/
        aviation_exchange_at_mission_0000.mat
        aviation_summary.csv
      mission_0010/
        ccl_feedback_after_mission_0010.mat
        ccl_state_checkpoint_mission_0010.mat
        aviation_exchange_at_mission_0010.mat
        aviation_summary.csv
      mission_0020/
        ccl_feedback_after_mission_0020.mat
        ccl_state_checkpoint_mission_0020.mat
        aviation_exchange_at_mission_0020.mat
        aviation_summary.csv
    batch_summaries/
      ccl_missions_0001_0010.csv
      ccl_missions_0011_0020.csv
    logs/
      aviation_mission_0000.log
      ccl_missions_0001_0010.log
      aviation_mission_0010.log
```

`coupling_history.csv` 每个耦合点一行，建议包含：

```text
run_id
coupling_point_mission
batch_index
aviation_elapsed_s
ccl_batch_elapsed_s
mean_ECSA
min_ECSA
max_ECSA
CV_ECSA_pct
gross_energy_kWh
max_CV_V_pct
min_cell_voltage_V
aviation_exchange_file
ccl_feedback_file
ccl_checkpoint_file
status
```

## 10. 检查点和断点恢复

### 10.1 耦合检查点

`checkpoint_latest.mat` 建议只保存小型索引数据：

```text
checkpoint.run_id
checkpoint.status
checkpoint.last_completed_stage
checkpoint.batch_index
checkpoint.completed_degradation_missions
checkpoint.current_ECSA_factor_cell
checkpoint.latest_aviation_exchange_file
checkpoint.latest_ccl_feedback_file
checkpoint.latest_ccl_state_checkpoint_file
checkpoint.next_action
checkpoint.updated_at
```

`last_completed_stage` 建议只使用有限状态：

```text
initialized
aviation_complete
ccl_batch_complete
final_aviation_complete
complete
```

恢复规则：

- `aviation_complete`：不重跑航空模型，直接用已保存的 `aviation_exchange` 启动当前 CCL 批次。
- `ccl_batch_complete`：不重跑当前 CCL 批次，直接用 `ECSA_factor_cell_after` 运行下一个航空耦合点。
- `final_aviation_complete`：保存最终摘要和性能对比后标记为 `complete`。

### 10.2 CCL 批次内检查点

`coupling_interval_missions = 10` 不应同时被当作断点保存间隔。建议另设：

```text
ccl_checkpoint_interval_missions = 1
```

即 CCL 依然每完成一个 mission 保存可恢复的最新状态，但只在完成 10 个 mission 后将 ECSA 反馈给航空模型。这样可以在不增加航空计算次数的前提下降低服务器中断造成的重算量。

### 10.3 原子保存

建议保存过程为：

```text
写入 *.tmp.mat
  -> 重新读取并执行字段/维度检查
  -> 重命名为正式 *.mat
  -> 原子替换 checkpoint_latest.mat
```

只有当正式输出已验证完成后，才推进 `completed_degradation_missions`。

## 11. 每个耦合点的数据检查

### 11.1 航空交换数据

1. `cell_ids` 必须为 `1:350`，不允许缺失或重复。
2. 所有 CCL 矩阵必须为 `1201×350`。
3. `t_s` 必须严格递增，并且与 `dt_s=1` 和 1200 s 终点一致。
4. `ECSA_factor_cell_in` 必须为正、实数、有限数。
5. 从 mission 10 开始，`ECSA_factor_cell_in` 必须逐片等于上一个 `ccl_feedback.ECSA_factor_cell_after`。
6. `pO2_ccl_Pa` 和 `pH2_acl_Pa` 必须保持为正。
7. CCL 电位重构残差必须低于现有阈值。
8. 混合边界不得存在入口流量约束失配、非法出口压力或反向流动。

### 11.2 CCL 回传数据

1. `cell_ids` 与航空文件的编号及顺序完全一致。
2. `ECSA_factor_cell_before` 与本批航空输入一致。
3. `ECSA_factor_cell_after` 为 `350×1` 正、实数、有限数。
4. `end_mission-start_mission+1 = n_missions_in_batch`。
5. CCL 内部状态检查点文件存在，并且可由 CCL 模型独立恢复。
6. 质量守恒误差、ECSA 范围和 Pt 质量保持率写入批次摘要，不仅保存平均值。

## 12. 建议的唯一新主入口

为避免脚本数量继续增加，建议后续只增加一个耦合调度主入口，例如：

```text
run_aviation_ccl_coupled_v1.m
```

该入口只负责：

1. 读取或创建 `run_manifest`。
2. 根据 `checkpoint_latest` 判断下一步。
3. 将当前 ECSA 向量传入航空主函数。
4. 构造和验证 `aviation_exchange`。
5. 调用 CCL 侧提供的单一标准包装接口，将 `coupling_interval_missions` 作为重复 mission 数传入。
6. 验证 `ccl_feedback`，更新检查点并进入下一批。
7. 在总 mission 数结束后再运行一次最终航空工况并保存性能摘要。

航空侧仍复用 `run_pemfc_transient_aviation_profile_v1`，CCL 侧仅需对外提供一个稳定包装函数。调度器不应直接依赖 CCL 内部粒子数组的字段名。

## 13. 实现前需要固定的接口结论

根据当前主程序，建议首版直接采用以下约定：

1. `coupling_interval_missions = 10`，`ccl_checkpoint_interval_missions = 1`。
2. 每个耦合点的航空任务从当前标准初始工况重新初始化，不传递上一次航空末状态。
3. CCL 模型在同一批内将当前 `aviation_exchange` 重复 10 次，但 CCL 内部状态在 mission 之间连续承接。
4. CCL 反馈给航空模型的唯一必需物理向量是逐片 `ECSA_factor_cell_after`。
5. 所有其他 CCL 内部状态作为不透明检查点由 CCL 模型自身保存和恢复。
6. 航空与 CCL 的主交换文件使用 MAT v7.3，CSV 仅用于摘要。
7. 后续通过对比 `coupling_interval_missions = 10`、5 和 1 的 ECSA、功率及 `CV_V` 结果，评估分批更新带来的误差与计算时间权衡。

