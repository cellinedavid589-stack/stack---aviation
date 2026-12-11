# 航空工况—CCL 衰退耦合接口说明 v1

> 2026-12-09 更新：本文保留旧标量 v1 协议作为历史说明。当前同名调度入口已使用分层 v2 数据与过程观察，调用方式和验证范围见 [39 号实现与检查](human%20read/39_分层Pt接口与循环批次耦合_实现与检查_20261209.md)。旧 v1 检查点不支持直接恢复到新版。

## 1. 生产入口与固定默认值

唯一生产调度入口为：

```matlab
result = run_aviation_ccl_coupled_v1(cfg);
```

默认配置为：

| 字段 | 默认值 | 含义 |
|---|---:|---|
| `total_degradation_missions` | 40 | CCL 总退化 mission 数 |
| `coupling_interval_missions` | 10 | 每份航空 forcing 重复推进的 mission 数 |
| `ccl_checkpoint_interval_missions` | 1 | 全堆 CCL 检查点间隔 |
| `n_cell` | 350 | 单体数 |
| `aviation_t_end_s` | 1200 | 单次航空任务时长，s |
| `aviation_dt_s` | 1 | 航空和 CCL 外层时间步，s |
| `aviation_progress_interval_s` | 10 | 航空进度输出间隔，s |
| `aviation_save_full_network_state` | `false` | 内存耦合不保留完整网络历史；不影响物理求解 |
| `ccl_param_overrides` | `struct()` | CCL 物理/数值参数覆盖结构 |
| `n_workers` | `[]` | 空值采用本地并行配置；已有池始终复用 |
| `operating_condition_id` | `normal_temp_normal_pressure` | 四工况目录中的工况 ID |
| `output_root` | `stack - aviation/coupled_runs` | 耦合运行根目录 |
| `run_id` | `<operating_condition_id>_<毫秒时间戳>` | 新运行标识 |
| `resume_run_dir` | `''` | 非空时从指定运行目录恢复 |

首版强制 CCL 使用 `H2Air` 边界、`direct_end_to_start_concatenation` 周期拼接和每 mission 检查点。与这些耦合语义冲突的 `ccl_param_overrides` 会在计算前报错。

四工况由 `aviation_ccl_operating_condition_v1.m` 集中定义：

| 工况 ID | 气体入口/冷却液/初始温度，°C | 阳极压力，kPa | 阴极压力，kPa | 阴/阳极 RH | 空气/氢气过量比 |
|---|---:|---:|---:|---:|---:|
| `normal_temp_normal_pressure` | 75 / 75 / 80 | 270 → 210 | 250 → 190 | 0.6 / 0.6 | 1.4 / 1.4 |
| `normal_temp_low_pressure` | 75 / 75 / 80 | 190 → 130 | 170 → 110 | 0.6 / 0.6 | 1.4 / 1.4 |
| `high_temp_normal_pressure` | 90 / 85 / 90 | 270 → 210 | 250 → 190 | 0.6 / 0.6 | 1.4 / 1.4 |
| `high_temp_low_pressure` | 90 / 85 / 90 | 190 → 130 | 170 → 110 | 0.6 / 0.6 | 1.4 / 1.4 |

阳极在整个压力剖面中保持比阴极高 20 kPa；初始到巡航均下降 60 kPa。

## 2. 航空接口

`run_pemfc_transient_aviation_profile_v1(cfg)` 新增：

```text
cfg.ECSA_factor_cell          标量或 n_cell×1 向量
cfg.coupling_point_mission    当前耦合点 mission，默认 0
```

标量会展开为逐片向量。ECSA 必须为实数、有限、严格大于零且不超过首版接口上限 `2.0`；非法值使用 `PemfcAviation:InvalidECSAFactor` 报错，不裁剪。零 ECSA 被定义为耦合终止条件。

`summary` 新增或明确记录：

```text
coupling_point_mission
is_BOL
ECSA_factor_mean
ECSA_factor_min
ECSA_factor_max
CV_ECSA
CV_ECSA_pct
```

输出校验逐片比较 `state.elec.ECSA_factor_cell`、`hist.ccl.ECSA_factor_cell`、CCL 长表与本次输入，并核对单体编号顺序。`save_results=false` 时不写航空完整 MAT/CSV。

每次航空调用都由 `Pemfc_process_transient_v1` 按当前工况的初始温度重新初始化。上一航空任务的流场、温度、水状态和冷却缓存不跨耦合点传递。

## 3. `aviation_exchange`

调度器从航空内存结果构造单一结构体。CCL 必需数组为：

```text
cell_ids               1×350
t_s                    1201×1
V_ccl_rhe_V            1201×350
T_ccl_K                1201×350
RH_ccl_frac            1201×350
pO2_ccl_Pa             1201×350
pH2_acl_Pa             1201×350
```

留档诊断还包括 `flight_phase`、`i_current_A_cm2`、电压分解、`lambda_ccl`、`s_ccl`、未截断 RH、恒等式残差、`stack_table`、`summary` 和 `ECSA_factor_cell_in`。

`meta.units` 明确记录各数组单位；保存前验证时间网格、维度、实数/有限性、正分压、RH 范围、单体顺序以及：

```text
V_ccl_rhe_V = V_cell_V + eta_ohm_V + eta_a_V
```

残差阈值为 `1e-10 V`。forcing SHA-256 基于实际 CCL 数组、时间网格、单体编号和输入 ECSA 内容，不使用文件名或路径。`meta` 另外保存 `operating_condition_id` 和工况快照 SHA-256，用于防止恢复时串用其他工况的交换文件。

## 4. CCL 批次接口

```matlab
[ccl_states_after,ccl_feedback,batch_diagnostics] = ...
    ccl_life_run_coupled_batch( ...
    aviation_exchange,ccl_states_before,params,batch_request);
```

`ccl_states_before` 和 `ccl_states_after` 为每片一个完整状态的 cell 向量。完整状态持续保留：

```text
state.t
state.ccl.d
state.ccl.Num
state.ccl.theta
state.ccl.cPt
state.ccl.active
state.initial.*
```

第一批允许空状态并调用 `ccl_life_initialize`；非第一批缺少状态会报错。批次采用外层 mission、内层单体 `parfor`。调度器只在没有并行池时创建一次，后续批次复用；批次函数自身要求池已存在。

一个航空时间步内：

- `V_ccl_rhe_V` 使用相邻端点线性插值；
- `T_ccl_K`、`RH_ccl_frac`、`pO2_ccl_Pa`、`pH2_acl_Pa` 使用该步末端样本；
- CCL 内部使用原有 `numerics.substeps` 继续细分。

该离散约定需要在后续动态阶段与旧独立入口做数值等价性确认。

只有 350 片都成功且状态维度、状态时间和绝对 ECSA 有效时，当前 mission 才提交。`mass_balance_error` 只进入逐片/逐 mission 诊断，不作为提交门槛。

`ccl_feedback.ECSA_factor_cell_after` 直接来自每片 `ccl_life_metrics` 的：

```text
GSA / state.initial.gsa0
```

它始终是相对 mission 0/BOL 的绝对保持率。调度器用它替换当前 ECSA，不与旧 ECSA 相乘。

## 5. 状态机和恢复

全局状态仅使用：

```text
initialized
aviation_complete
ccl_batch_complete
final_aviation_complete
complete
```

默认转移为：

```text
initialized
  -> aviation_complete (mission 0)
  -> ccl_batch_complete (mission 10)
  -> aviation_complete (mission 10)
  -> ...
  -> ccl_batch_complete (mission 40)
  -> final_aviation_complete (mission 40)
  -> complete
```

恢复规则：

- `aviation_complete`：读取已保存交换结构，直接进入当前 CCL 批次；
- `ccl_batch_complete`：读取绝对 ECSA 和完整 CCL 状态，运行下一耦合点航空模型；
- 批次中断：批次函数读取相同目录的 `ccl_checkpoint_latest.mat`，从最后完整全堆 mission 继续；
- `final_aviation_complete`：只生成最终摘要；
- 航空交换文件已验证但全局检查点尚未提升时，调度器复用该交换文件，不重复航空求解。

恢复时除 `n_workers` 外，不允许修改运行清单中的配置。工况快照及其哈希随 `run_manifest.mat` 保存，恢复始终使用该次运行的快照。

## 6. 文件结构与原子保存

```text
coupled_runs/
  aviation_ccl_<operating_condition_id>_<timestamp>/
    run_manifest.mat
    coupling_history.csv
    checkpoint_latest.mat
    run_summary.mat
    run_summary.csv
    coupling_points/
      mission_0000/
        aviation_exchange_at_mission_0000.mat
        aviation_summary.csv
      mission_0010/
        ccl_state_checkpoint_mission_0001.mat
        ...
        ccl_state_checkpoint_mission_0010.mat
        ccl_checkpoint_latest.mat
        ccl_feedback_after_mission_0010.mat
        aviation_exchange_at_mission_0010.mat
        aviation_summary.csv
      mission_0020/
      mission_0030/
      mission_0040/
    batch_summaries/
      ccl_missions_0001_0010.csv
      ccl_batch_diagnostics_0001_0010.mat
    logs/
```

MAT 使用 v7.3。检查点和交换文件按“同目录临时文件 → 回读 → 校验 schema/run_id/mission/维度/内容哈希 → `movefile` 提升”保存。检查点内文件索引均为运行目录相对路径，可整体迁移。

四工况可共用同一 `output_root`，但每个运行只写自己的 `aviation_ccl_<run_id>` 子目录。新运行的自动 `run_id` 含工况 ID 和毫秒时间戳；手工指定的目录若已存在，调度器在任何结果写入前报 `RunDirectoryExists`，不覆盖已有运行。
