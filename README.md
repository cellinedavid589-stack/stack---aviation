# PEMFC 航空电堆：模型、推导与代码

本仓库用于同步当前开发工程的 MATLAB 源码、模型说明和必要的小型输入。本地 Codex 负责实现与运行检查；GitHub 保存明确版本；Antigravity 阅读已同步的文件，协助理解公式、审查假设和讨论改造。物理方案由用户确认后再实现。

**这是当前开发工程，不是 2026-12-11 08:31 冻结的学习包。** 当前根目录 `Output_V.m` 已接入 `pemfc_water_batch.m`；旧学习包没有这一更新。学习包、检查点和完整计算结果保留在本地，默认不纳入 Git。后续以 Git 提交编号识别每轮讨论的版本。

## 阅读入口

先读 [项目约定](AGENTS.md) 和 [重构需求](<human read/01_项目重构需求说明.md>)，再按正在研究的模块查阅下表。说明中的“当时已完成”有时间边界，应与实际源码交叉核对；讨论稿中的设想不自动代表当前实现。

| 模块 | 实现入口 | 对应说明 |
|---|---|---|
| 独立单堆流量与几何 | [single_stack_flow_loop.m](single_stack_flow_loop.m)、[参数入口](pemfc_stage1_parameters.m) | [23：单堆与歧管尺寸](<human read/23_独立单堆与歧管尺寸调整_实现及短算例对照_20261125.md>) |
| 湿入口与电热固定点 | [wet_inlet_composition.m](wet_inlet_composition.m)、[pemfc_voltage_coupling.m](pemfc_voltage_coupling.m) | [20：入口组分与固定点](<human read/20_入口组分统一与电压固定点_实现与验证_20261119.md>) |
| MEA/气道稳态水 | [水参数](pemfc_water_parameters.m)、[水残差](pemfc_water_flux_residual.m)、[气道联合求解](pemfc_water_channel_steady.m) | [59：水边界守恒修订](<human read/59_水边界守恒修订_实施与独立验证_20261211.md>) |
| 水状态热启动与并行 | [pemfc_water_batch.m](pemfc_water_batch.m)、[Output_V.m](Output_V.m) | [64：热启动、并行与断点迁移](<human read/64_水模型热启动并行与断点迁移_20261211.md>) |
| 厚度局部电势 | [pemfc_potential_solve.m](pemfc_potential/pemfc_potential_solve.m) | [34：电势子模型](<human read/34_一维电势子模型实现与短算例对比_20261209.md>)、[35：耦合接入](<human read/35_局部电势接入完整短斜坡耦合与对比_20261209.md>) |
| 共用板热模型 | [thermal_shared_step.m](thermal_shared_mean3/thermal_shared_step.m) | [15：确认方案](<human read/15_共享板mean3整堆热瞬态_确认方案与接口_20261119.md>) |
| 局部 Pt 衰退与接口 | [ccl_life_step.m](ccl_life_step.m)、[层映射](ccl_coupling_layer_map.m) | [39：分层 Pt 与批次耦合](<human read/39_分层Pt接口与循环批次耦合_实现与检查_20261209.md>) |
| 四工况开环计算 | [飞行导出](export_aviation_openloop_profiles_v1.m)、[衰退分片](run_ccl_openloop_shard_v1.m) | [51：运行与检查](<human read/51_开环四工况计算_运行与检查说明_20261210.md>) |

私有仓库创建、上传、Antigravity 配置和后续同步见 [66：GitHub 与 Antigravity 操作指南](<human read/66_GitHub私有仓库与Antigravity协作_20261211.md>)。

## 模型状态与研究边界

- 推荐性能路线为 `single_stack + unified_composition + potential_field + shared_mean3 + voltage_fixed_point`。原飞行入口的无参默认设置不一定选择这条路线，实验调用应明确配置。
- [四工况目录](aviation_ccl_operating_condition_v1.m) 定义空气计量比 1.6、氢气 1.4、两侧入口 RH 0.6、单堆冷却流量 550 L/min；温度和压力按工况分开设置。这些入口目标不等于每片局部状态。
- 水模型保持稳态闭合；热启动复用的是数值初值。`water_parallel_workers=0` 为串行，正整数请求并行；进程池由实验层创建，不能仅指定 worker 数就假定核心会创建池。
- 64 号说明记录单点计时、数值等价、短段恢复及主动停止检查；它不证明更新后的四工况完整飞行已经全部完成。本次仓库配置没有重跑模型。
- 单次飞行内性能使用固定健康度。开环路线把固定飞行强迫用于连续 40 次 Pt 衰退，无性能反馈；反馈批次入口仍保留研究。
- Pt 内部厚度层序为气→膜；性能与交换数据为膜→气，通过显式映射连接。层序应结合膜侧 Pt 离子边界确认。
- 出口组成代表整片、沿程电流/耗氧分布、液水边界与储水、Sh 与几何对应、热源及相变记账仍需研究。数值收敛和守恒检查不替代物理验证。

## 目录与版本管理范围

| 路径 | 用途 | Git 策略 |
|---|---|---|
| 根目录 `.m` 与四个计算子目录 | 模型、接口、驱动和独立算例 | 保留原文件边界，纳入版本管理 |
| `human read/`、`new doc/`、根目录 `.md` | 原理、决策、实施和历史说明 | 纳入；旧记录按其时点解释 |
| `calibration/`、`calibration_data/` | 验证脚本及小型标定输入 | 纳入源码/输入，忽略日志与临时插入片段 |
| `openloop/`、`server_timing/` | 开环、Slurm 模板及计时工具 | 纳入工具和短输入，忽略生成的包及测试副本 |
| `packaging/` | 学习包构建工具和模板 | 纳入工具；`work_*` 为本地临时工作目录 |
| `*_results/`、`*_runs/`、子模块 `results/` | 大量输出、检查点和对应源码快照 | 忽略，原文件仍保留本地 |
| `deliverables/`、`ref pdf/` | 冻结学习包、原始论文库 | 忽略；需要时单独分享 |

MAT 文件默认忽略，但以下四个已知小型输入显式保留：三个根目录压缩机数据文件，以及 `server_timing/fixtures/ccl_forcing_short.mat`。新增必要输入时应在 `.gitignore` 中逐个列例外，避免误传大型结果。

历史说明中的本地绝对路径、原始结果链接、学习包链接可能指向未上传文件；这表示该证据在本地保留。源码读取者若需复核原始证据，应提出具体文件请求。GitHub 不是本项目完整数值结果备份。

## 独立阅读与短算例

Antigravity 仅阅读源码和 Markdown 时不需要 MATLAB。要实际运行算例，需要本地 MATLAB 与相应工具箱；既有验证使用 R2025a，服务器模板另配置了 R2025b 容器。版本适用性不能由文件能够打开推断。

在当前仓库根目录，可以从两个不依赖历史大结果的单片算例开始：

```matlab
addpath(pwd,fullfile(pwd,'calibration'),fullfile(pwd,'pemfc_potential'));
[water,diagnostics] = example_water_channel();
potential = example_pemfc_potential(false);
```

完整飞行、衰退批次和断点恢复按对应入口及实施说明配置。文件被 Git 忽略不会使本地计算失效，但新克隆没有被忽略的历史检查点；不要在新克隆里直接执行依赖这些路径的续算命令。

## 协作约定

每轮完成一个明确修改后，同步更新对应模型说明并记录实际检查，再由用户提交和推送。Antigravity 的独立阅读副本执行 `git pull --ff-only`，记录 `git rev-parse HEAD` 后重新读取相关文件。Git 更新文件不会自动改写旧聊天中的分析。

建议在 Antigravity 的任务开头明确：

> 本次只读审查。先读 README.md、AGENTS.md 和本轮指定模型说明；报告当前提交编号和工作区是否有改动。结论注明文件路径、函数名、变量单位和边界条件；区分实现事实、已确认设计、候选与待研究事项。先核对 pemfc_water_batch.m 是否存在，以及 Output_V.m 是否实际调用它。不要修改文件、提交、推送、启动完整飞行或衰退；不要把未运行的检查说成已通过。

该提示是工作分工，不是操作系统只读权限。涉及物理方程的修改继续按 AGENTS.md 先文档审阅；Antigravity 的审查建议由本地核对后再落地。
