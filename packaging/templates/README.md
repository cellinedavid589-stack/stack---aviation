# PEMFC 当前模型学习包 · 2026-12-11

本包为重新学习模型、推导公式和开启新对话整理。计算源码取自一次冻结快照，按入口依赖提取；没有修改物理方程，也没有清理原工程。它不是全工程备份，也不是旧检查点续算包。

**版本冻结：北京时间 2026-12-11 08:31:51。** 打包后续检查发现原工程 `Output_V.m` 已改用水批量/并行入口；本包保持冻结版本及其已核对的完整 NTNP 结果一致性，没有混入该更新。关于“生产/候选”的描述均指本包冻结时点，原工程之后的开发不由本包代表。差异另记在 `provenance/live_source_drift.json`。

## 从这里开始

1. [当前模型、工况与证据状态](<human read/00_阅读入口与当前状态.md>)。
2. [模块、调用顺序与接口](<human read/01_模块与调用关系.md>)。
3. [公式、变量与源码索引](<human read/02_公式_变量_代码索引.md>)。
4. [独立算例与验证边界](<human read/03_算例与验证边界.md>)。
5. [新对话交接说明](<human read/04_新对话交接.md>)。

`human read/原始说明` 保留选定设计/实施记录；每份副本添加了状态提示并重定位本地链接。`references` 保存已有相关文献和用户提供的审查报告。`evidence` 仅保留少量 CSV、JSON 和图，不包含批量 MAT 检查点。`model` 内保留原文件边界和函数名。

## 启动

将压缩包解压到独立目录，在 MATLAB 中把当前目录切换到本 README 所在目录：

```matlab
restoredefaultpath
learning_setup;
report = learning_examples(false); % 水、电势、Pt 层接口、流量、两单片热模型
% 以下命令额外计算 350 单片、0~1 s 飞行，需更多时间：
report = learning_examples(true);
```

不要对原工程和学习包同时 `addpath(genpath(...))`。`learning_setup` 会检查关键函数是否被其他目录的同名文件遮蔽。完整飞行和 40 次衰退不会由学习入口自动启动。

依赖扫描记录 MATLAB、Curve Fitting Toolbox、Parallel Computing Toolbox；并行工具箱主要用于衰退批次/并行任务。打包验证环境为 MATLAB R2025a；未进行其他版本或服务器运行验证。完整逐文件校验可在 Python 3 中运行 `python verify_package.py`。

## 可追溯性

- [完整载荷与 SHA256 清单](manifest.json)；清单不包含自身，ZIP 另有 SHA256 文件。
- [原文件到包内文件映射](source_map.csv)：源码应原样一致，文档副本的变换另行标识。
- [全部源码签名索引](<human read/05_全部源码索引.md>)。
- [已完成 NTNP 飞行的源码对应检查](provenance/complete_flight_source_comparison.json)。

原说明中“目前”“已完成”均有写作时点；当前入口文档优先解释本包状态。已经算完一个工况，不代表所有工况与全部物理假设均已验证。
