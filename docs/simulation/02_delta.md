# 02_delta：A2 的 delta 控制变量实验

本组唯一变化变量：`delta`。状态：done。

范围：只运行 A2。用户已取消 B2；没有安排或启动 B2 仿真。

固定基线：BP T=8、fixed=true、scale=0.625、post=BP_POST_ALWAYS、delta=8、candidate_limit=128、stop=DISABLED。每组仅修改其研究变量。

正式全局设置取自启动前当前脚本：p_start=0.02、p_stop=0.12、p_step=0.03，实际点为 0.02/0.05/0.08/0.11；max_frames=1000、failure_target=100、seed=2026。没有减少帧数或失败目标。上一轮已完成 T 对照使用 500/80，本轮采用脚本当前明确的 1000/100。

T=8 的选择依据：上一轮 A2 的 0.02/0.05/0.08/0.11 点，lc_T8 失败数为 0/22/80/80，均为该组最低。

新增大参数要求：delta 扫描 0/4/8/12；candidate_limit 扫描 128/512/1024/2048。delta=12 对应 4096 状态，是现有 state_limit 的上限。现有 SLVA 路径池 65536、64 MiB 不改；若实际候选数未达到大预算，将如实记录。

同组所有实例使用 main.c 同一 physical error / measured syndrome，帧序列、p、seed 相同；各组从相同 seed/frame 0 开始，失败目标会产生不同长度的共同前缀。

每次完整仿真返回、检查退出码与 CSV 后才开始下一组。stdout 完整保存在 stdout.log.xz（xz -T2 -3），stderr、参数及起止状态保存在 run.log。不绘图、不修改算法、不提交或推送。


## Experiment 配置

```c
static const QuantumExperiment experiments[] = {
    {"delta_0", BP_LCGCD, 8, true, .625, 0, 128, BP_POST_ALWAYS, QUANTUM_STOP_DISABLED},
    {"delta_4", BP_LCGCD, 8, true, .625, 4, 128, BP_POST_ALWAYS, QUANTUM_STOP_DISABLED},
    {"delta_8", BP_LCGCD, 8, true, .625, 8, 128, BP_POST_ALWAYS, QUANTUM_STOP_DISABLED},
    {"delta_12", BP_LCGCD, 8, true, .625, 12, 128, BP_POST_ALWAYS, QUANTUM_STOP_DISABLED},
};
```

## 文件与运行状态

- CSV：[result.csv](../../results/quantum/02_delta/A2/result.csv)
- 进度/错误/返回码：[run.log](../../results/quantum/02_delta/A2/run.log)
- 完整教学 stdout：`stdout.log.xz`（已于 2026-11-30 按用户要求清理）
- 开始：2026-11-29T12:10:05+08:00；结束：2026-11-29T12:47:00+08:00。

- shell 返回码：0；CSV 验证通过，共 16 行数据。

## 主要结果

| p | experiment | frames | failures | LER | avg BP iterations | avg LC searches |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0.02 | delta_0 | 1000 | 0 | 0.000% | 8 | 128.000 |
| 0.02 | delta_4 | 1000 | 0 | 0.000% | 8 | 128.000 |
| 0.02 | delta_8 | 1000 | 0 | 0.000% | 8 | 128.000 |
| 0.02 | delta_12 | 1000 | 0 | 0.000% | 8 | 128.000 |
| 0.05 | delta_0 | 1000 | 46 | 4.600% | 8 | 128.000 |
| 0.05 | delta_4 | 1000 | 45 | 4.500% | 8 | 128.000 |
| 0.05 | delta_8 | 1000 | 45 | 4.500% | 8 | 128.000 |
| 0.05 | delta_12 | 1000 | 45 | 4.500% | 8 | 128.000 |
| 0.08 | delta_0 | 249 | 104 | 41.767% | 8 | 128.000 |
| 0.08 | delta_4 | 249 | 102 | 40.964% | 8 | 128.000 |
| 0.08 | delta_8 | 249 | 100 | 40.161% | 8 | 128.000 |
| 0.08 | delta_12 | 249 | 100 | 40.161% | 8 | 128.000 |
| 0.11 | delta_0 | 118 | 101 | 85.593% | 8 | 128.000 |
| 0.11 | delta_4 | 118 | 100 | 84.746% | 8 | 128.000 |
| 0.11 | delta_8 | 118 | 100 | 84.746% | 8 | 128.000 |
| 0.11 | delta_12 | 118 | 100 | 84.746% | 8 | 128.000 |

## 结果分析

- p=0.02：最低 LER 为 delta_0, delta_4, delta_8, delta_12，0.000%；最少平均 LC 候选数为 delta_0, delta_4, delta_8, delta_12，128.000。
- p=0.05：最低 LER 为 delta_4, delta_8, delta_12，4.500%；最少平均 LC 候选数为 delta_0, delta_4, delta_8, delta_12，128.000。
- p=0.08：最低 LER 为 delta_8, delta_12，40.161%；最少平均 LC 候选数为 delta_0, delta_4, delta_8, delta_12，128.000。
- p=0.11：最低 LER 为 delta_4, delta_8, delta_12，84.746%；最少平均 LC 候选数为 delta_0, delta_4, delta_8, delta_12，128.000。

| experiment | 四个 p 等权平均 LER | 四个 p 等权平均 LC candidates/frame |
| --- | ---: | ---: |
| delta_0 | 32.990% | 128.000 |
| delta_4 | 32.552% | 128.000 |
| delta_8 | 32.352% | 128.000 |
| delta_12 | 32.352% | 128.000 |

本组按四点等权平均 LER 排序（同分时选搜索数更少者），首选 `delta_8`。上述等权值用于扫描配置排序；逐点结果见上表。

delta=0/4/8/12 对应 1/16/256/4096 个 Trellis 状态。候选评分次数相同也不意味着 Trellis 运算量相同。

### 结论与本轮上限

delta=8 和 12 的逐点失败数、LER 和平均候选数完全相同；把 Trellis 状态从 256 增至 4096 没有带来收益。当前 128 候选预算下，A2 的 delta 收益在 8 已经饱和，推荐 delta=8。delta=12 同时到达当前 state_limit=4096 允许的工程上限。

delta=4 使用 16 个状态，只在 p=0.08 比 delta=8 多失败 2 帧（102 对 100），其他三个点完全相同。若优先压低 Trellis 状态规模，可用 delta=4；若优先取本轮最低 LER，用 delta=8。状态数的减少是结构性资源差别，不按比例推算运行时间。

日志归档：仿真完成后将完整 gzip stdout 无损转存为 xz，转换流水线返回 0，全部 stdout 内容保留。归档从约 67 GiB 减至约 3.1 GiB。

## 日志清理说明

2026-11-30 已按用户授权删除教学 stdout 归档，CSV、run.log 和本报告保留，见 [cleanup.md](cleanup.md)。前文归档体积及转换过程为运行时的历史记录。
