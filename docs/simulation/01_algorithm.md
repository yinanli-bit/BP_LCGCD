# 01_algorithm：A2 的 algorithm 控制变量实验

本组唯一变化变量：`algorithm`。状态：done。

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
    {"qnms", QNMS, 8, true, .625, 8, 128, BP_POST_ALWAYS, QUANTUM_STOP_DISABLED},
    {"bp_lcgcd", BP_LCGCD, 8, true, .625, 8, 128, BP_POST_ALWAYS, QUANTUM_STOP_DISABLED},
};
```

## 文件与运行状态

- CSV：[result.csv](../../results/quantum/01_algorithm/A2/result.csv)
- 进度/错误/返回码：[run.log](../../results/quantum/01_algorithm/A2/run.log)
- 完整教学 stdout：`stdout.log.xz`（已于 2026-11-30 按用户要求清理）
- 开始：2026-11-29T11:59:54+08:00；结束：2026-11-29T12:10:02+08:00。

- shell 返回码：0；CSV 验证通过，共 8 行数据。

## 主要结果

| p | experiment | frames | failures | LER | avg BP iterations | avg LC searches |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0.02 | qnms | 1000 | 1 | 0.100% | 8 | 0.000 |
| 0.02 | bp_lcgcd | 1000 | 0 | 0.000% | 8 | 128.000 |
| 0.05 | qnms | 1000 | 82 | 8.200% | 8 | 0.000 |
| 0.05 | bp_lcgcd | 1000 | 45 | 4.500% | 8 | 128.000 |
| 0.08 | qnms | 249 | 121 | 48.594% | 8 | 0.000 |
| 0.08 | bp_lcgcd | 249 | 100 | 40.161% | 8 | 128.000 |
| 0.11 | qnms | 118 | 104 | 88.136% | 8 | 0.000 |
| 0.11 | bp_lcgcd | 118 | 100 | 84.746% | 8 | 128.000 |

## 结果分析

- p=0.02：最低 LER 为 bp_lcgcd，0.000%；最少平均 LC 候选数为 qnms，0.000。
- p=0.05：最低 LER 为 bp_lcgcd，4.500%；最少平均 LC 候选数为 qnms，0.000。
- p=0.08：最低 LER 为 bp_lcgcd，40.161%；最少平均 LC 候选数为 qnms，0.000。
- p=0.11：最低 LER 为 bp_lcgcd，84.746%；最少平均 LC 候选数为 qnms，0.000。

| experiment | 四个 p 等权平均 LER | 四个 p 等权平均 LC candidates/frame |
| --- | ---: | ---: |
| qnms | 36.257% | 0.000 |
| bp_lcgcd | 32.352% | 128.000 |

本组按四点等权平均 LER 排序（同分时选搜索数更少者），首选 `bp_lcgcd`。上述等权值用于扫描配置排序；逐点结果见上表。

QNMS 的 LC 次数为零；两算法 BP 轮数均固定为 8。LER 的变化体现增加 LC 后处理的效果。

### 结论

BP-LCGCD 在四个 p 点的 LER 全部低于 QNMS。p=0.05 时从 8.2% 降至 4.5%，减少 37 个失败，相对下降 45.12%；p=0.08 时从 48.594% 降至 40.161%。本轮以纠错效果为目标，选择 BP-LCGCD。代价是每帧增加 128 个完整候选评分，BP 轮数仍为 8。

日志归档：运行时的 gzip stdout 已在仿真结束后完整解压并转存为 xz；转换流水线返回 0，保留全部 stdout 内容。归档从约 17 GiB 减至约 831 MiB。

## 日志清理说明

2026-11-30 已按用户授权删除教学 stdout 归档，CSV、run.log 和本报告保留，见 [cleanup.md](cleanup.md)。前文归档体积及转换过程为运行时的历史记录。
