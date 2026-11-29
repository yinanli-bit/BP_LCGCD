# 03_stop_policy：A2 的 stop_policy 控制变量实验

本组唯一变化变量：`stop_policy`。状态：done。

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
    {"stop_disabled", BP_LCGCD, 8, true, .625, 8, 128, BP_POST_ALWAYS, QUANTUM_STOP_DISABLED},
    {"stop_trivial", BP_LCGCD, 8, true, .625, 8, 128, BP_POST_ALWAYS, QUANTUM_STOP_TRIVIAL},
    {"stop_dai", BP_LCGCD, 8, true, .625, 8, 128, BP_POST_ALWAYS, QUANTUM_STOP_DAI},
};
```

## 文件与运行状态

- CSV：[result.csv](../../results/quantum/03_stop_policy/A2/result.csv)
- 运行日志：[run.log](../../results/quantum/03_stop_policy/A2/run.log)
- 完整 stdout：`stdout.log.xz`（已于 2026-11-30 按用户要求清理）
- 开始：2026-11-29T12:49:50+08:00；结束：2026-11-29T13:09:13+08:00；退出码：0。
- 已核对 12 行、四个 p 点、各实例相同帧数、BP 实际总轮数及候选计数。

## 主要结果

| p | experiment | frames | failures | LER | avg BP iterations | avg LC searches |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0.02 | stop_disabled | 1000 | 0 | 0.000% | 8 | 128.000 |
| 0.02 | stop_trivial | 1000 | 0 | 0.000% | 8 | 1.127 |
| 0.02 | stop_dai | 1000 | 0 | 0.000% | 8 | 1.001 |
| 0.05 | stop_disabled | 1000 | 45 | 4.500% | 8 | 128.000 |
| 0.05 | stop_trivial | 1000 | 45 | 4.500% | 8 | 11.287 |
| 0.05 | stop_dai | 1000 | 45 | 4.500% | 8 | 7.529 |
| 0.08 | stop_disabled | 249 | 100 | 40.161% | 8 | 128.000 |
| 0.08 | stop_trivial | 249 | 100 | 40.161% | 8 | 62.715 |
| 0.08 | stop_dai | 249 | 100 | 40.161% | 8 | 53.598 |
| 0.11 | stop_disabled | 118 | 100 | 84.746% | 8 | 128.000 |
| 0.11 | stop_trivial | 118 | 100 | 84.746% | 8 | 112.932 |
| 0.11 | stop_dai | 118 | 100 | 84.746% | 8 | 109.169 |

## 结果分析

- p=0.02：最低 LER 为 stop_disabled, stop_trivial, stop_dai，0.000%。
- p=0.05：最低 LER 为 stop_disabled, stop_trivial, stop_dai，4.500%。
- p=0.08：最低 LER 为 stop_disabled, stop_trivial, stop_dai，40.161%。
- p=0.11：最低 LER 为 stop_disabled, stop_trivial, stop_dai，84.746%。

| experiment | 四点等权平均 LER | 四点等权平均 LC searches/frame |
| --- | ---: | ---: |
| stop_disabled | 32.352% | 128.000 |
| stop_trivial | 32.352% | 47.015 |
| stop_dai | 32.352% | 42.824 |

三种策略的等权平均 LER 并列；`stop_dai` 的候选数最少，因此折中首选 DAI。

stop_trivial 相对 disabled 的平均候选数降低 63.27%，等权 LER 从 32.352% 变为 32.352%。

stop_dai 相对 disabled 的平均候选数降低 66.54%，等权 LER 从 32.352% 变为 32.352%。

### 结论

三种策略的逐点逻辑失败数完全一致：0、45、100、100。DAI 在四个点的平均候选数都最低，因此是本轮 LER/搜索量折中的首选。四点等权平均候选数从 disabled 的 128 降至 42.824，减少 66.54%；Trivial 降至 47.015，减少 63.27%。

低错误率时收益最大：p=0.02 的 Trivial/DAI 平均仅 1.127/1.001 个候选；p=0.05 为 11.287/7.529，而 disabled 始终是 128。高错误率 p=0.11 时两者仍需 112.932/109.169 个候选，早停节省缩小。

本轮实测优先选 DAI；若运行要求严格的剩余评分下界证明，则选 Trivial。DAI 的近似停止语义保持原 API 定义，不把本轮相同 LER 改写成严格最优性保证。

### 本批实际搜索总量

各实例均处理 2367 个点内帧样本：

| 策略 | 总候选数 | 每帧平均候选数（按实际帧数加权） | 相对 disabled 总量减少 |
| --- | ---: | ---: | ---: |
| stop_disabled | 302976 | 128.000 | 0.00% |
| stop_trivial | 41356 | 17.472 | 86.35% |
| stop_dai | 34758 | 14.684 | 88.53% |

该表按本批实际帧数加权；前面的四点等权指标用于参数扫描排序，权重口径不同。两种口径均以 DAI 的搜索量最低。

## 日志清理说明

2026-11-30 已按用户授权删除教学 stdout 归档，CSV、run.log 和本报告保留，见 [cleanup.md](cleanup.md)。前文归档体积及转换过程为运行时的历史记录。
