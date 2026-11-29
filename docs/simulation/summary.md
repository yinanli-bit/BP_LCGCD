# A2 控制变量实验汇总

2026-11-29 按用户要求结束仿真。前三组完整完成，第四组在首个 p 点完成前中止。B2 已取消、未运行；没有后台任务，不自动续跑。未 commit/push。

## 配置与结果文件

固定 T=8、fixed=true、scale=0.625、post=BP_POST_ALWAYS；baseline 为 delta=8、limit=128、stop=DISABLED。T=8 取自上一轮 fixed BP 对照结果。各组只改变一个变量，同组所有实例共享每个 physical Pauli error、syndrome 和帧序列。

全局：max_frames=1000、failure_target=100、seed=2026；p_start=.02、p_stop=.12、p_step=.03，实际点 .02/.05/.08/.11。达到帧上限或所有实例均失败至少 100 次时结束当前 p。

| 顺序 | 变量配置 | 状态 | CSV |
| --- | --- | --- | --- |
| [01_algorithm](01_algorithm.md) | QNMS、BP-LCGCD | 完成，exit=0，8 行 | [result.csv](../../results/quantum/01_algorithm/A2/result.csv) |
| [02_delta](02_delta.md) | 0/4/8/12 | 完成，exit=0，16 行 | [result.csv](../../results/quantum/02_delta/A2/result.csv) |
| [03_stop_policy](03_stop_policy.md) | disabled/trivial/DAI | 完成，exit=0，12 行 | [result.csv](../../results/quantum/03_stop_policy/A2/result.csv) |
| [04_candidate_limit](04_candidate_limit.md) | 128/512/1024/2048 | 用户中止，exit=143，无完整 p 点 | [result.csv（空）](../../results/quantum/04_candidate_limit/A2/result.csv) |

每组同目录保留 run.log；stdout.log.xz 已于 2026-11-30 按用户要求清理，见 [cleanup.md](cleanup.md)。前三组 CSV 的行数、LER、BP 总轮数和候选计数均已再次核对，所有实例平均 BP 实际轮数为 8。

## Algorithm

| p | 共同帧数 | QNMS 失败数／LER | BP-LCGCD 失败数／LER |
| --- | ---: | ---: | ---: |
| .02 | 1000 | 1／0.100% | 0／0.000% |
| .05 | 1000 | 82／8.200% | 45／4.500% |
| .08 | 249 | 121／48.594% | 100／40.161% |
| .11 | 118 | 104／88.136% | 100／84.746% |

BP-LCGCD 在四个点的 LER 均更低，p=.05 相对下降 45.12%。QNMS 的 LC 搜索为 0；关闭早停的 BP-LCGCD 每帧为 128。

## Delta

| delta | Trellis 状态数 | .02/.05/.08/.11 的失败数 |
| ---: | ---: | --- |
| 0 | 1 | 0/46/104/101 |
| 4 | 16 | 0/45/102/100 |
| 8 | 256 | 0/45/100/100 |
| 12 | 4096 | 0/45/100/100 |

帧数同上表，所有实例均为 128 候选/frame。delta=8 与 12 逐点结果相同；当前预算下推荐 8。12 达到当前 state_limit=4096 允许的工程上限，增加到 12 没有改善 LER。

delta=4 仅在 p=.08 多失败 2 帧，适合更重视状态规模的场景。16/256 是状态数之比，不按比例推算运行时间。

## Stop policy

三种策略逐点失败数完全相同，均为 0/45/100/100。平均候选评分数：

| p | disabled | trivial | DAI |
| --- | ---: | ---: | ---: |
| .02 | 128.000 | 1.127 | 1.001 |
| .05 | 128.000 | 11.287 | 7.529 |
| .08 | 128.000 | 62.715 | 53.598 |
| .11 | 128.000 | 112.932 | 109.169 |

每种策略共处理 2367 帧，总候选数为 302976/41356/34758。Trivial/DAI 分别减少 86.35%/88.53%；按实际帧数加权的平均数为 17.472/14.684。

DAI 是已完成实验中 LER/搜索量折中最好的选择；需要严格的剩余评分下界证明时用 Trivial。DAI 保持现有近似停止语义。

## Candidate limit：已中止

该组从 13:08:46 运行至 22:40:42，按用户要求停止。首个 p=.02 未完成，CSV 为空，没有正式预算比较结论。

首帧观察为：名义 128/512/1024/2048，实际输出 128/512/587/587。大预算在该帧先触及现有 SLVA 路径池限制；65536 live slots、64 MiB 未修改。587 不是跨帧通用上限。

## 当前 A2 推荐配置

```text
algorithm = BP_LCGCD
bp_iterations = 8
bp_fixed_iterations = true
nms_scale = 0.625
delta = 8
candidate_limit = 128
post_policy = BP_POST_ALWAYS
stop_policy = QUANTUM_STOP_DAI
```

这是已完整测试的 stop_dai 实例：保持本批最低逐点 LER，同时减少候选搜索。严格下界需求可选已测试的 Trivial。较大预算的推荐待以后明确要求重跑后再更新；本次不续跑，不安排 B2。

## 修改范围与验证

本批源码只改 main.c 的 experiments[]，另改 run_quantum_sim.sh，并写入 docs/simulation 和结果日志。28 个其他 src/include 文件的 SHA256、main.c 数组之外内容均与批次启动前一致；译码数学和 logical recovery check 未改变。

四组构建通过，前三组完整仿真及 CSV 校验通过。第四组的 143 来自用户停止。本批未重跑整套测试、未绘图、未 commit/push。

状态见 [status.md](status.md)，后续上下文见 [context_handoff.md](context_handoff.md)。
