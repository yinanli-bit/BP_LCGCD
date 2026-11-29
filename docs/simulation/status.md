# A2 顺序控制变量实验状态

范围：只运行 A2。用户已取消 B2；没有安排或启动 B2 仿真。

固定基线：BP T=8、fixed=true、scale=0.625、post=BP_POST_ALWAYS、delta=8、candidate_limit=128、stop=DISABLED。每组仅修改其研究变量。

正式全局设置取自启动前当前脚本：p_start=0.02、p_stop=0.12、p_step=0.03，实际点为 0.02/0.05/0.08/0.11；max_frames=1000、failure_target=100、seed=2026。没有减少帧数或失败目标。上一轮已完成 T 对照使用 500/80，本轮采用脚本当前明确的 1000/100。

T=8 的选择依据：上一轮 A2 的 0.02/0.05/0.08/0.11 点，lc_T8 失败数为 0/22/80/80，均为该组最低。

新增大参数要求：delta 扫描 0/4/8/12；candidate_limit 扫描 128/512/1024/2048。delta=12 对应 4096 状态，是现有 state_limit 的上限。现有 SLVA 路径池 65536、64 MiB 不改；若实际候选数未达到大预算，将如实记录。

同组所有实例使用 main.c 同一 physical error / measured syndrome，帧序列、p、seed 相同；各组从相同 seed/frame 0 开始，失败目标会产生不同长度的共同前缀。

每次完整仿真返回、检查退出码与 CSV 后才开始下一组。stdout 完整压缩保存（统一为 stdout.log.xz；前两组由 gzip 无损转存），stderr、参数及起止状态保存在 run.log。不绘图、不修改算法、不提交或推送。

| 顺序 | code | status | CSV | start | finish |
| --- | --- | --- | --- | --- | --- |
| 01_algorithm | A2 | done | [result.csv](../../results/quantum/01_algorithm/A2/result.csv) | 2026-11-29T11:59:54+08:00 | 2026-11-29T12:10:02+08:00 |
| 02_delta | A2 | done | [result.csv](../../results/quantum/02_delta/A2/result.csv) | 2026-11-29T12:10:05+08:00 | 2026-11-29T12:47:00+08:00 |
| 03_stop_policy | A2 | done | [result.csv](../../results/quantum/03_stop_policy/A2/result.csv) | 2026-11-29T12:49:50+08:00 | 2026-11-29T13:09:13+08:00 |
| 04_candidate_limit | A2 | stopped_by_user | [result.csv](../../results/quantum/04_candidate_limit/A2/result.csv) | 2026-11-29T13:08:46+08:00 | 2026-11-29T22:40:42+08:00 |

## 用户停止

2026-11-29T22:40:42+08:00 按用户要求终止第四组，exit_code=143（SIGTERM）。仿真、压缩和协调进程均已退出，不自动续跑。第四组未完成首个 p=0.02，CSV 为 0 字节；前三组 exit=0，分别有 8/16/12 行有效 CSV，已再次校验。

起止时间采用 run.log 的系统时钟；03→04 的时间记录回拨 27 秒，执行顺序由前一进程实际退出后才启动下一项保证。

上下文摘要：[context_handoff.md](context_handoff.md)。结果汇总：[summary.md](summary.md)。

## 后续清理

2026-11-30 按用户授权删除四个 stdout 归档与八个 LastTest.log，共 47.891 GiB。CSV、run.log 与正式报告保留，详见 [cleanup.md](cleanup.md)。
