# 04_candidate_limit：A2 的 candidate_limit 控制变量实验

本组唯一变化变量：`candidate_limit`。状态：stopped_by_user（用户要求停止）。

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
    {"limit_128", BP_LCGCD, 8, true, .625, 8, 128, BP_POST_ALWAYS, QUANTUM_STOP_DISABLED},
    {"limit_512", BP_LCGCD, 8, true, .625, 8, 512, BP_POST_ALWAYS, QUANTUM_STOP_DISABLED},
    {"limit_1024", BP_LCGCD, 8, true, .625, 8, 1024, BP_POST_ALWAYS, QUANTUM_STOP_DISABLED},
    {"limit_2048", BP_LCGCD, 8, true, .625, 8, 2048, BP_POST_ALWAYS, QUANTUM_STOP_DISABLED},
};
```

## 首帧资源观察

从本组完整 stdout 的首个物理帧解析，四个实例的实际 `Paths Returned` 分别为：

| 名义 candidate_limit | 首帧实际完整候选数 |
| ---: | ---: |
| 128 | 128 |
| 512 | 512 |
| 1024 | 587 |
| 2048 | 587 |

本组关闭早停。A2 的 binary syndrome rank 为 98，binary free dimension 为 154，候选空间远大于 2048；因此该帧在 587 个候选停止来自现有 SLVA 资源池限制，而非枚举耗尽。路径池保持 65536 个 live slots、64 MiB 配置，未改动。资源截断返回已有有效候选，仍执行相同的 logical recovery check，没有删除样本或直接把截断等同于逻辑失败。

这张表是首帧观察；该组已按用户要求中止，没有整批平均实际候选数或 LER 的正式结果。

## 文件与运行状态

- 开始：2026-11-29T13:08:46+08:00；停止：2026-11-29T22:40:42+08:00，约 9 小时 32 分钟。
- 退出码：143，来自本次用户要求的 SIGTERM；仿真、压缩和协调进程均已结束，不自动重启。
- [result.csv](../../results/quantum/04_candidate_limit/A2/result.csv)：0 字节。首个 p=0.02 尚未完成，没有正式 LER 或平均候选数的预算对比结果。
- [run.log](../../results/quantum/04_candidate_limit/A2/run.log)：配置、停止时间与返回码。
- `stdout.log.xz`（已于 2026-11-30 按用户要求清理）：约 42.5 GiB，归档正常封口；解压尺寸约 1621.2 GiB。仅检查了归档目录，未全量解压。

主循环仍有 1000 帧上限，资源截断的有效候选正常参与 logical recovery check。大预算下现有 SLVA 逐候选打印整个堆，产生了大量输出；本轮未修改该源码。

上方 587 个候选只是首帧观察，不是跨帧通用上限。本组未完成，不能给出四种预算的正式 LER 排序。现有程序没有帧级 checkpoint；如以后明确要求重跑，需要使用新目录，从 seed/frame 0 开始，保留本次中止记录。

## 日志清理说明

2026-11-30 已按用户授权删除教学 stdout 归档，CSV、run.log 和本报告保留，见 [cleanup.md](cleanup.md)。前文归档体积及转换过程为运行时的历史记录。
