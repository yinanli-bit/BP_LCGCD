# Stage 3 整链路量化实现与验收

完成日期：2026-12-07。基于本地 `a58fc0547477c356a49545df95abec08871659da` 增量实现，工作树未提交。依据 v3 计划完成单 α BP-LCGCD 量化平台；正式参数扫描未执行。

## 实现

- `quantization.h/.c` 集中实现量化、对称饱和、有符号 5/8 缩放、范围推导、统计和 BP 配置比较。CMake 生成 `quantization_config.h`；`QUANTIZATION_MODE=OFF` 为默认值，ON 仅在 main.c 选择单 α BP-LCGCD。六类消息无独立开关。
- `qbp.c` 在现有 flooding 流程中接入 CH、V2C、λ、C2V、APP；`quantum_soft.c` 恢复实际 SWT 尺度；`quantum_decoder.c` 量化有符号 X/Z 边缘 LLR。复用原有固定基、局部约束、SLVA、重编码、syndrome 验证和完整 PRIOR_WEIGHT 评分，没有第二套译码算法。
- 参数为 `(W_ch,W_app,W_v2c,W_lambda,W_c2v,W_rel), Δ`，当前支持位宽 2～31、正的有限 Δ。公共接口仍为 double，ON 缓冲承载整数编码，非线性采用 Q-ref；这不是物理定点存储或纯整数硬件实现。
- BP 共享键区分浮点／量化、五类 BP 位宽和 Δ；本阶段量化模型固定为 Q-ref。仅 REL 不同可共享 BP，LC 按自身 REL 位宽重新量化；不匹配的 posterior 被拒绝。原 QNMS、BP-LCOSD、qOSD-10、Multi-α 和 SWT 浮点回归保留。

算法参数保持 `Tmax=32, α=5/8, δ=8, ℓmax=1024, PRIOR_WEIGHT, ON_FAILURE, STOP_DISABLED`。联合 `Hsyn=[Hz|Hx]`、固定基及 Y 计一次的完整 Pauli 重量沿用项目既有约定；联合后处理参考 2024 BP-LCOSD，并非声称 2026 原文已明确所有细节。

参考了设计报告 §2.5 的定标方法和 [cpicic_decoder，439fd79](https://github.com/yinanli-bit/cpicic_decoder/tree/439fd79012971bc46f8aa4cdf711f5e81f94b6cb) 的集中配置、独立量化模块及消息更新处切换方式。未复制其源文件，未采用经典 LDPC 的 layered 调度或将其最优参数当作量子结论。

## 数值规则与范围

`M(W)=2^(W-1)-1`，`q(x)=clip(floor(x/Δ+0.5),-M,M)`；半格点向正无穷取整，排除补码最负值。统计只在舍入后的编码真正越界时计饱和。

1. CH 每次 BP 调用量化一次，初始化 V2C 时按 W_v2c 限幅；真实信道采样和调用者 prior 不变。
2. λ 的 log-sum-exp 输入为 `Δ*q_v2c`，输出再量化。符号零为正，min1/min2 使用整数编码。degree-one 的有限替代值 50／配置值先量化到 λ 范围，再缩放；该额外操作也计入 λ 次数。
3. C2V 恢复符号后计算 `floor((5*q+4)/8)`，负整数除法显式修正，不使用负数右移，最后按 W_c2v 限幅。
4. APP 用量化 CH 和全部反对易 C2V 宽累加，最后只限幅一次。hard decision 和 V2C 反馈均使用该 APP，V2C 相减后再限幅。
5. Pauli SWT 先在宽范围中减最小值，再乘 Δ，不截回 W_app。稳定边缘化后量化 LX/LZ，参考位为 `q<0`，可靠度为 `abs(q)`；局部约束选择和 SLVA 使用同一整数可靠度。
6. GF(2)、syndrome、重编码和完整 Pauli 重量不量化。候选预算、自然耗尽、资源停止仍分别统计，未启用启发式早停。

APP 累加上界为 `M_ch+d_vmax*M_c2v`，V2C 相减为 `M_app+M_c2v`，SWT 差值为 `2*M_app`，α 乘积为 `5*M_lambda`。初始化／译码绑定时检查 double 所承载整数的精确范围。`Ltr=2n-rank(Hsyn)+δ`，路径代价上界 `Ltr*M_rel`，位宽为 `ceil(log2(Ltr*M_rel+1))`；超过 2^53 的配置拒绝使用当前搜索缓冲。

现有 SLVA 对完整路径重新求和，不通过度量差值更新。非负前缀、完整代价与堆键均由同一上界覆盖；不可达状态保留 INFINITY。路径代价不按 W_rel 限幅。

CSV 保留原列，ON 追加六类量化次数／越界饱和数／零值数和路径池峰值。注释记录模式、六元组、Δ、规则、模型、派生位宽、版本、seed 与样本前缀。诊断可关闭；关闭后计数为零并标注 `diagnostics=0`。

存储输出分开记录消息、可靠度、前缀度量、路径池度量／bit 串，以及矩阵、拓扑、堆结构、索引代理。对 d=5、`(5,5,5,4,3,5)`：`n=41,E=144,Ltr=50`，APP 累加上界 27，路径上界 750／10 bits；消息代理 4398 bits、可靠度 410 bits，前缀度量 130560 bits。均匀 CH 可共享、λ 可流式使用；这些显式存储代理不等于完整面积，软件结构字节数不与逻辑 bit 代理直接相加，CPU 时间不表示硬件延迟。

## 正确性验收

| 验收 | 实际结果 |
|---|---|
| 修改前 Release 基线 | 24/24 通过 |
| OFF Release | 27/27 通过，包含原有 CLI／算法及新增量化、绘图、原浮点逐字节回归 |
| ON Release | 28/28 通过，包含原浮点接口回归、整链路 CLI 和量化搜索 |
| BP 独立整数参考 | 322 次稠密逐轮比较、35315 次检查通过；覆盖四组数值配置、所有五量子比特码 syndrome、固定轮数／收敛退出、degree-one、APP 正负累加抵消和窄 V2C 初始化 |
| LC 独立穷举 | 240 组，δ=0～4、全部 16 个 syndrome、同分／普通／31-bit 输入；235702 次检查通过，含共享／混用检查 |
| ASan+UBSan | quantization、quantization_search、qbp、quantum_decoder 共 4/4 通过，启用 leak 检查 |
| 关闭诊断 | 标量、搜索、CLI 3/3 通过；两点实际仿真的 34 个非计时／非诊断字段与开启时完全一致 |
| 绘图 | 原绘图回归及新分组测试通过；检查双对数轴、明确基线、零错误上界、PNG/PDF 和输入 CSV 不变 |

LC oracle 直接穷举原始 Hsyn 的全部二进制错误，用整数代价和候选集合划分独立确定完整顺序；不调用生产 GE、Viterbi 或重编码来生成期望答案。检查所有合法候选的 SLVA 顺序、同分、节点数和路径峰值，以及各预算前缀的最后重构候选和完整辛重量赢家。最大验证整数路径代价为 **10737418220**，未截断到 REL 或 32-bit。小码 δ 只为合法穷举；实际仿真仍用 δ=8、1024 候选。

原浮点比对使用修改前构建保留的静态库及原头文件生成参考，覆盖五量子比特码与 d=5、p=0.03/0.10/0.16、每点四帧；另核对每帧前四轮全部消息。ON 中未绑定量化的旧接口与 OFF 均逐字节匹配：后验、hard、候选顺序／代价、恢复、逻辑结果、迭代、停止标志和工作量，排除 CPU 时间。参考共 1372458 字节，SHA256：

`e3c9353e37b2a3c62d9d6792bc6e589cbf0fc1fa996d69377d76be4a9be1be2a`

测试日志与原浮点参考保存在 `build/stage3-reference/`。基于同一编译环境／libm 的一致性已验收，不承诺非线性在不同数学库的舍入边界位级一致。

## 少量端到端结果

结果位于 `results/quantum/stage3_2026-12-07/`，均由实际 C 仿真产生；seed=2026。以下每格两个值依次对应 p=0.06、0.10，每点四帧。

| 配置／目录 | 错误帧 | BP 总迭代 | LC 次数 | 完整候选数 |
|---|---|---|---|---|
| float／smoke_report_like | 0,0 | 97,70 | 3,2 | 3072,2048 |
| (5,5,5,4,3,5), Δ=.7／smoke_report_like | 0,0 | 97,98 | 3,3 | 3072,3072 |
| (5,5,5,4,3,5), Δ=.8／smoke_report_like | 0,0 | 97,98 | 3,3 | 3072,3072 |
| (6,7,6,5,4,6), Δ=.8／smoke_mid | 0,0 | 97,98 | 3,3 | 3072,3072 |
| (5,5,5,4,3,5), Δ=.8，诊断关闭／smoke_no_diagnostics | 0,0 | 97,98 | 3,3 | 3072,3072 |

另验收 OFF 单 α 的帧数上限：`smoke_off_target`，p=.16，4 帧、0 错误，`max_limit`。`smoke_failure_target` 使用 ON、Δ=.8、p=.30，第一帧发生逻辑失败，完整评价 1024 候选后以 `failure_target` 停止。上述落盘 smoke 合计 45 个实验帧，全部后处理结果 syndrome 一致，无资源停止。

[分辨率图](../../results/quantum/stage3_2026-12-07/plots_resolution/surface_d5_5_5_5_4_3_5_resolution.png) 与 [另一位宽叠加图](../../results/quantum/stage3_2026-12-07/plots_widths_final/surface_d5_6_7_6_5_4_6_widths.png) 已生成，同目录有 PDF。低 p 的四帧样本均零失败，图上显示单侧 95% 上界，不能据此判断纠错性能等效或选择最优位宽／Δ。

## 使用

参数入口为仓库根目录 `run_quantum_quantization.sh` 顶部；CMake 的有效参数生成集中头文件。脚本自动隔离构建、逐点仿真、合并 CSV，输出目录必须不存在。默认 ON、report_like 元组、Δ=0.6/0.7/0.8/0.9/1.0、每点四帧；OFF 仅运行浮点单 α。完整终端说明见 [README](../../README.md)。

```bash
# 复制本次小样本配置，换用新输出目录。
DELTAS="0.7 0.8" P_POINTS="0.06 0.10" MAX_FRAMES=4 MAX_LOGICAL_FAILURES=0 \
  ./run_quantum_quantization.sh surface_d5 results/quantum/stage3/my_smoke

.venv/bin/python tools/plot_quantization.py results/quantum/stage3/my_smoke \
  --output-dir results/quantum/stage3/my_smoke/plots --pdf

# 本次已存在的数据：不同六元组分别叠加同一浮点及明确的定点基线。
# 输出名用新目录，已有图片拒绝覆盖。
.venv/bin/python tools/plot_quantization.py \
  results/quantum/stage3_2026-12-07/smoke_report_like \
  results/quantum/stage3_2026-12-07/smoke_mid \
  --fixed-baseline q_5_5_5_4_3_5_d0.8 --output-dir results/quantum/stage3/my_width_plots --pdf
```

自行运行另一位宽组时设置 `W_BITS="6 7 6 5 4 6"`、显式 `DELTAS`，并用 `INCLUDE_FLOAT=OFF` 复用先前浮点基线。正式样本量由用户设置；固定帧数比较保持 `MAX_LOGICAL_FAILURES=0`。支持 `--widths`、`--xlim/--ylim`，不自动选择最优曲线。

复验本地 OFF 原浮点和 ON 整链路测试：

```bash
for mode in off on; do
  ctest --test-dir "build/stage3-$mode" --output-on-failure
done
ASAN_OPTIONS=detect_leaks=1 ctest --test-dir build/stage3-sanitize \
  -R '^(quantization|quantization_search|qbp|quantum_decoder)$' --output-on-failure
```

## 未解决问题与边界

未发现未解决的算法正确性问题。尚无正式 LER 定标结论，默认元组和 Δ 仅为起点；Q-LUT、物理定点存储、硬件时序／面积实现不属于本次交付。未进行大规模扫描、算法性能对比、commit 或 push，既有实验结果未覆盖。
