# HW-P2G 通用 CSS 码 BP-GCD 研究

2026-12-15 · [正式验收](../../results/bp_gcd_hw_phase2_generalized/general-v1/acceptance_report.md) · [复现与数据字典](../../results/bp_gcd_hw_phase2_generalized/general-v1/reproduce.md) · [P1-R](../hw_p1_surface/README.md) · [P2](../hw_p2_surface/README.md)

## 研究决策

主目标是在 **128 次完整 Pauli 评估** 下缩小固定基 GCD 和动态 LCOSD 的差距。对同一个 CSS 约束系统分路猜测自由位，从多个离线固定基得到满足各路 syndrome 的分量，按后验边缘代价各选一个参考分量，再与另一路的列表交叉，最后按联合 Pauli 重量选出恢复。该流程只需校验矩阵、实测 syndrome 和一次 BP 的输出。与码距、几何坐标、逻辑算符个数均解耦。

**建议以 CorePW 作为性能和正确性参考，以可旁路局部筛选器的双路固定基 GCD 作为硬件研究起点。** 单 α QNMS 采用 0.625，最多 8 轮，每轮匹配即返回。每轴预存 16 基，后验选 8 基，Top-12，最大自由翻转重量 4，δ=12，256 个局部模式留 8 个分量，每轴最终 64 个。完整评分用 PRIOR_WEIGHT，按首次最小选择。性能对照关闭早停。密集比较器和读端口昂贵，优先给表面码保留 LeanPW 旁路，Gross 优先保留软约束。严格分块门控可减少完整评分操作，收益需与控制代价一起评估。

![独立复核](../../results/bp_gcd_hw_phase2_generalized/general-v1/figures/02_replication.png)

| 资料 | 内容 |
|---|---|
| [数学模型和正确性](algorithm.md) | 逐轴系统化、分量配对、软约束、Pauli 条件重排、历史后验、严格下界 |
| [实验设计及实证](experiments.md) | 筛选、同预算消融、失败样本、独立复核、按码族选择 |
| [复杂度模型](hardware.md) | 内部模式、矩阵与 XOR、重复、比较网络、最坏调度与门控 |
| [文献导读](reading.md) | 论文链接、先读顺序、与本方案的异同及新颖性边界 |
| [图集](../../results/bp_gcd_hw_phase2_generalized/general-v1/figures/) | 11 组 PNG 和 PDF，原始记录、汇总和配对表按实验组存放 |

## 独立模块入口

[头文件](../../include/bplcgcd/css_gcd.hpp) 和 [译码器](../../src/decoders/css_gcd.cpp) 对外只用 CSS 数据与已有量子 BP 接口。[实验程序](../../src/apps/css_sim.cpp) 额外链接 P1、P2、LC 参考和离线逻辑评估。下例的 code、bp、prior、syndrome 由调用方按仓库的 QuantumCode、QbpWorkspace、QbpPrior 和 BitVector 接口初始化。Bank 跨帧只读，工作区按并发实例分配。

```cpp
css::Bank bank(code, 16);
css::List trace;
css::Config c{128, 16, 8, 12, 256, css::Order::Soft, css::Score::Prior, true};
QbpConfig q{};
q.max_iterations = 8;
q.nms_scale = .625;
q.fixed_iterations = false;
auto result = css::decode(bank, bp, q, prior, syndrome, c, trace);
bank.unpack(result.word, recovery);
```

LeanPW 使用 `{128,16,4,0,128,css::Order::Orb,css::Score::Prior,true}`，ORB 实际只读每基 16 项。CorePW 可单独设 `c.bound_blocks=8` 进行严格门控，或设 `c.condition=true` 做两段条件搜索。没有测量两者联合开启的效果。仿真器共享一次失败后验，多组不同评分复用同一个列表，逻辑帧号只用于仿真。集成时用 decode 完成有界 BP 和一次后处理。低层 search 接收已经准备好的 Input，历史后验实验另用 rank_input 准备输入。

## 适用边界

本轮实证覆盖三类 CSS 码，独立均匀退极化、理想测量、浮点后验。容量限制为 n≤192、每轴检查行数≤192、每轴至少 12 个自由列、最多 16 基和 256 个完整槽位。未验证非 CSS、带测量噪声、多轮 syndrome 或跨噪声模型迁移。候选列表的成功只要求恢复与真实错误相差稳定子。既有 P2 four6 依赖平面码几何，仅在原非旋转码上对照。保持 P1-R 与 P2 归档不变。本轮自验后停止，待独立验收。
