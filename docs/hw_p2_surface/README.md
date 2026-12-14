# HW-P2 · 面向 Surface Code 的 BP-GCD 低延迟译码

2026-12-15 · [正式验收报告](../../results/bp_gcd_hw_phase2/surface-p2-v1/acceptance_report.md) · [原始观测、数据字典与复现](../../results/bp_gcd_hw_phase2/surface-p2-v1/reproduce.md) · [P1-R 基线](../hw_p1_surface/README.md)

## 决策摘要

推荐 **8 轮上限的单 α QNMS + 单中心固定基 + 四个逻辑类各一个候选 + 后验切线投票**。α 固定 0.625，BP 每轮都检查 syndrome。首次匹配即返回，只有到上限仍失败才启动一次后处理。建议候选侧固定 L=4，不开启额外早停。d5 用直线投票，d7、d9、d11、d13 集成直线和三种分段绕行。采用 6 位切线可靠度，先按逻辑类的投票代价、再按完整 POSTERIOR_SWT、最后按先到者选择。保留完整浮点 BP 和 SWT，没有进行全译码器定点化。

![公共帧与独立复核](../../results/bp_gcd_hw_phase2/surface-p2-v1/figures/02_scaling.png)

d9 的核心问题是有限前缀偏向少数逻辑类及其特定代表。只重排原始自由位或给列表内重复出现的类累加质量，无法保证找到低代价的正确类代表。用已知几何把同一个逻辑奇偶写成多种含 syndrome 偏移的估计，可以绕开依赖某个物理代表的偏差。四个候选确保可选到任一预测类。类预测唯一时，更长的列表只提供类内优化。P2 的主要新证据来自这一机制的消融，不能把收益笼统归于 LUT。

## 研究设计与证据索引

| 研究环节 | 问题与方法 | 证据 |
|---|---|---|
| 数学模型 | 固定基重编码、逻辑算符、同 syndrome 的等价关系、绕行与停止证明、文献来源 | [推导和文献](methods.md) |
| P2A | 保持预算不变，依次改变中心、修复、评分、四类覆盖和后验利用方式 | [消融](P2A.md) · [真实帧案例](../../results/bp_gcd_hw_phase2/surface-p2-v1/case_studies.csv) |
| P2B | 比较固定调度、可靠度窗口、重量限制、位宽、短表和提前停止 | [生成器实验](P2B.md) · [位置与分布](../../results/bp_gcd_hw_phase2/surface-p2-v1/B/histograms.csv) |
| 码距与复核 | 复用 P1 帧标识和旧算法结果，扩展到 d11、d13，以独立种子复核 | [主表](../../results/bp_gcd_hw_phase2/surface-p2-v1/B/summary.csv) · [复核](../../results/bp_gcd_hw_phase2/surface-p2-v1/validation/summary.csv) |
| P2C | 预存 1、4、8、16 基，每帧只选一套，量化时间和空间代价 | [先导研究和假设](P2C.md) · [硬件模型](../../results/bp_gcd_hw_phase2/surface-p2-v1/hardware.csv) |

三阶段采用固定样本量，同组内按帧配对。先以 3401、3402 探索，再用 2026 分离各因素，3403 筛选排序。P2B 复用 2026 做公共对照，独立种子 4501 不参与筛选。P2C 使用 4502。原计划的后续阶段内容仅纳入用户要求的先导范围。所有实际失败和无优势的分支均保留。

## 实现入口

新模块 [surface_gcd.hpp](../../include/bplcgcd/surface_gcd.hpp) 与 [surface_gcd.cpp](../../src/decoders/surface_gcd.cpp) 只面向本仓库命名和列顺序的非旋转平面码，容量上限 d13。预先初始化 QuantumCode、QbpWorkspace、QbpPrior、BitVector 和 QbpConfig 后，以下展示单帧集成方式。code 和 bp 均由调用方保有。离线对象可跨帧复用，工作区按并发实例独占。

```cpp
surface::Graph g(code, 0);
surface::Basis basis(g, code, g.d / 2);
surface::Anchors anchors(g, basis);
surface::Schedule lut(surface::Order::Four, 0, 0, 4);
surface::Search workspace;
QbpConfig cfg{};
cfg.max_iterations = 8;
cfg.nms_scale = .625;
cfg.fixed_iterations = false;
auto result = surface::decode(bp, cfg, prior, syndrome, g, basis, anchors, lut,
                              surface::Metric::Sector, 6, false, workspace);
g.unpack(result.word, recovery);
```

ORB 对照使用 Order::Orb、q=16、h=4、L=128 与 Metric::Posterior。Cover 使用 Order::Four、q=16、h=4、L=128，Metric::Sector。只允许覆盖四类后按唯一最小代价提前停止，未采用部分顺序下界。仿真器在多个方案间共享 BP，并将所需列表前缀传给同一个选择函数，避免重复搜索。原软件 Exact、单 α LC-GCD 和 LCOSD 仍可独立使用。

## 局限与后续优先级

1. 理想测量使邻接切线的 syndrome 偏移可靠。测量有误或存在时间维时，错误偏移可影响多张票。当前没有验证这类条件，不能将码距趋势外推为阈值或电路级实时性能。
2. P2 消除了四候选后处理列表的逻辑类缺失，保留了类预测错误和 BP 直接误判。d9 高 p 仍有可重复的 LCOSD 差距。值得先定位错误切线的相关性、桥接边重复和近边界的过度计票。
3. 类内只有一个代表会提高物理恢复重量。可分别研究稳定子约化、投票唯一时只合成一个代表、投票同分时的低成本补充评分。不能把这些设想计入现有结果。
4. 低延迟研究优先验证切线归约共享、定点边缘可靠度、同分处理和最坏布线。多基优先保留给通用 ORB 对照，无证据支持给四候选主路径增加大规模基库。

本轮停在 HW-P2。尚未实施完整 HW-P3、RTL 或综合。
