# 参考文献与建议阅读顺序

以下按与本轮决策的关系排序。包含仓库 PDF、外部论文与预印本。文献提供模型、概念和相关技术线索。本文报告的数值均来自仓库实验，不引用其他论文的阈值或综合结果替代本轮验证。

## 优先阅读

1. [Shang，Logical-Space Theory of Ordered-Statistics Decoding for Quantum LDPC Codes](https://arxiv.org/abs/2610.24503)，预印本。建议先看逻辑签名、固定列表覆盖与类内代表的关系，再对照 [cases.csv](../../results/bp_gcd_hw_phase2_generalized/general-v1/cases.csv)。本工作用商空间基做诊断。基和候选由后验选择，不能直接套用其固定次序的分布结论。
2. [Delfosse 与 Tillich，A decoding algorithm for CSS codes using the X/Z correlations](https://arxiv.org/abs/1401.6975)。分别看 CSS 两路和如何把一侧的估计用于另一侧。Cond 的条件代价取四元 BP 后验，使用固定配额的 GCD 扩展，两段不重跑 BP。
3. [Wang、Li、Mueller，Fully Parallelized BP Decoding for Quantum LDPC Codes Can Outperform BP-OSD](https://arxiv.org/abs/2507.00254)。关注免消元的推测并行与 Chase 思路。这里仅借鉴有限并行探索的方向，新方案依赖固定矩阵重编码，无候选级 BP 重跑。
4. [Rowshan 与 Yuan，Segmented GRAND](https://arxiv.org/abs/2305.14892)。适合对照局部校验、子模式组合与提前排除。新方案通过 [G I] 直接算出每个模式的局部补偿，不需要生成直到出现足够多合法项。

## 方法来源与交叉对照

- [Wang 等，BP-LCGCD](https://doi.org/10.1109/LCOMM.2025.3646724) 提供固定基与局部约束比较起点。本轮只运行单 α 路径。[Wang 等，ORB-GCD](https://doi.org/10.1109/LWC.2025.3580156) 为自由位名次掩码顺序的直接参照。[Ji 等，Efficient ORBGRAND Implementation With Parallel Noise Sequence Generation](https://doi.org/10.1109/TVLSI.2024.3466474) 可用于理解 LUT、移位和并行生成。三篇原文见[本地文献目录](../bibliography/)。
- [Roffe 等，Decoding Across the Quantum LDPC Code Landscape](https://arxiv.org/abs/2005.07016) 提供跨码族的 BP+OSD 研究视角。[Kung、Kuo 与 Lai，On Belief Propagation Decoding of Quantum Codes with Quaternary Reliability Statistics](https://arxiv.org/abs/2305.03321) 讨论四元可靠度和历史信息。本轮只尝试末两轮浮点 APP 平均，并保留负结果。[Localized statistics decoding](https://arxiv.org/abs/2406.18655) 的局部消元适合作为后续软件对照，本轮主路径规避在线消元。
- [Bravyi 等的量子存储论文](https://arxiv.org/abs/2308.07915) 与 [BB 参数表](https://arxiv.org/pdf/2407.16336#page=3) 用于确定 Gross 多项式与目标参数。[旋转码几何资料](https://errorcorrectionzoo.org/c/rotated_surface) 给出棋盘格边界和码参数。[LDPC 距离验证](https://arxiv.org/abs/1611.07164) 提供不可约簇枚举背景。实际秩、逻辑对、平移对称性和距离用本仓库脚本核验。

## 新颖性边界

分轴、相关性、ORB、局部校验、固定基与先验重量各有已有研究基础。本阶段可验证的组合是风险选基、固定宽度局部补偿代价筛选、双路参考交叉配对和分块 PW 下界。已通过控制变量比较各部分的表现，尚未做全面查新或专利检索，不主张首创。
