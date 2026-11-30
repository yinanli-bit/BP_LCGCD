# 第三方来源与改写记录

## 当前 BP-OSD：Panteleev–Kalachev qOSD-10

- 仍使用 `third_party/ldpc`，固定 commit `d3429964cd4ffe1abfc041c6ec8b8425cb174f40`（2.4.1）。原始 MIT License / Copyright (c) 2024 Joschka Roffe 保留，第三方源码未修改。
- 当前适配层为 `src/decoders/quantum_osd.cpp`：只包含 `gf2sparse_linalg.hpp`，复用 `GF2Sparse<>` 和 `RowReduce<>`；每个 BP 失败帧调用完整 `rref(false,true,column_ordering)`，1024 个候选复用该分解的 `lu_solve(rhs)`。
- 实际检查了 `gf2sparse.hpp`、`gf2sparse_linalg.hpp`、`osd.hpp` 和 `sort.hpp`。后两者用于核对旧二元 OSD 路径，不再调用其中的 `OsdDecoder`、signed-LLR sort 或 `fast_solve`，也未引入上游 BP。
- qubit `pI` 排序、X/Z 成对坐标映射、完整信息集赋值和辛重量评分按 PK2021 §3.1–3.3、Algorithms 1/3 实现，属于本项目代码；不将上游经典高阶 OSD 等同于 qOSD。具体数学和参数来源边界见 [当前报告](quantum_bp_osd10_report.md)。

## 历史 BP-OSD-0：quantumgizmos/ldpc（已替换）

以下记录原实现及其来源；旧文件/API 已由上述 qOSD-10 替换，历史实验不作为当前算法的结果。

- Git Submodule：`third_party/ldpc`，上游 https://github.com/quantumgizmos/ldpc。
- 固定 commit：`d3429964cd4ffe1abfc041c6ec8b8425cb174f40`，上游包版本 2.4.1。
- 原始 [MIT License](../third_party/ldpc/LICENSE) 与 `Copyright (c) 2024 Joschka Roffe` 完整保留，未修改第三方源码。
- 实际核对 `src_cpp/osd.hpp` 的 order=0 分支、`sort.hpp` 的 signed-LLR 升序 qsort、`gf2sparse_linalg.hpp` 的 `RowReduce::fast_solve` 与 `lu_solve`。
- 本项目 `src/decoders/quantum_osd0.cpp` 只复用零阶分支的两个原始调用：`soft_decision_col_sort` 和 `fast_solve`。采用同一库通用 `GF2Sparse<>` entry；不包含 `bp.hpp`，不实例化上游 BP，也不接入高阶 OSD。原 `OsdDecoder` 与 BP 存储类型的耦合留在第三方源码中。
- 上述两个调用构成 OSD-0 的排序/求解路径；Pauli posterior 的转换由已有 quantum_soft 完成，C ABI、Pauli 映射和统计由本项目实现。完整说明见 [BP-OSD-0 报告](quantum_bp_osd0.md)。

## TASK1：cpicic_decoder

- 仓库：[yinanli-bit/cpicic_decoder](https://github.com/yinanli-bit/cpicic_decoder)。本轮实际读取并固定在 commit `439fd79012971bc46f8aa4cdf711f5e81f94b6cb`。
- 原版权：`Copyright (C) ICAIS Lab at NJU. 2020 - 2021. All rights reserved`。
- 原作者：Yangcan Zhou，`yczhou@smail.nju.edu.cn`。
- 原文件声明日期：2020-12-10。仓库没有单独的 LICENSE；保留源文件版权/作者，并在改写位置标明 adapted 和本记录的路径。

| 实际参考源码 | 本项目位置 | 保留的设计与改动 |
| --- | --- | --- |
| [parity_check_matrix.h，Entry / PrtChkMtrx](https://github.com/yinanli-bit/cpicic_decoder/blob/439fd79012971bc46f8aa4cdf711f5e81f94b6cb/parity_check_matrix.h) | `include/bplcgcd/quantum.h` | 保留 left/right/up/down、row/column headers 和连续 edge block；改为 size_t 坐标、Pauli label、稳定 edge_index；移除拓扑内的动态消息 |
| [parity_check_matrix.c，PrtChkMtrxAllocate / EntryInsert](https://github.com/yinanli-bit/cpicic_decoder/blob/439fd79012971bc46f8aa4cdf711f5e81f94b6cb/parity_check_matrix.c) | `src/core/quantum.c` 的 `build_graph` | 保留 circular header 与双向插入；由已排序 Hx/Hz 扫描直接尾插，省去任意位置查找和重复 entry 处理；增加 Y 单边标签 |
| [dec.c，CheckNodeProcMinSum / Min1Min2Scaled](https://github.com/yinanli-bit/cpicic_decoder/blob/439fd79012971bc46f8aa4cdf711f5e81f94b6cb/dec.c) | `src/decoders/qbp.c` 的 `check_update` | 保留 sign parity、min1/min2、minimum edge 和两次 row traversal；增加 measured syndrome sign，用 quantum commutation LLR 替代 classical V2C；消息位于 workspace，直接乘 nms_scale |
| 同上，FloodingIterate / DecInit | `qbp_decode`、`posterior_update`、`variable_update` | 参考先完成所有 checks 再按列更新的组织；所有概率语义改用论文的 quantum XYZ 公式，未移植 classical 二元 VN 公式 |

未迁入固定码长、交织、shortening、整数消息、quantization 或 layered 分支。新增概率转换、Pauli 采样、commutation 验证与测试独立编写；SplitMix64 使用当前项目已有的固定整数混合公式，量子样本另外加入 domain 常量。

## 论文

实际资料为本地 `docs/` 的三篇 PDF，逐项公式到函数映射见 [TASK1 记录](quantum_task1.md)。2024 论文负责 stabilizer/symplectic 与 soft output 语义；2025 论文负责完整 XYZ quantum NMS 公式；2026 论文负责目标 single-scale 前端架构及直接乘法参数含义。没有从 classical 实现推导或替代 quantum 消息公式。

原 GCD/LC-GCD 的参考审计继续见 [source_audit.md](source_audit.md) 和 [trellis_slva_notes.md](trellis_slva_notes.md)。TASK1 未修改这些笔记及其对应生产代码；TASK2 的相关扩展记录如下。

## TASK2：复用边界

本轮重新读取同一固定 commit 的 `dec.c`，通过 TASK1 的 `qbp_decode` 继续复用四方向图、min1/min2 与 flooding 组织；没有新增复制 cpicic 源码或使用其 classical 公式。既有版权/作者声明保留。

Quantum LC-GCD 复用本项目 `local_constraints_prepare`、`syndrome_trellis_prepare`、Viterbi/SLVA 及固定 basis 重建语义。`SlvaGenerator` 仅增加具体的预分配 path pool、heap/prefix storage 和 reset 入口，同一分组搜索算法服务两种存储方式；旧动态入口、调试打印和经典评分/早停不改动。

新增 posterior/partial SWT、完整 Pauli 评分、BP-LCGCD 调度、stabilizer row-space 检查与 oracle 独立编写。依据为本地 2024 BP-LCOSD、2025 low-complexity BP-OSD、2026 BP-LCGCD 和 Zheng/Ma 2024 LC-GCD 四篇 PDF。逐公式、函数和数学边界见 [TASK2 记录](quantum_task2_.md)。

2026-11-27 全文复核后补齐 2025 Eq. (23) 的严格早停适配和 Eq. (24)～(26) 的 DAI 模式。保持现有 marginal SLVA 顺序，通过四个 Pauli SWT 分量推导下界修正 C；C 的证明属于本项目适配推导，不归于论文原文。DAI 对 Ac 使用明确的 qubit 投影约定，并与严格 proof 分离。详见 [量子早停补充](quantum_early_stopping.md)。本次没有新增第三方源码复制或修改经典搜索。

## TASK3：简化的 Quantum main

重新读取固定 commit `439fd79012971bc46f8aa4cdf711f5e81f94b6cb` 的 `main.c`，重点参考 `SnglThrdCodecStatistic`、point loop 和 main 的参数/矩阵/信道/decoder 初始化顺序。新逻辑直接写在本项目 `src/apps/main.c`：一次初始化、point/frame loop、共享物理帧、逐点 CSV。采用接近参考的 `QuantumSimPara`、`errFrmNum/iterNum/frmNum` 命名；没有复制第三方代码或引入其 classical 译码公式。使用说明见 [quantum_task3.md](quantum_task3.md)。

2026-11-28 按用户要求改为 main.c 中的简单 experiment 数组；再次读取参考缓存，并通过 GitHub 工具核对上述固定 commit 的 main.c 帧循环。新增 fixed BP iterations 是本项目的研究停止策略：只在 `qbp_decode` 的返回条件增加开关，不改变 TASK1 更新公式或 TASK2 后处理数学。默认四个实例使用 fixed T=1/2/4/8 + `BP_POST_ALWAYS`。仍未引入参考工程的 callbacks、多线程、量化或其他框架部分；既有版权声明保留。
