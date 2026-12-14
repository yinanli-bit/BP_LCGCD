# 联合 BP-LCOSD 实现与正确性验收

完成日期：2026-12-05。

当前 `BP_OSD` 采用联合 `2n` 维 BP-LCOSD，支持通用 stabilizer code。默认全局 δ=8、每次后处理完整 Pauli 候选预算 ℓmax=1024、PRIOR_WEIGHT、关闭早停。BP 前端保持原有 NMS 32 次迭代、α=0.625。旧 qOSD-10 继续由 `QOSD_10` 独立选择，原实现及公开接口未改动。

## 论文对应与项目定义

| 来源 | 本次采用的内容 |
| --- | --- |
| [Panteleev–Kalachev 2021，[18]](<Panteleev和Kalachev - 2021 - Degenerate Quantum LDPC Codes With Good Finite Length Performance.pdf>) §3.2/3.3 | 标准退极化信道使用联合二进制 qOSD 与辛重量；两侧独立 OSD 是针对 X/Z 独立信道的另行讨论。其交错表示与本项目 `(EX|EZ)` 仅差列置换。 |
| [Decoding algorithms for surface codes，[19]](https://quantum-journal.org/papers/q-2024-10-10-1498/) §5.3.3 | BP syndrome 失败后，依据软信息选择可靠基，通过在线 GE 和 syndrome 方程重编码。其经典/CSS 说明不作为标准退极化信道必须拆开搜索的依据。 |
| [2024 BP-LCOSD](<Jifan Liang, Qianfan Wang, Lvzhou Li and Xiao Ma - 2024 - The BP-LCOSD Algorithm for Toric Codes.pdf>) §III-B/C | 式 (13)–(15) 的 partial SWT、统一 MREIS、局部约束及式 (21)–(24) 的联合重构。独立稳定子情形 MREIS 长度为 `n+kq+δ`。 |
| [2022 LC-OSD](<Wang 等 - 2022 - Local Constraint-Based Ordered Statistics Decoding for Short Block Codes.pdf>) §II-B/C | 扩展信息集、局部校验、SLVA 与重编码。未启用其启发式早停。 |

**联合 MREIS、全局 δ 与本报告所述搜索口径，是参考 2024 BP-LCOSD 和 [18] 作出的项目实现约定；不声称 2026 BP-LCGCD 论文明确规定了全部实现细节。** 2026 论文提供 BP 前端、扩展信息集有序搜索的高层框架及基准参数。

使用 `Hsyn=[Hz|Hx]`，实际错误为 `e=(EX|EZ)`，满足 `Hsyn*e=s`。令 `r=rank(Hsyn)`、`Kb=2*n−r`，统一扩展信息集长度为 `Kb+δ`；当 `r=n−kq` 时即为 `n+kq+δ`。δ 是全局局部约束数，ℓmax 是每次调用的完整候选数量，均不解释为传统 OSD 阶数。

## 共用算法实现

1. 将 BP Pauli SWT 边缘化为 X/Z partial SWT，在全部 `2n` 个坐标上获得二进制参考 q 和非负 flip 权重 `|LLR|`。
2. 将全部列按可靠度升序排列，调用现有 `binary_matrix_systematize()` 在线 GE，得到 `U Hsyn Π=[I_r P;0 0]`，组合可靠度排列与 GE 列映射，恢复到原始坐标。
3. 复用 LCGCD 的局部约束构造：从可靠基中选择 δ 个最可靠位置 A，统一 MREIS 为自由列与 A 的并集。其补集是大小 `r−δ` 的最不可靠独立列集。
4. 对残差 `s+Hsyn*q` 做 U 变换；在 `[Iδ|P_A]` 上运行一个 SLVA，按 partial flip SWT 枚举 MREIS 上的 TEP。其余位置由 `f_Ac=s'_Ac+P_Ac*f_P` 重编码，再逆置换、加回 q，重构完整 Pauli。
5. 每个完整候选验证原始 measured syndrome 后，调用与 LCGCD 相同的 `quantum_candidate_cost()`。PRIOR_WEIGHT 计非 I qubit 数，Y 计一次；POSTERIOR_SWT 累加完整 Pauli SWT。partial SWT 只决定搜索顺序。

BP-LCOSD 与 BP-LCGCD 共用 `prepare_search()`、局部约束、trellis、SLVA、重构、评分和停止计数；区别集中在 `dynamic_basis=true` 的在线可靠基与默认离线固定基。删除了两侧搜索、分量缓存及配对堆，未新增生产 GE 或重复实现候选生成。

关闭早停时，零评分也继续搜索。预算停止为 `TRUNCATED/BUDGET`；自然耗尽全部 `2^Kb` 个有效候选为 `SUCCESS/EXHAUSTED`，与预算恰好重合时优先记录耗尽；资源截断独立计数并保留已找到的有效候选。每个失败 BP 后处理调用执行一次在线 GE，BP 成功时零 GE、零搜索。

默认资源为一个 SLVA 的 4096 状态上限、262144 条存活路径和 128 MiB 存储；δ=8 时实际为 256 状态。全局 δ 只要求 `δ<=rank(Hsyn)`，不作参数降级，也不限制 CSS 输入。surface d=3/5/7/9 均可采用默认 δ=8。

## 代码与入口

- `quantum_decoder.h/.c`：在现有 workspace/config 中增加动态基策略及排列缓冲；动态/固定基进入同一搜索内核。候选逐一验证 syndrome，并统一处理预算恰好等于空间大小的耗尽边界。
- `quantum_lcosd.h/.cpp`：保留独立 LCOSD 接口，使用共用 decoder workspace；不再维护另一套搜索与重编码实现。
- `quantum_soft.c`：共用完整评分函数，保留 PRIOR_WEIGHT 与 POSTERIOR_SWT。
- `main.c`：默认增加 `bp_osd`，与 NMS、单 α 和 Multi-α LCGCD 共享 Phase-I BP，独立停止；qOSD-10 单独选择。CSV 注释记录 `joint_xz`、`dynamic_mreis`、全局 δ、完整 Pauli 预算与 `mreis_length`。
- `tests/quantum_lcosd_test.cpp`、`quantum_sim_cli.py`、`CMakeLists.txt`：联合穷举、GE 次数、同基重放及入口验收。README 已同步定义和统计口径。

CSV 列结构保留。`post_candidates` 是实际完整 Pauli 评分次数，`post_seconds` 包含 GE 与搜索；`budget_stops/exhausted_stops/resource_stops` 按一次 LCOSD 调用计。`lc_searches/lc_branch_calls/trivial_stops/dai_stops` 对 BP-LCOSD 为 0。

## 实际验证结果

| 验证 | 结果 |
| --- | --- |
| Release 全部回归 | **24/24 通过**，含旧 qOSD-10、LCGCD、Multi-α、绘图和 CLI。 |
| 联合穷举主体 | **3380 次译码、138448 个完整候选、2386425 项检查通过**。5 类 CSS/非 CSS stabilizer fixture、全部有效 syndrome、行/列置换、全局 δ=0/1/2/4/5、两种评分及预算 1/3/17/完整空间/1024。 |
| GE 与 MREIS | 独立秩枚举验证 MREIS 补集的最小可靠度和线性独立性；检查 `UHsynΠ`、双向列映射及软信息变化后的基更新。失败 BP 每次一次在线 GE、BP 成功零 GE 均通过。 |
| 候选与评分 | 穷举原始 Pauli 错误，验证 SLVA 全前缀顺序、局部约束、唯一性、重构 syndrome 和前 ℓ 个候选中的最终最优评分。2172 个赢家不同于首个 partial 候选。 |
| 共用内核重放 | **3380 次相同基的固定 LCGCD 重放全部一致**：候选数、最终恢复、评分、停止原因相同；重放没有在线 GE。 |
| 边界与资源 | 零评分不停、完全同分的确定性与耗尽、冗余/零行 syndrome 不一致、零秩、δ 超秩、状态/内存/路径限制、截断保留有效候选、预算恰好耗尽均通过。 |
| 默认参数非 CSS | 两个五量子比特码组成的 10-qubit 非 CSS 码，`r=8、Kb=12、δ=8`，MREIS 长度 20、256 状态，实际评分 1024 个候选后预算停止；零评分没有提前退出。 |
| ASan + UBSan | **4/4 通过**：联合 LCOSD、LCGCD、旧 qOSD-10、CLI；启用泄漏检查及遇错停止。 |
| d=9 原参数入口 | p=0.1、4 帧、seed=2026。`r=144、Kb=146`，MREIS 长度 **154**；LCOSD 调用 4 次、实际评分 **4096** 个候选、budget_stops=4、resource_stops=0、syndrome_mismatch_frames=0。 |
| 全局脚本 | d=3 的 8 点单帧流程、合并 CSV、共享 BP、各实验独立停止、前缀重放与拒绝覆盖检查通过。 |

上述穷举数量只统计 oracle 主体；同基重放与边界/默认参数用例另行执行。d=9 的真实入口输出为 `build/bp-osd/acceptance_joint_2026-12-05/surface_d9.csv`。验证使用新目录，未覆盖既有实验数据；旧分量版验证数据不作为联合版本结果。

复验：

```bash
cmake -S . -B build/bp-osd -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DBPLCGCD_SEARCH_TRACE=OFF -DPython3_EXECUTABLE="$PWD/.venv/bin/python"
cmake --build build/bp-osd -j 4
ctest --test-dir build/bp-osd --output-on-failure
```

## 验收范围与未解决问题

联合 BP-LCOSD 的算法接入和本报告列出的小规模正确性验收已通过。尚未验收论文 LER 曲线复现，也没有作者内部实现可供逐候选对照；GE 主元与完全同分的生成顺序采用本项目确定性约定。`optimality_proven` 仅表示配置评分下的最小单个错误模式，不表示简并 coset ML。

`run_quantum_sim.sh`、第三方库以及旧 qOSD-10 源文件与接口未修改。未开展大规模性能对比或硬件优化，未 commit 或 push。
