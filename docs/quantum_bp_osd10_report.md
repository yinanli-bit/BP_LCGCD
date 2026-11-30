# BP-OSD：Panteleev–Kalachev qOSD-10 实现与验证

本次用 **qOSD-10、完整 1024 候选、辛重量评分**替换旧 BP-OSD-0，只保留一种 OSD 实现。默认三算法为 QNMS / BP-OSD / BP-LCGCD；保留 main.c 的 experiment 数组、共享帧、共享 BP 和现有 16 列 CSV。未修改 QNMS 更新公式、LC-GCD 搜索/评分/早停、信道采样、矩阵生成器及逻辑恢复检查。没有 commit/push。

## 1. 阅读资料与参数核对

编码前重新提取并通读本地两篇 PDF 全文（2021 年 21 页、2026 年 5 页），并查看算法及参数表的页面图像，避免 PDF 文本抽取遗漏表格。

| 资料 | 本次直接采用的内容 |
| --- | --- |
| [Panteleev–Kalachev 2021，Quantum 5, 585](https://quantum-journal.org/wp-content/uploads/2021/11/q-2021-11-22-585.pdf) | §3.1 的信息集、式 (7)–(11)、Algorithms 1/2；§3.2 的二进制辛映射和辛重量；§3.3、Algorithm 3 的 BP 成功直返、qubit 可靠度和排序；第 9 页的 NMS 参数；Appendix B/Table 1 的目标码参数 |
| Wang et al. 2026，*BP-LCGCD: A Gaussian-Elimination-Free and High-Performance Decoder for Surface Codes*，[DOI](https://doi.org/10.1109/LCOMM.2025.3646724) | §II-B 的 QNMS、BP-OSD 和 syndrome 判据；§III 的失败后处理及复杂度；§IV、Table I、Fig. 3 的参数与比较范围 |

本地文件分别为 `docs/Panteleev和Kalachev - 2021 - Degenerate Quantum LDPC Codes With Good Finite Length Performance.pdf`、`docs/Wang 等 - 2026 - BP-LCGCD A Gaussian-Elimination-Free and High-Performance Decoder for Surface Codes.pdf`。

### 必须区分：1024 与 w=10 的数学关系、2026 年原文的表述

PK2021 Algorithm 1 枚举最不可靠的前 **w 个信息集二进制坐标**的全部赋值，因此列表大小恰为 `2^w`。本次指定 `w=10`，所以完整列表恰有 `2^10=1024` 个候选。它不是经典 OSD 中“所有信息位中重量不超过 w 的翻转组合”。

**2026 年 Table I 的原始条目是 “LC-GCD list size”，符号 ℓ_max，数值 2^10；不是明确标注为 BP-OSD 的阶数。**第 784 页讨论 top ℓ_max TEP 的上下文同样在说明该文实现的扩展基搜索。Fig. 3 图例写 `BP-OSD (32)`，但没有把它定义为 `qOSD-10`。因此，仅凭这两篇论文，不能宣称“2026 年原文明确证明 BP-OSD 就是 qOSD-10”。

本次实现的是用户明确选定的 **PK2021 qOSD-10 基线**；其 1024 与 w=10 的对应关系可以严格确认。它具有与 2026 年表中列表参数相同的数值规模，但这不构成对 2026 年原作者 OSD 实现细节的证明。

2026 年 Table I 的其余参数为：`T_max=32`、`α0=5/8`、第二阶段 `{1/8,2/8,…,2}`、`δ=8`、`p=10^-3…10^-0.5`；正文默认 `L=16, L'=8`。PK2021 第 9 页也采用 NMS scale=0.625、最多 32 轮，并使用 **layered scheduling**。本项目继续使用已经存在的 **flooding QNMS**，只将三个默认实验的 BP 上限从 8 改为 32，scale 保持 0.625；未实现多 α，未修改更新次序。LC 的 128 候选和 DAI 配置保持原样。因此，本次是算法接入与正确性验证，不是论文全部实验条件的性能复现。

## 2. 数学流程：BP 与量子 OSD 的衔接

设物理 qubit 数为 n，稳定子行数为 m，二进制坐标数 `N_bin=2n`，`r=rank(Hsyn)`，`K_bin=2n-r`。这里 `K_bin` 是 syndrome 方程的自由变量数，不能与逻辑量子比特数 k 混淆；对本项目稳定子码，`r=n-k`，所以 `K_bin=n+k`。

1. QNMS 输出每个 qubit 的 Pauli posterior 和 Pauli MAP 硬判决。
2. 若硬判决满足 measured syndrome，直接返回；OSD 触发数和候选数均为 0。
3. 否则计算每个 qubit 的 `ρ_i=p_{i,I}`，按升序排列 qubit。
4. 对排序后的 qubit，每个 X/Z 坐标相邻排列；按该列顺序完整消元。
5. 贪心选出前 r 个独立列，作为最不可靠基 J；有序补集 I 是最可靠信息集。
6. 对 I 的前 10 个二进制坐标枚举 0…1023 的全部赋值；其余 I 坐标保持 BP 的 Pauli 硬判决所对应的二进制值。
7. 每次求解 J，得到满足 syndrome 的完整候选，以辛重量评分。
8. 完整评价 1024 个候选后返回列表内辛重量最小者，并通过现有接口验证 syndrome。

PK2021 §3.1 用独立列构成的 matroid 说明贪心方法：可靠信息集 I 的补集 J 是最不可靠的独立列基。代码按给定列顺序做完整消元，实现同一个贪心列选择。上游内部如何选择主元行不改变这个独立列集合。

Algorithm 2 是零阶专用优化：当剩余 syndrome 已经落入当前列空间时，可以停止扩展 J，再保留其他位置的硬判决。本次十阶搜索需要完整的 J/I，不能继续使用这种提前结束消元的路径。

## 3. Posterior、硬判决与可靠度

`src/decoders/qbp.c` 的三个 posterior 数组定义为：

\[
\mu_i^P=\log(q_{i,I}/q_{i,P}),\qquad P\in\{X,Y,Z\}.
\]

故未归一化质量为 `(1, exp(-μX), exp(-μY), exp(-μZ))`。现有 `qbp_posterior_to_swt()` 返回

\[
c_{i,P}=a_{i,P}-\min_Q a_{i,Q},\qquad
(a_I,a_X,a_Y,a_Z)=(0,\mu^X,\mu^Y,\mu^Z).
\]

复用这个转换，再计算

\[
\log p_{i,I}=-c_{i,I}-\log\!\left(\sum_{P\in\{I,X,Y,Z\}}e^{-c_{i,P}}\right).
\]

各项非负且至少一项为 0，指数求和在 [1,4] 内；直接按 `log_pI` 排序，无须把极小 pI 转成可能下溢的浮点概率。SWT 在这里仅用于稳定归一化，**不用于候选评分**。

现有 QNMS 硬判决是在 `{0,μX,μY,μZ}` 中取最小值，恰等价于 posterior 的最大概率；相等时按 I、X、Y、Z 的顺序取第一个。因此直接复用 `hard_estimate`，不能改成二进制边缘 MAP。独立测试既检查真实 QNMS 输出，也检查含负值、相等值和约 -1000 的 posterior。

PK2021 §3.3 先介绍 `max_P p_{i,P}` 的可靠度，再明确其全部实际仿真使用 `p_{i,I}`。本次采用后者；不使用 maxPauli、signed LLR、abs LLR 或 X/Z 边缘概率。qubit 可靠度相等时按原 qubit 下标排序，是本项目为了确定性所选的 tie rule，原论文没有要求该规则。

## 4. 矩阵、列排列和坐标映射

工程始终保持

\[
H_{\rm syn}=[H_Z\mid H_X],\qquad
E_{\rm bin}=(E_X\mid E_Z),\qquad H_{\rm syn}E_{\rm bin}^T=s.
\]

PK2021 §3.2 使用交错坐标 `b(e)=(X1,Z1,X2,Z2,…)`，稳定子矩阵每个 qubit 对应 `b*(H)=(Z1,X1,…)`。若 qubit 排列为 σ，传入上游的零起始列顺序为

```text
σ[0], n+σ[0], σ[1], n+σ[1], …, σ[n-1], n+σ[n-1]
```

这只是把工程的 X/Z 两段坐标交错访问，不更改 Hsyn 内容或 syndrome 定义。排序单位为物理 qubit，两个坐标共用 pI；随后选出的前 10 个信息坐标则是二进制坐标，允许只包含某个 qubit 的其中一个分量。

| Pauli | E_X | E_Z | 辛重量 |
| --- | ---: | ---: | ---: |
| I | 0 | 0 | 0 |
| X | 1 | 0 | 1 |
| Y | 1 | 1 | 1 |
| Z | 0 | 1 | 1 |

`RowReduce::cols[0:r]` 返回 J，`cols[r:2n]` 返回按输入可靠度顺序保留的 I。`lu_solve()` 的结果已经按**原始矩阵列下标**存储，且每次先清零所有非主元位置；因此只把其中的 J 分量合入候选，不能覆盖已经赋值的 I。最后直接由原始坐标 `(candidate[i],candidate[n+i])` 映射回 Pauli，不再做一次多余的逆排列。

保留所有冗余校验行：消元使用 rank r，不假定 `r=m`；最终 syndrome 检查覆盖全部 m 行。

## 5. 完整候选构造与评分

每个失败帧调用一次 `rref(false,true,column_ordering)`，完成 LU。对 `assignment=0…1023`：

\[
e_{I_j}=\begin{cases}
\operatorname{bit}_j(assignment),&0\le j<10,\\
\hat e_{I_j},&10\le j<K_{\rm bin},
\end{cases}
\qquad
H_J e_J=s\oplus H_I e_I.
\]

`make_candidate()` 在预分配 rhs 中做 GF(2) XOR，调用同一 LU 的 `lu_solve(rhs)`，合并主元解和信息位赋值，然后计算

\[
\operatorname{wt}_{Sp}(e)=\sum_{i=1}^{n}(e_{X,i}\lor e_{Z,i}).
\]

depolarizing channel 下每个非 I Pauli 同概率，原文因此采用 Pauli 重量，即上述辛重量。Y 只计 1，不计二进制 Hamming weight 的 2，也不按 posterior SWT 选候选。

每个 assignment 都实际生成、求解、评分并增加一次计数；不额外添加 OSD-0 候选，也不因 weight=0、syndrome matched 或 LC 的 candidate_limit 而停止。列表中已经包含“全部 I 保持 BP hard”的那个赋值，即 PK Algorithm 1 的零阶 completion；它不一定是 mask=0。

注意：旧上游 `fast_solve(s)` 的非主元全零候选，与“保留 BP hard 信息位”的 completion 并非总是同一个候选，因此不能把旧实现的输出自动称作这张新列表中的 OSD-0。

按严格 `<` 更新当前最优者；同重量保留数值最小的 assignment，也是本项目确定性选择。只保留当前候选和最优 Pauli recovery，不保存 1024 个候选的列表。候选循环没有动态分配；上游稀疏消元阶段仍有其自身的分配开销，不把整个后处理宣称为零分配。

仅证明列表内的最小辛重量，不证明所有 syndrome 解的全局最小重量、coset ML 或逻辑成功；`optimality_proven` 保持 false。最终通过现有 `quantum_code_syndrome()` 验证 recovery，逻辑成功继续使用原 `quantum_recovery_check()` 的 `E XOR R ∈ rowspan([Hx|Hz])`。

## 6. 旧 OSD-0 与新实现的区别

| 项目 | 历史 OSD-0 | 当前 BP-OSD |
| --- | --- | --- |
| 排序 | X/Z 独立的有符号边缘 LLR | 物理 qubit 的 pI 升序，X/Z 成对 |
| 消元 | 上游 fast_solve，可在 syndrome 已可解时停止 | 完整 rank、完整 J/I、完整 LU |
| 信息位 | 上游求解器非主元全零 | 前 10 个全赋值，其余保持 Pauli BP hard |
| 失败帧候选数 | 1 | 实际生成并评价 1024 |
| 候选指标 | 唯一候选附带 posterior SWT cost | 列表内最小辛重量 |
| BP 成功 | 直接返回 | 直接返回，0 个候选 |

旧三个源码/测试文件已删除并由新命名替换；没有保留旧算法的 CLI、enum 或 API 别名。[quantum_bp_osd0.md](quantum_bp_osd0.md) 原样保留，`results/quantum/bp_osd0_baseline/` 的历史结果也未改写。

## 7. C API、workspace 和第三方复用

新接口位于 `include/bplcgcd/quantum_osd.h`：

```c
QuantumOsdWorkspace *osd = NULL;
quantum_osd_init(&osd, &code);
/* qbp_decode 由调用者完成；也可与 LC-GCD 共用同一 QbpResult。 */
quantum_bp_osd_decode(osd, &posterior, &syndrome, &result);
quantum_osd_free(osd);
```

保持 C ABI，仅适配层使用 C++17。init 要求 NULL handle，code 必须活到 free；返回 recovery 借用 workspace，下一次 decode/free 后失效；posterior 视图仍归调用者。`result.cost` 在 OSD 路径表示辛重量，BP 直返路径不计算 cost。`stats.candidates_evaluated` 为 0 或 1024。

| 缓冲区 | 长度 | 用途 |
| --- | --- | --- |
| swt、log_pI、qubit_order、recovery | n | Pauli 归一化、qubit 排序、最终恢复 |
| column_ordering、hard、candidate | 2n | 列排列、Pauli hard 的二进制映射、当前候选 |
| information | 2n-r | 有序信息集 I |
| syndrome、rhs、checked | m | 原 syndrome、每个候选的右端项、最终检查 |
| 第三方 pcm / L / U / solver vectors | 由 m、2n、r 决定 | 稀疏存储、完整消元与回代 |

init 完成矩阵稀疏转换、一次秩计算、分配缓冲区；失败帧根据 posterior 的列顺序重新完整消元，1024 次回代复用同一分解。

`third_party/ldpc` 仍固定在 `d3429964cd4ffe1abfc041c6ec8b8425cb174f40`（2.4.1），MIT License 和版权保留，子模块无修改。检查了 `gf2sparse.hpp`、`gf2sparse_linalg.hpp`、`osd.hpp`、`sort.hpp`；实际仅包含并使用通用 `GF2Sparse<>` / `RowReduce<>`，不调用上游 BP、`OsdDecoder`、signed sort 或 `fast_solve`。来源记录已更新到 [third_party_sources.md](third_party_sources.md)。

### 信息集长度限制

拒绝 `K_bin<10`，返回 `DECODE_DIMENSION_MISMATCH`；没有自动降阶或 fallback。原五量子比特码的 `K_bin=10-4=6`，不能直接运行固定十阶；其原有 QNMS/LC 回归继续保留，新测试用附加空闲 qubit 后的非 CSS 稳定子构造独立小码 oracle。

论文 11 个已生成码的 `K_bin=n+k` 依次为：A1 282、A2 154、A3 54、A4 48、A5 190、A6 950、B1 906、B2 930、B3 1298、C1 8516、C2 1972，均满足十阶要求。A3/A2/B2 的实际 init 和运行也已验证。

## 8. main.c、公平比较与 CSV

主流程保持：初始化 code / decoder workspace 一次 → p loop → frame loop → 每帧采样一次 error、计算一次 syndrome → 每组相同 BP 参数运行一次 QNMS → 各算法消费该输出 → 同一逻辑检查 → 统计 → 每个 p 输出 CSV。

默认 experiments：

```text
qnms      QNMS       T_max=32  normal  scale=.625
bp_osd    BP-OSD     T_max=32  normal  scale=.625  qOSD-10 固定 1024
bp_lcgcd  BP-LCGCD   T_max=32  normal  scale=.625  delta=8 limit=128 DAI
```

BP-OSD 始终仅失败时调用；数组里的 delta/candidate_limit/post_policy/stop_policy 是 LC 配置，不能改变 OSD 的阶数、列表大小或触发条件。启动打印对 OSD 显示真实 `limit=1024`；三行默认 `BP_groups=1`。

CSV 保持原来的 16 列：

```text
p,experiment,algorithm,frames,failures,ler,bp_iterations,avg_bp_iterations,
lc_searches,avg_lc_searches,bp_mode,post_invocations,post_seconds,
avg_post_seconds,post_candidates,avg_post_candidates
```

- `bp_iterations` 为全部帧的累计 BP 轮数，不是配置的 T；同一 BP 组的三个实验累计值一致。
- `lc_searches` 仅统计 LC-GCD，OSD 为 0；OSD 的候选数在通用 `post_candidates` 中。
- BP-OSD 恒有 `post_candidates=1024*post_invocations`；`avg_post_candidates=post_candidates/frames`，包含成功帧的 0。条件于触发的平均候选数为两列相除，恰为 1024。
- `post_seconds` 为后处理累计进程 CPU 秒，包含排序、完整消元、1024 候选和最终 syndrome 验证；不含 BP、初始化、噪声采样或逻辑检查。
- `avg_post_seconds=post_seconds/post_invocations`，未触发时为 0。不是全帧平均耗时，也不是硬件延迟指标。

现有绘图脚本按 experiment 名称读数据，继续生成五张 PNG：LER、平均 BP 轮数、全帧平均后处理候选数、后处理触发率、每次后处理平均 CPU 时间。仅补充当前名称示例，没有新绘图框架或增加图表。

## 9. 修改文件

| 文件 | 作用 |
| --- | --- |
| `include/bplcgcd/quantum_osd.h`（新增） | 三个 C API、固定阶数和候选数、借用语义 |
| `src/decoders/quantum_osd.cpp`（新增） | pI 排序、完整信息集、1024 次 LU completion、辛重量选优 |
| `tests/quantum_osd_test.cpp`（新增） | 独立 dense oracle、逐候选白盒检查、真实 QNMS/逻辑检查及分配计数 |
| `include/bplcgcd/quantum_osd0.h`、`src/decoders/quantum_osd0.cpp`、`tests/quantum_osd0_test.c`（删除） | 移除旧 OSD-0 API、signed 排序/fast_solve 路径及过时测试 |
| `src/apps/main.c` | BP-OSD 名称/API、默认 32 轮、固定 1024 的启动显示、短码 init 错误提示 |
| `CMakeLists.txt` | 新库/测试目标、C++ oracle 构建、保留共享 BP 调用计数测试 |
| `tests/quantum_sim_cli.py` | 新名称、失败触发数乘 1024 的断言，保留 replay/共享 BP 实测 |
| `run_quantum_sim.sh` | 一行注释标明三算法当前默认配置，运行参数/入口不变 |
| `tools/plot_quantum.py` | 一行当前 experiment 名称示例，绘图逻辑不变 |
| `README.md`、`docs/third_party_sources.md` | 当前基线、历史记录区别、接口与来源索引 |
| `docs/quantum_bp_osd10_report.md` | 本报告 |

## 10. 实际测试结果

环境：WSL2 Ubuntu，GCC/G++ 13.3.0，C11/C++17，单线程译码，teaching trace OFF。

### 独立 oracle 和接口测试

`quantum_osd_test` 为避免新增生产 debug API，在独立测试 translation unit 中包含适配层，读取实际 J/I 和当前候选；期望值由**独立 dense Gauss–Jordan** 计算，不依赖上游 `RowReduce`。生产 executable 单独链接正常 `bplcgcd_osd` 库，CLI 测试覆盖这条实际链接路径。

- 小码 n=7、r=4、K_bin=10，以及 n=8、r=4、K_bin=12；第二种含冗余行、Y 稳定子、零行和 qubit 重排列。
- 对 6 组 posterior、有效非匹配 syndrome，独立核对 pI/qubit 顺序、X/Z 配对、J/I、1024 个不同赋值、未枚举信息位保留 BP hard、上游非主元解为 0。
- **184,320 个候选**逐个与 dense completion 的全部二进制坐标比较，逐行验 syndrome，逐个验辛重量，最后比较实际返回的最小重量及完整 Pauli recovery。
- 共核对 **353,280 个 Y 分量**，确保一个 Y 只计一个单位；候选生成循环动态分配计数为 **0**。
- 专门构造首个候选已为 identity 的失败帧，检查实际 scratch 最终到达 mask=1023，排除找到重量 0 后提前停止或只伪填计数。
- 真实 QNMS 的 128 个共享输入帧中，**124 次 BP 成功直返、4 次完整 qOSD-10**；核对 Pauli MAP、posterior 未被修改、同一输出可供 LC 使用，并用独立枚举稳定子行组合检查逻辑结果。
- 五量子比特码显式拒绝固定十阶，没有降阶。
- 两种构建的 oracle 输出均为 **3,332,182 checks passed**。

### Release 与 sanitizer

```bash
cmake -S . -B build/bp-osd10-release -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DBPLCGCD_SEARCH_TRACE=OFF
cmake --build build/bp-osd10-release -j 4
ctest --test-dir build/bp-osd10-release --output-on-failure

cmake -S . -B build/bp-osd10-asan -DCMAKE_BUILD_TYPE=Debug -DBUILD_TESTING=ON \
  '-DCMAKE_C_FLAGS=-fsanitize=address,undefined -fno-omit-frame-pointer -fno-pie' \
  '-DCMAKE_CXX_FLAGS=-fsanitize=address,undefined -fno-omit-frame-pointer -fno-pie' \
  '-DCMAKE_EXE_LINKER_FLAGS=-fsanitize=address,undefined -no-pie'
cmake --build build/bp-osd10-asan -j 4
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 \
  ctest --test-dir build/bp-osd10-asan --output-on-failure
```

Release **20/20 通过**；ASan+UBSan+leak detection **20/20 通过**。包含全部既有 classical、quantum、QNMS、LC-GCD 回归，以及更新的 OSD oracle、生成器和实测 BP 复用的 CLI 测试。CLI 检查非时间字段的 deterministic replay、逐点/单点一致、相同物理帧及停止条件，并通过 linker wrapper 实测：共享 BP 组的实际 `qbp_decode` 调用数等于物理帧数，不是三倍。

构建遇到 WSL 的文件时间偏差提示，随后 clean-first 重建以保证当前源码实际编译；未修改主机时钟或第三方源码。

## 11. A3、A2、B2 小规模 smoke test

三种码**顺序执行**，各 `p=0.04,0.12`、每点 16 帧、seed=2026、失败数目标=0（固定帧数）。采用上面的三个默认实验、同一帧和同一 QNMS 输出。只验证接口/计数/可运行性，不据此估计阈值或声称性能优劣。

| 码 | p | QNMS failures / LER | BP-OSD failures / LER | BP-LCGCD failures / LER | 平均 BP 轮数（三者相同） | OSD 触发数 | OSD 候选总数 |
| --- | ---: | --- | --- | --- | ---: | ---: | ---: |
| A3 | 0.04 | 0 / 0 | 0 / 0 | 0 / 0 | 3.4375 | 0 | 0 |
| A3 | 0.12 | 9 / 0.5625 | 7 / 0.4375 | 5 / 0.3125 | 20.375 | 9 | 9216 |
| A2 | 0.04 | 0 / 0 | 0 / 0 | 0 / 0 | 2.8125 | 0 | 0 |
| A2 | 0.12 | 16 / 1 | 16 / 1 | 16 / 1 | 32 | 16 | 16384 |
| B2 | 0.04 | 0 / 0 | 0 / 0 | 0 / 0 | 3.375 | 0 | 0 |
| B2 | 0.12 | 7 / 0.4375 | 4 / 0.25 | 7 / 0.4375 | 23.375 | 7 | 7168 |

共 96 个物理帧、32 次 OSD 调用、**32,768 个实际 OSD 候选**；LC 在相同失败帧触发，保留自己的每次最多 128 个候选。所有 OSD 输出 syndrome 检查通过；逻辑失败仍可能发生，因此候选 syndrome 正确不等于 recovery 逻辑成功。

本次观测到 p=0.12 时 OSD 每次触发平均 CPU 时间分别约为 A3 1.578 ms、A2 8.729 ms、B2 674.878 ms；累计时间分别为 0.014201、0.139670、4.724144 秒。它们是本机此次小样本运行的记录，不是稳定性能基准，也未与历史 OSD-0 的时间混合。

原始 CSV、完整短日志和图均位于：

- `results/quantum/bp_osd10_smoke/A3/`
- `results/quantum/bp_osd10_smoke/A2/`
- `results/quantum/bp_osd10_smoke/B2/`

每个目录含 `result.csv`、`run.log`、`plots/` 的五张 PNG。实际用 `--cases qnms bp_osd bp_lcgcd` 绘制三条曲线，无需修改绘图主循环。results 继续按项目原约定由 Git 忽略，没有把生成数据写进源码。

## 12. 如何运行对比实验

```bash
git submodule update --init --recursive
cmake -S . -B build/quantum -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build/quantum -j 4

# 已有矩阵可直接复用；缺失时使用原生成器。
python3 tools/generate_qldpc.py --code A2
./run_quantum_sim.sh A2 results/quantum/manual/osd10_A2
python3 tools/plot_quantum.py results/quantum/manual/osd10_A2/result.csv \
  --cases qnms bp_osd bp_lcgcd
```

常改参数仍在 `run_quantum_sim.sh` 顶部：p 起止/步长、帧数、失败数目标、seed、executable；码和结果目录通过脚本的两个简短参数选择。脚本当前默认每点 64 帧，仅用于小规模运行，输出目录应选择新的目录。

若要准确重跑上面的 16 帧 smoke：

```bash
mkdir -p results/quantum/manual/osd10_A3_small
./build/quantum/bp_lcgcd --quantum \
  assets/quantum/A3/hx.txt assets/quantum/A3/hz.txt \
  .04 .12 .08 16 0 2026 results/quantum/manual/osd10_A3_small/result.csv
```

只修改 `src/apps/main.c` 的 `experiments[]` 便可选曲线、改共享 BP 轮数等配置，修改后重新编译。公平单前端对比时保持三者 BP 参数一致，并让 LC 使用 `BP_POST_ON_FAILURE`。`bp_fixed_iterations` 等已有研究配置仍可使用；OSD 仍仅在最终 BP syndrome 不匹配时运行，始终固定 qOSD-10。

## 13. 当前限制与结论边界

- 对应的是 PK2021 depolarizing qOSD-10 的候选定义，不是高阶二元 OSD 的组合重量扫描，也不是 posterior-MAP 评分搜索。
- 1024 个候选是信息集前十位的全部赋值；`K_bin>10` 时并不穷举全部 syndrome 解，可能漏掉更低重量或逻辑正确的候选。
- 最小辛重量不能消除量子简并带来的 coset 概率差异；未实现 coset 求和。
- 排序 tie、枚举 bit 顺序及同重量 tie 属于明确的工程选择；其确定性已测试，不声称与论文未公开的 tie 实现逐位一致。
- 第三方稀疏消元与 1024 次回代有真实计算开销，尤其 B2；本次没有为速度引入新算法、缓存逆矩阵、多线程或候选提前停止。
- 原五量子比特码不能容纳十个信息坐标，明确拒绝，不自动降阶。
- 测试证明了候选构造、评分、接口和共享输入的正确性；没有完成 surface code 曲线、2026 多 α 配置或大规模统计复现。2026 年 ℓ_max 条目的来源边界见第 1 节，不能以本次小样本替代该论文的实验结果。
