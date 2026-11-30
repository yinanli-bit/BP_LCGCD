# BP-OSD-0 基线接入与验证报告

日期：2026-11-30。当前工程加入 QNMS / BP-OSD-0 / BP-LCGCD 三算法对照，保留 main.c 主导的初始化、point loop、frame loop 和统计结构。未 commit/push。

## 1. 本次实现与参考关系

实际打开本地三篇 PDF 并通读，同时核对对应文本、现有 TASK1/TASK2、Guide 和固定参考 commit 的 cpicic_decoder/main.c。

| 理论／源码 | 本次对应实现 |
| --- | --- |
| Liang 2024 §III-B、Eq. (9)-(15) | Hsyn 二进制坐标；posterior Pauli SWT 到 X/Z 边缘权重及 LLR |
| Liang 2025 §2.2、Eq. (3)-(10)、(12) | 复用原 QNMS；scale=0.625，更新公式不变 |
| Liang 2025 §2.3-2.4、§3.3、Eq. (21)-(22) | 区分 OSD／LCOSD、posterior 完整 Pauli 评分与搜索工作量 |
| Wang 2026 §II-B、§III-A/B、Fig. 2 | BP 满足 syndrome 即返回，仅失败才后处理；单独统计后处理触发和开销 |
| ldpc/src_cpp/osd.hpp 的 order=0 分支 | 直接复用 signed column sort + fast_solve 两个原始调用 |
| sort.hpp、gf2sparse_linalg.hpp | 使用原始排序、在线稀疏消元、提前求解和候选构造 |
| 当前 Quantum API | QbpResult、quantum_soft、Hsyn 与 logical recovery check |

第三方作为 [third_party/ldpc](../third_party/ldpc) Git Submodule 接入：

- 仓库：https://github.com/quantumgizmos/ldpc。
- 固定 commit：`d3429964cd4ffe1abfc041c6ec8b8425cb174f40`，包版本 2.4.1。
- 原 [MIT License](../third_party/ldpc/LICENSE)、Copyright (c) 2024 Joschka Roffe 完整保留。
- 第三方源码没有修改；没有构建其 Python 包、BP 或高阶 OSD。

上游 OsdDecoder 绑定了 BpSparse，并包含 bp.hpp。为了只接入零阶后处理，本项目使用其通用 GF2Sparse<> 存储，执行 osd.hpp 中零阶分支的两条原始调用；具体排序和求解仍完全由上游函数完成，不另写消元器。编译依赖已经核对不含 bp.hpp/osd.hpp；不存在上游 BP 算法实例。

## 2. 输入、坐标和数组长度

```text
S    = [Hx|Hz]                         m × 2n，定义稳定子行空间
Hsyn = [Hz|Hx]                         m × 2n，用于 syndrome 方程
Ebin = (EX|EZ)                        长度 2n
Hsyn * Ebin = measured syndrome        长度 m
```

| 符号 | 含义 | 五量子比特 | A3 | A2 | B2 |
| --- | --- | ---: | ---: | ---: | ---: |
| n | physical qubits | 5 | 48 | 126 | 882 |
| N=2n | binary error coordinates | 10 | 96 | 252 | 1764 |
| m | 原始稳定子行数 | 4 | 48 | 126 | 882 |
| r | rank(Hsyn)=rank(S) | 4 | 42 | 98 | 834 |
| k | logical qubits，n-r | 1 | 6 | 28 | 48 |
| K | binary nullity，N-r=n+k | 6 | 54 | 154 | 930 |

原始冗余行完整保留。OSD 使用原始 Hsyn，不使用 LC-GCD 的 Hsys。上游 fast_solve 每次触发时按本帧软信息重新消元；输出已经在原始列坐标中，适配层不再做第二次列置换。

QuantumOsd0Workspace 内部缓冲：

| 字段 | 长度／维度 | 用途 |
| --- | --- | --- |
| pcm | m × N 稀疏矩阵 | Hsyn 的一次性复制 |
| llr | N | 前 n 项为 X-component LLR，后 n 项为 Z-component LLR |
| column_ordering | N | 上游本帧列排序 |
| swt | n，每项 4 个 double | Pauli posterior soft weight |
| partial | n，每项 x[2], z[2] | 二进制边缘 SWT |
| hard、reliability | N | 复用 quantum_swt_to_partial 所需输出；不用于修改 OSD 候选 |
| syndrome、checked | m | measured syndrome 副本和输出 syndrome 检查 |
| recovery | n 个 Pauli | 原始 qubit 顺序的恢复模式 |
| solver | RowReduce<> | 上游 L/U、行列映射和求解缓冲 |

QbpResult 的 post_x/post_y/post_z/hard_estimate 均长 n。fast_solve 的 solver.rank 是本次为表示 syndrome 找到的主元数量，可能小于完整矩阵秩 r；逻辑 k 始终由现有离线完整秩计算。

## 3. Pauli posterior 如何进入 OSD-0

先复用现有两个函数：

```text
QbpResult
  -> qbp_posterior_to_swt
  -> quantum_swt_to_partial
  -> signed binary LLR
```

设 qI/qX/qY/qZ 是某个 qubit 的 BP posterior，则：

```text
muX = log(qI/qX), muY = log(qI/qY), muZ = log(qI/qZ)
wP  = (0,muX,muY,muZ)[P] - min(0,muX,muY,muZ)

L_X = log((qI+qZ)/(qX+qY)) = partial.x[1] - partial.x[0]
L_Z = log((qI+qX)/(qZ+qY)) = partial.z[1] - partial.z[0]
```

现有 quantum_soft 用稳定的 log-sum-exp 完成边缘化，Y 的概率同时进入 X=1 和 Z=1。适配层不裁剪 posterior，不把负 LLR 改为正数，也不以原始信道 prior 替换 posterior。

### 上游的排序与唯一候选

本项目调用的顺序就是 osd.hpp 的零阶路径：

```cpp
ldpc::sort::soft_decision_col_sort(llr, column_ordering, N);
solver->fast_solve(measured_syndrome, column_ordering);
```

1. sort.hpp 按有符号 LLR 数值升序排序，负值排在正值之前。
2. 对完全相等的值，原 qsort 比较器返回 0；保留上游行为，不另外增加索引 tie-break。
3. fast_solve 按该列顺序寻找独立主元，做稀疏消元；一旦 syndrome 已在选中列的张成空间内就结束继续找主元。
4. lu_solve 先把整个 binary 输出清零，再回代主元位置；其余位置保持零。
5. 将结果的 (EX_i,EZ_i) 映射为 00→I、10→X、11→Y、01→Z，检查原始 measured syndrome。

这里传入的是原始 measured syndrome。没有执行“先取 abs(LLR)、对 BP hard decision 求 residual syndrome、再 XOR 回 hard decision”的另一套路径。OSD-0 产生一个候选，没有高阶 MRB 翻转和多候选重排序。

完整 Pauli SWT 分数仍写入 result.cost；因为只有一个 OSD-0 候选，该分数不改变候选选择。optimality_proven=false。

### 与经典二元 OSD 入口的区别

- 量子入口提供 measured syndrome 和 Pauli posterior，目标是找恢复模式；当前接口没有经典接收码字输入。
- 一个 qubit 对应 X/Z 两个坐标，Y 同时占据两者。二进制 LLR 来自联合 Pauli 分布的边缘化，完整 Pauli 分数仍保留 Y 的关联。
- 量子逻辑成功允许 E 与 R 相差一个稳定子；不要求逐 qubit 完全相同，也不以 syndrome 匹配代替 logical success。

## 4. 默认同帧流程

```mermaid
flowchart TD
    A[每帧采样一次 physical Pauli error] --> B[计算一次 measured syndrome]
    B --> C[每组相同 BP 参数执行一次 QNMS]
    C --> D[QNMS 使用同一 hard estimate]
    C --> E{BP syndrome matched?}
    E -- 是 --> F[BP-OSD-0 和默认 BP-LCGCD 返回同一 BP estimate]
    E -- 否 --> G[OSD-0: signed LLR 排序与在线 GF2 求解]
    E -- 否 --> H[现有 LC-GCD: fixed basis 搜索与完整 Pauli 评分]
    D --> I[原有 logical recovery check]
    F --> I
    G --> I
    H --> I
    I --> J[累计 LER / BP / 后处理统计]
```

main.c 的 bpSource[] 仅在初始化时按 max_iterations、fixed_iterations、nms_scale 查找相同参数；每帧只对组内首个 workspace 调 qbp_decode。其余实例复制 QbpResult 视图，借用相同的 posterior 缓冲。没有 registry/factory。

默认三个实例均为 T=8、normal BP、scale=0.625；BP-LCGCD 使用 delta=8、candidate_limit=128、post=ON_FAILURE、stop=DAI。LC 直接调用接收现有 posterior 的 quantum_lcgcd_decode，不再使用内部重新跑 BP 的 wrapper。QNMS、OSD-0 和 LC 使用原有 E XOR R in rowspan(S) 判据统计 logical failure。

策略区别：2025 的一组研究配置始终后处理；本次按用户指定的 Wang 2026 流程，OSD-0 固定仅失败时调用。LC 原有 BP_POST_ALWAYS 与 fixed BP 研究模式继续可配置；改变这些配置后，对照的触发策略也应按实际配置解读。

| 算法 | BP 输出 | 后处理 | 完整候选计数 |
| --- | --- | --- | --- |
| QNMS | 共用原 QNMS | 无 | 0 |
| BP-OSD-0 | 同一 QbpResult | signed 排序 + 在线 GE/fast solve | 每次调用 1 |
| BP-LCGCD | 同一 QbpResult | 原 fixed-basis LC、SLVA、Pauli 评分和早停 | 实际评分数，受候选和资源预算限制 |

候选数衡量完整恢复模式数量；耗时另行包含 OSD 的在线消元工作。candidate_limit、delta、stop_policy 只控制 LC；OSD-0 不读取这些 LC 配置。

## 5. C API 与生命周期

接口位于 [quantum_osd0.h](../include/bplcgcd/quantum_osd0.h)，实现位于 [quantum_osd0.cpp](../src/decoders/quantum_osd0.cpp)：

```c
DecodeStatus quantum_osd0_init(QuantumOsd0Workspace **workspace, const QuantumCode *code);
DecodeStatus quantum_bp_osd0_decode(QuantumOsd0Workspace *workspace,
    const QbpResult *posterior, const BitVector *measured, QuantumDecodeResult *result);
void quantum_osd0_free(QuantumOsd0Workspace *workspace);
```

- handle 初始为 NULL，code 已通过 quantum_code_init；code 的生命期覆盖 OSD workspace。
- init 复制 Hsyn 到上游稀疏矩阵并准备求解器；每帧复用同一个 handle。
- decode 消费相同 code、相同 measured syndrome 已计算好的 QbpResult，自身不执行 BP。
- BP 已匹配时复制 hard_estimate，postprocess_invoked=false、候选数 0；否则运行零阶后处理，候选数为 1。
- result.recovery 借用 workspace 存储，保持到下一次 decode/free；result.posterior 继续借用调用方的 QNMS 缓冲。
- 返回 DECODE_SUCCESS 表示恢复模式有效；logical success 仍由 quantum_recovery_check 独立计算。
- C++ 分配／库异常在 C ABI 内转换为现有 DecodeStatus，不穿越 C 调用边界。

适配层的 Pauli/LLR 缓冲在 init 分配。上游 fast_solve 仍会做每次触发的稀疏 LU 初始化和动态分配，保留原实现。OSD 的在线 GE 是此次新增基线的工作；原 LC-GCD 路径仍保持离线系统化、在线无 GE。

## 6. CSV、耗时和绘图

CSV 保留原 11 列，在末尾追加 5 列，共 16 列：

| 字段 | 定义 |
| --- | --- |
| p / experiment / algorithm | 物理错误率、实例名、QNMS/BP-OSD-0/BP-LCGCD |
| frames / failures / ler | 共同采样帧数、logical failures、failures/frames |
| bp_iterations / avg_bp_iterations | 该实例使用的实际 BP 总轮数／每帧平均；共用 BP 的实例数值相同 |
| lc_searches / avg_lc_searches | 原字段，仅记录 LC-GCD 的完整评分数及每帧平均 |
| bp_mode | normal 或 fixed |
| post_invocations | 实际触发后处理的帧数 |
| post_seconds | 后处理累计 CPU 秒数 |
| avg_post_seconds | post_seconds/post_invocations，无调用时为 0 |
| post_candidates | 通用后处理完整候选总数；OSD-0 为触发次数，QNMS 为 0 |
| avg_post_candidates | post_candidates/frames，含未触发的帧 |

计时使用 C clock()。范围包含 posterior 转换、排序／GE 或 LC 搜索、Pauli 恢复和候选 syndrome 检查；不包含 QNMS、workspace 初始化和 logical check。若需要摊到每个物理帧的 CPU 时间，可直接计算 post_seconds/frames。回放比较排除两个计时列，其余字段逐项一致。

[plot_quantum.py](../tools/plot_quantum.py) 新 CSV 输出五张 PNG：

1. ler.png：LER vs p。
2. bp_iterations.png：平均 BP 轮数 vs p。
3. post_candidates.png：每帧平均后处理候选数 vs p。
4. post_invocations.png：后处理触发率 post_invocations/frames vs p。
5. post_time.png：每次触发的平均后处理 CPU 微秒数 vs p。

plot_cases=[] 读取全部 experiment；也可修改该数组，或用 --cases 指定曲线。旧 11 列 CSV 继续输出原三类图，已实际验证。

## 7. 内存配置与教学输出

主仿真的 SLVA 内存预算由 64 MiB 改为 128 MiB，活路径上限仍为 65536，数学和 candidate_limit 不变。B2 的 K=930、delta=8，Trellis 长度 938；当前前缀表、堆、路径池等预分配合计约 66.63 MiB，超过原 64 MiB。核心 Quantum API 在配置为 0 时仍使用原默认值；此调整仅在 main.c 的配置区。

为保证后处理耗时可比较、避免重复生成巨量日志，新增 BPLCGCD_SEARCH_TRACE 编译期开关，默认 OFF。systematic、local_constraints、TEP、Viterbi、SLVA 五个现有文件只在原教学打印块外增加 #ifdef/#endif，未修改原计算语句、搜索顺序、代价、早停或资源处理。BP、quantum_soft、quantum_decoder.c 本身保持原样。

如需小码教学输出，可用 -DBPLCGCD_SEARCH_TRACE=ON 单独配置构建；性能仿真保持 OFF。运行脚本仍保留 run.log 和 CSV，默认构建的教学 stdout 为空，xz 归档仅 32 字节。

## 8. 本轮验证

- Release：20/20 CTest 通过。
- Debug + ASan/UBSan，detect_leaks=1、halt_on_error=1：20/20 通过。
- 新 quantum_osd0_test：9576 项检查，253 个用例能区分 signed 与 abs 排序。
- 独立 oracle 直接由概率计算二进制 LLR，再用 dense Gauss-Jordan 求解；覆盖五量子比特、混合 Y 稳定子、冗余／零行、正负值、零值、全部小码 syndrome 和重复调用。
- 五量子比特码 256 个真实 depolarizing 帧：226 次 BP syndrome 匹配直接返回、30 次触发 OSD-0；posterior 内容保持不变，logical 判断与独立稳定子枚举一致。
- CLI 测试通过链接器包装 qbp_decode 统计真实调用数，核对“每帧 × 不同 BP 参数组数”，确认默认三实例不是重复运行三次 BP。
- C 与 C++ 调用者均验证了公共 C ABI；C++ 可以直接包含 quantum_osd0.h 并调用初始化／释放函数。
- A3、A2、B2 使用相同默认实验配置，依次完成以下小规模验证，返回码均为 0。

## 9. 小规模仿真结果

全局参数：p=.02/.05/.08/.11，每点 64 帧，max_logical_failures=0，seed=2026；每码每算法共 256 帧。均为 Release、trace OFF。同组帧和 QNMS 输出共用，以下 post 次数为 OSD-0/LC 两者共同的触发次数。

| code | p | QNMS 失败数 / LER | BP-OSD-0 失败数 / LER | BP-LCGCD 失败数 / LER | 平均 BP 轮数 | post 次数 |
| --- | --- | --- | --- | --- | ---: | ---: |
| A3 | 0.02 | 0 / 0.000% | 0 / 0.000% | 0 / 0.000% | 1.312500 | 0 |
| A3 | 0.05 | 4 / 6.250% | 3 / 4.688% | 3 / 4.688% | 2.578125 | 4 |
| A3 | 0.08 | 20 / 31.250% | 12 / 18.750% | 8 / 12.500% | 4.562500 | 20 |
| A3 | 0.11 | 37 / 57.812% | 27 / 42.188% | 26 / 40.625% | 6.265625 | 37 |
| A2 | 0.02 | 0 / 0.000% | 0 / 0.000% | 0 / 0.000% | 1.375000 | 0 |
| A2 | 0.05 | 7 / 10.938% | 2 / 3.125% | 1 / 1.562% | 3.734375 | 7 |
| A2 | 0.08 | 28 / 43.750% | 16 / 25.000% | 19 / 29.688% | 6.390625 | 28 |
| A2 | 0.11 | 55 / 85.938% | 48 / 75.000% | 53 / 82.812% | 7.703125 | 55 |
| B2 | 0.02 | 0 / 0.000% | 0 / 0.000% | 0 / 0.000% | 1.921875 | 0 |
| B2 | 0.05 | 1 / 1.562% | 0 / 0.000% | 0 / 0.000% | 4.078125 | 1 |
| B2 | 0.08 | 16 / 25.000% | 2 / 3.125% | 7 / 10.938% | 6.828125 | 16 |
| B2 | 0.11 | 61 / 95.312% | 29 / 45.312% | 55 / 85.938% | 7.984375 | 61 |

工作量与 CPU 耗时汇总（四个 p 的全部帧；耗时按实际触发次数加权）：

| code | 算法 | post 次数 | 总候选数 | 每帧平均候选数 | 每次 post 平均 CPU ms |
| --- | --- | ---: | ---: | ---: | ---: |
| A3 | BP-OSD-0 | 61 | 61 | 0.238281 | 0.060738 |
| A3 | BP-LCGCD | 61 | 6838 | 26.710938 | 0.680918 |
| A2 | BP-OSD-0 | 90 | 90 | 0.351562 | 0.595311 |
| A2 | BP-LCGCD | 90 | 9948 | 38.859375 | 5.105344 |
| B2 | BP-OSD-0 | 78 | 78 | 0.304688 | 30.222128 |
| B2 | BP-LCGCD | 78 | 8151 | 31.839844 | 120.186615 |

本配置的直接观察：A3 的 LC 在 p=.08 时失败 8 帧，少于 OSD-0 的 12 帧；A2 在 p=.05 时 LC 为 1 帧、OSD-0 为 2 帧，而 .08/.11 时 OSD-0 更低。B2 的 .08/.11 点，OSD-0 失败 2/29 帧，LC 为 7/55 帧。OSD-0 在本批三个码的平均后处理 CPU 耗时都更低。

这些是每点 64 帧的小规模基线记录。正式 LER 曲线可保持同一配置并提高帧数；本轮不自动启动长时间扫描。

结果文件：

| code | CSV | 运行日志 | 图目录 |
| --- | --- | --- | --- |
| A3 | [result.csv](../results/quantum/bp_osd0_baseline/A3/result.csv) | [run.log](../results/quantum/bp_osd0_baseline/A3/run.log) | [plots](../results/quantum/bp_osd0_baseline/A3/plots) |
| A2 | [result.csv](../results/quantum/bp_osd0_baseline/A2/result.csv) | [run.log](../results/quantum/bp_osd0_baseline/A2/run.log) | [plots](../results/quantum/bp_osd0_baseline/A2/plots) |
| B2 | [result.csv](../results/quantum/bp_osd0_baseline/B2/result.csv) | [run.log](../results/quantum/bp_osd0_baseline/B2/run.log) | [plots](../results/quantum/bp_osd0_baseline/B2/plots) |

## 10. 手工使用步骤

准备 C11/C++17 编译器、CMake、Git；作图沿用 matplotlib。没有新增 Python OSD 依赖。

```bash
git submodule update --init --recursive
cmake -S . -B build/quantum -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DBPLCGCD_SEARCH_TRACE=OFF
cmake --build build/quantum -j 4
python3 tools/generate_qldpc.py --code A2
python3 tools/generate_qldpc.py --code B2
```

1. 修改 main.c 顶部 experiments[] 选择算法和 BP/LC 配置；修改后重新 build。
2. 修改 run_quantum_sim.sh 顶部 p_start/stop/step、MAX_FRAMES、失败目标和 seed。脚本默认是本轮小规模配置。
3. 给每次运行选择新的输出目录，脚本会拒绝覆盖已有结果。
4. 跑完并检查 run.log 的 exit_code=0，再绘图。

```bash
./run_quantum_sim.sh A2 results/quantum/manual/A2
./run_quantum_sim.sh B2 results/quantum/manual/B2
python3 tools/plot_quantum.py results/quantum/manual/A2/result.csv \
  --cases qnms bp_osd0 bp_lcgcd
ctest --test-dir build/quantum --output-on-failure
```

脚本也支持 A3。单独运行五量子比特接口验证：

```bash
ctest --test-dir build/bp-osd0-release -R '^quantum_osd0$' --output-on-failure
```

如果手动将 main.c 用于五量子比特码，先把 LC delta 设为 2（或其他不超过 rank=4 的值）再重编译，使用 assets/quantum/five_qubit_hx.txt、five_qubit_hz.txt。没有自动修改用户指定 delta 的行为。

CLI 仍为：

```text
bp_lcgcd --quantum HX HZ P_START P_STOP P_STEP MAX_FRAMES MAX_FAILURES SEED OUTPUT.csv
```

## 11. 文件变更索引

- [quantum_osd0.h](../include/bplcgcd/quantum_osd0.h)、[quantum_osd0.cpp](../src/decoders/quantum_osd0.cpp)：轻量 C/C++ 适配。
- [.gitmodules](../.gitmodules)、third_party/ldpc：固定上游版本和完整 MIT 声明。
- [CMakeLists.txt](../CMakeLists.txt)：C++17 适配库、submodule 提示、新测试和默认关闭的教学打印开关。
- [main.c](../src/apps/main.c)：三算法、共享 QNMS、直接后处理、统计。
- [run_quantum_sim.sh](../run_quantum_sim.sh)：64 帧小规模默认值、A3 选择，参数仍集中在开头。
- [plot_quantum.py](../tools/plot_quantum.py)：五类多曲线图和旧 CSV 兼容。
- [quantum_osd0_test.c](../tests/quantum_osd0_test.c)、[qbp_call_counter.c](../tests/qbp_call_counter.c)、[quantum_sim_cli.py](../tests/quantum_sim_cli.py)：独立 oracle、真实前端调用计数与统计／回放验证。
- systematic/local_constraints/TEP/Viterbi/SLVA：只增加教学打印编译条件。
- [README](../README.md)、[第三方记录](third_party_sources.md)、本报告：使用方法、来源与算法说明。
