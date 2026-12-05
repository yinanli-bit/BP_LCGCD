# Phase 2 最终实现与验收报告

日期：2026-12-03（Asia/Shanghai）

状态：**PARTIAL — 算法正确性与资源验收通过，论文统计复现待完成。**

基线 HEAD：`f8ffc34323d858c1c4106c48fba1d510d06abf78`。进入阶段时已有 main、运行脚本、历史 A2 CSV 修改及文档移动/删除，均未回退；历史实验未写入。初始状态见 [baseline.txt](../../results/quantum/phase2_2026-12-03/evidence/baseline.txt)。GCC/G++ 13.3.0、CMake 3.28.3、Python 3.12.3；Release、`BPLCGCD_SEARCH_TRACE=OFF`。

## 1. 实际实现

- [quantum_decoder.c](../../src/decoders/quantum_decoder.c)：保留 POSTERIOR_SWT，增加 PRIOR_WEIGHT，完整 Pauli 中 Y 计一次；两种模式共用 partial SWT、SLVA 和固定基重编码。PRIOR_WEIGHT 与 Trivial/DAI 在初始化判为不相容；零重量也不提前停止。严格小码 oracle 同时检查两个目标、同分首次到达及候选序列。
- `quantum_multi_alpha_decode`：实现 2026 Algorithm 1。Phase I 合法即返回；Phase II 评估完整列表，先选最小重量的合法 BP 输出；全失败才按 `λ_t=Σ_{j∈I_P∪A_t}r_j` 排名，执行 Top-8 LC 分支并按 Pauli 重量归并。排名和搜索共用 `prepare_search`，没有独立的 A 选择实现。
- 每个 α 的 XYZ posterior、硬判以及跨分支赢家在初始化分配的缓冲区内保存，后续分支不会覆盖。α0 分支复用 Phase-I 输出：完整列表触发时是 **17 个逻辑 BP 分支、16 次单算法实际 BP 调用**，再由 main 共享各算法的 Phase I。
- [qbp.c](../../src/decoders/qbp.c)：去掉 α≤1 限制，保留正有限输入边界及原消息公式。采用 **2026 II-B 的乘法 α**；2025 式 (12) 使用倒数记号，不将其数值参数直接混用。V2C 外信息更新按 2025 式 (10) 验证。
- [SLVA](../../src/search/slva.c)：增加同时存活路径峰值。关闭早停时，达到完整候选预算便检查已有 heap/pending 状态，不再无谓 peek/扩展；自然耗尽仍证明当前目标最优。原 SWT 的下界/DAI 检查顺序保留。
- [main.c](../../src/apps/main.c)：默认只启用 NMS、单 α LC-GCD、Multi-α LC-GCD。保留原 CLI、experiments[] 和共享帧方式；追加实际/逻辑 BP 工作、条件失败分母、LC 分支、候选与退出原因统计。Multi 的后处理计时只计 LC。CLI 使用独占创建，拒绝覆盖 CSV；[运行脚本](../../run_quantum_sim.sh) 支持 Surface 和环境变量参数，保存普通短日志。
- [矩阵生成器](../../tools/generate_qldpc.py)：复用现有 repetition/Kronecker/HP 和矩阵写出函数，增加非旋转 planar Surface d=3/5/7/9，即 `[[13,1,3]]`、`[[41,1,5]]`、`[[85,1,7]]`、`[[145,1,9]]`。
- [绘图脚本](../../tools/plot_quantum.py)：LER 仅使用原始 p/LER 的双对数坐标，支持多码距 CSV；加入 Clopper–Pearson 区间。零失败 CSV 保持 0，以空心倒三角显示单侧 95% 上界；没有线性 LER 路径。
- 删除逐候选的主元清零：A 与 Ac 已将所有主元各写一次，free 部分也完整写入。全 δ、置换、穷举及 sanitizer 回归通过。未改动 OSD 源码、接口或第三方库。

可直接复用的配置：严格基线为 `Tmax=32, α0=.625, α={1/8,…,2}, L=16, L′=8, δ=8, ℓmax=1024`，`PRIOR_WEIGHT + DISABLED + ON_FAILURE`；单 α 省略 α 列表。兼容 SWT 在单 α 实例选择 `POSTERIOR_SWT` 及 DISABLED/TRIVIAL/DAI。Multi 本阶段只开放 PRIOR_WEIGHT。

文献依据：2024 BP-LCOSD III-B/C、式 (10)、(13)–(15)、(24) 的联合二进制化与重编码；2025 式 (21)–(26) 的归一化 SWT 和早停；2026 II-C、Algorithm 1、Table I 的固定基、两阶段及最小重量选择；2024 LC-GCD 式 (9)/(10) 与 1994 SLVA 的串行有序路径生成。

项目约定：联合 `2n` 搜索、λ 的 partial-reliability 映射、单 α 复用失败的 α0 输出、同分保留先处理者；λ 同分按原 α 下标。它们不全部由 2026 原文明示。没有跨 α 比较 SWT 数值。`optimality_proven` 只证明指定评分目标，不表示简并 coset ML。

## 2. 正确性验收

| 任务 | 结果 | 关键证据 |
|---|---|---|
| P2-T00 | PASS | 基线 18/18；已有 trace 开关有效。原实现缺 PRIOR、α>1、Phase II/Top-8、Surface；实际 main 启用了 OSD 和多个 δ/预算配置。[基线测试](../../results/quantum/phase2_2026-12-03/evidence/ctest_baseline.log) |
| P2-T01 | PASS | 五比特码 4⁵ 模式、全可达 syndrome、δ=0 至 rank、反向 qubit 排列、零/同分/Y 主导/强不均匀 posterior；独立完整列表无重复、非降序及覆盖检查；冗余行、不一致 syndrome、稳定子等价与逻辑残差通过 |
| P2-T02 | PASS | 两目标独立 oracle；同预算逐前缀候选一致；确定性例中 SWT 选 YZ（重量 2），PRIOR 选重量 1；Trivial 修正下界与 DAI 非证明反例保留 |
| P2-T03 | PASS | Phase-I 成功即返回（含逻辑失败）、完整 Phase-II 成功选优、全失败 Top-8、排名同分、资源截断赢家保存、L=1 等价、借用缓冲区及 α=1.125/1.6/2；Multi 571 项检查 |
| P2-T04 | PASS | Surface 对易、rank、边界/逻辑与码距证据；代表性 1024 候选及 8×1024 分支搜索；资源问题定位和修正见下文。[Surface 回归](../../results/quantum/phase2_2026-12-03/evidence/ctest_t04_resource_final_verbose.log) |
| P2-T05 | PARTIAL | 24 个组合、72 行曲线数据与 Fig. 3/4 图已生成；低 LER 精度不足，部分点未对齐原图。见第 3 节 |
| P2-T06 | PASS | 最终 Release 22/22，ASan/UBSan 5/5，A2/A3 短回归及同 posterior 两评分控制实验通过；报告与 README 已更新 |

最终 [Release 日志](../../results/quantum/phase2_2026-12-03/evidence/ctest_final.log)、[详细计数](../../results/quantum/phase2_2026-12-03/evidence/ctest_final_verbose.log)、[ASan/UBSan 日志](../../results/quantum/phase2_2026-12-03/evidence/ctest_sanitize.log)。QNMS 独立 dense 消息 oracle 69,005 项检查；量子译码测试 1,104,943 项检查、1,130 组穷举配置、2,260 个逻辑残差。在线 BP/搜索/逻辑检查的分配、释放、GE 计数均为 0。

实际运行的 CTest：`gf2, systematic, decoder, tep, gcd, lcgcd, lcgcd_oracle, channel, simulation, simulation_pair, local_constraints, trellis, viterbi, slva, quantum, qbp, quantum_decoder, quantum_multi_alpha, qldpc_generator, quantum_surface, quantum_plot, quantum_sim_cli`。**quantum_osd 全程排除**；T00 同时排除当时依赖 OSD 的 quantum_sim_cli，修改为当前三类配置后才运行。未执行 OSD 算法或仿真。

Surface 两个 CSS rank 均为 `d(d−1)`，总 rank=n−1；校验重为边界 3、内部 4。给出的 d 重 X/Z 逻辑算符反对易；逻辑 X/Z coset 分别保持 d 条不交 grid 列/行的奇校验，证明重量至少 d。结合 CSS k=1，覆盖非平凡逻辑类别；d=3 再独立穷举二进制 kernel/coset。n=13/41 等码的零误差、边界与中心 X/Y/Z 恢复也通过。

资源反例：d=9、p=.12、seed=2026、frame=3，原池 65536 时，α=1.125/1/.875 在 **793/595/636** 个候选处资源停止。[反例日志](../../results/quantum/phase2_2026-12-03/evidence/surface_d9_resource_repro.log)。仿真池改为 262144、128 MiB 后，同帧完成 8192 个候选，峰值 105334。154 阶段、1024 候选的保守路径峰值界为 `2+1023×153=156521`；因此没有降低搜索预算或引入近似剪枝。

评分控制：[256 帧结果](../../results/quantum/phase2_2026-12-03/evidence/score_control.csv)，五比特码、p=.12、seed=2026、δ=2、预算 1024、DISABLED，同一 BP posterior。每模式实际评分 16384 次，即每帧自然穷尽 64 次；均为 35/256 逻辑失败，赢家无差异。这批样本不能得出评分优劣结论；评分可改变赢家由上述 YZ 确定性反例证明。

A2/A3：各 8 帧、p=.12、seed=2026。NMS/单 α/Multi 的逻辑失败数分别为 A2 **8/8/8**、A3 **5/3/2**；后处理 syndrome 错配、无候选及资源停止均为 0。仅验收通用入口、rank、恢复及统计，A2 的高失败率未隐去，也不作为性能结论。[结果目录](../../results/quantum/phase2_2026-12-03/regression/)

复现检查命令：

```bash
cmake -S . -B build/phase2 -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DBPLCGCD_SEARCH_TRACE=OFF
cmake --build build/phase2 -j 4
ctest --test-dir build/phase2 -E '^quantum_osd$' --output-on-failure
```

绘图测试需要 matplotlib 可用于 CMake 选中的 Python；本次使用 `build/phase2/venv/bin/python`。ASan/UBSan 使用独立 `build/phase2-sanitize`、`-fsanitize=address,undefined -fno-omit-frame-pointer -O1`，启用 leak 检查，运行 qbp、quantum_decoder、quantum_multi_alpha、quantum_surface、quantum_sim_cli。

## 3. 原文曲线复现结果

码距 d=5/7/9，独立均匀 depolarizing，seed=2026，共 **80,309 个物理帧**。每点三算法共享帧，failure_target=100；达到共同目标或帧数上限退出。帧数上限：p=.001/.01 为 10000，.03 为 3000，.06/.1 为 1500，.16 为 2000，.24/10⁻⁰·⁵ 为 1000。9 个高错误率组合达到了每算法至少 100 个逻辑错误，其余达到帧数上限。

完整配置、逐点命令、退出原因：[manifest.jsonl](../../results/quantum/phase2_2026-12-03/curves/manifest.jsonl)、[运行脚本](../../results/quantum/phase2_2026-12-03/evidence/run_curve_points.py)。原始分点 CSV 和短日志保留在 `results/quantum/phase2_2026-12-03/curves/d*/p*/`；[汇总与置信区间](../../results/quantum/phase2_2026-12-03/curves/summary_with_ci.csv)。

**d=9 的实际失败数**（分母为共同物理帧数）：

| p | 帧数 | NMS | 单 α | Multi-α |
|---:|---:|---:|---:|---:|
| .001 | 10000 | 1 | 0 | 0 |
| .01 | 10000 | 227 | 0 | 0 |
| .03 | 3000 | 561 | 0 | 0 |
| .06 | 1500 | 825 | 9 | 3 |
| .1 | 1500 | 1379 | 89 | 49 |
| .16 | 398 | 397 | 165 | 100 |
| .24 | 146 | 146 | 100 | 100 |
| .316227766 | 139 | 139 | 108 | 100 |

正式曲线合计 **41,498 次 LC 分支、42,493,952 次完整候选评分**，全部是每分支 1024 次预算退出；资源停止、无合法候选、后处理 syndrome 错配均为 **0**，最大路径峰值 **110791**。普通 stdout 总计 0 字节。初始小池 smoke 的截断数据未混入正式曲线。

[Fig. 3 对应图](../../results/quantum/phase2_2026-12-03/fig3/ler.png)、[Fig. 4 对应图](../../results/quantum/phase2_2026-12-03/fig4/ler.png) 已目视和程序验收：两轴均 log，直接使用原始正值；零失败点为上界标记，原始 CSV 没有改写。

对照结论：

- 两种 LC-GCD 在中低 p 明显改善 NMS，d=9 的 Multi 在 .06/.1/.16 优于单 α 的点估计。p=.1 时单 α 为 **.0593**、Multi 为 **.0327**；Multi 的 95% 二项区间为 **[.0243,.0430]**。原 Fig. 3 可读值约为 .04/.02，不能声称数值重合或差异已解释。
- Multi 的 d=5/7/9 点估计在 p=.06 为 **.0107/.00533/.002**，p=.1 为 **.0573/.0347/.0327**；p=.24 反转为 **.423/.508/.685**。与原 Fig. 4 的低 p 码距改善、高 p 反转方向一致；d=7/9 的区间明显重叠，尚不能定位论文约 18% 阈值。
- 保留非单调结果：d=5、p=.03，单 α 与 Multi 分别失败 **1/6** 帧；p=.06 为 **15/16**。不预设 Multi 必然改善，不剔除这些帧。
- N=10000 的零失败仅给出 **LER<2.9953×10⁻⁴** 的单侧 95% 上界；N=3000 时为 **9.9808×10⁻⁴**。这些样本无法检验原图 10⁻⁵～10⁻⁷ 区域。
- 非零失败误差条为按实际 N 计算的 95% Clopper–Pearson 二项区间；failure_target 触发的自适应停止不附带固定 N 区间的可选停止覆盖保证。原论文未给出逐点样本量/停止规则，未设置虚假的逐点一致阈值。

## 4. 完成清单与未解决问题

- [x] T00–T06 均已执行对应验收，证据集中于本报告。
- [x] 联合 X/Z、partial SWT、系统化、完整候选与重编码通过独立小码 oracle。
- [x] syndrome/逻辑判定正确；在线 GE=0。
- [x] 两评分可切换、候选顺序一致、早停与最优性语义区分。
- [x] 完整 α 范围、两阶段成功/失败分支、Top-8、赢家保存通过测试。
- [x] 1024 实际候选预算可审计，正式实验无隐藏资源失败。
- [ ] Fig. 3/4 统计复现充分通过：低 p 样本不足，部分数值差异仍待解释。
- [x] LER 双对数及零失败上界验收通过，无线性 LER 绘图模式。
- [x] SWT/Trivial/DAI 回归通过；OSD 源码/接口未修改，专用测试及算法未运行。
- [x] 原文参数、项目约定、兼容扩展和未确定处已区分。
- [x] 未开展阶段三、硬件或 OSD/GCD 对比，未 commit/push。

剩余事项只有证据边界和既知限制：低 LER 需要更大固定样本；联合/分离搜索组织、固定基具体选择、λ 的二进制映射和同分规则等未完全由原文确定，不能把它们当作已证实的曲线偏差原因。当前计算仍是浮点：原经典 oracle 的大动态范围诊断保留 **16 个高精度 ML 差异**（164 组小数诊断中的 104 个评分舍入差异），没有把这部分称为任意实数精确 ML 通过。[诊断记录](../../results/quantum/phase2_2026-12-03/evidence/lcgcd_numeric_diagnostics.log)

OSD 的已知问题延期，未尝试定位或修复。可交接的是当前 main 三算法配置、两评分单 α API、完整 Multi-α API、Surface 构造和上述验收数据。阶段三未启动。
