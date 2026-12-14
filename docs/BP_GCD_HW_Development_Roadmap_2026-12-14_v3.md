# 面向 Surface Code 的低延迟 BP-GCD 译码器与硬件架构

2026-12-14 · v3 的 HW-P1-R 补充修订。保留原路径便于引用。HW-P1 至 HW-P4 均以非旋转平面 Surface Code d5、d7、d9 为正式研究对象。d3 与五比特码用于冒烟、穷举和回归。通用矩阵和译码接口继续维护。

[HW-P1-R 设计与研究结论](hw_p1_surface/README.md) · [正式验收报告](../results/bp_gcd_hw_phase1/surface-baseline-v1/acceptance_report.md)。HW-P1-R 完成后等待独立验收，后续阶段均为规划。

## 1. 研究目标与约束

目标是在有限硬件资源、有限最坏译码延迟下，实现较低逻辑错误率（LER）的 Surface Code 译码器。技术主线为 **single-α 有界提前终止 BP + 固定基 GCD + 硬件友好候选生成 + 可选多固定基**。

- BP 使用现有量子 NMS，`fixed_iterations=false`；每轮检查 syndrome，成功立即返回，达到 `Tmax` 仍失败才执行后处理。BP 收敛不等于逻辑纠错成功。
- 新算法不复现 multi-α；同一配置/同一物理帧只进行一次逻辑 BP 调用，比较算法共享同一 BP posterior。不同 Tmax 可以分组运行。
- 新 GCD 不使用局部约束（δ=0），不使用 trellis、Viterbi、SLVA，不执行逐帧 GE。单 α BP-LCGCD 和动态 LCOSD 用作软件对照。保留其他历史算法及回归测试，正式实验不运行 multi-α。
- HW-P1 的精确候选生成器允许软件 heap 和动态分配；它是 golden/reference，不是最终硬件架构。HW-P2 才替换动态搜索。
- 有限候选预算 Lmax（包含零翻转候选）；候选早停是核心研究变量：PRIOR_WEIGHT+DISABLED、POSTERIOR_SWT+DISABLED、POSTERIOR_SWT+TRIVIAL、POSTERIOR_SWT+DAI（独立启发式实验）。预算耗尽仍返回已搜索的最佳合法候选。BP 提前终止与候选提前终止独立控制。除真实空间穷尽或严格证明外，不宣称全局最优；即使全局评分最优也不是简并 coset ML。
- 第一轮沿用浮点和 depolarizing code-capacity noise；后续单独验证定点与更真实的噪声模型。

## 2. 数学约定与数据通路

设 n 为物理量子比特数，k_q 为逻辑量子比特数，Hsyn=[Hz|Hx]，N=2n，r=rank(Hsyn)，K_b=N-r。固定基指 r 个线性无关的校验矩阵列（不是一个比特）。M 表示预存固定基的数量；M=1 只使用一套系统矩阵，K_b 不变。

离线获得 `T Hsyn Π = [I_r | P]`（冗余行按已有系统化接口处理）；在线以 BP posterior 转换得到的二进制参考 z 为中心，计算 residual `s XOR Hsyn*z`，经行变换得到 s'。枚举自由区翻转 `f_P` 后，`f_I = s' XOR P*f_P`；逆映射后与 z 异或得到完整错误，按 `(EX|EZ)` 还原 Pauli 标签。候选必须满足原 syndrome。

本路线使用的非旋转平面码满足 n=d²+(d−1)²、r=n−1、K_b=n+1。各码距独立系统化并验证秩和列映射。

| 码距 | n | N | r | K_b |
|---|---:|---:|---:|---:|
| 5 | 41 | 82 | 40 | 42 |
| 7 | 85 | 170 | 84 | 86 |
| 9 | 145 | 290 | 144 | 146 |

候选排序与最终评分分开：使用现有 partial SWT 导出的非负二进制翻转可靠度进行候选排序，PRIOR_WEIGHT（均匀独立 depolarizing 且 p<0.75 时最小完整 Pauli 非 I 重量，Y 计一次）与 POSTERIOR_SWT（完整四元 Pauli 后验相对软权重之和）均为主实验。二者共用相同的 partial SWT 候选排序。后验评分只是 BP 近似边缘后验构造的评分，不是严格联合后验或简并 coset ML。近似排名权重不能直接作为完整 Pauli 评分的严格下界。

数据通路：syndrome → bounded QNMS → syndrome check → 成功直接返回；失败 → posterior/参考向量/可靠度 → 固定基（HW-P3 可选择）→ 候选生成 → XOR 重编码 → 完整 Pauli 评分 → 最优合法候选 → 逻辑错误统计。

## 3. HW-P1：单固定基 BP-Exact-GCD 软件基线

### 3.1 要实现什么

- 建立独立的量子 Exact-GCD 后处理，接受已有 QbpResult，共用现有 GF(2)、固定系统化、partial SWT、完整 Pauli 评分和逻辑判定工具；复用或适配 `tep.c`，使候选生成可在 HW-P2 替换。文件组织、接口及实现细节由 Codex 根据仓库分析决定。
- M=1（仅一套固定系统矩阵，非一个自由位）、δ=0；按真实部分软权重非递减枚举，无重复、确定性同分规则；零翻转候选计入正的 Lmax。完整评分同分保留先到者。记录预算、穷尽、早停与资源异常；正常停止返回已搜索的最佳合法候选。
- 单 α QNMS，`fixed_iterations=false`：每轮检查 syndrome，匹配即返回，达到 Tmax 仍失败才调用一次后处理，使用最后一次 posterior；相同 BP 配置共享物理帧和 posterior。候选早停与 BP 提前终止独立。
- 新 GCD 路径禁止在线 GE、SLVA、trellis、Viterbi、局部约束、multi-α；不得用旧 LC-GCD δ=0 的 SLVA 路径冒充新实现。Exact-GCD 允许软件 heap 与动态内存，本阶段不是 RTL 实现。

### 3.2 必须回答的实验问题：评分与候选早停

| 实验 ID | score_mode | stop_policy | 目的 |
|---|---|---|---|
| PW-OFF | PRIOR_WEIGHT | QUANTUM_STOP_DISABLED | 物理 Pauli 重量基准 |
| SWT-OFF | POSTERIOR_SWT | QUANTUM_STOP_DISABLED | 分离评分方式影响 |
| SWT-TRIVIAL | POSTERIOR_SWT | QUANTUM_STOP_TRIVIAL | 严格早停收益 |
| SWT-DAI | POSTERIOR_SWT | QUANTUM_STOP_DAI | 近似早停的收益与风险 |

四组共用 BP posterior、固定基、部分代价顺序、同分规则、Lmax 和物理样本。PW-OFF 与 SWT-OFF 比评分；SWT-OFF 与 SWT-TRIVIAL 比严格早停；SWT-TRIVIAL 与 SWT-DAI 比近似早停；最后比较 LER、实际搜索数和实现成本。未经证明的 PRIOR_WEIGHT+软权重早停组合显式拒绝。

**早停正确性约束**：X/Z 边缘代价之和不是天然的完整 Pauli SWT 下界。使用 `quantum_bounds.c` 中的共享下界与 DAI 阈值，脱离 trellis，按 GCD 自由列集合 F 计算。作为参考，令 B_i(a) 为 Pauli a 在自由列 X/Z 分量上相对参考 z 的边缘翻转权重和，C_i=max(0,max_a(B_i(a)-w_i(a)))。下一未评估候选部分代价为 next 时，`LB=max(0,next-sum(C_i))` 在精确算术下是保守下界；实际实现须处理排序与浮点误差。允许使用其他经过证明和测试的安全下界。

已有合法 incumbent 且 LB>=best 才可严格停止（同分保留先到者）。在相同预算、顺序、同分规则、无资源/数值异常时，SWT-TRIVIAL 必须与 SWT-OFF 逐帧输出一致，搜索次数不得更多。DAI 可参考现有量子实现（2025 low-complexity BP-OSD 式 24–26）及自由区补集的唯一 qubit 投影；先判严格条件，再判近似条件。DAI-only 不得宣称证明最优。若无法证明严格界安全，继续搜索并记录，不得用随意 epsilon 冒充证明。明确终止原因及计数口径；全局评分最优也不等于简并 coset ML。

### 3.3 仿真设计：先正确性，再小规模，再较大规模

以下参数是建议起点，不要求机械跑完所有笛卡尔组合。Codex 可根据实际 BP 失败率、LER、运行成本和信息增益调整点位、样本量与扫描顺序，说明理由并记录实际配置；不得省略四组核心消融或隐瞒不利结果。

| 层次 | 建议配置 | 必须获得的证据 |
|---|---|---|
| 独立 oracle | 五比特码及必要的小矩阵 | 全部/有限候选覆盖、重编码、评分、严格早停及异常处理 |
| Smoke | surface_d3/d5；p=0.03/0.08/0.12；每点 1000–3000 帧；Tmax=8、α=.625；Lmax=1/16/64/128 | 四组可运行，含确定性 BP 失败样本，统计口径正确 |
| 较大规模 | d5、d7、d9，p=0.03/0.05/0.07/0.10，每点固定 20,000 帧；Tmax=8；Lmax=16/64/128/256 | 四组在代表性点上的 LER、实际搜索量和预算权衡；至少有 QNMS 及适当旧算法对照 |
| BP 迭代扫描 | 三种码距在 p=0.05/0.10 扫描 Tmax=2/4/8/16/32，四档预算分别配对，另补 p=0.03/0.07 的 32 轮 | BP 后验质量、后处理触发率与 LER/搜索次数的变化 |
| 专项预算复核 | seed=2028，Tmax=8，p=0.05/0.10，d5 比较 64 与 128，d9 比较 128 与 256，每点 30,000 帧 | 根据主实验确定的取舍，独立报告同帧新增及挽回的失败和搜索成本 |

全程浮点、独立均匀 depolarizing code-capacity noise，默认 seed=2026、α=.625；所有新 BP 配置均为有界提前终止。正确性与 smoke 通过后直接开展较大规模实验，无需再次询问。优先控制变量和统计可信度，不追求无意义的大量组合。另用 seed=2027 在三种码距的四个 p 点复核 Tmax=8、Lmax=128，每点固定 50,000 帧。若算力不足，优先保留四组核心对照及三个码距的共同点，明确未完成范围、原因和 PARTIAL 状态。

现有 `BP_OSD` 实际为动态 MREIS LCOSD，`QOSD_10` 为 qOSD-10（1024 个候选）；按审计后的实际实现命名。对照优先单 α LC-GCD、LCOSD 等同预算方案；不同预算或评分必须标明，不要求新增 OSD-0。严格配对使用共同样本和分母或明确共同前缀。零失败报告统计上界，不称真实 LER 为零。

### 3.4 需要保留的数据及解释

| 指标 | 定义与用途 |
|---|---|
| LER、实际帧数/失败数、置信区间 | 整体纠错性能 |
| BP 迭代、失败率、后处理触发率 | 有界 BP 的收益与代价 |
| 实际完整候选数 | 包含零翻转；全帧均值（BP 成功帧为零）及 BP 失败条件均值/P50/P95/P99/max；没有后处理时条件统计为 NA |
| best_candidate_index / best_update_count | 实际列表最终评分赢家首次出现的 1-based 序号；严格改善 incumbent 的次数（不含初始化） |
| first_logical_success_index / correct_coset_hit_rate | 第一个逻辑正确候选的序号（未命中单列）；后处理列表至少含一个逻辑正确候选的比例 |
| list_hit_but_output_wrong | 列表包含逻辑正确候选但最终输出逻辑错误的帧数 |
| 终止原因与配对差异 | 严格早停、DAI-only、预算、穷尽、资源异常；SWT-OFF/TRIVIAL 输出不一致数、不同配置逻辑成败配对四格表 |
| 算法成本 | heap 峰值、push/pop/peek、内部生成次数与完整评分次数分别计量；评分、早停额外运算、CPU 计时、在线 GE/SLVA 等调用证据 |

Oracle LER 在每种实际访问前缀上按 (BP 直接返回但逻辑错误帧数 + 列表未命中帧数)/全帧数计算。它保留 BP 直接返回路径。单列已命中却选错的帧数。物理错误率 p 作为横轴时使用对数刻度，LER 纵轴同样使用对数刻度。零错误样本保留 0/N 和统计上界，不能用任意正数替换。输出高分辨率 PNG 和矢量 PDF，并保留绘图脚本。

术语：partial TEP 是自由区翻转模式；valid candidate 是重编码后 syndrome 匹配的完整候选；best candidate 是已搜索列表中评分最小者；logically correct candidate 满足真实误差与恢复算符的乘积属于稳定子群（忽略相位）。不再使用含义模糊的“有效候选”。真实误差仅用于离线诊断，不进入实际译码决策。早停未搜索的候选只能通过 OFF 参考组做诊断，不计入 ON 的实际搜索数或译码计时。逻辑诊断开销与译码开销分离。

至少形成 LER vs p、实际平均及尾部搜索数 vs p、LER vs 预算/实际搜索数、候选位置与正确 coset 命中分布、Tmax 影响及终止原因对照。可合并图表，保存原始统计及配对证据。LER—搜索次数比较须注明码型、p 和样本条件；CPU 时间不是 RTL 延迟。

### 3.5 完成门槛与交付

- 开发前审计 HEAD、工作区、现有算法、构建与测试基线；开发后全量 CTest（包括 OSD/LCOSD）及新增测试，支持时运行 ASan/UBSan。保留真实失败证据，不删除测试或回退用户修改。
- 独立 oracle 验证完整与有限前缀、非递减顺序、无重复、零/同权重、Y/XZ 耦合、非零 syndrome、冗余行、逆映射、两种完整评分、逻辑判定和 workspace 复用；验证非法配置和资源异常。小码覆盖可达 syndrome 与多种 posterior；构造原始部分代价不能充当严格下界、DAI-only 可能错过更优候选的反例。严格界不超过真实剩余最小 SWT，同预算 OFF/TRIVIAL 输出一致，DAI-only 不标记证明最优。
- 验证 BP 成功无后处理，失败只调用一次；新 GCD 在线 GE/SLVA/trellis/Viterbi 调用为零。所有正常重编码候选 syndrome 一致，零模式先评分；明确区分实际完整候选数和生成器内部操作。
- 完成 smoke、较大规模四组对照、代表性 Tmax 扫描，提供足以回答评分、早停与有限搜索预算取舍的数据。不能只凭小仿真或单点就声称结论普适，也不以优于 BP-OSD 作为正确性验收门槛。
- 交付代码、测试、复现脚本、原始 CSV、汇总和配对统计、图表、证据日志、`acceptance_report.md`；按第 7 节保存并验证 Git 可跟踪。报告 PASS/PARTIAL/FAIL、实际完成范围及已知问题，等待用户与 ChatGPT 验收，不自动进入 HW-P2。

### 3.6 最终必须给出 HW-P1 推荐方案

Codex 在报告中基于实际数据推荐一套单固定基 BP-Exact-GCD 软件基线，作为 HW-P2 的输入；如果不同码或工作区间明显不一致，可给主方案与有条件的备选方案。至少说明：

- 推荐的 Tmax、α（若未扫描则注明固定值，不称最优）、Lmax、score_mode、stop_policy 及适用码型/物理错误率；BP 必须保持有界提前终止。
- 与 PW-OFF、SWT-OFF、SWT-TRIVIAL、SWT-DAI 中其他方案相比的 LER、样本/置信区间、实际平均及尾部搜索数、候选命中和评分/早停额外开销；解释为什么选择它。
- 区分列表覆盖不足、评分选错、近似早停和 BP 后验问题；提出 HW-P2 优先研究的问题，但不实施 HW-P2。
- 若样本不足或没有明显优势，明确推荐只是暂定，列出最值得补充的实验；保留 Exact-GCD 无早停对照作为 golden，不以推荐方案替代它。

推荐面向硬件取舍，但不是已完成综合的硬件结论。可以自主决定实现和实验细节，不得擅自改变研究主线或验收口径。

## 4. HW-P2：硬件友好候选生成（单固定基）

在 d5、d7、d9 上冻结 HW-P1-R 的物理帧、QNMS、各码的单固定基和最终评分。主对照采用 Tmax=8、α=0.625、Lmax=128 的 Exact SWT-OFF，PW-OFF 为独立评分对照。另在 16/64/256 预算下逐档对齐。先测生成器引起的覆盖和赢家变化，再单独评估早停。按码距报告 Oracle LER、BP 触发率、尾部负载和相同误差目标下的实际候选数。

- Chase-like：取自由区 q 个最不可靠位置（q=4/8/12/16），枚举重量 ≤h（h=1/2/3），含零模式。固定顺序和预算；例如 q=8,h=2 有 37 个候选，若截断必须说明顺序。
- ORB-GCD：将自由区可靠度排序后的名次作为整数近似权重，按 logistic weight 枚举；明确 rank/tie/预算，检查相关 ORB-GCD 文献，不宣称首创。候选索引可用离线 LUT 或规则化整数分拆生成；避免全量枚举指数级空间后再排序。
- 统一接口输出候选 mask/索引和可选排序度量，复用重编码与最终评分；比较精确、Chase 和 ORB 的相同预算 LER、best index、Top-q 排序代价、ROM/生成逻辑规模、并行候选输出可行性。
- 保留 HW-P1 两种评分的对照。对于 ORB/Chase 顺序，不能直接使用真实部分代价的 next 作为所有未搜索候选下界；无证明时关闭严格早停，或单独设计可验证下界/标注启发式。对近似 DAI 的效果重新实验。
- 固定资源上限；初步引入 4/6/8 bit 定点可靠度的受控实验，明确定点饱和与 tie；BP 定点化和候选量化分开消融。记录是否存在真实代价逆序、去重及截断损失；不要求近似候选与 exact 前缀一致。

阶段门槛：至少一个无动态 heap、无 SLVA、可固定调度的候选生成方案，并有相同样本/同预算对照及可量化性能损失。若性能不足，保留 exact 作为参考，先定位固定基和搜索排序问题，再决定是否进入 HW-P3。

## 5. HW-P3：多固定基与有限预算选择

在 d5、d7、d9 上分别离线构造 M=1/2/4/8/16 套合法系统矩阵和各自行变换、列映射；保存生成方法、seed、矩阵哈希、秩和存储规模。可研究结构化/稀疏/互补基和按码结构生成的基；M 不是 K_b。

在线优先只选择一套基：比较自由区可靠度和、最小可靠度、低可靠度计数、基于 residual syndrome 的评分等。Oracle（所有基搜索后选最优）仅作离线上界参考，不计为实际单基硬件方案；如实际选择多基，必须在固定总候选预算下分配，并计入基选择、映射和矩阵存储成本。

按码距和边界/内部校验分组，比较同 BP、同候选生成器、同总预算时 M 对 LER 的改善，统计基使用频率、选基代价、P/T 的密度及 ROM/连线成本。必要时根据失败样本优化离线基，但训练/调参样本与正式评估种子分离。参考预存系统矩阵的已有工作，避免将多基思想本身表述为首创。

阶段门槛：证明多基对有限预算的增益是否值得额外存储与选择逻辑；如果没有增益，保留 M=1 继续 HW-P4。

## 6. HW-P4：定点、周期模型与 RTL/综合

- 固定 QNMS Tmax、α、量化格式、候选预算、基数量及评分/早停策略；计入完整 Pauli 评分和早停逻辑面积/周期/位宽，定点下重新验证严格下界。保留每轮提前终止。评估 BP 后验可靠度变化、定点 LER、候选排序 tie 和 Pauli 评分位宽。记录溢出/饱和规则并建立 bit-accurate golden。
- 构建周期精确模型，包含 syndrome check、BP、基选择、可靠度 Top-q/排序、候选生成、XOR 重编码、完整评分及归约，计入存储端口/带宽和流水填充。不能只用 ceil(Lmax/并行度) 作为总延迟。
- 实现 RTL（优先候选生成器、固定矩阵 XOR 数据通路和评分，再集成 BP）。仿真对齐 golden，包括 BP 提前成功、后处理全预算、异常状态与 backpressure。评估 FPGA/ASIC 面积、频率、最坏/平均延迟、吞吐与功耗；没有综合或物理实现时不虚报。
- 性能对照按同码、同噪声、同 LER 或同预算/资源报告；OSD-0 与高阶 OSD 硬件延迟不能混用。后处理条件延迟与整体尾部/积压分别报告。目标时钟如 500 MHz 仅为初始假设，按实际平台调整。
- 在 d5、d7、d9 上分别报告最坏周期、P95/P99、存储、吞吐及积压。关注 d9 增长的自由位数、重编码扇出和 BP 触发率。多轮测量和电路级噪声需单独验证，code-capacity 结果不能直接作为实时容错证据。

## 7. 仓库、结果与协作约定

新阶段根目录使用 `results/bp_gcd_hw_phase1/`、`results/bp_gcd_hw_phase2/` 等；每轮使用新 run-id 子目录，不覆盖历史结果。Phase 1 建议结构：

```text
results/bp_gcd_hw_phase1/
  README.md
  <run-id>/
    manifest.jsonl             # commit/工作区状态、矩阵哈希、命令、seed、配置、停止规则
    validation/smoke/<code>/<point>/result.csv
    confirmation/points/<code>/<point>/result.csv
    budget_check/points/<code>/<point>/result.csv
    larger/<code>/<point>/result.csv
    iteration_sweep/<code>/<point>/result.csv
    # 各点另存 observations.npz，可逐字节还原仿真逐帧 CSV
    summary.csv                # 每实验实际分母、LER、置信区间、关键条件统计
    paired_comparison.csv      # 同帧评分/早停配对差异、逻辑成败四格表
    search_histograms.csv      # 实际搜索数、best index、首次逻辑命中、未命中计数
    figures/                   # 高分辨率 PNG 和矢量 PDF
    evidence/                  # baseline / CTest / sanitizer 短日志、退出状态、断言证据
    acceptance_report.md      # PASS/PARTIAL/FAIL、已知问题、复现命令、下一步建议
```

当前 `.gitignore` 使用 `/results/*` 并明确放行 `/results/bp_gcd_hw_phase1/`。后续阶段按需放行。HW-P1-R 只在新基线验证后移除已提交的旧 HW-P1 混合目录，不改写历史，不触及其他研究结果。新目录内不提交构建产物、超大逐帧 trace、临时缓存等；将必要数据汇总成小体积 CSV/日志。用 `git check-ignore -v` 与 `git status --short --untracked-files=all` 验证规则；需要时用 `git add -n` 检查，不擅自暂存、commit 或 push。

矩阵继续遵循已有 assets 规则；保存生成命令与 SHA256 以便复现，不为上传结果而放开全部生成矩阵。大实验记录真实停止规则；共享帧前缀的实验若独立停止，配对分析只用实际共同样本或另行统计共同前缀，不能将不同分母当配对数据。零失败时报告单侧 95% 上界（固定 N 时约 3/N）；若按失败数提前停，说明区间/停止设计的局限。

Codex 负责实现、运行测试、仿真和保存证据；本对话负责审计代码、数据、实验口径与验收，不因 Codex 的 PASS 自述而自动进入下一阶段。每阶段仅授权当期任务，失败应定位并保留记录，不能自动跨阶段。研究结论、候选参数和创新性均以实际数据和后续查新为准。

## 8. HW-P1-R 独立验收

正式目录为 `results/bp_gcd_hw_phase1/surface-baseline-v1/`。核对来源提交、三种码距参数网格、共同样本、四组同分规则和旧算法预算。验证原始观测能重新生成汇总与图表。把主实验、独立复核和正确性验证分开统计。给出逐码距建议与限制后停止，独立验收不自动授权 HW-P2。
