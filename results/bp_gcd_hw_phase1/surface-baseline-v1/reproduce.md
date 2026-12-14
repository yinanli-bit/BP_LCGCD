# HW-P1-R 复现和数据口径

以下命令在仓库根目录运行。使用 Python 3.12（不用 -O），NumPy 2.5.5，Matplotlib 3.11.2。编译环境为 Linux x86-64、CMake 3.28.3、GCC/G++ 13.3、LDPC 子模块 d3429964cd4ffe1abfc041c6ec8b8425cb174f40。沿用默认 IEEE 近邻舍入，未启用 fast-math。项目源文件及可执行程序校验和见 [manifest.jsonl](manifest.jsonl)，脚本摘要见 [evidence/tools.sha256](evidence/tools.sha256)。

## 无需重新仿真的验证

```bash
R=results/bp_gcd_hw_phase1/surface-baseline-v1
python3 tools/verify_hw_p1.py "$R"
python3 tools/summarize_hw_p1.py "$R"
python3 tools/summarize_hw_p1.py "$R" --export-raw "build/frames-$(date +%Y%m%d-%H%M%S)"
python3 tools/confirm_hw_p1.py "$R"
sha256sum --check --quiet "$R/evidence/tools.sha256"
sha256sum --check --quiet "$R/evidence/checksums.sha256"
python3 tools/plot_hw_p1.py "$R" --out "build/figures-$(date +%Y%m%d-%H%M%S)"
```

verify 校验正式网格、矩阵维度、计数恒等式、各分位数和配对边际。summarize 只读每点 observations.npz，在临时目录重新汇总并对所有 CSV 做字节级比较。可选的 --export-raw 另将逐帧 CSV 写入指定新目录，逐个核对清单中的 trace_sha256。可通过 --group main、validation、confirmation 或 budget_check 单独导出一组。

confirm 仅用于本次迁移，需要保有原提交的 Git 对象。它通过 git show 读取 244120999f4144c8f947760bd99c8e80480cb5aa 下 results/bp_gcd_hw_phase1/20261214-exact01/，不依赖旧目录仍位于工作树。核对复用点原始命令、日志、联合事件、已有统计列、直方图、配对表及后验诊断。原确认组 phase 从运行 ID 规范为 points。新增 oracle 列由同帧数据重算。

## 从头构建与仿真

已有子模块和 Python 环境时可跳过初始化及安装。选择新 ID，避免与任何历史或本轮结果重名。脚本拒绝覆盖原数据。资源有限时可降低 --jobs。

```bash
git submodule update --init --recursive
python3 -m venv build/surface-env
source build/surface-env/bin/activate
python3 -m pip install numpy==2.5.5 matplotlib==3.11.2
id="surface-replay-$(date +%Y%m%d-%H%M%S)"
R="results/bp_gcd_hw_phase1/$id"
B="build/$id"
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release -DQUANTIZATION_MODE=OFF -DPython3_EXECUTABLE="$(command -v python3)"
cmake --build "$B" -j8
ctest --test-dir "$B" -j4 --output-on-failure
python3 tools/run_hw_p1.py "$id" --build "$B" --jobs 10
python3 tests/hw_p1_surface_stats_test.py "$B/quantum_exact_sim" "$B/matrices/surface_d5"
python3 tools/summarize_hw_p1.py "$R" --raw "$B/$id"
python3 tools/summarize_hw_p1.py "$R"
python3 tools/verify_hw_p1.py "$R"
python3 tools/plot_hw_p1.py "$R"
```

本次使用 B=build/hwp1r 和 id=surface-baseline-v1。首次驱动加 `--reuse-cache build/hwp1` 读取已存在的原始逐帧 CSV，验证旧提交和程序哈希，并复制到新构建目录进行汇总。第三种子预算核验是在看过前两种码距部分主结果后确定，另用同一驱动的 run_group、4 个工作进程并行执行。现在完整命令默认包含它。没有缓存时使用上面的全新仿真命令。按点回放可直接使用对应清单的 command 数组，每点标准输出为原始帧 CSV，标准错误为 check.log。示例运行 d9 的主对照之一。

```bash
"$B/quantum_exact_sim" "$B/matrices/surface_d9/hx.txt" "$B/matrices/surface_d9/hz.txt" 0.07 20000 8 2026 1 16 64 128 256 > "$(mktemp)"
```

命令中的矩阵由 tools/generate_qldpc.py 的 build_code、verify、save_stabilizers 生成，放在构建树，不修改已有 assets。仿真采用相同程序、同一 seed 和帧索引 0 到 N−1，无按失败数截断。CPU 计时、完整原始 CSV 的摘要、运行路径和构建元数据可随环境变化。同一浮点环境下应复现逻辑统计。新运行会生成数据和图，验收报告、复用审计和研究结论记录本轮具体观测。

## 目录与字段

| 目录 | 用途 | 采样 |
|---|---|---|
| 根目录 larger、iteration_sweep | 三码距主实验与迭代扫描 | seed 2026，每点 20,000 帧 |
| confirmation/points | L=128、Tmax=8 的独立复核 | seed 2027，每点 50,000 帧 |
| budget_check/points | 专项复核 d5 的 64→128、d9 的 128→256 | seed 2028，每点 30,000 帧 |
| validation/smoke | d3、d5 功能和计数口径 | seed 2026，每点 2,000 帧，单独存放 |

四个目录各有 manifest.jsonl、summary.csv、paired_comparison.csv、search_histograms.csv、common_failures.csv、posterior_tail.csv。每个点包含下列数据。

- **observations.npz** 保留仿真程序输出的整套逐帧观测，按列无损压缩，使用 NumPy 加载，无 pickle 和候选向量。时间精确可逆时改存整数微秒，读取由 summarize_hw_p1.restore 恢复。原始文本位于忽略的构建树。**check.log** 记录实际矩阵参数、首个失败帧、调用和逐候选核验数。
- **result.csv** 与本组 summary.csv 的对应行一致。**outcomes.csv** 按预算和四组联合事件向量统计 BP 失败帧频数，1 表示事件成立。可核对算法各自新增及挽回的失败。
- **frames、errors、LER** 分别是实际分母、逻辑失败数、失败率。QNMS 未匹配一律为失败，匹配后检查真实错误与恢复之积是否属于稳定子群。bp_failed 只计未匹配，direct_wrong 只计收敛后逻辑错。lo95/hi95 为双侧 Wilson 区间，零失败时保留 0/N 和单侧精确 95% 上界 1−0.05^(1/N)。表中比例按 0–1 存储。图中 LER 轴用对数，零点不以正数代替。
- **evaluations** 只计通过原 syndrome 校验并完整评分的候选，包含零翻转。all_mean 按全帧平均，BP 直接返回贡献零。conditional_mean、p50/p95/p99/maximum 的分母为实际后处理帧，经验分位数为排序后第 ceil(qN) 项。无后处理时用 NA。直方图 eval、best、updates、first 分别为实际搜索数、最终赢家首次出现位置、严格更新数和首个逻辑正确位置。序号从 1 开始，初始化不计更新，未命中为 miss。first_hit_mean 仅统计已命中帧。
- **hit_rate** 为命中帧数除以 BP 失败数。oracle_errors = direct_wrong + misses，oracle_LER = oracle_errors / frames。Oracle 只能在各自实际访问列表中选对，保留 BP 直接错误。实际 errors = oracle_errors + list_hit_but_output_wrong。未采集旧算法列表的这些量以 NA 表示。真实标签仅由信道和计时外的仿真评价使用。最长 OFF 轨迹已验证共同前缀，截到各组真实访问长度后才统计命中。
- **budget、exhausted、strict、dai、resource** 是互斥终止原因。dai 只指近似条件单独触发，不证明最优。exhausted 优先，预算最后一次不算早停。changed_vs_swt_off 计完整恢复向量改变，worse_vs_swt_off 计完整 SWT 变差，lost_hits_vs_off 计相比 OFF 丢失的命中。近似早停的新增错误按配对表计算，不能与未命中及选错再相加。
- **push、pop、peek、expanded** 分别为内部入堆（含根）、出堆、只读查看和产生子模式的父节点数。heap_peak 是单次搜索的最大堆节点数。strict_tests、dai_tests 和 dai_qubits 是严格比较、近似比较和唯一 qubit 投影累计数。fallback 是无法使用严格条件的帧数。CPU 时间由 clock() 采集，含新组轨迹写内存，排除采样、逻辑诊断、跨组核验及磁盘输出。定序和并行负载影响时间，不将其换算成硬件周期。
- **配对** 在同一码距、同 p、同种子和同帧号上比较。A_ok_B_fail 为 B 新增失败，A_fail_B_ok 为 B 挽回。差值为 B 减 A 的失败率。差异帧数至少 30 时给出近似 95% 配对区间，半宽为 1.96 × sqrt(((新增+挽回)/N − 差值²)/(N−1))。稀少差异保留原始四格表。扫描结果未做多重检验校正。
- **后验诊断** 按本码距和 p 在最大 Tmax 仍失败的共同帧重算，避免较短迭代混入较容易样本。每 qubit 真实 Pauli 的负对数概率为对应 SWT 加 log(sum(exp(−SWT)))，单位 nat。hard_error 为硬判 Pauli 与物理标签不同的比例。二者都不直接衡量逻辑纠错。
