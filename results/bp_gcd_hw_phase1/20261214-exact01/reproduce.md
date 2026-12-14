# HW-P1 复现与数据字典

在仓库根目录执行。原始运行使用已有工作树，包含尚未提交的量化代码。只检出 a58fc0547477c356a49545df95abec08871659da 无法复现。请使用与本报告一起交付的源文件及 LDPC 子模块 d3429964cd4ffe1abfc041c6ec8b8425cb174f40。工具版本和原始修改清单见 [baseline-state.log](evidence/baseline-state.log)。主实验 [manifest.jsonl](manifest.jsonl) 含实际命令、工作区状态、源码与矩阵 SHA256。初次构建后只在 CMake 增加 CLI 测试注册，最终源码摘要和仿真二进制一致性见 [source.log](evidence/source.log)。

## 复现步骤

使用 Python 3.12、NumPy 2.5.5、Matplotlib 3.11.2、CMake 3.28.3、GCC/G++ 13.3，Linux x86-64。不要启用 fast-math、FTZ/DAZ 或 Python 的 -O。复用已有环境时可略过环境安装。已初始化子模块时可略过子模块命令。

```bash
git submodule update --init --recursive
python3 -m venv build/hwp1-venv
source build/hwp1-venv/bin/activate
python3 -m pip install numpy==2.5.5 matplotlib==3.11.2
id="replay-$(date +%Y%m%d-%H%M%S)"
R="results/bp_gcd_hw_phase1/$id"
B="build/$id"
mkdir -p "$R/evidence"
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release -DQUANTIZATION_MODE=OFF -DPython3_EXECUTABLE="$(command -v python3)"
cmake --build "$B" -j8
ctest --test-dir "$B" -j4 --output-on-failure
ctest --test-dir "$B" -V -R '^quantum_(decoder|exact|exact_sim_cli)$'
tools/test_hw_p1.sh "$R/evidence" sanitize-o1
tools/test_hw_p1.sh "$R/evidence" quantized
python3 tools/run_hw_p1.py "$id" --build "$B" --jobs 10
python3 tools/posterior_hw_p1.py "$R" "$B/$id"
python3 tools/confirm_hw_p1.py "$R" "$B"
python3 tools/verify_hw_p1.py "$R"
python3 tools/verify_hw_p1.py "$R/confirmation"
python3 tools/plot_hw_p1.py "$R"
```

主脚本先跑 smoke 并按帧校验，写入 smoke.ok 后再跑较大规模和迭代扫描。也可分开执行 `--phase smoke` 和 `--phase large`，后者检查前者的可执行文件摘要。复核脚本用同一文件和矩阵，独立种子 2027。脚本新建文件，不复用旧 run-id。预留约 1 GiB 临时数据空间及构建空间，减少 --jobs 只影响并行度。时间、并行完成次序和路径会变化，逻辑统计在相同浮点环境下应一致。汇总、绘图及复核可按上面列出的命令执行，文字验收报告按本次观测编写。

本轮仓库中运行命令的实际参数为 `B=build/hwp1`，`id=20261214-exact01`。首次 smoke 结束时汇总入口尚未就绪，[驱动错误](evidence/smoke.log) 已保留。未改动当次 6 个 CSV，完成入口后执行了以下命令。

```bash
python3 tools/check_hw_p1.py "$R" "$B/$id"
python3 tools/run_hw_p1.py "$id" --build "$B" --phase large
```

[独立复核命令](confirmation/manifest.jsonl) 中每个点的 path 相对 confirmation/。主数据临时 CSV 在 `$B/$id/<path>/frames.csv`，复核临时 CSV 在 `$B/confirmation/<path>/frames.csv`。工作区保有这些文件，不上传。生成矩阵使用 tools/generate_qldpc.py 的 build_code、verify 和 save_stabilizers，输出到构建树的 matrices/。与清单中的 --code 命令等价，避免写入用户 assets。按点重放可使用清单中的 command 数组，例如以下命令输出逐帧 CSV 至临时目录，标准错误输出检查计数。

```bash
"$B/quantum_exact_sim" "$B/matrices/surface_d7/hx.txt" "$B/matrices/surface_d7/hz.txt" 0.1 20000 8 2026 1 16 64 128 256 > "$(mktemp)"
```

尾部参数依次为 p、帧数、Tmax、seed、旧算法对照开关、候选预算列表。驱动要求 0 < p < 0.75，预算互异且为正。实验用码的完整空间大于最大预算。耗尽行为在独立 oracle 验证。可单独复查仓库中已归档的数据，无须编译或临时逐帧 CSV。

```bash
R=results/bp_gcd_hw_phase1/20261214-exact01
python3 tools/verify_hw_p1.py "$R"
python3 tools/verify_hw_p1.py "$R/confirmation"
sha256sum --check "$R/evidence/checksums.sha256"
```

## 原始统计与口径

- 每点 check.log 给出首个失败帧（从 0 起）、实际秩、BP/后处理调用计数、逐候选 syndrome 核验数、严格对照及前缀检查。result.csv 为独立配置的完整原始计数和统计，summary.csv 按点合并。outcomes.csv 为 BP 失败帧按预算和四臂联合事件向量分组的原始频数。1 表示对应事件成立。DAI 的 strict、only 分开，两者都没有则为预算终止。事件向量不包含 BP 直接返回帧。
- QNMS 的 L 为 0。未匹配 syndrome 一律为逻辑失败。匹配时再检验真实错误与恢复之积是否属于稳定子群。bp_failed 只计 syndrome 未匹配，direct_wrong 计已匹配但逻辑错误，trigger_rate 计本组实际后处理帧占比。全帧 LER = errors / frames。post_errors 仅计后处理帧中的错误。
- 所有候选搜索数均指完成合法性检查及完整评分的候选个数，含第一个零翻转。evaluations 是全体求和，all_mean 分母为所有帧，BP 直接返回贡献零。conditional_mean 和 p50/p95/p99/maximum 的分母为实际后处理帧，分位数用经验分布逆函数即第 ceil(qN) 项，无样本为 NA。
- search_histograms.csv 的 eval、best、updates、first 分别为实际搜索数、最终赢家首次出现序号、严格改善次数（不含首次）、首个逻辑正确候选序号。序号从 1 开始，未命中为 miss。hit_rate 即 correct_coset_hit_rate，分母为 BP 失败帧。first_hit_mean 只平均已命中的序号。list_hit_but_output_wrong 只计实际前缀命中但选错者。lost_hits_vs_off 统计完整同预算 SWT-OFF 命中而本组未命中帧数。changed_vs_swt_off 比较整个恢复向量，worse_vs_swt_off 比较完整 SWT。未采集的旧算法列表诊断为 NA。
- push 是内部成功生成并入堆的模式数（含根），pop 是出堆次数，expanded 是生成至少一个子节点的父节点数，peek 是只读查看下一代价的次数，heap_peak 是单帧堆中节点数的最大值。完整评分次数另记 evaluations。strict_tests、dai_tests 分开，dai_qubits 是阈值计算的唯一投影 qubit 数累计，fallback 是严格条件不可用而禁用早停的帧数。budget、exhausted、strict、dai、resource 为互斥终止原因，dai 仅含近似终止。资源或数值异常时实验进程非零退出并记录错误，禁止当作正常列表纳入统计。
- 每个方案都实际运行搜索。用 clock() 记录 BP 和独立后处理 CPU 秒数，包含每组写内存候选轨迹，不含采样、磁盘输出、逻辑判断和跨方案比较。全帧 total_us_per_frame 含一次共享 BP。固定顺序、缓存和并行负载会影响计时，旧算法未录候选轨迹。仅用于软件成本参考。
- 配对表中 A_ok_B_fail 为 B 新增失败，A_fail_B_ok 为 B 挽回，差值为 B 减 A 的失败率。只配对同一码、p、seed、物理帧号。不同 Tmax 的同配置也配对。分母 n 为所有帧，BP 直接返回结果也纳入。差异帧数至少 30 时给出配对差值的近似 95% 区间，半宽为 1.96 × sqrt(((新增+挽回)/n − 差值²)/(n−1))。稀少差异保留原始四格表。各点 LER 用 Wilson 双侧 95% 区间，零失败用单侧精确上界 1−0.05^(1/n)。未作多重检验校正，区间用于探索。
- logloss_failed 是 BP 未收敛帧每 qubit 的物理 Pauli 对数损失均值，单位 nat。使用真实标签的相对 SWT 加 log(sum(exp(−SWT)))，按帧先对 qubit 平均。hard_error_failed 是 BP 硬判 Pauli 与真实标签不同的比例。二者衡量物理边缘估计，均不等价于逻辑纠错。common_failures.csv 与 posterior_tail.csv 按相同帧号限制到最大 Tmax 仍失败的集合。复核各码只固定一个 Tmax。
