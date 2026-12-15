# HW-P2G 复现、配置与数据字典

在仓库根目录执行。开发基线为 1ede303b51311c73bea11d949238bacc02d872cc，含 P1-R、P2 和 LDPC 子模块。本轮文件见 [source.sha256](evidence/source.sha256)，基线环境与依赖见 [before.log](evidence/before.log)。Linux x86-64，GCC/G++ 13.3、CMake 3.28、Python 3.12.3。不要使用 fast-math 或 Python -O。不同编译器、字体、库版本可能改变同分和输出字节。

## 只读核验与构建

```bash
set -e
git submodule update --init --recursive
python3 -m venv build/p2g-env
source build/p2g-env/bin/activate
python3 -m pip install numpy==2.5.5 matplotlib==3.11.2 pillow==13.0.0
R=results/bp_gcd_hw_phase2_generalized/general-v1
T=tools/hw_p2g
B=build/p2g-reproduction
sha256sum --check --quiet "$R/evidence/source.sha256"
sha256sum --check --quiet "$R/evidence/checksums.sha256"
python3 "$T/verify.py" "$R"
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release -DQUANTIZATION_MODE=OFF -DPython3_EXECUTABLE="$(command -v python3)"
cmake --build "$B" -j8
ctest --test-dir "$B" --output-on-failure -j4
ctest --test-dir "$B" -R '^css_gcd$' -V
python3 "$T/plot.py" "$R" --out "$B/figures"
diff -qr "$B/figures" "$R/figures"
python3 "$T/replay.py" "$R" "$B/css_sim" --jobs 10
```

verify 只读压缩数据，不需要 local。最后一条按清单生成临时矩阵，逐片重新运行，核对解压前的原始 CSV 文本 SHA256 和程序退出摘要。可加 `--stages pilot` 先检查少量分片。main 的非旋转旧 LC 行由 P1-R 复用，未包含在这些分片中，可按下节重新打包核对。相同程序参数不会重跑原提交中的其他算法。

## 全部重新采样和生成统计

```bash
NEW=build/p2g-records-$(date +%Y%m%d-%H%M%S)
mkdir "$NEW"
python3 "$T/codes.py" "$B" --certificate "$NEW/codes.json"
for stage in pilot screen tune ablation main holdout history gate
do
    shard=1000
    if [ "$stage" = pilot ]; then shard=500; fi
    python3 "$T/run.py" "$NEW" "$B" "$stage" --jobs 10 --shard "$shard"
    python3 "$T/summarize.py" "$NEW" "$stage" --pack
    diff -u "$R/$stage/summary.csv" "$NEW/$stage/summary.csv"
    diff -u "$R/$stage/paired.csv" "$NEW/$stage/paired.csv"
done
python3 "$T/resources.py" "$NEW"
python3 "$T/plot.py" "$NEW"
python3 "$T/verify.py" "$NEW" --create
python3 "$T/summarize.py" "$NEW" pilot screen tune ablation main holdout history gate --pack --check
```

脚本使用新目录，避免覆盖既有记录。可用 `"$B/css_sim" "$B"/gross/{hx,hz}.txt .10 0 1000 5104 ablation 0 0` 单独运行 Gross 消融的第一个分片。位置参数依次是 HX、HZ、p、起始帧号、帧数、seed、组名、启用非旋转 P2 对照、启用旧 LC 对照。帧从 0 编号。每个分片前 3 个触发帧用原 P1 解码器核对全部 128 个候选、逻辑判据和得分。额外核对不计入译码预算。

兼容构建另建目录追加 `-DQUANTIZATION_MODE=ON`。检测构建示例使用独立目录。

```bash
A=build/p2g-sanitize-reproduction
flags='-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-pie'
cmake -S . -B "$A" -DCMAKE_BUILD_TYPE=Debug -DCMAKE_C_FLAGS="$flags" -DCMAKE_CXX_FLAGS="$flags" -DCMAKE_EXE_LINKER_FLAGS=-no-pie -DPython3_EXECUTABLE="$(command -v python3)"
cmake --build "$A" --target css_gcd_test css_sim -j4
export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1
ctest --test-dir "$A" -V -R '^css_gcd$'
for stage in main gate history ablation
do
    "$A/css_sim" "$B"/gross/{hx,hz}.txt .10 0 20 666 "$stage" 0 1 >/dev/null
done
"$A/css_sim" "$B"/u9/{hx,hz}.txt .10 0 20 666 main 1 0 >/dev/null
"$A/css_sim" "$B"/r5/{hx,hz}.txt .10 0 20 666 holdout 0 0 >/dev/null
```

## 固定采样计划

所有组均采用理想 syndrome、独立均匀退极化、Tmax=8、α=.625、fixed_iterations=false。p 为概率。只有 main 使用多个 p，其他组均为 .10。表中并发数仅为执行资源，复现可改。

| 组 | seed | 码和每点帧数 | 用途 | 并发 |
|---|---:|---|---|---:|
| [pilot](pilot/summary.csv) | 5101 | U9/R9/Gross 各 1500 | 小样本筛选和旧算法 | 10 |
| [screen](screen/summary.csv) | 5102 | 同三种，各 4000 | 局部投影、容量、选基 | 12 |
| [tune](tune/summary.csv) | 5103 | 同三种，各 4000 | 掩码、条件搜索、评分 | 12 |
| [ablation](ablation/summary.csv) | 5104 | 同三种，各 10000 | 同预算控制变量 | 12 |
| [main](main/summary.csv) | 2026 | 七码 × .05/.07/.10，U 各 20000，其他各 12000 | 正式比较和预算 | 12 |
| [holdout](holdout/summary.csv) | 5105 | 七码各 12000 | 独立复核，重跑旧算法 | 12 |
| [history](history/summary.csv) | 5106 | U9/R9/Gross 各 4000 | 附加探索 | 9 |
| [gate](gate/summary.csv) | 5105 | 七码各 12000 | 同帧门控证明检查 | 12 |

矩阵按 code 名生成，u/r 对应非旋转/旋转。各组 JSONL 每行记录程序 SHA256、code、百分数形式的 p、分片文件名、first、count、seed、是否运行旧算法及文本哈希。探索期间各版程序的二进制摘要会不同。最终构建逐片重放结果见 [replay.log](evidence/replay.log)。同组和跨组都不能合并为单一 LER 分母。

## 归档和统计定义

- **发布的原始观测** 为每个工作点一个 NPZ，无 pickle。bp_wrong、trigger、iterations 按全帧顺序。methods 与 limits 给出各臂，wrong、used、best、first、dup、weight、minpw 的行是方法，列是按原帧号升序的触发帧。可用 np.flatnonzero(trigger) 恢复帧号。分别表示逻辑失败、完整评分数、赢家在实际评分序列的位置、首次正确类位置、重复完整字数、赢家物理重量、已评分正确类最小重量。序号从 1 起，首次未命中为 0，值 −1 或 NA 表示不适用或没有观测。gate 的 last_batch 有 3 行，依次为 1、4、8 块方案的最后活跃批次。
- **不上传的中间量** 在 local 下。原始 CSV.gz 包含逐帧内部计数与选择掩码。Git 中仅保留各臂内部计数总和、必要的帧级观测和分片哈希。可用 --pack --check 从本地 CSV 重新打包核对。CSV 的 QNMS 行 first 借作 trigger，it 为实际迭代。Gate 行 it 为最后活跃批次。maskX/Z 是实际选择编号集合，条件模式为两段并集。其他未测的占位 0 不作统计。主实验 U 的触发帧旧 LC 数据来自 [P1-R](../../bp_gcd_hw_phase1/surface-baseline-v1/larger/)，对齐 BP 结果、迭代、Exact 成败、赢家、首命中。另对照 [P2 的 B 组](../../bp_gcd_hw_phase2/surface-p2-v1/B/) 核实 four6 帧记录。
- **内部计数** 取触发帧平均。probes 表示分路内部掩码数，JointORB 为联合掩码数，Exact 为堆生成计数，传统 LC 为 SLVA 部分模式计数。violations 记录局部补偿非零，dropped 记录筛掉的模式，二者可能重叠。flips、xors 计展开时自由位翻转和主元列非零扇出之和。reads 是构造基字时激活的列数，compares 是软件插入比较。states 和 pool 是旧 LC 有限前缀访问及路径池峰值。P2 仅比较最终结果和列表位置。未测的内部计数保留 NA。
- **分母** errors=direct_wrong+misses+hit_wrong，Oracle 错误为前两项，均除以全帧数。hit_rate、重复数和各工作量均值以 BP 失败数为分母。all_mean 按全帧，P50/P95/P99 按触发帧第 ceil(qn) 个次序统计量。early 计完整评分数低于预算的帧，Gate 组包括跳过槽位，不代表已在最后一批前返回。旧 LC 没有完整轨迹，不能构造列表 Oracle。QNMS 将未匹配全计错。
- **统计** LER 给 Wilson 双侧 95% 区间，零错误用 1−0.05^(1/N) 单侧上界，图中零点留空。paired.csv 保留关键配对。saved 为 A 错 B 对，added 为 A 对 B 错。Δ=(added−saved)/N 为 B−A 的概率差，差异事件至少 30 时给近似 95% 半宽 1.96√(((added+saved)/N−Δ²)/(N−1))。未做多重比较修正。完整帧标记可以构造其他配对。图表均无置信带。

## 配置对照

以 [design 函数](../../../src/apps/css_sim.cpp) 为精确定义。默认 L=128，未加后缀的新方法为 POSTERIOR_SWT，PW、Mix、Tie 为同列表不同完整评分。CorePW、Stop2、Stop6 和 Gate 各档按 PW 选择。P2 使用原四候选投票。LCGCD、LCOSD 为原 δ=8 的 PW 实现。

- JointORB 使用原联合基。Split 与 Chase 用第 0 基分路。Fixed、Base、Spread 和 PickAll 取前 A 套，Pick 按风险选，Pick4 对应 Lean，Pick8 使用 8 套。D0/4/8/12 是 M=16、A=8、U=256 的局部投影消融，D12 对应 Core。Diag 只更换配对。Hard 对非零补偿降优先。OneLC 与 FixedLC 固定预存和激活相同基数。Short8/16 各基只取 128 个模式。
- screen 的 Soft 档为 A=4、U=128，Touch 只在掩码可影响的主元中选，Wide12 对应 Core，Bias 对参考选择加重量，Broad 使用全部 16 基。tune 的 Cube 枚举 8 位，Small 激活 4 基，Heavy 激活 16 基，Y、Y8 两段各激活 4、8 基，Y8 对应 Cond。history 的 Hist1 至 Hist4 使用前一轮占比 1/4 至 1。L16 至 L256 沿用 Core 的内部探测总量。算法细节见[推导](../../../docs/hw_p2_generalized/algorithm.md)。
