# HW-P3 复现与数据字典

[BP-OSD 补充实验复现](osd_curves/README.md) 单独生成第 11、12 图及同帧对照表。下文的主实验校验脚本覆盖前 10 图，补充实验用 `tools/hw_p3/osd_curves/report.py` 核对和重画。两部分均纳入本目录的 SHA256 清单。

从仓库根目录执行，使用带本轮源码的工作树。基点 `0a4be0c0056b29c537bbbf52d144d8c930eef31d` 是 P2G 归档来源，单独检出该点不含本轮实现。依赖见 [environment.log](evidence/environment.log)。需要 CMake、C/C++17 编译器、Python 3.12、NumPy 和 Matplotlib。仓库现有虚拟环境已具备这些包。

## 构建与快速验收

```bash
set -eu
git submodule update --init --recursive
P=$PWD/.venv/bin/python
T=tools/hw_p3
R=results/bp_gcd_hw_phase3/general-v1
B=build/p3-repro
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release -DQUANTIZATION_MODE=OFF -DPython3_EXECUTABLE="$P"
cmake --build "$B" -j8
ctest --test-dir "$B" --output-on-failure -j3
"$P" "$T/matrices.py" "$B"
"$P" "$T/verify.py" --build "$B" --history
sha256sum --check --quiet "$R/evidence/source.sha256"
sha256sum --check --quiet "$R/evidence/checksums.sha256"
```

`verify.py` 不依赖 local。它核对分片范围、种子、尺寸、每帧统计约束、前缀表成本、门控前后一致性、矩阵证书、13 组基线对齐、汇总 CSV 字节、图像尺寸和 PDF 格式。`--history` 另用旧程序重跑 P2G 三组各三个首分片，含传统 LC，会慢一些。归档中的 `verify.log` 为初次校验和历史重放，`compact.log` 为增加 Pareto 表后的完整复算。

单独复查 Gross 不利帧 268，或重画图集到新的路径。

```bash
"$B/multi_sim_192" "$B/gross/hx.txt" "$B/gross/hz.txt" .1 268 1 6501 "$T/plans/holdout.txt" 0
"$P" "$T/plot.py" --root "$R" --out "$B/figures-$(date +%s)"
```

## 全部原始记录重放

```bash
for s in pilot select iterate refine choose paper ablate reference main holdout cost
do
    "$P" "$T/run.py" "$s" --build "$B" --root "$R" --replay -j 10
done
```

逐分片从第一个采样开始重算，按未压缩 STDOUT 的 SHA256 匹配原 JSONL，不依赖原始压缩分片。`reference` 的 LCOSD 在线消元和 SLVA 仅用于对照。不同标准库、浮点优化或编译器可能导致极少同分次序变化，建议先用记录环境排查。若要另建一份数据而非核对原哈希，使用空目录。

```bash
NEW=$(mktemp -d "$B/archive.XXXXXX")
"$P" "$T/matrices.py" "$B" "$NEW/codes.json"
for s in pilot select iterate refine choose paper ablate reference main holdout cost
do
    "$P" "$T/run.py" "$s" --build "$B" --root "$NEW" -j 10
done
"$P" "$T/pack.py" --root "$NEW"
"$P" "$T/pack.py" --root "$NEW" --verify
"$P" "$T/summary.py" --root "$NEW"
"$P" "$T/resources.py" --build "$B" --out "$NEW"
"$P" "$T/plot.py" --root "$NEW"
"$P" "$T/verify.py" --root "$NEW" --build "$B"
```

历史依赖是 `results/bp_gcd_hw_phase2/surface-p2-v1/A/` 的 U11、U13，及 `results/bp_gcd_hw_phase2_generalized/general-v1/main/` 的 U5/7/9、R5/7/9、Gross。保留这些路径。其他四码 p=.10 的前 5,000 帧为新 reference。P2 对齐检查 QNMS 错误与触发帧编号，P2G 对齐全部 BP 字段和 CorePW 的七项逐帧观测，reference 对齐相同前缀。只有 [benchmark.csv](benchmark.csv) 使用按码限制的历史共同样本数，不能混用整点分母。

## 兼容性与消毒检查

```bash
cmake -S . -B build/p3q -DQUANTIZATION_MODE=ON -DCMAKE_BUILD_TYPE=Release -DPython3_EXECUTABLE="$P"
cmake --build build/p3q -j6
ctest --test-dir build/p3q --output-on-failure -j3
FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer -fno-pie -O1"
cmake -S . -B build/p3san -DPython3_EXECUTABLE="$P" -DCMAKE_BUILD_TYPE=Debug \
    -DCMAKE_C_FLAGS="$FLAGS" -DCMAKE_CXX_FLAGS="$FLAGS" -DCMAKE_EXE_LINKER_FLAGS=-no-pie
cmake --build build/p3san --target multi_gcd_test_192 multi_gcd_test_320 multi_gcd_test_448 -j4
UBSAN_OPTIONS=halt_on_error=1 ctest --test-dir build/p3san -R '^multi_gcd$' -V
```

量化构建只作兼容回归，正式数据为浮点。

## 数据字典

- `<stage>.jsonl` 记录码型、p 的百分数整数、帧数、起点、种子、是否使用旧对照、分片文件名、原始字节哈希。使用小数形式 p 的是汇总表。`tools/hw_p3/plans/` 是原始计划，`reference.txt` 有意为空，仅跑内置 CorePW 和旧算法。`configs.csv` 给出额外方法的 15 个数值配置列。`design` 对应[算法文档](../../../docs/hw_p3_generalized/algorithm.md)中 0–6。`rule` 按 0–5 为风险、总和、最小值、覆盖、固定、共享特解偏置。`mode` 按 0–2 为 ORB 重排、三位表、直接输出。A 是每轴活跃次数，Q=L/(2A)。组数、触碰行、参考配对、反馈、门控及头方程优先也按该文定义。
- `<stage>/<code>_p<百分数>.npz` 是无 pickle 的紧凑原始数据。`bp[N,3]` 按帧为 QNMS 错、触发、迭代数。未收敛也算 QNMS 错。`methods` 给出方法行名，`observations[方法,触发序号,7]` 为逻辑错、实际完整评分数、获胜位置、首次逻辑正确位置、重复数、获胜 PW、正确类最小 PW。位置从 1 起，首次为 0 表示未命中，255 表示不可观测。LCGCD 和 LCOSD 不提供列表轨迹。按 `flatnonzero(bp[:,1])` 映回零基物理帧。`work` 保留各计数之和，`tails` 保存 XOR、比较和基字读数的条件 P50/95/99/max。分位数采用 NumPy higher。
- 仅本地保留原始数值 CSV.gz。每行无表头，依次为 frame、method ID、上述七项、[pack.py](../../../tools/hw_p3/pack.py) 中 COUNTERS 顺序的 20 个计数、两轴选基位图。原始缺失为 −1。ID 0 的第 3–5 列为 BP 三项。ID 1 为 CorePW，其后为计划文件顺序。−1、−2、−3、−4 分别为 Exact-SWT、ExactPW、LCGCD、LCOSD。对 CorePW，aux1/2 为旧实现的比较和基础读。对 LC 为访问状态与路径池峰值，probes 是内部部分模式数。Exact 为 heap pushes。paper 组新增方法的 aux1/2 为两轴最大覆盖之和及全部选中基覆盖之和。汇总中空白为未测或不适用。
- [summary.csv](summary.csv) 中 `trigger` 是 BP 未收敛数，`bp_wrong` 只计 BP 直接误判。`errors=bp_wrong+misses+hit_wrong`。`oracle=(bp_wrong+misses)/N`，`hit_rate` 分母为触发数，`heavier` 计正确类最轻代表仍比获胜错误代表更重的帧。`unique` 计物理字去重，`utilization` 分母为标称 L。`scores_all` 按全部帧、`scores_mean` 和分位数按触发，`mean_first` 只在命中时统计。`work.csv` 的 probes、base_reads 等为条件均值，后缀 all 为非触发计零的全帧均值。`dropped` 是局部未保留数，不是非法解。
- LER 为原始错误数除以全部帧数，区间为 Wilson 双侧 95%。零错误原样记零，双对数图以空心倒三角标单侧 95% 上界 1−0.05^(1/N)，不把该点接入实测线。`paired.csv` 定义 A−B，repaired 是 A 成功 B 失败，introduced 相反。记两者之差 introduced−repaired 为 v，和为 m，差估计 v/N，近似标准误 √[(m−v²/N)/(N(N−1))]。另给两侧条件二项 McNemar 值，极小值可能浮点下溢。小 m 尤其 m=0 时正态区间会退化，不据此证明等效。没有多重检验校正。`interaction.csv` 为逐帧差中差。筛选和复核不合并，不按所有 BP 调用加总算 LER。
- [banks.csv](banks.csv)、[hardware.csv](hardware.csv)、[pareto.csv](pareto.csv) 口径见[硬件文档](../../../docs/hw_p3_generalized/hardware.md)。[cases.csv](cases.csv) 提供可逐帧核验的修复和退化样本。
