# HW-P2 数据与复现

在含有 P1-R 原始观测和 LDPC 子模块的仓库根目录执行。基线提交为 `766e78b1571071b3e5cd86e0001a7d51880d2c11`。本轮未提交，新增代码以 [源码摘要](evidence/source.sha256) 标识。Linux x86-64，GCC/G++ 13.3，CMake 3.28，Python 3.12.3，NumPy 2.5.5，Matplotlib 3.11.2。原环境见 [预检](evidence/preflight.log)。不用 Python -O 或浮点 fast-math。

## 构建与只读核验

```bash
git submodule update --init --recursive
python3 -m venv build/hwp2-env
source build/hwp2-env/bin/activate
python3 -m pip install numpy==2.5.5 matplotlib==3.11.2 pillow==13.0.0
B=build/hwp2-check
R=results/bp_gcd_hw_phase2/surface-p2-v1
cmake -S . -B "$B" -DQUANTIZATION_MODE=OFF -DCMAKE_BUILD_TYPE=Release -DPython3_EXECUTABLE="$(command -v python3)"
cmake --build "$B" -j6
ctest --test-dir "$B" --output-on-failure -j4
ctest --test-dir "$B" -R '^surface_gcd$' -V
sha256sum --check --quiet "$R/evidence/source.sha256"
sha256sum --check --quiet "$R/evidence/checksums.sha256"
python3 tools/hw_p2/verify.py "$R"
python3 tools/hw_p2/summarize.py "$R" pilot screen A tune B validation C --check
python3 tools/hw_p2/plot.py "$R" --out "$B/figures"
python3 tools/hw_p2/replay.py "$R" "$B/surface_sim" --jobs 10
```

最后一条按实际分片重跑全部 BP 和新算法，逐行比较解压后的帧记录。可加 `--legacy` 同时重跑本轮重新仿真的 LC-GCD 和 LCOSD，耗时更长。本轮全量重放未加该选项。旧算法原始输出及哈希由归档校验与统计复算核验。绘图命令要求新输出目录。更换编译器、数学库、字体或绘图版本可能影响同分、浮点值或图形文件的字节一致性。

## 独立运行所有组

```bash
set -e
NEW=results/bp_gcd_hw_phase2/replay-$(date +%Y%m%d-%H%M%S)
for phase in pilot screen A tune B validation C
do
    python3 tools/hw_p2/run.py "$NEW" "$phase" --build "$B" --jobs 10
    python3 tools/hw_p2/summarize.py "$NEW" "$phase"
done
python3 tools/hw_p2/resources.py "$NEW"
python3 tools/hw_p2/plot.py "$NEW"
python3 tools/hw_p2/verify.py "$NEW" --create
python3 tools/hw_p2/summarize.py "$NEW" pilot screen A tune B validation C --check
```

生成器调用 tools/generate_qldpc.py 中的 surface_code、verify 和 save_stabilizers，把 HX/HZ 写到构建目录。可单点执行以下命令，位置参数依次为 HX、HZ、p、首帧号、帧数、seed、分组和是否重跑旧算法。每点均从帧号 0 开始，按连续区间切片。独立运行的证据、时间和报告需与本归档区分。

```bash
"$B/surface_sim" "$B"/surface_d9/{hx,hz}.txt 0.10 0 5000 2026 B 0 > "$(mktemp)"
```

本轮 pilot 与 screen 用 shell 并行后 gzip -1n 压缩，按 d 命名，采样配置见 [总索引](archive.csv)。二者的计时在宿主时钟偏移下不可靠。A、tune、B、validation、C 分别使用驱动的 10、10、12、7、7 个并发任务，构建路径和二进制摘要见各组 manifest.jsonl。最初两次探索中仅运行已实现的子集，最终驱动通过同名分组重现当时列和顺序。正式代码整理后在全新目录重建并进行 [逐帧重放](evidence/replay.log)。重建产生的新文件名、压缩容器及 manifest 可能不同。复核应比较解压的内容和统计表。未覆盖旧归档。

## 数据结构

| 分组 | 固定样本 | 作用 |
|---|---|---|
| pilot | seed 3401，d5/9/11/13，.10，1,500 帧 | 参考修复、固定基、评分 |
| screen | seed 3402，五种码距，.10，3,000 帧 | 逻辑类覆盖、绕行块长 |
| A | seed 2026，五种码距 .10，另 d9 .05 | 128 同预算，关闭早停 |
| tune | seed 3403，d5/7/9/13，.10，4,000 帧 | Top-q、重量、位宽、排序 |
| B | seed 2026，五种码距 × .03/.05/.07/.10 | 正式共同点和扩展 |
| validation | seed 4501，五种码距 .10，另 d9 .07 | 独立验证，重跑两个旧算法 |
| C | seed 4502，五种码距 .10，d9 为 20,000 帧，其他为 10,000 帧 | 固定单次搜索，多套预存基 |

A、B、validation 每个点 d5/7/9 为 20,000 帧，d11/13 为 10,000 帧。A、B 重放相同的 seed 2026，不能合并分母。A、B 的 d≤9 逐帧校验 P1-R 的 BP 成败、迭代、匹配、Exact 成败、赢家与首次命中位置，并从 [P1 原始数据](../../bp_gcd_hw_phase1/surface-baseline-v1/larger/) 引入两种旧算法。B 的 d11/13 在 .10 对齐 A 的 QNMS 全列后复用 A 的旧算法。其他正式旧对照直接仿真，L=128、单 α、PW、δ=8。QNMS 不匹配计失败。

各组保留分片原始 CSV.gz、运行日志、summary.csv、histograms.csv、paired.csv。gzip -dc 可直接解压。每帧仅一条 QNMS 记录，residual=1 表示 BP 未匹配。只有未匹配帧才有各臂记录，直接收敛逻辑错误向所有臂继承。原始 −1 或汇总 NA 表示未测或不适用。

- **frame, method, L, it, wrong** 为帧号、策略、上限、实际 BP 迭代和逻辑失败标记。**used, best, first** 为实际已评分数、最终输出首次位置和第一次命中正确类的位置，1 起算，first=0 单列未命中。对逻辑优先评分，best 指其字典序赢家。**keep** 为同 L 原基 Exact-SWT 赢家是否保留，**overlap** 为与该原始列表相同的完整候选数，按实际 used 归一后逐帧平均。基或顺序不同时也逐位比较。
- **flips, xors** 为该帧候选自由翻转重量之和及每次翻转引入的主元列非零数之和，按完整候选数加权汇总。xors 不含基字生成、列选择和评分，初始基字成本另见 hardware.csv。**inversions** 计相邻两项真实部分代价下降，包含锚点插入造成的逆序。原 Exact 用精确和排序，比较键向下舍入。**residual** 是重编码前参考的未满足检查数，**basis** 在 C 中是从 0 开始的基编号，其他组为默认标记。
- **true_pw, win_pw, correct_min_pw, classes, win_flips** 为实际物理重量、赢家重量、已访问正确类最轻重量、列表覆盖的类数和赢家翻转重量。标签相关字段全为离线诊断。**hit_wrong_heavier/tie/lighter** 比较正确类最轻成员与最终赢家的物理重量。
- **frames, errors, LER** 保留全帧分母与错误数。**direct_wrong** 是直接返回的逻辑错误。**misses** 与 **hit_wrong** 只计后处理，三者相加为 errors。Oracle 错误数为 direct_wrong+misses。其分母同为全帧。命中率按后处理帧统计。Wilson 双侧 95% 区间在零错误时改用 [0,1−0.05^(1/N)] 单侧精确上界，对数图中不替换为非零点。
- **all_mean** 按全帧平均，直接返回贡献 0。**conditional_mean、P50/P95/P99、maximum** 只计后处理。分位数为第 ceil(qn) 个次序统计量。histograms.csv 按 used、best、first、win_flips 和 basis 计数。early 表示在上限前返回，四项固定表恒为 0。
- **paired.csv** 包含每个点的全部两两组合。added 为 A 成功 B 失败，saved 为 A 失败 B 成功，delta=(added−saved)/N。差异帧至少 30 时，近似 95% 半宽为 1.96 sqrt(((added+saved)/N−delta²)/(N−1))。未做多重比较调整，低事件数仅作描述。

## 方法缩写

A 中 exact、center、r1…r5、unit4、centerR4、anchor 分别为原基、中心基、原基不同半径加权修复、单位边修复、中心基半径四修复、中心基加三项逻辑翻转并去重补满。后缀 pw、swt、mix、mass、vote 对应物理重量、后验、线性混合、类内权重求和、投票加罚。sector、strip、ensemble 是逻辑优先的直线、单一块长和集成，partial 为未补齐的列表，soft 和 blend 为加罚评分。其公式和同分规则见 [算法说明](../../../docs/hw_p2_surface/methods.md)。

B 中 edge_orb 为原基，orb、shift、chase 均用中心基。four0/4/6/8 为四候选的浮点或不同位宽投票。cover/cover6 将四项扩展到 128，early6 在满足唯一最小类条件时只看 4 个。后缀 _swt 或 _pw 为仅用完整 SWT 或 PW 的对照。tune 中 q8、q12 对应 h=3，h2 对应 q=16，quant 是对 ORB 名次量化，cuts 是对投票量化。C 中 sum/min 表示两种基选择，后续数字为预存 M，_orb、_vote、_four 各用 128、128、4 个候选。详见 [多基与资源模型](../../../docs/hw_p2_surface/P2C.md)。
