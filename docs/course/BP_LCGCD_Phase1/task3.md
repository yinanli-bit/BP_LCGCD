# TASK3：简单 Quantum 多实验仿真与 fixed BP iterations

本报告描述 2026-11-28 的当前实现。全局参数放在运行脚本，decoder 配置放在 main.c 的一个 experiment 数组；main.c 直接完成初始化、point loop、共享 frame loop、统计和 CSV 输出。默认实验研究固定 BP 轮数 1/2/4/8 对 posterior 和最终 LER 的影响。

## 1. 修改范围与参考映射

| 文件 | 修改 |
| --- | --- |
| [qbp.h](../include/bplcgcd/qbp.h)、[qbp.c](../src/decoders/qbp.c) | 增加 `fixed_iterations` 配置；仅改变 syndrome 匹配后的返回条件 |
| [main.c](../src/apps/main.c) | 集中 experiment 数组、每实例独立工作区、共享物理帧、多实例共同停止、11 字段 CSV |
| [run_quantum_sim.sh](../run_quantum_sim.sh) | 仅保留全局参数，最终调用同一个 executable；输出放入 `results/A2_fixed_bp/` |
| [plot_quantum.py](../tools/plot_quantum.py) | 按 experiment 名称选择任意数量曲线，仍只输出三张 PNG |
| [qbp_test.c](../tests/qbp_test.c)、[quantum_decoder_test.c](../tests/quantum_decoder_test.c) | 在已有测试中补充 fixed 更新、最后一轮 posterior 与独立后处理对照 |
| [quantum_sim_cli.py](../tests/quantum_sim_cli.py) | 验证默认四实验、实际轮数、ALWAYS 搜索、共同帧数、点循环、确定性重放及共同停止 |
| [README](../README.md)、本报告、[来源记录](third_party_sources.md) | 更新操作方法、参数和验证结果 |

未新增 simulation executable、配置 parser、registry/factory 或统计框架。用户已有的 `docs/Todolist.md` 修改保留，既有 A2 结果与分析未覆盖。

实际重新打开了 docs 中的三篇 PDF，并读取固定 commit `439fd79012971bc46f8aa4cdf711f5e81f94b6cb` 的 cpicic 源码缓存；另通过 GitHub 工具重新核对了该 commit 的 `main.c` 帧循环。

| 来源 | 当前实现的对应关系 |
| --- | --- |
| 2025 §2.2，Eq. (3)–(10)；§3.2，Eq. (12) | prior、commutation、QNMS C2V、posterior、hard decision、V2C 更新沿用 TASK1；仅修改 Eq. (9) 后的停止策略 |
| 2024 的 SWT、partial SWT，Eq. (5)、(13)–(15) | TASK2 继续从返回的 posterior 构造 SWT，未修改转换公式 |
| 2025 §2.4 的 always post-processing；§3.3.3，Eq. (23)–(26) | 使用已有 `BP_POST_ALWAYS`、Trivial / DAI API；评分与早停公式未修改 |
| 2026 §III 的两阶段组织 | 普通低延迟对照可采用 normal BP + on-failure；本轮 fixed + always 是用户指定的研究设置，并不声称它是论文默认设置 |
| cpicic `main.c` 的 `SnglThrdCodecStatistic`、初始化及 point loop | 保留参数 → code/channel/decoder 初始化 → point → frame → 计数 → 输出的组织；计数采用 `frmNum/errFrmNum/iterNum` 等名称 |

本轮没有改动 `quantum_decoder.c`、`quantum_soft.c`、信道采样、LC-GCD 搜索、Pauli 评分、logical recovery check 或 LC 早停数学。

## 2. fixed BP 的准确语义

`QbpConfig` 末尾新增：

```c
bool fixed_iterations;
```

- `false`：普通模式，当前轮 syndrome 匹配或达到 `max_iterations` 后返回。旧的零初始化、指定字段初始化保持普通模式。
- `true`：固定模式，`max_iterations=T`；中间匹配不返回，真正执行 T 轮全图 check / posterior 更新，轮间继续 V2C 更新，输出第 T 轮 posterior。不是重复运行 T 次独立的一轮 BP，也不是提前收敛后仅补齐计数。
- `iterations_used` 是实际执行轮数；`syndrome_matched` 反映最终第 T 轮 hard decision，不保留“中途曾匹配”的状态。
- 每帧仍从同一个 channel prior 初始化，不把上一帧或其他实验的消息带入当前实验。

正常完成的 fixed 调用必须满足 `iterations_used=T`；数值错误仍按原 API 返回错误，不生成伪造的第 T 轮结果。T 必须为正；可以自行设置 1、2、4、6、8、10 或其他正整数。

BP-LCGCD 原有 wrapper 接收这个配置，取得最后一轮 `QbpResult`，再由现有 `prepare_posterior → SWT → partial SWT → LC-GCD` 路径处理。没有增加 posterior 包装层。

研究 T 时默认使用 `BP_POST_ALWAYS`。它与 `bp_fixed_iterations` 是两个独立配置：前者决定是否进入后处理，后者决定 BP 是否提前返回。固定轮数研究的四个默认实例同时显式开启二者，避免把“不同 T 改变 BP 成功与否，从而跳过 LC”的影响混入比较。

## 3. main.c 的集中实验配置

`QuantumExperiment` 每行包含以下字段，顺序与初始化数组一致：

```text
name, algorithm, bp_iterations, bp_fixed_iterations, nms_scale,
delta, candidate_limit, post_policy, stop_policy
```

当前默认：

```c
static const QuantumExperiment experiments[] = {
    {"lc_T1", BP_LCGCD, 1, true, .625, 2, 128, BP_POST_ALWAYS, QUANTUM_STOP_TRIVIAL},
    {"lc_T2", BP_LCGCD, 2, true, .625, 2, 128, BP_POST_ALWAYS, QUANTUM_STOP_TRIVIAL},
    {"lc_T4", BP_LCGCD, 4, true, .625, 2, 128, BP_POST_ALWAYS, QUANTUM_STOP_TRIVIAL},
    {"lc_T8", BP_LCGCD, 8, true, .625, 2, 128, BP_POST_ALWAYS, QUANTUM_STOP_TRIVIAL},
};
```

四行只改变 T，其他参数一致。delta 默认 2，以便同样支持 five-qubit 小例子；使用 A2 等更大码时可按实验目的一起改为 8。添加 T=6、10 直接复制一行并修改名称及 T；修改后重新编译。

例如，比较不同 delta 时只替换上述数组，不改主循环：

```c
    {"lc_d2", BP_LCGCD, 4, true, .625, 2, 128, BP_POST_ALWAYS, QUANTUM_STOP_TRIVIAL},
    {"lc_d4", BP_LCGCD, 4, true, .625, 4, 128, BP_POST_ALWAYS, QUANTUM_STOP_TRIVIAL},
    {"lc_d6", BP_LCGCD, 4, true, .625, 6, 128, BP_POST_ALWAYS, QUANTUM_STOP_TRIVIAL},
```

这组 delta 需要码的 `rank(Hsyn)≥6`，例如 A2/A3；five-qubit 示例的秩只有 4。

普通 BP、普通 BP-LCGCD 和 DAI 对照可改为：

```c
    {"bp",     QNMS,     12, false, .625, 0,   0, BP_POST_ON_FAILURE, QUANTUM_STOP_TRIVIAL},
    {"lc",     BP_LCGCD, 12, false, .625, 2, 128, BP_POST_ON_FAILURE, QUANTUM_STOP_TRIVIAL},
    {"lc_dai", BP_LCGCD, 12, false, .625, 2, 128, BP_POST_ON_FAILURE, QUANTUM_STOP_DAI},
```

名称须唯一，且不能包含 CSV 分隔符或换行。`algorithm` 只有 `QNMS` 和 `BP_LCGCD` 两种直接分支。QNMS 不使用 LC 参数。`candidate_limit=0` 表示不限候选；`QUANTUM_STOP_DISABLED` 关闭 LC 早停。用指定字段初始化时，未设置的布尔值为 false，post policy 的零值为 on-failure，stop policy 的零值为 Trivial；BP 轮数和 scale 必须显式给出正值。

资源设置仍集中在 main.c 顶部：state limit=4096、SLVA slots=65536、SLVA bytes=64 MiB；singleton message 保持原有政策。它们不进入 CLI。没有新增 layered BP、multi-scale 或其他 decoder。

## 4. 仿真流程与工作区

```text
读取全局位置参数
加载 Hx/Hz，构造 QuantumCode 一次
按 experiments[] 初始化每个实例的工作区及 BP 配置一次
打开 CSV
for each p:
    设置该点共享的 channel prior
    清零各实例统计和共同帧数
    while 未到共同帧上限:
        采样一次 physical Pauli error
        计算一次 measured syndrome
        for each experiment:
            QNMS 或 BP-LCGCD 使用同一个 prior / syndrome
            用原 quantum_recovery_check 检查 logical success
            累加 failures、实际 BP iterations、完整 LC candidates
        共同帧数 +1
        若启用了失败目标，且全部实例均达到目标，则结束该点
    打印一行简短摘要
    每个 experiment 写一行 CSV 并 flush
释放各工作区和 code
```

各实例独立保存 BP 消息和 LC 工作区，共享只读 code、prior 及本帧 syndrome。采样明确位于 experiment 循环外；一个实例先达到失败目标后仍继续处理同样的帧，直到全部实例达到目标或触及共同帧上限。`MAX_FAILURES=0` 时采用固定帧数，适合轮数对照实验。

logical check 仍使用 `E XOR R ∈ rowspan(S)`。存在 LC 实例时复用其中一个工作区的离线 stabilizer form 和 scratch；QNMS-only 配置则一次初始化一个小的已有 TASK2 工作区，仅用于同一 logical-check API。正常截断但没有有效 recovery 的帧仍计为失败，不丢弃样本。

frame loop 不分配动态内存，不重新构造图，不做 GE。所有 BP/LC 初始化在 p/frame 循环外。不同 p 继续按原采样器复用相同 seed/frame index 随机流。

## 5. 人工仿真需要的材料与步骤

准备 C11 compiler、CMake、Python；作图另需 matplotlib。输入为同尺寸且稳定子对易的 Hx/Hz 文本矩阵，首行为行数和列数，随后为用空白分隔的 0/1。可以使用仓库 five-qubit 示例或生成 A2/A3；不需要额外准备 Hsys、生成矩阵或 logical strings。

1. 编辑 main.c 的 `experiments[]`，设置本次算法、轮数或 delta 对照。
2. 构建，并运行测试：

```bash
cmake -S . -B build/quantum -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build/quantum -j 4
ctest --test-dir build/quantum --output-on-failure
```

3. 如需 A2 矩阵，运行：

```bash
python3 tools/generate_qldpc.py --code A2
```

4. 编辑 `run_quantum_sim.sh` 顶部的全局配置，随后执行 `./run_quantum_sim.sh`：

```bash
HX=assets/quantum/A2/hx.txt
HZ=assets/quantum/A2/hz.txt
P_START=0.02
P_STOP=0.12
P_STEP=0.01
MAX_FRAMES=1000
MAX_LOGICAL_FAILURES=100  # 轮数研究可改为 0，固定每点样本数
SEED=2026
OUTPUT=results/A2_fixed_bp/run.csv
```

只改脚本的全局参数不需要重新编译；改 main.c 的实验数组需要重新编译。脚本创建输出目录，最终只 exec `bp_lcgcd`。stdout 仍重定向到 `/dev/null` 隐藏既有搜索教学打印；参数和每点摘要保留在 stderr。

CLI 已缩短为 9 个全局位置值；不再接收旧版的 BP_ITER/NMS_SCALE/DELTA/CANDIDATE_LIMIT 位置值：

```text
bp_lcgcd --quantum HX HZ P_START P_STOP P_STEP MAX_FRAMES MAX_FAILURES SEED OUTPUT.csv
```

5. 修改绘图脚本顶部 `plot_cases`，然后画图：

```bash
python3 -m venv build/plot-venv
build/plot-venv/bin/python -m pip install matplotlib
build/plot-venv/bin/python tools/plot_quantum.py results/A2_fixed_bp/run.csv
```

矩阵、源码中的实验数组、运行脚本与 CSV 一起保留即可重现该组设置。输出路径避免覆盖其他参数组；旧的 `results/A2/run.csv` 与分析属于旧实验，不会被当前默认脚本覆盖。

## 6. CSV 与三张多曲线图

CSV 每个 `(p, experiment)` 一行，共 11 字段：

```text
p,experiment,algorithm,frames,failures,ler,bp_iterations,avg_bp_iterations,lc_searches,avg_lc_searches,bp_mode
```

`algorithm` 为 QNMS / BP-LCGCD，`bp_mode` 为 normal / fixed。**`bp_iterations` 是累计实际执行轮数，不是配置的 T**；`avg_bp_iterations=bp_iterations/frames`，fixed 模式应严格等于 T。`lc_searches` 是累计完整 Pauli 候选评分数，`avg_lc_searches=lc_searches/frames`。平均值分母均为全部帧，不是只进入 LC 的帧。失败仍使用 logical check，不用 syndrome 匹配代替。

绘图选择仅按名称：

```python
plot_cases = []  # 全部 experiment，按 CSV 中首次出现的顺序
# 或直接列名称：
plot_cases = ["lc_T1", "lc_T2", "lc_T4", "lc_T8"]
# 同一算法比较某个参数，用与 main.c 一致的名称：
plot_cases = [f"lc_T{t}" for t in [1, 2, 4, 8]]
# 或
plot_cases = [f"lc_d{delta}" for delta in [2, 4, 6]]
```

上面是几种互选写法，实际保留一种即可。命名无需遵循固定模板；只需选中的名字与 CSV 对应。也可临时使用 `--cases lc_T1 lc_T8`，顺序就是图例顺序。不根据算法猜测必须存在的曲线；名称不存在时明确报错。该选择配置没有复杂参数匹配或 schema 系统。

只输出 CSV 同目录 `plots/` 下的三张 PNG：`ler.png`、`lc_searches.png`、`bp_iterations.png`。每张允许任意数量 experiment 曲线，QNMS 的 LC 曲线为零。fixed 的 BP 图应为水平线；普通 BP 则显示实际平均轮数。可用 `--output-dir` 修改图片目录。本轮没有增加 LER-vs-T、CDF、runtime 或其他图。

旧 CSV 的 `decoder/logical_failures/bp_iterations_total/...` 字段未被回写；当前绘图脚本面向这里的新 CSV 列名。

## 7. 实际验证与 smoke 结果

环境为 WSL Ubuntu、GCC 13.3.0、CMake 3.28.3，作图使用现有 `build/task3-venv`。Release、Debug、ASan/UBSan 的 CTest 均 **19/19 通过**；sanitizer 开启 leak detection，无诊断。

验证包含：

- dense QNMS oracle：T=1/2/4/6/8/10，比较实际迭代数、全部 posterior、hard decision、最终匹配标志及消息；确认普通模式早停的帧在 fixed 模式中继续更新，posterior 确实变化。
- 最后一轮 posterior 链：对同一帧的 T=1/2/4/8，比较 `BP-LCGCD wrapper` 与 `独立 fixed QNMS → 独立 LC-GCD` 的 posterior、SWT、recovery、候选数和评分；另用完整 Pauli 小码 oracle 验证最终评分。已匹配的帧仍进入 ALWAYS 后处理。
- CLI：四实例同时写 CSV，实际总轮数严格为 `frames×T`，均使用共同帧数；相同 seed 可逐字节重放，多点与各单点结果一致，所有实例共同达到失败目标后停止。
- 临时替换数组的构建：QNMS + LC + DAI，以及 QNMS-only normal/fixed，均可不改主循环运行。旧 64 帧参考 QNMS 失败 23 次、LC 失败 10 次、LC 候选 172 次仍重现；DAI 同批失败 10 次、候选 72 次。QNMS-only 的 normal 平均 2.015625 轮，fixed8 严格 8 轮。
- 绘图：验证三张图各有四条具名曲线，BP 水平分别为 1/2/4/8；选取 lc_T8、lc_T2 后三图均仅含这两条曲线，顺序正确。没有新增测试 executable。

实际 A3 smoke 命令：

```bash
python3 tools/generate_qldpc.py --code A3
mkdir -p results/fixed_bp_smoke
./build/quantum/bp_lcgcd --quantum \
  assets/quantum/A3/hx.txt assets/quantum/A3/hz.txt \
  0.04 0.08 0.04 16 0 2026 results/fixed_bp_smoke/run.csv > /dev/null
build/task3-venv/bin/python tools/plot_quantum.py results/fixed_bp_smoke/run.csv
```

同一 p 的四实例使用完全相同的 16 个物理帧；仅固定 BP 轮数不同。其他参数均为 scale=.625、delta=2、candidate limit=128、post=always、stop=Trivial：

| p | experiment | frames | failures | LER | BP 实际总轮数 | BP 平均轮数 | LC 总候选数 | LC 平均候选数 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| .04 | lc_T1 | 16 | 1 | .0625 | 16 | 1 | 778 | 48.625 |
| .04 | lc_T2 | 16 | 2 | .1250 | 32 | 2 | 524 | 32.750 |
| .04 | lc_T4 | 16 | 0 | 0 | 64 | 4 | 270 | 16.875 |
| .04 | lc_T8 | 16 | 0 | 0 | 128 | 8 | 143 | 8.9375 |
| .08 | lc_T1 | 16 | 7 | .4375 | 16 | 1 | 1667 | 104.1875 |
| .08 | lc_T2 | 16 | 7 | .4375 | 32 | 2 | 1286 | 80.375 |
| .08 | lc_T4 | 16 | 6 | .3750 | 64 | 4 | 1032 | 64.500 |
| .08 | lc_T8 | 16 | 4 | .2500 | 128 | 8 | 778 | 48.625 |

这些样本验证执行链和统计。BP 轮数更多不保证 posterior 或 LER 单调改善，例如 .04 下 T=2 比 T=1 多失败一帧；这里不据短样本推荐最优 T，也不把后验评分最优等同于物理 coset ML。候选上限仍可能截断搜索，DAI 的近似停止也仍不构成严格最优性证明；本轮没有引入新的数学桥接。

当前仍在 TASK3 / PAUSE C 的实验能力完善范围内，没有启动量化或其他 TASK。未 commit/push。
