# HW-P3 补充实验 · BP-GCD 与 BP-OSD 的同帧性能曲线

2026-12-16 · [阶段报告](../acceptance_report.md) · [LER 与帧数](summary.csv) · [同帧差异](paired.csv) · [信道曲线 PDF](figures/11_osd_vs_p.pdf) · [码距曲线 PDF](figures/12_osd_distance.pdf)

**在 p=.10 的七个重点码型上，P3 推荐档的 LER 点估计都低于 BP-qOSD-7 和 BP-qOSD-10。动态 BP-LCOSD 仍然是更强的对照。** 例如 U13 上，C64 比同预算 qOSD-7 少错 50 帧，比动态 LCOSD 多错 14 帧，共 10,000 帧。Gross 上，B128 比 qOSD-7 少错 118 帧，比 LCOSD 多错 213 帧，共 12,000 帧。图中每种译码器均包含 BP 直接误判。

![相同信道样本和 BP 配置下，非旋转表面码、旋转表面码与 Gross 的 LER 双对数曲线](figures/11_osd_vs_p.png)

U 为非旋转表面码，R 为旋转表面码。各面板纵轴刻度范围不同。N 为每个 p 的总帧数。p=.05 时 U11 的 P3 和 LCOSD、U13 的四种算法都观测到 0/10,000。空心倒三角重叠于单侧 95% 上界约 0.030%，零错点不连线，CSV 中 LER 保留 0。Gross 在 p=.05 时四条曲线分别仅有 5、3、4、3 帧错误，按图例顺序列出。

## p=.10 的同帧比较

下表算法列是逻辑错误数。末两列是 P3 减对照的全帧 LER 差及配对近似 95% 区间，单位为百分点，负值有利于 P3。

| 码 | 帧数 | P3 | qOSD-7 | qOSD-10 | LCOSD | 相对 qOSD-7 | 相对 LCOSD |
|---|---:|---:|---:|---:|---:|---|---|
| U9 | 20,000 | 391 | 532 | 513 | 394 | −0.705 [−0.887, −0.523] | −0.015 [−0.153, 0.123] |
| U11 | 10,000 | 140 | 167 | 162 | 112 | −0.270 [−0.512, −0.028] | +0.280 [0.074, 0.486] |
| U13 | 10,000 | 114 | 164 | 162 | 100 | −0.500 [−0.760, −0.240] | +0.140 [−0.075, 0.355] |
| R9 | 12,000 | 407 | 447 | 439 | 400 | −0.333 [−0.581, −0.086] | +0.058 [−0.131, 0.248] |
| R11 | 12,000 | 234 | 330 | 327 | 238 | −0.800 [−1.045, −0.555] | −0.033 [−0.222, 0.156] |
| R13 | 12,000 | 186 | 280 | 275 | 197 | −0.783 [−1.028, −0.538] | −0.092 [−0.274, 0.091] |
| Gross | 12,000 | 1,016 | 1,134 | 1,050 | 803 | −0.983 [−1.333, −0.633] | +1.775 [1.448, 2.102] |

- 在 U9 和三个旋转码上，P3 与 LCOSD 的配对差区间均跨零。U11 和 Gross 的剩余差距更明确。U11 和 Gross 对 qOSD-10 的改善区间也跨零。这里的区间逐项计算，未作多重比较校正，不能据此断言等效或全面胜出。
- p=.12 时 U9、U11、U13 的 P3 相对 LCOSD 已分别高 0.355、0.900、0.740 个百分点，Gross 高 3.400 个百分点。R11、R13 则分别只少错 1 和 3 帧。p=.07 时 Gross 的 B128 也比 qOSD-10 多错 1 帧。高噪声下仍需研究动态基带来的覆盖差异，单看 LER 无法把收益归因给选基或搜索顺序。
- 曲线使用原 `main` 的 seed 2026，服务于基准对照。它与 seed 6501 的推荐档独立复核分开报告。R11、R13 在 p=.10 从原 [benchmark.csv](../benchmark.csv) 的前 5,000 帧扩到 12,000 帧，原 5,000 帧结果已逐组核对。两种 d15 仍取前 5,000 帧。各 p 共用种子，不能把不同工作点视作独立重复实验。

![固定 p=.10 的 d5 至 d15 码距对照，含 CorePW 和 qOSD-0](figures/12_osd_distance.png)

## 基准的实际含义

所有组使用独立退极化 code-capacity 信道，单 α=.625，浮点 QNMS，Tmax=8，`fixed_iterations=false`。成功立即返回，满 8 轮仍不匹配才调用后处理。所有列表均关闭候选早停，用联合 Pauli 重量选完整字。真实错误只用于生成测量值和检查恢复结果。

| 算法 | 每次 BP 失败可参与选择的完整字 | 列表定义 |
|---|---:|---|
| P3、CorePW | 128 | 无在线消元。表面码固定用 C64，Gross 固定用 B128。数字表示每活跃基的尾部数。两档和 CorePW 都在汇总表中。 |
| BP-LCOSD | 128 | 仓库动态 MREIS、在线 GE、δ=8 和 SLVA。候选预算为 128。 |
| BP-qOSD-7 | 128 | 同预算软件对照，枚举 qOSD 信息集前 7 个二进制位，余位保持 BP 硬判决。 |
| BP-qOSD-10 | 1,024 | 仓库原版枚举前 10 个信息位，用作八倍完整评分预算的参照。 |
| BP-qOSD-0 | 1 | 同一信息集全部固定位取 BP 硬判决，求解主元。仅在码距图与统计表中列出。 |

这里的 qOSD 数字指枚举的二进制信息位数。按仓库 [quantum_osd.cpp](../../../../src/decoders/quantum_osd.cpp) 的后验 I 概率升序排列量子位，交错 X/Z 列后在线消元，按赋值升序、并列取首项。qOSD-7 与 qOSD-0 是本次新增的诊断子列表。qOSD-7 固定第 8 至 10 位为 BP 硬判决，直接截取原列表最前 128 项会把这三位全部置零。

[仿真器](../../../../tools/hw_p3/osd_curves/simulate.cpp) 复用同一次 qOSD 消元。固定其余信息位后，完整解关于十位赋值为仿射函数。计算零向量和十个单位向量的解，用相对零解的异或差得到十个线性方向，再按二进制计数器变化异或更新。三个独立最小值寄存器只读取各自子集，故同一轮遍历能得到三种预算的判决。仿真实际共享 1,024 项枚举，表中的 L 是各决策可以使用的列表大小。消元、SLVA、选基和局部探测的代价不同，不据此推断等面积或等延迟。生产译码路径未引入在线 GE。

## 逐帧数据与核验

- 34 个工作点共 426,000 帧，其中 28 个 p 扫描点共 352,000 帧，另 6 个点补齐 d5、7、15 两类表面码。共 314,762 帧触发后处理。沿用 P3 原帧号、信道和 BP 实现重新计算 qOSD，对齐每帧 BP 错误、触发标志和迭代数。未单独存储完整 BP 后验向量。
- LCOSD 从 [P2](../../../bp_gcd_hw_phase2/surface-p2-v1/)、[P2G](../../../bp_gcd_hw_phase2_generalized/general-v1/) 及 [P3 reference](../reference/) 复用 184,205 个触发帧，补算 130,557 帧。[manifest.jsonl](manifest.jsonl) 列出分片、原始文本 SHA256 和新算起点 `first_new`。原始列依次为帧号、BP 错误、触发、迭代数、qOSD-0/7/10 错误、LCOSD 错误，−1 代表待从档案回填的 LCOSD。重复 CSV 不纳入 Git。
- [frames](frames/) 每个 NPZ 的 `wrong` 按 [main](../main/) 的触发帧顺序存四列 qOSD-0、7、10、LCOSD 的 0/1 错误。BP 直接误判计入所有算法分母和错误数。[summary.csv](summary.csv) 含实际帧数、错误数、Wilson 区间、零错单侧上界及每帧平均完整评分预算。[paired.csv](paired.csv) 含 A 相对 B 挽回与新增的错误帧数、A−B 差及区间、双侧精确 McNemar 检验。
- 每个千帧分片的第一个触发帧核对全部 1,024 个直接解和原 API 胜者。合计 436,224 次向量核验、426 次原 API 核验。重建后抽取四个分片重放，所有分片重打包并重画图，字节一致。[核验日志](evidence/check.log) · [三项回归](evidence/regression.log) · [数据对齐](evidence/pack.log) · [复算](evidence/report.log)

## 复现

从仓库根目录，使用 [主实验环境](../reproduce.md)。已归档的数据可直接复算两份表和两套图。

```bash
set -eu
P=$PWD/.venv/bin/python
A=tools/hw_p3/osd_curves
Z=results/bp_gcd_hw_phase3/general-v1/osd_curves
OUT=$(mktemp -d)
"$P" "$A/report.py" --src "$Z" --out "$OUT"
for f in summary.csv paired.csv figures/11_osd_vs_p.{png,pdf} figures/12_osd_distance.{png,pdf}
do
    cmp "$OUT/$f" "$Z/$f"
done
```

完整重跑先按主实验构建浮点库并生成矩阵，下面沿用主实验复现的构建目录。输出到新目录，不覆盖现有实验。不同绘图库版本可能改变渲染字节。

```bash
B=build/p3-repro
bash "$A/build.sh" "$B"
ctest --test-dir "$B" -R 'quantum_osd|quantum_lcosd|multi_gcd' --output-on-failure
NEW=$(mktemp -d "$B/osd.XXXXXX")
"$P" "$A/run_curves.py" run --build "$B" --raw "$NEW/raw" -j 12
"$P" "$A/run_curves.py" pack --raw "$NEW/raw" --out "$NEW"
"$P" "$A/report.py" --src "$NEW" --out "$NEW"
for f in manifest.jsonl summary.csv paired.csv
do
    cmp "$Z/$f" "$NEW/$f"
done
for f in "$Z"/frames/*.npz
do
    cmp "$f" "$NEW/frames/$(basename "$f")"
done
```
