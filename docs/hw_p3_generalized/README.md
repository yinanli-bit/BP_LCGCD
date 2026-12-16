# HW-P3 通用多基 BP-GCD

2026-12-15 · [自验报告](../../results/bp_gcd_hw_phase3/general-v1/acceptance_report.md) · [数据及复现](../../results/bp_gcd_hw_phase3/general-v1/reproduce.md) · [双格式图集](../../results/bp_gcd_hw_phase3/general-v1/figures/)

本轮要解决的问题是，BP 已经失败时，怎样在 128 个完整字内找到更好的代表，又不为每个基重排可靠度和全量筛选 256 个模式。研究从 [P1-R 单基](../hw_p1_surface/README.md)、[P2 的几何特例](../hw_p2_surface/README.md) 和 [P2G 分路基线](../hw_p2_generalized/README.md) 继续。P2 的几何信息没有进入这里的离线选基、在线搜索或评分。

## 建议先看哪些证据

- [与 OSD 的同帧对照](../../results/bp_gcd_hw_phase3/general-v1/osd_curves/README.md) 提供 [LER 双对数曲线](../../results/bp_gcd_hw_phase3/general-v1/osd_curves/figures/11_osd_vs_p.pdf) 和 [d5 至 d15 码距曲线](../../results/bp_gcd_hw_phase3/general-v1/osd_curves/figures/12_osd_distance.pdf)，分开比较同预算 qOSD-7、动态 LCOSD 及更大预算 qOSD-10。
- [算法与推导](algorithm.md) 给出公共解变换、离线主元交换、三位前缀表、分组最小值和伪代码。
- [文献核对与选基试验](matrices.md) 说明指定 WCNC 论文、同作者期刊扩展、CSS 上的构造变化及理论适用条件。
- [实验设计与迭代](experiments.md) 区分筛选、消融、公共基准、复核和不利案例。方法缩写只在组内解释，以 [配置表](../../results/bp_gcd_hw_phase3/general-v1/configs.csv) 为准。
- [硬件代价](hardware.md) 拆分局部探测、表内操作、比较、矩阵流量、XOR、并行度和最坏调度估算。

## 推荐与适用范围

推荐一条可配置通路。保留单 α=.625、Tmax=8 的有界 QNMS。X、Z 各预存 16 基、风险选 8 基，各分量先从 12 个自由位生成模式，最多看 12 个受影响主元。用 8 状态的加权最小值表补全前三位，再由 8 组各选一个分量。两轴各 64 个分量，交叉形成 L=128 项，按联合 Pauli 重量取首个最小者。默认关闭候选早停。**C64、B128 的数字是每轴每活跃基的尾部数 U，均不等于完整候选预算。**

- 两种表面码先用 C64，偏重主元互补性，兼顾列重。U13、U15 的独立收益最清楚。R9 和小码距应把无前缀表的 CP64/96 一并列为低开销选择。
- Gross 先用 B128，较强地稀疏化基。B64 的表和分组不变，局部探测再减半，代价是更多列表未命中。对新 CSS 码建议同时离线评估 C 和 B，用独立样本冻结部署配置。尚未验证按密度自动选档的阈值。
- 本轮覆盖理想 syndrome、独立退极化、每轴至少 12 个自由位的 CSS 码。三个静态字宽为 192、320、448，已测最大 n=421。未测多轮带噪测量、其他 BB 实例、一般非 CSS 稳定子或定点饱和。硬件数据为结构和调度估算。

## 工程入口

[接口](../../include/bplcgcd/multi_gcd.hpp) · [核心](../../src/decoders/multi_gcd.cpp) · [实验驱动](../../src/apps/multi_sim.cpp) · [独立枚举测试](../../tests/multi_gcd_test.cpp) · [仿真与复算](../../tools/hw_p3/)

使用 `css::Bank` 完成离线系统化，构造 `multi::Codebook`。两者的寿命应覆盖调用。`multi::decode` 接收单个 BP 工作区、配置、先验和实测 syndrome。对照仿真把同一失败后验送入 `multi::search`，物理错误只交给仿真评估器。`Output.list` 中只计算 PW，SWT 字段为占位值，不能用它重判。P2G `css::search` 与 P1 的 Exact 保留原有评分。

```cpp
css::Bank offline(code, 16);
multi::Codebook book(offline, multi::Design::Complement);
multi::Plan p{16, 8, 64, 12, 128, multi::Rule::Risk, multi::Mode::Join,
              true, false, false, 8, 0, 0, true};
QbpConfig cfg{};
cfg.max_iterations = 8;
cfg.nms_scale = .625;
cfg.fixed_iterations = false;
multi::Output scratch;
auto answer = multi::decode(book, bp, cfg, prior, syndrome, p, scratch);
```

B128 对应 `Design::Balanced` 和 `p.probes=128`。调用方与库必须编译为同一字宽，链接对应的 `multi_gcd_192`、`multi_gcd_320` 或 `multi_gcd_448` 目标后由 CMake 传递定义。禁止在同一进程混链不同字宽。实验驱动按码长选择可容纳它的最小已编译实例，矩阵和索引按实际秩、行数、基数分配。工作区使用定长上界，在线路径只读取已建好的矩阵。
