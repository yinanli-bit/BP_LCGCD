# 上下文摘要／后续交接

## 当前状态

- 仓库 /home/liyinan/BP_LCGCD_CProject，时区 Asia/Shanghai。
- 用户已要求结束仿真，2026-11-29T22:40:42+08:00 停止完成。仿真、压缩、协调进程均已退出；原 session 35601、monitor cell 35 结束，返回 143。不要自动续跑。
- B2 已取消且未运行；未 commit/push。
- 新增当前任务：用户报告 C 盘爆满，要求排查原因并告知可清理数据。2026-11-30 已追加授权清理不必要的仿真中间产物，已执行清理。
- TASK1/TASK2、简化 TASK3、fixed BP／多 experiment 功能为此前已完成内容。本批仅配置、运行、分析。

## 约束

- main.c 主导、参考 cpicic_decoder，不造框架／parser／factory／schema，不做 Python 绘图。
- src/include 只准改 main.c 顶部 experiments[]；可改 run_quantum_sim.sh、docs/simulation、results。
- 不改 QNMS、SWT、LC-GCD、SLVA、早停数学或 logical recovery check。
- 串行、每组一个变量、同组实例共享物理 error／syndrome；用户要求大参数，不减少帧数或失败目标。

## 配置和已完成结果

- baseline：T8 fixed、scale=.625、delta8、limit128、post ALWAYS、stop DISABLED；T8 来自上一轮最佳 fixed BP 结果。
- p=.02/.05/.08/.11（脚本 stop=.12、step=.03），max_frames1000、failure_target100、seed2026。
- A2 输入 assets/quantum/A2/hx.txt、hz.txt；n126、逻辑 k28、binary syndrome rank98、free dimension154。
- 01_algorithm：QNMS 与 BP-LCGCD，exit0，8 行 CSV。
- 02_delta：0/4/8/12，exit0，16 行 CSV。
- 03_stop_policy：disabled/trivial/DAI，exit0，12 行 CSV。
- 三组逐点帧数 1000/1000/249/118；实际 BP 平均轮数均8。
- QNMS 失败数 1/82/121/104；LC baseline 为0/45/100/100。
- delta0 失败0/46/104/101；delta4 为0/45/102/100；delta8=delta12=baseline。全部128候选/frame。delta12达当前4096-state工程上限；推荐8。
- 三早停策略失败数均等于baseline；候选总数302976/41356/34758。DAI减少88.53%，Trivial减少86.35%；DAI保留近似停止语义。
- 当前已完整测试推荐：T8 fixed、scale .625、delta8、limit128、post ALWAYS、stop DAI。

## 第四组中止

- limit128/512/1024/2048，其他为baseline；13:08:46→22:40:42，约9h32。首个p=.02未完成，CSV0字节，exit143为用户停止，无正式LER比较。
- 首帧实际候选128/512/587/587，大预算先触及SLVA池；587不是跨帧上限。
- 现有默认 state_limit4096、SLVA live slots65536、64MiB保持不变。
- 中止时stdout.log.xz约42.5GiB，解压约1621.2GiB，归档正常封口；该归档已于2026-11-30按用户要求删除，此前仅检查归档目录，没有全量解压。大量逐候选堆打印导致日志膨胀。
- 无checkpoint；将来明确重跑应新目录、从seed/frame0开始，不覆盖中止记录。

## 文件与后续

- docs/simulation/summary.md、status.md、四组报告记录结果。
- results/quantum/<组名>/A2/保留result.csv与run.log；stdout.log.xz已清理。
- main.c 当前保留第四组四种limit实例；脚本顶部为全局参数，默认A2，不会自行进入下一组。
- 缓存程序 build/quantum/a2_control/{01_algorithm,02_delta,03_stop_policy,04_candidate_limit}；同目录.build.log。
- 以后明确重跑可用 EXECUTABLE 指定缓存程序再调用 ./run_quantum_sim.sh A2 新目录。CLI仍是 --quantum HX HZ P_START P_STOP P_STEP MAX_FRAMES MAX_FAILURES SEED OUTPUT.csv。
- CSV字段：p,experiment,algorithm,frames,failures,ler,bp_iterations,avg_bp_iterations,lc_searches,avg_lc_searches,bp_mode；bp_iterations为总实际轮数。
- 停止后再次验证28个其他src/include文件哈希及main数组外内容均未变。保护文件为build/quantum/a2_control/unchanged_sources.sha256、main_outside_array.txt。
- 四组构建通过，前三组CSV和完整仿真通过；本批没有重跑整套测试。保留其他此前已有的未提交修改，不回滚。
- C盘排查已完成，详见 [disk_usage.md](disk_usage.md)。C盘剩余约2.2GiB；本批四个stdout.log.xz共47.42GiB，其中第四组42.52GiB。CSV总共约4KiB，已保留。2026-11-30 已删除四个stdout归档和八个LastTest.log，共47.891GiB，见cleanup.md。
- Ubuntu虚拟盘位于C:\Users\11568\AppData\Local\wsl\{51921f4a-ef68-498f-80f5-2864bbf5982c}\ext4.vhdx，最初179.73GiB、用户压缩后140GiB；本轮清理后WSL根文件系统已用90GiB。删除日志释放Linux内部空间后，通常仍需fstrim、关闭WSL并离线compact VHD才能回收Windows空间；本轮已通过wsl.exe以root完成fstrim；尚未再次关闭WSL和离线压缩。
- 用户已授权并完成清理；CSV、run.log、报告、源码、码矩阵和.git保留，保护文件哈希未变。不要误删整个ext4.vhdx。其他GPU项目约69GiB，与本批无关，未删除。
- git diff --check发现main.c数组之外4处原有尾随空白；这些内容受范围约束未改，不要声称该检查全部通过。

- Windows扫描已完成，无待轮询session；原始盘点为/tmp/bplcgcd_windows_disk_scan.json。主要其他占用：Downloads48.264GiB、VirtualBox38.533GiB、Xilinx48.076GiB、LarkShell19.414GiB，详见disk_usage.md；这些未删除。
- 清理后C盘仍604GiB已用/49GiB剩余，VHD140GiB、Linux实际90GiB。fstrim已完成，下一步Windows端关闭WSL并diskpart离线compact，预计回收约50GiB量级；会断开IDE/本助手会话，因此本轮未执行关闭。新用户指令如明确要求可据此继续。
