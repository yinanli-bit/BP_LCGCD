# 仿真中间产物清理记录

时间：2026-11-30T00:05:10+08:00。用户已授权清理不必要的仿真中间产物。

实际删除 12 个文件，共 47.890570 GiB。

| 已删除路径 | 大小 MiB |
| --- | ---: |
| results/quantum/01_algorithm/A2/stdout.log.xz | 830.611 |
| results/quantum/02_delta/A2/stdout.log.xz | 3172.257 |
| results/quantum/03_stop_policy/A2/stdout.log.xz | 1012.599 |
| results/quantum/04_candidate_limit/A2/stdout.log.xz | 43542.967 |
| build/wsl-task3-debug/Testing/Temporary/LastTest.log | 55.137 |
| build/quantum/Testing/Temporary/LastTest.log | 63.219 |
| build/quantum-release/Testing/Temporary/LastTest.log | 55.137 |
| build/wsl-task3-asan/Testing/Temporary/LastTest.log | 55.137 |
| build/task3-simple-asan/Testing/Temporary/LastTest.log | 63.219 |
| build/task3-simple-debug/Testing/Temporary/LastTest.log | 63.220 |
| build/wsl-debug/Testing/Temporary/LastTest.log | 63.219 |
| build/wsl-task2-asan/Testing/Temporary/LastTest.log | 63.219 |

四个教学 stdout 归档共 47.420 GiB，八个可再生成的 LastTest.log 共约 0.470 GiB。

保留全部 CSV、run.log、绘图结果、报告、源码、码矩阵、.git、可执行程序与依赖环境。清理前后全部 CSV/run.log 的 SHA256 完全相同。

清理后 WSL 根文件系统已用约 90 GiB（清理前约 138 GiB）。C 盘仍已用约 604 GiB，剩余约 49 GiB；Ubuntu ext4.vhdx 仍约 140 GiB，尚需离线压缩才能回收虚拟磁盘文件的空闲部分。

已经通过 wsl.exe -d Ubuntu -u root -- fstrim -v / 完成 TRIM。其输出约 889.8 GiB 是虚拟盘内标记的空闲范围，不等于 Windows C 盘实际新增可用空间。

本次没有关闭当前 WSL / IDE，也没有删除其他项目、Windows 文件或整个虚拟磁盘。更多盘点见 [disk_usage.md](disk_usage.md)。
