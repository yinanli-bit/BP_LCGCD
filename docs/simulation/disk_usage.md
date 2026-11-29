# C 盘排查与仿真产物清理

2026-11-30：用户授权清理不必要的仿真中间产物后，已经删除 47.891 GiB 日志并完成 TRIM。CSV、run.log、源码、码矩阵、报告和当前可执行程序保留；仿真未重启。

## 占用变化

| 对象 | 首次排查 | 本轮开始时（用户已压缩） | 本轮删除后 |
| --- | ---: | ---: | ---: |
| C 盘已用 | 约 650 GiB | 约 604 GiB | 约 604 GiB |
| C 盘剩余 | 约 2.2 GiB | 约 49 GiB | 约 49 GiB |
| Ubuntu ext4.vhdx 文件 | 179.73 GiB | 140 GiB | 140 GiB |
| WSL 根文件系统实际已用 | 约 138 GiB | 约 138 GiB | 约 90 GiB |
| 本项目 results/ | 约 48 GiB | 约 48 GiB | 约 860 KiB |

刚才回收的四十几 GiB 对应此前虚拟磁盘文件的收缩。本轮检查时，四个 stdout.log.xz 仍存在，合计 47.420 GiB；现已删除。Linux 的删除已经生效，Windows 虚拟磁盘文件还未再次收缩，因此 C 盘读数暂时未变。

## 已清理

- 四个 results/quantum/<组名>/A2/stdout.log.xz，共 47.420 GiB。
- 八个 build/*/Testing/Temporary/LastTest.log，共约 0.470 GiB。
- 总计 47.890570 GiB。完整清单见 [cleanup.md](cleanup.md)。

所有 CSV 和 run.log 在清理前后的 SHA256 均相同。build 中的程序、依赖环境、参考源码与源码范围校验资料均保留。

原日志膨胀来自 src/search/slva.c 的 expand_pending()：每次扩展候选都打印 generator、子候选和整个堆。第四组压缩归档达到 42.52 GiB，解压尺寸约 1621.2 GiB；未实际解压到磁盘。当前脚本仍保存全量 stdout，后续大规模运行前应先调整日志输出策略，本轮没有改译码代码。

## 现在如何回收 C 盘空间

已通过 `wsl.exe -d Ubuntu -u root -- fstrim -v /` 完成 TRIM。输出约 889.8 GiB 表示 1 TiB 虚拟盘中被标记的空闲范围，不等于 Windows 新增了 889.8 GiB 空间。

下一步是在 Windows 端再次离线压缩虚拟盘。虚拟盘目前约 140 GiB，Linux 实际已用约 90 GiB，尚有约 50 GiB 量级的回收空间，实际值以压缩结果为准。动态 VHD 的删除与物理文件收缩是两步，Microsoft 规定 compact vdisk 用于已分离或只读挂载的动态磁盘。[官方说明](https://learn.microsoft.com/en-us/windows-server/administration/windows-commands/compact-vdisk)

该操作会关闭当前 WSL、IDE 的 WSL 连接和本助手所在会话，所以没有从在线会话中直接执行。保存工作并关闭依赖 WSL 的应用后，在 **Windows 管理员 PowerShell** 中执行：

```powershell
wsl --shutdown
diskpart
```

进入 DISKPART 提示符后执行：

```text
select vdisk file="C:\Users\11568\AppData\Local\wsl\{51921f4a-ef68-498f-80f5-2864bbf5982c}\ext4.vhdx"
compact vdisk
exit
```

完成后查看 C 盘剩余空间。ext4.vhdx 是整个 Ubuntu 文件系统，应保留文件本身；此处只压缩其中的空闲空间。[WSL 虚拟磁盘说明](https://learn.microsoft.com/en-us/windows/wsl/disk-space)

## C 盘其他主要占用

扫描覆盖可访问的 C 盘目录，跳过重解析点，避免重复统计或触发云文件下载。以下按文件长度汇总；系统保护目录存在访问限制，Windows 硬链接也会影响目录合计与实际磁盘读数的对应关系。这些目录未作为本次仿真垃圾删除。

| 路径 | 当前大小 GiB | 处理建议 |
| --- | ---: | --- |
| C:\Users\11568\Downloads | 48.264 | 旧安装镜像、安装包可按用途删除或移至 D 盘；整个下载目录不宜盲删 |
| C:\Users\11568\VirtualBox VMs | 38.533 | 包含完整 Ubuntu22 虚拟机；若仍使用应保留，可通过 VirtualBox 迁移 |
| C:\Xilinx | 48.076 | 已安装 FPGA 工具，通过卸载或正规迁移处理 |
| C:\Windows | 58.619 | 系统目录，通过 Windows 存储清理功能处理 |
| C:\Program Files | 24.884 | 按不再使用的软件卸载，不直接删目录 |
| C:\Program Files (x86) | 22.178 | 同上 |
| C:\Users\11568\AppData\Roaming\LarkShell | 19.414 | 飞书本地数据，先用应用内存储管理确认缓存及文件用途 |
| C:\Users\11568\Videos | 14.254 | 用户视频，按需迁移 |
| C:\Users\11568\miniconda3 | 13.077 | Python 环境，按需移除不再使用的环境 |
| C:\Users\11568\AppData\Local\pip | 6.032 | 主要为包下载缓存，可清理缓存并在需要时重新下载 |
| C:\pagefile.sys | 23.726 | Windows 分页文件，交由系统管理，不是仿真日志 |

下载目录内较大的可选安装材料包括：R2024a_Windows.iso 约 12.53 GiB、Ubuntu ISO 约 4.44 GiB、TD 安装包约 1.31 GiB、Efinity 压缩包／安装包各约 1 GiB。C 盘根目录另有一份约 4.44 GiB 的 Ubuntu ISO。无需再用于安装时，可删除这些安装材料或移至 D 盘；本轮未代替用户判断其保留用途。

当前扫描结果表明，完成本轮日志清理和虚拟盘压缩后，C 盘仍有较多软件、下载材料及其他虚拟机数据。恢复到“半盘以下”还需处理这些占用，不能通过继续删除本项目的仿真日志实现；当前本项目整体已降至约 1 GiB。

WSL 内另有 /home/liyinan/projects 约 69 GiB（其他 GPU 项目和工作目录），其中 gpu2d/build 约 14 GiB；未删除其他项目的数据。
