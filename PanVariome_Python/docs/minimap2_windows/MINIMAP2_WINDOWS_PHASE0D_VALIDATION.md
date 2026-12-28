# minimap2 Windows Phase 0-D：独立源码编译与运行验证

日期：2026-12-08
项目：`D:/syri/PanVariome_Python`
隔离目录：`dev\minimap2_windows_phase0d\`
范围：只做隔离编译与验证；未修改 `src/`、PyInstaller spec、正式 EXE、`external_tools/`、OrthoFinder/DIAMOND/HMMER/MCScanX、B1/B2/OG/SV、R/Shiny。

## 0. 状态总览

| 项目 | 状态 |
| --- | --- |
| 官方源码获取与哈希 | 已实际完成 |
| Windows x86_64 原生编译 | 已实际完成 |
| 静态链接（无第三方 DLL） | 已实际完成 |
| 无 MSYS2 环境运行 | 已实际完成（sanitized PATH） |
| 基本运行测试（version/help/asm5/10/20/SAM） | 已实际完成 |
| 中文路径 / 空格路径 | 已实际完成（asm10 有结果） |
| 线程一致性 | 已实际完成（t1 与 t4 一致） |
| 异常输入 | 已实际完成 |
| 任务中断 | 已实际完成（外部终止） |
| PAF+CIGAR 文本/坐标/链方向检查 | 已实际完成 |
| SyRI 实际解析 | **未完成**：本机无 SyRI CLI / Python 包 / R 包 |
| 大植物基因组性能 | **未执行**：另行安排 |
| 正式项目集成 | 未执行（按约束停止） |

## 1. 工具链与环境

用户批准将计划中的 MSYS2 UCRT64 替代为已安装的 RTools45 MinGW-w64 静态工具链；这是本阶段唯一偏离计划之处。

| 项 | 值 |
| --- | --- |
| 编译器 | `C:/rtools45/x86_64-w64-mingw32.static.posix/bin/gcc.exe` |
| GCC | 14.3.0 |
| Make | `C:/rtools45/usr/bin/make.exe`，GNU Make 4.4.1 |
| zlib | RTools 静态库 `libz.a`，zlib.h `ZLIB_VERSION "1.3.1"` |
| pthread | `libpthread.a` / `libwinpthread.a`（RTools） |
| 磁盘 | D: 剩余约 49 GB |
| MSYS2 UCRT64 | 未安装（检查记录：无 `C:/msys64`） |

## 2. 源码与哈希

| 项 | 值 |
| --- | --- |
| 上游 | https://github.com/lh3/minimap2 |
| Tag | `v2.31` |
| 说明 | minimap2 2.31 (r1302)，官方 release 日期 2026-05-19 |
| Commit | `3c28777e7e2dcc90f825de1b9f17a89cca7d4452` |
| 下载 URL | `https://github.com/lh3/minimap2/archive/refs/tags/v2.31.tar.gz` |
| 本地源码包 | `dev/minimap2_windows_phase0d/source/minimap2-2.31.tar.gz` |
| 源码包 SHA256 | `bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b` |
| Commit API | `https://api.github.com/repos/lh3/minimap2/git/ref/tags/v2.31` |

没有使用社区预编译 EXE。

## 3. 编译

### 3.1 首次失败（已解决）

直接 `make` 失败：

```
Cannot create temporary file in C:/Windows/: Permission denied
```

原因：原生 Windows gcc 的 TMP/TEMP 指向不可写目录。Git Bash 的 TMP 导出未能被 gcc 正确继承。解决：在 Windows PS 中设置临时目录为隔离目录 `dev\minimap2_windows_phase0d\build\tmp` 后重新编译。

### 3.2 成功命令与环境

```text
TMP = D:/syri/PanVariome_Python/dev/minimap2_windows_phase0d/build/tmp
PATH = C:/rtools45/x86_64-w64-mingw32.static.posix/bin;C:/rtools45/usr/bin;...
make clean
make CC=gcc LIBS="-lm -lz -lpthread -static -static-libgcc"
```

| 项 | 值 |
| --- | --- |
| 编译退出码 | 0 |
| 日志 | `dev/minimap2_windows_phase0d/build/static_build.log` |
| 产物 | `dev/minimap2_windows_phase0d/bin/minimap2.exe` |
| 文件大小 | 1,552,647 bytes |
| EXE SHA256 | `637BBC4B788CB4432F81CCC76573E990A3983F5EB8C4FB1CB7F29BD028A1C961` |
| PE 架构 | `pei-x86-64`, `i386:x86-64` |
| DLL 依赖 | 仅 `KERNEL32.dll` + `api-ms-win-crt-*.dll`（Windows 系统） |

`objdump -p` 未发现 `zlib1.dll`、`libwinpthread-1.dll` 或任何 MSYS2/UCRT64 运行时 DLL。**静态链接判定成立**，不是仅凭编译命令推断。

## 4. Windows 实际运行测试

测试输入：官方 `test/MT-human.fa`（ref）与 `test/MT-orang.fa`（query）。输出均使用 `-o`，避免 Windows 重定向文本模式/CRLF 问题。

| 测试 | 命令要点 | 退出码 | 结果大小 | 说明 |
| --- | --- | --- | --- | --- |
| `--version` | `minimap2.exe --version` | 0 | — | `2.31-r1302` |
| `--help` | `minimap2.exe --help` | 0 | 55 行 | `tests/logs/help.txt` |
| asm5 PAF | `-cx asm5 --eqx --cs=long -t 1` | 0 | 0 B | 该小样本在 asm5 阈值下无比对，非错误 |
| asm10 PAF | `-cx asm10 --eqx --cs=long -t 4` | 0 | 2,616 B | 1 条 PAF 记录 |
| asm20 PAF | `-cx asm20 --eqx --cs=long -t 4` | 0 | 30,851 B | 1 条 PAF 记录 |
| SAM | `-ax asm5 -t 4 -o asm5.sam` | 0 | 16,724 B | 含 `@HD/@SQ/@PG` 与比对记录 |
| 中文路径 | asm10，路径 `tests/fasta/中文路径/参考.fa` | 0 | 2,616 B | 通过 |
| 空格路径 | asm10，路径 `tests/fasta/path with spaces/ref genome.fa` | 0 | 2,616 B | 通过 |
| 线程一致性 | asm10 `-t 1` vs `-t 4` | 0 | 均 1 条 | 排序后逐行一致 |
| 空 FASTA | 空 query | 0 | 0 B | 工具未报错，仅输出空结果 |
| 非 FASTA | 文本 `not a fasta` | 0 | 0 B | 工具未报错，仅输出空结果 |
| 缺失文件 | 不存在的 query | 1 | — | 正确报错退出 |
| 任务中断 | 运行约 50 MB query 后外部终止 | 137（shell 报告被 SIGKILL） | 输出不完整 | 进程可被中断 |
| 无 MSYS2 运行 | `env -i PATH=/c/Windows/System32:/c/Windows minimap2.exe --version` | 0 | — | 输出 `2.31-r1302` |

注：asm5 中文/空格路径首轮也因 preset 阈值输出 0 条；已用 asm10 重测并确认路径本身可用。

## 5. PAF+CIGAR 与 SyRI 专项

生成命令（SyRI 格式要求）：

```bash
minimap2 -cx asm5 --eqx --cs=long -t 4 ref.fa query.fa -o alignment.paf
```

实际因样本差异改用 `asm10` 得到非空结果；`asm5` 在本样本上功能正常但无记录。

对 `asm10.paf`、`asm20.paf`、`中文结果/cn10.paf`、`space10.paf` 的文本与字段检查：

- 每条记录均含 `cg:Z:` 与 `cs:Z:`；
- `cg` 仅含 `= X I D`，**无普通 `M`**；
- PAF 坐标字段（qstart/qend/tstart/tend/nmatch/alnlen）均为整数；
- 链字段为 `+` 或 `-`；
- 中文/空格路径输出与 ASCII 路径输出字节数一致（2,616 B）。

### SyRI 实际解析

**未完成。** 本机检查结果：

- `syri` CLI：不存在；
- Python `import syri`：失败；
- R 4.6.0 可用，但 `requireNamespace('syri')` 返回 FALSE。

因此不能宣称 SyRI 兼容性已通过；只能说 PAF 文本格式满足已知要求，仍需 SyRI 实际解析器验证。

## 6. 性能记录（仅小型样本）

CPU 环境：Intel Core Ultra 5 225H，14 逻辑核心。以下不是植物染色体级性能结论。

| 测试 | Threads | 耗时 | 输出 | Alignment |
| --- | --- | --- | --- | --- |
| asm10 | 4 | 200 ms | 2,616 B | 1 |
| asm20 | 4 | 188 ms | 30,851 B | 1 |
| SAM asm5 | 4 | 178 ms | 16,724 B | 1 条 SAM 记录集 |

大型植物基因组测试未执行；不得据此推断油菜基因组性能。

## 7. 证据目录

```
dev/minimap2_windows_phase0d/
├── source/minimap2-2.31.tar.gz
├── source/minimap2-2.31/
├── build/static_build.log
├── bin/minimap2.exe
├── tests/fasta/{ref.fa,query.fa,big_query.fa,中文路径/,path with spaces/}
├── tests/output/{asm5.paf,asm10.paf,asm20.paf,asm5.sam,cn10.paf,space10.paf,...}
└── tests/logs/{help.txt,asm5.stderr,asm10.stderr,asm20.stderr,sam5.stderr,
                cn10.stderr,space10.stderr,t1.stderr,empty.stderr,notfa.stderr,
                missing.stderr,interrupt.stderr}
```

## 8. 风险与未完成项

| 项 | 状态 | 说明 |
| --- | --- | --- |
| SyRI 解析 | 未执行 | 环境无 SyRI，必须后续补测 |
| 大基因组性能 | 未执行 | 需单独安排油菜染色体级数据 |
| UCRT64 编译器 | 未使用 | 使用 RTools MinGW-w64 static-posix，已获批准 |
| 中文路径 | 通过 | asm10 实跑通过；未覆盖极长中文路径 |
| 长路径 >260 | 未执行 | 需单独测试 |
| 社区二进制 | 未采用 | 仅审计，未下载/未使用 |

## 9. 结论与建议

1. **是否成功生成 Windows 原生 minimap2.exe？** 是，PE x86-64，版本 2.31-r1302。
2. **是否真正实现静态链接？** 是，`objdump -p` 仅见 Windows 系统 DLL，无 zlib/winpthread/MSYS2 DLL。
3. **能否在没有 MSYS2 的 Windows 环境运行？** 是，sanitized PATH 下 `--version` 成功。
4. **中文路径和空格路径是否通过？** 是，asm10 实跑均通过。
5. **PAF+CIGAR 是否通过 SyRI 实际解析？** 未通过验证（SyRI 未安装），不能宣称兼容。
6. **是否建议进入 Phase 1？** **有条件建议**：在补齐 SyRI 实际解析和大型基因组性能测试后进入；若只做工具封装，可先进入 Phase 1 的设计阶段。
7. **最小修复方案（若需继续）**：安装 SyRI CLI/Python 包或可用的 R `syri`，用本报告生成的 `asm10.paf`（`--eqx --cs=long`）执行真实解析；再安排大基因组计时/内存测试。

按 Phase 0-D 约束，**停止，不进行正式项目集成**。
