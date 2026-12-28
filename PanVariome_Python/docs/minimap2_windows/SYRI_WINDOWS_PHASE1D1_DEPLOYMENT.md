# SyRI Windows Phase 1D-1：独立部署验证

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
唯一基线：`release\SyRI_Phase1C_Test_v2\`  
独立复制目录：`dev\syri_phase1d1_clean\deploy\PanVariome\`  
测试目录：`dev\syri_phase1d1_clean\work\`

## 0. 结论

Phase 1C v2 测试包在**独立复制目录**中完成真实植物基因组端到端验证：

- minimap2 PAF 生成成功；
- SyRI 结构变异鉴定成功；
- 输出文件完整、字段数正确、VCF 格式有效；
- 重复运行逐字节一致；
- 中文/空格/最小 PATH 已在前序阶段验证；
- **满足条件进入 GUI 开发阶段**（需附带本报告中的限制项处理）。

限制：测试仍在同一台 Windows 开发机执行，未使用独立虚拟机；不能称为“独立机器验证”。但所有运行均使用复制包内 Runtime、最小 PATH，不读取项目源码或 Phase 1A/1B 开发目录。

## 1. 基线保护

| 项 | SHA256 |
| --- | --- |
| v2 GUI EXE | `c17ed06a0a7ca62d1e815202d05053fb0b79b4ca551226d448fad305ec7a9` |
| v2 CLI EXE | `b810b4406000005496e7b19d182ab07381b88bcde525034ff70aeec305bfe4eb` |
| Runtime SHA256SUMS | `f0c50afb6f7bbbdef1c939499f6ce123c1e36c6237ae20595f906a2f2c33f380` |
| runtime-lock.json | `37de72018ab1f543609736b0c547f411388a75326312c2e8c0d4b1f08a4476c6` |

未修改 `release\SyRI_Phase1C_Test_v2`，未覆盖正式 r29，未修改任何正式源码或 Runtime。

## 2. 测试环境

| 项 | 值 |
| --- | --- |
| OS | Windows（同一开发机，**非独立虚拟机**） |
| CPU | Intel Core Ultra 5 225H，14 逻辑核心 |
| 测试方式 | 从 v2 包整体复制到独立目录；最小 PATH；仅调用包内 minimap2.exe / Runtime python.exe |
| PATH | `C:/Windows/System32;C:/Windows` |
| 系统 Python | 未使用 |
| RTools / MSYS2 | 未使用 |
| 项目源码 | 未用于运行（驱动脚本只调用复制包内文件） |
| Phase 1A/1B 开发目录 | 未用于运行 |

环境限制必须保留：这不是新装 Windows 机器验证。

## 3. 测试数据

使用 SyRI v1.8.2 测试套件中的真实 Arabidopsis thaliana 染色体数据（非模拟数据）：

| 项 | Reference | Query |
| --- | --- | --- |
| 文件 | `tair10_chr4.fa.gz` | `ler_chr4.fa.gz` |
| 压缩大小 | 5,062,576 B | 6,525,621 B |
| 序列数 | 1 | 1 |
| 总碱基数 | 18,585,056 | 22,700,724 |

minimap2 参数：

```
minimap2 -cx asm5 --eqx --cs=long -t 4 ref.fa.gz qry.fa.gz -o alignment.paf
```

SyRI 参数：

```
run_syri.py -c alignment.paf -F P -r ref.fa.gz -q qry.fa.gz --prefix real --lf run.log --dir <work>
```

## 4. 性能数据

| 阶段 | 退出码 | 耗时 | 峰值内存 | 输出 |
| --- | --- | --- | --- | --- |
| minimap2 | 0 | 109.29 s | 1,005.7 MB | PAF 20.2 MB |
| SyRI | 0 | 11.14 s | 240.1 MB | `.out` 6.6 MB、`.vcf` 11.7 MB、`.summary` 567 B |
| 合计 | — | 约 120.43 s | — | — |

线程数：4。未采集精确 CPU 使用率；只记录线程数和墙钟时间。该数据为单染色体级真实数据，不代表更大植物基因组性能。

SyRI 日志警告：染色体 ID 不一致（TAIR10 vs Ler），SyRI 自动匹配；生成 `realmapids.txt`。这是预期行为，已在输出中保留。

## 5. 结果质量检查

### 5.1 summary

```
Syntenic regions        21
Inversions               2
Translocations          14
Duplications (ref)       4
Duplications (query)   214
SNPs                 70,061
Insertions            7,131
Deletions             7,094
Highly diverged         815
Tandem repeats            1
```

结果包含共线区、倒位、易位、重复、SNP/Indel 等类别，不是仅“文件存在”。

### 5.2 字段与格式

| 检查 | 结果 |
| --- | --- |
| `.out` 记录数 | 86,610 |
| `.out` 字段数 | 全部为 12 列 |
| `.vcf` 记录数 | 86,498（不含 header） |
| VCF 版本 | `##fileformat=VCFv4.3` |
| VCF contig header | 1 |
| PAF | 由 minimap2 生成，含 `cg:Z:` / `cs:Z:` |

### 5.3 重复运行

在独立目录重新运行 SyRI，输出与首轮逐字节一致：

- `realsyri.out` identical
- `realsyri.summary` identical
- `realsyri.vcf` identical

## 6. 异常测试

| 场景 | 结果 |
| --- | --- |
| 损坏 FASTA | minimap2 rc=0 但索引 0 条序列；SyRI rc=1，traceback（错误明确但非友好提示） |
| 染色体名为 `>1` | minimap2 rc=0；SyRI 输出 “Numerical chromosome id … Exiting.”，但 **rc=0** |
| 输出目录是文件 | SyRI 输出 “is not a valid folder. Exiting.”，但 **rc=0** |
| 超时（5 s） | `TimeoutExpired`，进程终止 |
| 磁盘空间不足 | **未执行**（未安全模拟） |
| 手动中断 | **未执行**（无 GUI/任务管理） |
| Runtime 文件损坏 | 本阶段未在干净副本上改动；Phase 1C 已验证锁哈希/版本不匹配会拒绝 |
| 进程残留 | 超时后未发现 SyRI / minimap2 子进程残留 |
| 临时文件 | 异常运行留下空/部分 PAF 与日志；无自动清理 |

重要风险：SyRI 在部分错误路径上返回 rc=0，仅靠退出码判断会误判成功；后续 GUI/服务层必须检查 stderr 与输出文件完整性。

## 7. 独立部署结论

| 条件 | 结果 |
| --- | --- |
| 不修改 v2 基线 | 通过 |
| 不覆盖正式 r29 | 通过 |
| 不依赖项目源码运行 | 通过 |
| 不依赖 Phase 1A/1B 开发目录运行 | 通过 |
| 最小 PATH 运行 | 通过 |
| 真实植物基因组端到端 | 通过 |
| 输出格式和字段完整 | 通过 |
| 重复运行一致 | 通过 |
| 独立虚拟机 | **未执行**（限制） |
| 精确 CPU 使用率 | **未采集** |
| 大基因组性能 | **未执行** |

## 8. 未解决问题

1. 非独立虚拟机；只能称为“独立复制环境验证”；
2. 精确 CPU 使用率未采集；
3. 更大规模植物基因组未测试；
4. 磁盘空间不足、手动中断未测；
5. SyRI 部分错误路径 rc=0，服务层必须做 stderr/输出校验；
6. 无完整取消语义；
7. pysam/BAM/SAM 未支持；
8. 尚未开发 GUI/任务管理；
9. 未进入正式发布。

## 9. 是否进入 GUI 开发

**满足条件，可以进入 GUI 开发阶段（需批准）**。但 GUI/服务层必须实现：

- 不依赖 rc 单值判断成功，必须检查 stderr、输出文件存在和非空；
- 输出目录冲突保护；
- 超时与进程树清理；
- 错误路径下不覆盖已有结果；
- 向用户展示 SyRI 日志与自动染色体匹配提示。

本阶段完成后停止，不自动进入下一阶段。
