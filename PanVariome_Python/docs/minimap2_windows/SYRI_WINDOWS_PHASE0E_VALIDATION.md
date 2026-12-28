# SyRI Windows Phase 0E：int64_t 跨平台 ABI 修复与完整验证

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
隔离目录：`dev\syri_windows_phase0e\`  
固定版本：SyRI v1.8.2 (`acf72ccf47beffaaeade849fd258827ef24bedf4`)、Python 3.12.10、NumPy 2.5.5、Cython 3.3.2、minimap2 2.31-r1302

## 0. 结论

Phase 0E 在独立副本中**通过 Windows 原生验证**：

- Cython 扩展重新编译成功；
- ABI 最小复现通过（int64 可传入 `apply_TS`）；
- PAF 能被 SyRI 实际解析并生成 `.out/.vcf/.summary`；
- 模拟 DEL/INS/INV 与预期一致；
- 中文、空格、224 字符长路径均通过；
- 重复运行输出一致。

Linux 对照**未执行**（本机无独立 Linux 环境），因此跨平台结论仅基于类型分析，标记为待验证。

## 1. 隔离与保护

- Phase 0B/0C/0D 原始文件、日志、补丁全部保留；
- Phase 0E 使用 `dev/syri_windows_phase0e/`；
- 主验证源码：`dev/syri_windows_phase0e/source_fresh/syri-1.8.2`；
- `source/` 保留为编译过程中被沙箱临时文件清理阻断的副本，作为证据；
- 未修改 PanVariome 源码、正式 EXE、spec、r30、minimap2 Runtime、B1/B2/OG/SV、MCScanX、OrthoFinder、R/Shiny。

## 2. E1：Cython 类型声明审计

扫描 `.pyx`、`.pxd`、`.pxi`，修改前坐标 buffer 声明：

| 文件 | 函数 | 修改前声明 | 输入来源 | 实际 dtype | 处理 |
| --- | --- | --- | --- | --- | --- |
| `synsearchFunctions.pyx` | `apply_TS` | `const long[:]` ×4 | `coordsData.*.values`（pandas） | int64 | 改 `const int64_t[:]` |
| `function.pxd` | `getmeblocks` | `long[:]` ×多个 | `np.array(DataFrame)` | int64 | 改 `int64_t[:]` |
| `inversions.pyx` | `invPath` | `long[:]`、`long[:,:]` | DataFrame / numpy | int64 | 改 `int64_t[:]` |
| `inversions.pyx` | `getProfitable` | `const long[:]` ×多 | DataFrame | int64 | 改 `const int64_t[:]` |
| `inversions.pyx` | 局部 `long[:]` | `long[:]` | `np.zeros/array(dtype=int)` | Windows int32 | 改 int64 声明并把 dtype 改 int64 |
| `tdfunc.pyx` | `getmeblocks2` | `unsigned long[:]` | 坐标数组 | int64/int | 改 `uint64_t[:]` |
| `tdfunc.pyx` | `makeBlocksTree` / `makeBlocksTree_ctx` | `const long[:]` | DataFrame `values` | int64 | 改 `const int64_t[:]` |
| `tdfunc.pyx` | `getProfitableTrans` | `const long[:]` ×多 | DataFrame | int64 | 改 `const int64_t[:]` |
| `tdfunc.pyx` | greedy 系列局部 buffer | `long[:]` / `unsigned long[:]` | numpy 数组 | int32/int64 | 改 int64/uint64 并统一 dtype |

修改后 `grep -rn "long\[:\]"` 在 `pyx/pxd` 中 **无残留坐标 buffer 声明**。

仍保留的 `cpp_map[long, ...]` / `cpp_vec[long]` 共 23 处，是 C++ 容器键/值，不是 NumPy buffer；未做无差别替换。标量 `long` 参数也未改，属于后续风险点（见第 8 节）。

## 3. E2：补丁

保存在 `dev/syri_windows_phase0e/patches/`：

- `0001-windows-cython-module-name.patch`（Phase 0C C1）
- `0002-windows-log-file-lifecycle.patch`（Phase 0C C3）
- `0004-int64-apply_TS.patch`
- `0005-int64-inversions.patch`
- `0006-int64-tdfunc.patch`
- `0007-int64-function.pxd.patch`

所有补丁只作用于 Phase 0E 副本，可用原始文件回滚。

## 4. E3：重新编译

| 项 | 值 |
| --- | --- |
| 编译器 | RTools45 g++ 14.3.0 |
| Python | 3.12.10 |
| NumPy | 2.5.5 |
| Cython | 3.3.2 |
| 命令 | `python setup.py build_ext --inplace --compiler=mingw32` |
| 日志 | `logs/build_ext_fresh.log` |
| 结果 | 退出码 0，6 个 `.pyd` 全部生成 |

新 `.pyd` SHA256（`logs/pyd_sha256_phase0e.txt`）：

```
5d8797e5…399e  findshv
5eee3bcd…5f1b  findsv
bca464b5…fe08  inversions
9471745e…35ad  synsearchFunctions
18aee820…38f9  tdfunc
84fe6998…cf02  writeout
```

导入验证（`logs/final_imports.log`）：6 个扩展全部 OK。

## 5. E3：ABI 最小复现

`logs/abi_after_fix.log`：

```
numpy 2.5.5
int32 FAIL: expected 'const int64_t' but got 'long'
int64 OK: 3
```

- 修复后 int64 正常传入 `apply_TS`；
- int32 现在被拒绝，这是预期结果：Python 层统一使用 int64；
- 不再出现 `expected 'long' but got 'long long'`。

## 6. E4：官方样本 PAF → SyRI

- minimap2：`-cx asm10 --eqx --cs=long -t 4`（asm5 对该样本无记录，Phase 0D 已知）
- SyRI：`-c alignment.paf -F P -r ref.fa -q query.fa --prefix sample --lf run.log`
- 退出码：0
- 输出：`samplesyri.out`、`samplesyri.summary`、`samplesyri.vcf`
- 日志：`logs/e2e2.stderr`、`results/e2e2/samplerun.log`
- **未安装 pysam**，PAF 路线成功，证明 PAF 工作流不加载 pysam。

## 7. E5：模拟结构变异真值对照

测试数据：`test_data/synthetic/`，5 条 8 kb 染色体，随机序列，已知修改。

| 事件 | 预期 | SyRI 输出 | 结论 |
| --- | --- | --- | --- |
| Chr2 DEL | ref 3000–3500，500 bp | `DEL2` ref 3000–3500，500 bp | 一致 |
| Chr3 INS | ref 4000，300 bp | `INS3` ref 3998，query 3998–4298，300 bp | 一致（边界 2 bp） |
| Chr4 INV | ref 2001–4000，2000 bp | `INV8` ref 2001–4000，query 方向反转 4000–2001 | 一致 |
| Chr5 DEL | ref 2000–2200，200 bp | `DEL4` ref 2000–2200，200 bp | 一致 |
| Chr5 INS | ~5000，150 bp | `INS5` ref 5200，query 5000–5150，150 bp | 长度一致；ref 坐标因前序 DEL 偏移 200 bp，可解释 |
| Chr5 INV | ~6000–7000，1000 bp | `INV9` ref 6053–7048，996 bp | 长度差 4 bp（边界/比对裁切），方向一致 |

`summary`：

```
Syntenic regions 7
Inversions 2 (2996 bp)
Insertions 2 (450 bp)
Deletions 2 (700 bp)
```

预期：INV 2 个（2000 + 1000），INS 2 个（300 + 150 = 450），DEL 2 个（500 + 200 = 700）。计数与总长度一致；单个 INV 的 4 bp 差异已记录，未修改算法。

## 8. E6：路径与稳定性

| 场景 | 结果 |
| --- | --- |
| ASCII 路径 | rc=0，生成 `.out/.summary/.vcf` |
| 含空格路径 | rc=0 |
| 中文路径 | rc=0 |
| 224 字符长路径 | rc=0 |
| 不同工作目录 + `--dir` | rc=0，输出写入指定目录 |
| 最小 PATH（仅 System32/Windows） | rc=0，minimap2 与 SyRI 均成功 |
| 默认日志（不传 `--lf`） | rc=0，无 WinError 32；生成 `synsyri.log` |
| 显式 `--lf run.log` | rc=0，生成 `synrun.log` |
| 已存在日志 | rc=0，正常重建 |

重复运行：`ascii1` 与 `ascii2` 的 `synsyri.out`、`synsyri.summary`、`synsyri.vcf` **逐字节一致**。

## 9. E7：Linux 对照

**未执行。** 本机没有独立 Linux 环境；未使用 WSL 冒充。跨平台结论仅基于 `int64_t` 宽度分析，标记为待验证。

## 10. 失败案例

| 失败 | 状态 | 说明 |
| --- | --- | --- |
| 沙箱临时文件清理阻断 Cython 生成 `.cpp` | 已规避 | 使用全新无生成文件副本编译；不是 SyRI 问题 |
| pysam 无 Windows/Python 3.12 wheel | 未解决 | PAF 路线不需要；BAM/SAM 仍需要 |
| 源码归档 SHA256 与 conda recipe 不一致 | 未解决 | 已确认 tag/commit 与解压内容；见 Phase 0D |
| 标量 `long` / `cpp_map[long]` 未改 | 未验证 | 坐标 >2^31 时可能有截断风险，需后续专项 |

## 11. Runtime 部署建议

优先 **独立 Python Runtime**：

- 固定 Python 3.12.10 + NumPy 2.5.5 + Cython 3.3.2；
- 打包 6 个重新编译的 `.pyd`；
- PAF 路线可不安装 pysam；若需要 BAM/SAM，再解决 pysam Windows 安装；
- 调用时显式传 `--lf` 或保留 C3 日志补丁；
- Windows 下所有坐标数组保持 int64，不再转 int32；
- 不建议直接把这个补丁合并进主程序 Python 环境，先以独立 Runtime 验证。

## 12. 验收状态

| 条件 | 结果 |
| --- | --- |
| Cython 扩展重新编译成功 | 通过 |
| ABI 最小复现通过 | 通过 |
| PAF 完整解析并执行 | 通过 |
| SyRI 生成有效结果文件 | 通过 |
| DEL/INS/INV 与预期一致 | 通过（记录 2 bp / 4 bp 边界差异） |
| 中文与空格路径 | 通过 |
| 重复运行可解释且稳定 | 通过 |
| Linux 对照 | 未执行 |

Windows 原生验证通过；跨平台验证未完成。按约束停止，不进入 Phase 1B，不做正式 Runtime 集成。
