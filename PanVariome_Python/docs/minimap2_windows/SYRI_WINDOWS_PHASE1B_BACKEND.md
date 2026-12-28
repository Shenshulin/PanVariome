# SyRI Windows Phase 1B：后端服务集成

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
范围：仅后端服务集成；无 GUI、无任务管理、无正式 EXE / spec / 发布目录改动。  
Runtime 基线：`dev\syri_windows_phase1a\runtime`（Phase 1A 已验证）

## 0. 结论

后端服务集成完成并通过验证：

- 新增 SyRI 独立 Runtime 的定位、自检、版本读取、PAF→SyRI 调用、FASTA→minimap2→SyRI 全链路；
- 调用使用参数列表，不经过 shell；显式传入输入/输出/日志路径；
- 默认拒绝覆盖已有输出；
- 3 个后端测试通过；全量回归 1864 passed / 2 known failed / 1 skipped；
- 未修改 GUI、任务管理、PyInstaller spec、正式 EXE、r30 测试包、minimap2 Runtime、B1/B2/OG/SV、MCScanX、OrthoFinder、R/Shiny。

## 1. 修改文件

| 文件 | 变更 |
| --- | --- |
| `src/panvariome/integrations/syri.py` | 从空壳说明替换为实际后端实现 |
| `tests/test_integrations/test_syri_backend.py` | 新增后端测试 |

未修改其他正式模块；未修改 `build/windows/panvariome_phase1_2_preview_final.spec`。

## 2. 提供的接口

`panvariome.integrations.syri`：

- `SyriRuntimeInfo`
- `locate_syri_runtime(runtime_root=None)`
- `check_syri_runtime(runtime_root=None, minimap2=None)`
- `get_syri_version(runtime_root=None)`
- `run_syri_paf(paf, reference, query, out_dir, *, prefix, log_name, runtime_root, timeout, overwrite=False)`
- `validate_syri_outputs(out_dir, prefix)`
- `run_syri_from_fasta(reference, query, out_dir, *, preset, threads, prefix, runtime_root, minimap2, timeout, overwrite=False)`

### 2.1 Runtime 定位

顺序：

1. 显式 `runtime_root`；
2. 环境变量 `PANVAR_SYRI_RUNTIME`；
3. `app_dir()/external_tools/syri/runtime`（冻结态/正式布局）；
4. 开发态回退 `app_dir()/dev/syri_windows_phase1a/runtime`。

绝不回退到系统 PATH 中的 `syri`。Runtime 目录必须同时存在：

```
python/python.exe
bin/run_syri.py
bin/check_runtime.py
syri_src/syri/
```

### 2.2 调用约束

- 使用 `subprocess.run(list[str], ...)`，无 `shell=True`；
- 子进程环境仅保留 `SystemRoot`、系统 PATH、`PYTHONNOUSERSITE=1`；
- 输入、输出、日志路径均为显式参数；
- `run_syri_paf` 默认检查 `<prefix>syri.out/.vcf/.summary`，已存在则拒绝覆盖；
- `run_syri_from_fasta` 先生成 `alignment.paf`，再调用 SyRI；
- 超时抛 `PanVariomeError`，保留退出码/stdout/stderr。

## 3. 测试

`tests/test_integrations/test_syri_backend.py`：3 passed。

| 测试 | 内容 | 结果 |
| --- | --- | --- |
| `test_locate_check_version` | Runtime 定位、自检 PASS、版本 1.8.2 | 通过 |
| `test_run_syri_paf_matches_phase0e_baseline` | 用 Phase 0E 合成 PAF 运行；`.out/.summary/.vcf` 与基线逐字节一致；覆盖保护 | 通过 |
| `test_run_syri_from_fasta` | FASTA → minimap2 → PAF → SyRI，输出完整 | 通过 |

测试输出目录位于 `build/syri_backend_tests/`（工作区），避免 Windows 临时目录权限问题。

## 4. 全量回归

```
1864 passed, 2 failed, 1 skipped
```

2 个失败仍是已知的 OrthoFinder golden 文件缺失：

- `test_sequence_id_mapping_from_golden`
- `test_golden_conversion_gene_integrity_and_og_pipeline`

与 SyRI 后端集成无关。日志：`build/full_syri_backend.log`。

## 5. 交付物

```
src/panvariome/integrations/syri.py
tests/test_integrations/test_syri_backend.py
docs/minimap2_windows/SYRI_WINDOWS_PHASE1B_BACKEND.md
build/full_syri_backend.log
```

Runtime 仍位于 Phase 1A 隔离目录：

```
dev/syri_windows_phase1a/runtime/
```

## 6. 已知限制

1. **仅 PAF+CIGAR**；不包含 pysam/BAM/SAM。
2. **未打包进正式 EXE/spec**：后端模块尚未进入发布包，冻结版需要后续在 spec 中复制 Runtime 并加入 hiddenimports。
3. Runtime 目前不在 `app_dir()/external_tools/syri/runtime`，开发态使用 Phase 1A 回退路径；正式布局需在打包阶段落地。
4. Linux 未验证。
5. 未开发 GUI、任务管理、取消按钮；这些属于后续阶段。
6. 默认输出文件名固定为 `<prefix>syri.out/.vcf/.summary`，与 SyRI v1.8.2 一致。

## 7. 下一步建议

1. 评估是否进入 **Phase 1C：正式打包集成**（把 Runtime 放入 `external_tools/syri/runtime`，spec 复制，测试版 EXE 验证）；
2. 或先做 **Phase 1B-2：服务层接线**（在现有控制器/CLI 中提供命令入口，仍不做 GUI）；
3. GUI 与任务管理留到最后，并且需要单独定义交互与取消语义。

本阶段只完成后端服务集成，未进入 GUI、任务管理或正式 EXE 发布。
