# minimap2 Windows Phase 1A：Runtime 正式集成报告

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
阶段范围：Runtime 与工具自检；未开发 GUI，未接入 SyRI，未修改 B1/B2/OG/SV 算法。

## 0. 结论

Phase 1A 已完成并通过受控验证。已验证的 minimap2 2.31-r1302 二进制已复制到项目 `external_tools/minimap2/`，并新增独立定位/自检服务；PyInstaller spec 已能将其复制到 GUI 发布目录。正式发布目录 **未被覆盖**，测试构建使用独立目录 `release/B1_MultiFamily_Release_r30_minimap2_test`。

等待 Phase 1B 批准后再进入 GUI / SyRI 集成。

## 1. 开发前检查

| 检查项 | 结果 |
| --- | --- |
| Phase 0-D 报告 | 存在：`docs/minimap2_windows/MINIMAP2_WINDOWS_PHASE0D_VALIDATION.md` |
| 已验证 EXE | 存在：`dev/minimap2_windows_phase0d/bin/minimap2.exe` |
| SHA256 复核 | 与报告一致 |
| PE 架构 | `pei-x86-64`, `i386:x86-64` |
| DLL 依赖 | 仅 `KERNEL32.dll` + `api-ms-win-crt-*.dll`；无 zlib/winpthread/MSYS2 DLL |
| 正式发布目录 | `release/B1_MultiFamily_Release` 未被覆盖 |
| spec / 工具定位 | 已检查；未改 DIAMOND/HMMER/MCScanX/OrthoFinder 定位逻辑 |

## 2. 新增文件

```text
external_tools/minimap2/
├── bin/minimap2.exe
└── metadata/
    ├── version.json
    ├── LICENSE.txt
    ├── BUILD_INFO.txt
    └── SHA256SUMS

src/panvariome/integrations/minimap2_runtime.py
tests/test_homology/test_minimap2_runtime.py
docs/minimap2_windows/MINIMAP2_WINDOWS_PHASE1A_INTEGRATION.md
```

## 3. 修改文件

| 文件 | 变更 |
| --- | --- |
| `build/windows/panvariome_phase1_2_preview_final.spec` | 新增 `MINIMAP2_DIR` 存在性检查；GUI hiddenimports 增加 `panvariome.integrations.minimap2_runtime`；COLLECT 后复制 `external_tools/minimap2` 到 GUI 发布目录；CLI hiddenimports 也加入该模块，但未复制 CLI 工具目录 |

未修改：OrthoFinder Runtime、DIAMOND、HMMER、MCScanX、B1/B2/OG/SV 算法、R/Shiny、正式发布目录。

## 4. Runtime 目录与哈希

复制的是 Phase 0-D 已验证 EXE，**没有重新编译、没有修改 EXE**。

| 文件 | 说明 |
| --- | --- |
| `external_tools/minimap2/bin/minimap2.exe` | 1,552,647 bytes |
| `.../metadata/version.json` | 版本、上游、tag、commit、SHA256 |
| `.../metadata/LICENSE.txt` | 上游 MIT 许可 |
| `.../metadata/BUILD_INFO.txt` | 编译器、zlib、构建命令、静态链接结论 |
| `.../metadata/SHA256SUMS` | EXE 哈希 |

EXE SHA256：

```
637bbc4b788cb4432f81ccc76573e990a3983f5eb8c4fb1cb7f29bd028a1c961
```

## 5. 定位逻辑

`src/panvariome/integrations/minimap2_runtime.py` 提供：

- `locate_minimap2(root=None)`
- `verify_minimap2(root=None, exe=None)`
- `get_minimap2_version(root=None, exe=None)`
- `build_minimap2_command(reference, query, output, ...)`
- `run_minimap2_version_check(root=None)`

规则：

1. 冻结态：`apppaths.app_dir()` = EXE 所在目录，相对定位 `external_tools/minimap2/bin/minimap2.exe`；
2. 开发态：`apppaths.app_dir()` = 项目根，同样相对定位；
3. `root` 参数可显式指定安装目录，用于冻结包验证；
4. **不做 PATH 回退**，找不到就报错；
5. 执行前校验 SHA256，不匹配直接拒绝；
6. `--version` 必须是 `2.31-r1302`；
7. 命令构造使用 `list[str]`，无 shell 字符串拼接；
8. 子进程环境仅保留系统目录，不依赖 MSYS2/Conda/用户 PATH；
9. 输入路径使用 `Path`，中文、空格、`\` 分隔符均可直接进入参数列表。

## 6. 自检结果

### 开发态

```
locate: D:/syri/PanVariome_Python/external_tools/minimap2/bin/minimap2.exe
version check: ok=True, version=2.31-r1302
```

### 冻结态（r30 测试包）

测试包：`release/B1_MultiFamily_Release_r30_minimap2_test/PanVariome`

```
locate: <测试包>\PanVariome\external_tools\minimap2\bin\minimap2.exe
version check: ok=True, version=2.31-r1302, sha256 匹配
最小 PATH 环境运行 --version: 2.31-r1302
```

r30 测试包内 minimap2 文件：

```
bin/minimap2.exe               1552647
metadata/BUILD_INFO.txt        938
metadata/LICENSE.txt           1140
metadata/SHA256SUMS            107
metadata/version.json          255
```

r30 测试构建产物：

| 项 | SHA256 |
| --- | --- |
| GUI EXE | `ae3e19339bfe5187735dfe48165ff8391afa920bcaf7c160e6e9f009369a6d9b` |
| CLI EXE | `ee44f00a577f3dde65be460d9fd92714558d3c8bfbd90e3101604ca49c5381cc` |

CLI 发布目录未包含 minimap2：当前 CLI 没有 minimap2 命令入口；Phase 1B 若新增 CLI 命令，需要同步复制。

## 7. PyInstaller 变更

spec 中新增：

- `MINIMAP2_DIR = PROJECT_ROOT / "external_tools" / "minimap2"`；
- 构建前检查 `bin/minimap2.exe` 存在；
- GUI hiddenimports 增加 `panvariome.integrations.minimap2_runtime`；
- CLI hiddenimports 同样加入，保证模块可导入；
- `_copy_tree(MINIMAP2_DIR, GUI_DIR / "external_tools" / "minimap2")`。

未改变 DIAMOND / HMMER / MCScanX 复制方式；未改变产物命名和目录结构。

## 8. 验证结果

### 新增测试

`tests/test_homology/test_minimap2_runtime.py`：4 passed。

覆盖：

- 开发态定位；
- `--version` 与 SHA256；
- SHA256 错误时拒绝；
- 无 PATH 回退；
- 中文/空格路径命令构造。

### 全量回归

```
1861 passed, 2 failed, 1 skipped
```

2 个失败仍是 Phase 0 已知的 OrthoFinder golden 文件缺失：

- `test_sequence_id_mapping_from_golden`
- `test_golden_conversion_gene_integrity_and_og_pipeline`

与 Phase 1A 无关。B1/B2/OG/SV/MCScanX/GUI 相关回归均通过。

## 9. 尚未解决的问题

| 项 | 状态 | 说明 |
| --- | --- | --- |
| SyRI 实际解析 | 未解决 | 环境无 SyRI，Phase 1A 明确不开发 SyRI |
| 大植物基因组性能 | 未执行 | Phase 0-D 未测，另行安排 |
| CLI 发布目录 minimap2 | 未纳入 | 当前 CLI 无调用入口；Phase 1B 如需 CLI 命令需同步复制 |
| GUI | 未开发 | Phase 1A 禁止开发 GUI |
| 正式发布目录 | 未更新 | 当前改动只进入源码与独立测试包 |

## 10. 结论

Phase 1A 完成：Runtime 已正式纳入项目源码树，定位和自检服务可用，冻结包可正确找到并运行内置 minimap2。正式发布版尚未更新，SyRI 与 GUI 尚未接入。按约束停止，等待 Phase 1B 批准。
