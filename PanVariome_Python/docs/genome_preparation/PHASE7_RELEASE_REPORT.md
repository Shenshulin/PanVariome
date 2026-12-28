# Phase 7 Genome Preparation + Genome Replacement 正式候选构建报告

日期：2026-12-16
项目目录：`D:\syri\PanVariome_Python`
依据：`docs/genome_preparation/PHASE6_ACCEPTANCE_REPORT.md`

## 1. 结论

**候选版本：Flet_F4_2_59_GenomePrepReplace**

- 独立 Release 目录已生成，未覆盖任何历史 release；
- 正式 EXE 已实际启动并完成独立测试项目 UI 验证；
- Genome Preparation、文件替换、历史、STALE 拦截和恢复均通过；
- 可作为**正式候选版本**，等待人工确认后再决定是否正式替换。

正式候选 EXE：

```text
D:\syri\PanVariome_Python\release\Flet_F4_2_59_GenomePrepReplace\PanVariomeFlet\PanVariomeFlet.exe
```

- 大小：32,024,427 bytes
- SHA256：`4bcffb2a50a477e03fb240be9cf1ddc7cf7ced955be54e9f385478ecb7055c14`
- 候选包大小：约 987 MB（含 external_tools 六个运行时）
- 构建时间：2026-12-16 17:46

## 2. Phase 7.1 Release Preflight 结果

| 检查项 | 结果 |
|---|---|
| Git 状态 | 仓库根 `D:/syri`，分支 `main`，HEAD `fc67113`；工作区存在既有无关变更 `D ../docs/screenshots/local-landing.png`；`PanVariome_Python` 源码当前未被 git 跟踪（`git ls-files PanVariome_Python` 为空），无法提供源码提交哈希 |
| Phase 6 报告对应源码 | Phase 6 报告已存在；本轮为让正式 Flet 入口可验证替换功能，在 `src/panvariome/flet_app/app.py` 的 Genome Collection 补入替换/重跑/历史 UI（复用 Phase 6 已有服务），随后构建候选包 |
| PyInstaller spec | `PanVariomeFlet.spec`，入口 `flet_entry.py`，`pathex=src`，`hiddenimports=['panvariome.flet_app.app']`，`datas=[external_tools]` |
| Runtime 依赖规则 | 沿用历史 F4_2_5x 打包后处理：构建后把 `_internal/external_tools` 移到 EXE 根目录；Flet 客户端 `flet-windows.zip` 从 F4_2_58 缓存复制到 `_internal/flet_desktop/app/`（44,617,688 bytes） |
| 新增 GUI/服务进入 PYZ | 已检查 `build/pyi59_work/PanVariomeFlet/PYZ-00.pyz`：`panvariome.flet_app.app`、`panvariome.gui.services_project`、`services_mcscanx`、`services_project_b1`、`services_project_b2`、`homology.inputs.preparation`、`homology.cleaning.id_mapper` 均存在；Flet UI 新字符串与 `replace_genome_files` 均存在 |
| 新增报告生成路径 | `transcript_statistics.tsv`、`alternative_transcripts.tsv`、`duplicate_proteins.tsv`、`chromosome_id_check.tsv`、`input_fingerprint.json` 在 `<project>/genomes/<gid>/prepared/` 生成 |
| file_history.json | `<project>/genomes/<gid>/file_history.json`，原子写入，替换记录含 old/new path 与 SHA256 |
| SHA256 / input_fingerprint | `input_fingerprint.json` 含四类输入路径、SHA256、stat 与 Preparation 参数；替换/外部修改会触发 STALE |
| STALE.json | 替换已有 prepared 时写入；Preparation 成功后删除；`preparation_is_stale()` 优先读取 |
| project_snapshot / prepared_genomes / mcscanx_genomes | `project_snapshot` 要求 `PREPARED_FILES` 完整；`b1/b2 prepared_genomes` 仅接受 `prepared`；`mcscanx_genomes` 已接入 `project_snapshot` 的 `preparation` 状态 |
| B1/B2 导出拦截 | `export_b1_results` / `export_b2_results` 对 STALE/FAILED 抛错；非 prepared 且无蛋白的 legacy 夹具保持跳过 |
| 历史项目兼容性 | 旧项目无 input_fingerprint 时会重新准备一次；项目 JSON schema 未改；历史 release 与正式 EXE 未改 |
| 动态导入/资源路径 | 新增逻辑静态 import；external_tools 按既有规则复制；未发现新增运行期外部资源遗漏。注意 Flet web 测试模式（非正式桌面运行方式）缺少 `flet_web` 静态资源，见第 6 节 |

## 3. Phase 7.2 独立构建配置

构建命令：

```text
python -m PyInstaller --noconfirm \
  --distpath release\Flet_F4_2_59_GenomePrepReplace \
  --workpath build\pyi59_work \
  PanVariomeFlet.spec
```

构建版本（`build/phase7/versions.json`）：

- Python 3.12.10
- PyInstaller 6.20.0
- Flet 1.1.4
- PySide6 6.8.3
- NumPy 2.4.4
- pandas 3.0.2
- scipy / scikit-learn / biopython：构建宿主主 Python 未安装（随包 SyRI/OrthoFinder Runtime 自带独立环境，EXE 自检通过）

构建日志：

```text
build/phase7/pyinstaller_build.log
```

构建信息：

```text
build/phase7/build_info.json
```

候选包内容：

```text
PanVariomeFlet.exe
_internal/
external_tools/{diamond,hmmer,mcscanx,minimap2,orthofinder,syri}
```

未覆盖历史目录 `Flet_F4_2_53` ~ `Flet_F4_2_58`，未修改正式发布入口。

## 4. Phase 7.3 EXE 实际运行验证

验证方式：在隔离的 `PANVAR_CONFIG_DIR` / `PANVAR_DATA_HOME` 下启动候选 `PanVariomeFlet.exe` 桌面窗口，使用独立测试项目 `build/phase7/live/project`、`build/phase7/live/project_sources` 进行真实 UI 操作；所有测试数据均在 `build/phase7/live` 下，未操作真实 `D:\syri\pathway` 项目。

### 4.1 启动与 Genome Collection

- 程序正常启动，窗口 `PanVariome Flet` 正常出现，Project Overview 正常显示；
- 打开独立测试项目后，Project Overview 与 Genome Collection 显示 G1（DNA/Protein/CDS/GFF3 均 ready，prepared）；
- Genome Collection 显示替换原始文件区域、当前路径、大小、SHA256、最近替换时间与 Preparation 状态。

截图证据：

```text
build/phase7/live/desktop1.png
build/phase7/live/opened_project2.png
build/phase7/live/genome_collection.png
build/phase7/live/genome_scrolled.png
```

### 4.2 单文件替换、历史、STALE、恢复

在 EXE UI 中通过文件选择器选择 `prepared_inputs/new_pep.fa` 并点击 `Replace Protein FASTA`：

- `project.json` 中 `protein_fasta` 更新为绝对路径 `D:\syri\PanVariome_Python\build\phase7\live\prepared_inputs\new_pep.fa`；
- `file_history.json` 新增一条记录，old/new SHA256 正确；
- `prepared/STALE.json` 写入；
- Genome Collection 显示 `STALE（需重新运行 Preparation）`，表格 Preparation 列显示 `stale`；
- 点击 `View Replacement History` 正常显示 old/new 路径与 SHA256 摘要；
- 点击 `Re-run Genome Preparation` 后：`STALE.json` 删除、`preparation_report.json ok=true`、`proteins.fasta` 包含新蛋白 `MKAVLGGHHM`、input_fingerprint 更新为新 Protein SHA256。

证据：

```text
build/phase7/live/after_pick_ok.png
build/phase7/live/after_replace_protein.png
build/phase7/live/history_view.png
build/phase7/live/after_rerun.png
```

实际校验：

```text
STALE.json 存在 -> true（替换后）
STALE.json 存在 -> false（重跑后）
proteins.fasta contains new protein -> true
fingerprint protein_fasta_sha256 = 51664cb596c7b8102c4f1ab5d6bc058469c307da6b4ada335803e8a2bd7ba8c6
```

### 4.3 多文件替换

在 EXE UI 中同时选择 `new_dna.fa` 与 `new_cds.fa`，点击 `Replace Multiple Files`：

- `project.json` 同时更新 DNA 与 CDS 路径，Protein/GFF3 未替换字段保持；
- `file_history.json` 记录变为 2 条，最后一条 `replaced = ['dna_fasta', 'cds_fasta']`；
- STALE 状态出现。

证据：

```text
build/phase7/live/after_multiple.png
```

### 4.4 Preparation 失败保留旧结果与恢复

在 EXE UI 中替换 GFF3 为 `empty.gff3`（仅 `##gff-version 3`）并点击重跑 Preparation：

- 旧 `prepared/proteins.fasta` 保留，替换前后 SHA256 完全相同；
- `preparation_report.json ok=false`，error 为“没有从 ... empty.gff3 读到任何基因”；
- `prepared/STALE.json` 存在，未混入新结果。

随后在 UI 中替换回 `new_g.gff3` 并重跑 Preparation：

- `STALE.json` 删除；
- `preparation_report.json ok=true`；
- `file_history.json` 共 4 条；
- 恢复 `prepared`。

证据：

```text
build/phase7/live/after_prep_fail.png
build/phase7/live/after_recover2.png
```

### 4.5 B1/B2/MCScanX STALE 拦截与恢复

STALE 期间在 EXE UI 中检查：

- **B1 Sequence**：目标 Genome 区域显示“没有 prepared Genome”；
- **B2 Pfam HMM**：目标 Genome 区域显示“没有 prepared Genome”；
- **MCScanX Analysis**：G1 显示未勾选，错误为 `Preparation 状态为 stale（STALE，请重新运行 Preparation）`；
- **OG Analysis**：页面正常打开；
- **Minimap2 + SyRI**：页面正常打开，并明确显示“项目 Genome 只读原始 DNA FASTA，绕过 Preparation”。

恢复 Preparation 后重新打开 MCScanX：G1 恢复为勾选 `G1 (ready)`。

证据：

```text
build/phase7/live/page_b1_check.png
build/phase7/live/page_b2_check.png
build/phase7/live/page_mcscanx_stale2.png
build/phase7/live/page_og_stale2.png
build/phase7/live/page_syri_stale2.png
build/phase7/live/mcscanx_recovered.png
```

### 4.6 四类输入来源在 EXE 中运行 Preparation

独立项目 `build/phase7/live/project_sources`，在 EXE 的 Genome Preparation 页面点击 `Run Preparation`（4 个 Genome 全部勾选），结果：

| Genome | 输入 | report.ok | source_priority |
|---|---|---:|---|
| ProteinOnly | Protein-only | true | `protein_fasta` |
| CdsOnly | CDS-only | true | `cds_fasta` |
| DnaProtein | DNA + GFF3 + Protein | true | `protein_fasta` |
| DnaCds | DNA + GFF3 + CDS | true | `cds_fasta` |

UI 状态全部显示 `prepared`。

证据：

```text
build/phase7/live/prep_sources_done2.png
```

### 4.7 随包依赖与原有功能检查

在候选 EXE 内打开 Settings 自动依赖检测：

```text
依赖自检：13 项正常 · 2 项警告 · 0 项缺失/错误
```

- minimap2 2.31-r1302：OK
- SyRI Runtime 1.8.2：OK（Python 3.12.10，6384 校验文件）
- DIAMOND 2.1.8：OK
- HMMER 3.4 hmmsearch/hmmbuild/hmmpress/hmmstat：OK
- MCScanX / duplicate_gene_classifier：OK
- OrthoFinder Runtime 3.0.1b1（Python 3.12.10、MCL）：OK
- 可选 mafft / famsa：WARN（未安装，可选）

证据：

```text
build/phase7/live/settings_deps.png
build/phase7/live/settings_deps2.png
```

OrthoFinder / SyRI 页面与运行时自检正常；本次 GUI 实测未运行完整生物学计算流程（见剩余风险）。

## 5. 测试日志与截图

- 构建日志：`build/phase7/pyinstaller_build.log`
- 构建版本：`build/phase7/versions.json`
- 构建信息/SHA：`build/phase7/build_info.json`
- 独立测试项目：`build/phase7/live/project/`、`build/phase7/live/project_sources/`
- 测试截图：`build/phase7/live/*.png`（关键截图见上文）
- Phase 6 验收与回归：`docs/genome_preparation/PHASE6_ACCEPTANCE_REPORT.md`

本轮 Flet UI 改动后相关测试：

```text
tests/test_gui/test_flet_app.py  50 passed
```

## 6. 未解决问题与风险

1. **Flet web 测试模式**：设置 `FLET_FORCE_WEB_SERVER=1` 时页面返回 500，原因是正式 spec 未收集 `flet_web` 静态资源；正式桌面模式不受影响（本次全部运行验证使用桌面窗口）。若未来需要 web 模式，需扩展 spec 的 flet_web datas/hiddenimports。
2. **Git 追踪限制**：`PanVariome_Python` 源码当前不在 git 索引中，无法给出本轮源码提交哈希；交付以候选 release 目录和 SHA256 为准。
3. **Flet Genome Collection 顶部 project_label 文案**：从 Project Overview 打开项目后，Genome Collection 顶部按钮旁的项目标签仍显示旧状态/未同步，但数据表、Genome 下拉、文件信息、替换/历史/Preparation 均正常。属于既有文案同步问题，不影响本轮功能验证。
4. **OrthoFinder / SyRI 完整计算**：本轮验证了页面可打开、随包 Runtime/依赖自检通过，未在测试目录运行完整 OrthoFinder 或 SyRI 生物学计算；原有服务/算法未改动，Phase 6 回归与既有测试通过。
5. **历史 prepared**：旧项目无 `input_fingerprint.json` 时首次会重新准备一次，属于预期兼容行为。
6. **外部工具临时目录限制**：全量测试中 DIAMOND/HMMER 在 `C:\Users\...\Temp` 受限，正式回归建议使用 D 盘 basetemp；候选 EXE 运行无此问题（项目数据在 D 盘）。

## 7. 是否正式发布

**尚未正式替换。** 本阶段仅交付独立候选版本：

```text
release\Flet_F4_2_59_GenomePrepReplace\PanVariomeFlet\PanVariomeFlet.exe
```

未修改历史 release，未覆盖正式 EXE，未清理历史版本。请人工确认候选包后再决定是否正式替换。
