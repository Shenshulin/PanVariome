# SyRI Windows Phase 1E-4：独立测试 EXE 构建与部署验证

日期：2026-12-08  
项目：`D:/syri/PanVariome_Python`  
构建目录：`release\SyRI_Phase1E4_Test`  
验收状态：**PASS WITH LIMITATIONS**

## 0. 结论

独立测试 EXE 构建成功，Runtime 部署完整，打包 Runtime 的四组输入组合与真实计算通过，输出与 Phase 1D-1 基线逐字节一致。

限制：

- 人工鼠标 GUI 未验证；
- 冻结 EXE GUI 驱动的四组任务与 Cancel 未验证；
- 仅验证了打包目录内 Runtime 的实际计算路径；
- `--screenshot` 模式在冻结 EXE 中未生效（入口忽略 argv），未获得导航截图。

未覆盖正式 r29、Phase 1C v2，未修改 spec/Runtime/源码。

## 1. 源码与构建环境

| 项 | 值 |
| --- | --- |
| 源码基线 | Phase 1E-3 最终验收源码 |
| SyRI 后端 | `5c9f9d25f073e25d165fecca3ecddbcbbbba871c2374d6af50da165dbaa5ac76` |
| GUI Service | `cb75bcba221e4ba298b1b5570b42766ea24eed53598a636e71074ab5f4aced1b` |
| GUI 页面 | `59f705e98177f8e01d3bba05f612e3d172421d73d3645983449352cffc70deaf` |
| PyInstaller spec | `418c6d462bb373ae8a74071b1692191c72a1f4beeb65ccfe742fa08a395fab00` |
| Python | 3.12.10 |
| PyInstaller | 6.20.0 |
| 构建命令 | `py -3.12 -m PyInstaller build/windows/panvariome_phase1_2_preview_final.spec --distpath release/SyRI_Phase1E4_Test --workpath build/syri_phase1e4_work --noconfirm` |
| 开始/结束 | 2026-12-08T14:40:49Z / 2026-12-08T14:45:01Z |
| 构建退出码 | 0 |
| 构建日志 | `build/syri_phase1e4_build.log` |

## 2. spec 核查

- 未修改 spec；
- 沿用已验证的 GUI/CLI Analysis + COLLECT；
- SyRI runtime 通过 `_copy_tree` 复制到 `PanVariome/external_tools/syri/runtime`；
- minimap2/DIAMOND/HMMER/MCScanX/OrthoFinder 复制逻辑未变；
- 新页面 `panvariome.gui.pages.syri` 由 main_window 静态导入，`panvariome.integrations.syri` 已在 hiddenimports。

## 3. 构建产物

| 项 | 值 |
| --- | --- |
| 目录 | `release/SyRI_Phase1E4_Test` |
| 体积 | 约 1.1 GB |
| 文件数 | 18,016 |
| GUI EXE | `PanVariome/PanVariome.exe`，SHA256 `dedffa10c279b4e6778fde3732ed73d961fd0e1a2c9e7bdb988d3583fc86c1b2` |
| CLI EXE | `PanVariomeCLI/PanVariomeCLI.exe`，SHA256 `03652e27cec9572ff2e62fe88e6b7ff8cd0526326f181b85938e3030484c8af2` |
| SyRI Runtime | `PanVariome/external_tools/syri/runtime` |
| minimap2 | `PanVariome/external_tools/minimap2` |

## 4. Runtime 与 Qt 部署

| 检查 | 结果 |
| --- | --- |
| SyRI Runtime lock | `37de72018ab1f543609736b0c547f411388a75326312c2e8c0d4b1f08a4476c6` |
| SyRI Runtime SHA256SUMS | `f0c50afb6f7bbbdef1c939499f6ce123c1e36c6237ae20595f906a2f2c33f380` |
| SyRI Runtime 自检 | PASS |
| SyRI 版本 | 1.8.2 |
| Qt `qwindows.dll` | 存在 |
| Qt `qoffscreen.dll` | 存在 |
| Runtime 文件数 | 10,353 |
| Runtime 体积 | 约 368 MB |

打包 Runtime 自检命令与结果：

```
external_tools/syri/runtime/python/python.exe \
  external_tools/syri/runtime/bin/check_runtime.py \
  external_tools/minimap2/bin/minimap2.exe
→ rc=0, overall=PASS
```

## 5. EXE 启动测试

- 以最小 PATH、offscreen 模式启动 `PanVariome.exe`；
- 进程存活 8 秒，未崩溃；
- 日志为空，无启动错误；
- 由于冻结入口 `entry_gui.py` 调用 `gui_main([])`，`--screenshot`/`--page` 参数不会传入 GUI，因此未生成导航截图；
- 未进行人工鼠标点击。

## 6. 四组输入组合验证

使用 Phase 1E-3 已验证的 TAIR10 chr4 / Ler chr4 真实数据，在**打包目录内 Runtime**执行。

| 组合 | Reference | Query | SyRI rc | `.out` 大小 |
| --- | --- | --- | --- | --- |
| A | Project Genome | Project Genome | 0 | 6,842,829 |
| B | External FASTA | External FASTA | 0 | 6,842,829 |
| C | Project Genome | External FASTA | 0 | 6,842,829 |
| D | External FASTA | Project Genome | 0 | 6,842,829 |

- Reference：中文路径 FASTA；
- Query：空格路径 FASTA；
- 一次打包 minimap2 生成 PAF，20,203,463 B；
- 四组 SyRI 均 rc=0。

**说明**：这是“打包 Runtime + 打包 minimap2”的四组路径验证，不是用鼠标在冻结 GUI 中逐组点击。

## 7. 输出一致性

| 文件 | 四组 |
| --- | --- |
| `alignment.paf` | 与 Phase 1D-1 基线相同 |
| `.out` | 四组均与基线逐字节一致 |
| `.vcf` | 四组均与基线逐字节一致 |
| `.summary` | 四组均与基线逐字节一致 |

基线：`dev/syri_phase1d1_clean/work/realsyri.*`。

## 8. 中文与空格路径

- Reference：`dev/syri_phase1e2/external 中文 路径/拟南芥_参考.fa`；
- Query：`dev/syri_phase1e2/external path with spaces/ler chr4.fa`；
- 打包 Runtime 四组全部成功，说明中文/空格路径在部署 Runtime 中可用。

## 9. 取消测试

| 场景 | 状态 |
| --- | --- |
| 源码级 GUI Cancel（Phase 1E-3） | 通过：CANCELLED，进程树终止，无结果提交 |
| 打包 EXE GUI Cancel | **NOT VERIFIED** |
| 打包 EXE minimap2 阶段取消 | **NOT VERIFIED** |
| 打包 EXE SyRI 阶段取消 | **NOT VERIFIED** |

原因：当前环境不能对冻结 GUI 做鼠标/UI 自动化操作，不能用 offscreen 源码入口替代 EXE GUI 取消验证。

## 10. 人工鼠标 GUI

**NOT VERIFIED**。

未完成：

- 鼠标打开 `Minimap2 + SyRI Analysis` 页面；
- 鼠标切换 Project/External；
- 鼠标选择 Reference/Query；
- 鼠标 Run/Cancel；
- 鼠标查看日志与结果表。

## 11. 保护文件核查

| 项 | SHA256 | 状态 |
| --- | --- | --- |
| 正式 r29 GUI | `1f0175e2520b0145397012fd6ea13969e6201bb9613b3f483495253012805127` | 未变 |
| Phase 1C v2 GUI | `c17ed06a0a7ca62d1e815202d05053fb0b79b4ca551226d448fad305ec7a9` | 未变 |
| spec | `418c6d462bb373ae8a74071b1692191c72a1f4beeb65ccfe742fa08a395fab00` | 未变 |
| Phase 1D-1 基线目录 | 本阶段未写入 | 未变（本阶段未修改） |

## 12. 遗留问题

1. 冻结 EXE 的人工鼠标验证未完成；
2. 冻结 EXE GUI 驱动的四种输入组合未验证；
3. 冻结 EXE 的 Cancel 未验证；
4. `--screenshot` 在冻结入口失效，需后续决定是否支持；
5. 测试项目 `project.json` 中 DNA 路径为相对路径；本次用绝对路径验证打包 Runtime，GUI 从项目根启动时应可解析，但跨工作目录场景未验证；
6. 未构建正式发布，不切换正式版本。

## 13. 最终结论

**PASS WITH LIMITATIONS**

核心构建、Runtime 部署、四组真实计算与 Phase 1D-1 基线一致性通过；但人工鼠标 GUI、冻结 EXE GUI 驱动的输入组合和取消场景未验证。

因此：

- 测试 EXE 可以交付用于人工验证；
- **不允许直接进入正式发布**；
- 下一步应由人工在 Windows 桌面上完成鼠标验收，或批准补充 GUI 自动化方案。
