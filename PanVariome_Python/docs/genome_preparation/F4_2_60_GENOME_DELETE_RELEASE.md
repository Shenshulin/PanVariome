# F4_2_60 Genome Delete 候选版本

日期：2026-12-16

## 版本

```text
D:\syri\PanVariome_Python\release\Flet_F4_2_60_GenomeDelete\PanVariomeFlet\PanVariomeFlet.exe
```

- 大小：32,027,678 bytes
- SHA256：`ffec7962e93c89b85212b9e5c22b1a539885f89a4d5430be2fbb6e0166289396`
- 构建配置：`PanVariomeFlet.spec`
- 构建日志：`build/phase8/pyinstaller_build.log`
- 构建信息：`build/phase8/build_info.json`

## 新增功能

- Genome Collection 新增 `Remove Genome`。
- 失败/未准备的 Genome 可直接删除；
- 已有 prepared/分析结果的 Genome 需要两次点击确认强制删除；
- 删除时把项目内 `genomes/<Genome_ID>` 归档到：
  `<project>/removed_genomes/<Genome_ID>-<时间>-<随机号>/`
- 不删除用户原始 DNA/Protein/CDS/GFF3 文件；
- 删除后可用相同 `Genome_ID` 重新导入，旧的失败目录不会干扰新导入。

## 验证

构建前测试：

```text
tests/test_gui/test_genome_delete_reimport.py
tests/test_gui/test_flet_app.py
53 passed
```

候选 EXE 桌面实际验证：

- 在独立项目 `build/phase8/live/project` 中打开失败 Genome `G_fail`（Preparation failed）；
- 在 Genome Collection 点击 `Remove Genome`；
- 项目 `genomes` 为空，`genomes/G_fail` 目录已移走；
- `removed_genomes/G_fail-20261216_191517-705b31/` 归档存在；
- `removed_genomes/history.json` 记录删除事件；
- 用户原始 `pep.fa` 文件保留；
- UI 显示“已删除 Genome：G_fail（项目内数据已归档，原始输入文件未删除；可用相同 Genome_ID 重新导入）”。

截图：

```text
build/phase8/live/genome_page.png
build/phase8/live/after_remove.png
```

## 兼容性/说明

- 未覆盖历史 release，未修改正式 EXE。
- 旧版 `Flet_F4_2_59_GenomePrepReplace` 不含删除功能；本版本为新的独立候选目录。
- Flet web 测试模式仍不是正式桌面运行方式；本次验证使用真实桌面窗口。
