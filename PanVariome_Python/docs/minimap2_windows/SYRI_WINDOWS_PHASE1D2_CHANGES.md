# SyRI Phase 1D-2：修改清单与测试证据索引

## 修改文件

| 文件 | 修改前 SHA256 | 修改后 SHA256 | 理由 |
| --- | --- | --- | --- |
| `src/panvariome/integrations/syri.py` | `91a6a673…f890` | `130875d16e07…` | 统一结果状态、输出内容校验、staging/原子提交、进程树清理、染色体匹配诊断、结构化日志 |
| `tests/test_integrations/test_syri_backend.py` | `91126345…d2747a` | `95f9794e…840b28` | 覆盖正常/异常 rc、空 SV、路径/覆盖保护、超时、进程残留、真实错误码捕获 |

Git 状态审计：源码文件未被 Git 跟踪，`git diff` 不可用；以修改前后 SHA256 作为证据。工作区仅有用户已有的 `docs/screenshots/local-landing.png` 删除记录，本阶段未触碰。

## 未修改（禁止范围）

| 项 | 证据 |
| --- | --- |
| `release/B1_MultiFamily_Release/PanVariome/PanVariome.exe` | `1f0175e2520b0145…` |
| `release/SyRI_Phase1C_Test_v2/PanVariome/external_tools/syri/runtime/metadata/runtime-lock.json` | `37de72018ab1f…` |
| `build/windows/panvariome_phase1_2_preview_final.spec` | `418c6d462bb3…` |
| `dev/syri_windows_phase1a/runtime/syri_api.py` | `23c8ba40518f…` |

未修改 B1/B2/OG/SV/MCScanX/OrthoFinder、R/Shiny、minimap2 与 SyRI 算法和参数默认值。

## 测试证据

| 证据 | 路径 |
| --- | --- |
| 修改前哈希 | `build/syri_phase1d2_pre_hashes.txt` |
| 修改后哈希 | `build/syri_phase1d2_post_hashes.txt` |
| SyRI 专项测试 | `py -3.12 -m pytest tests/test_integrations/test_syri_backend.py -q` |
| 全量回归 | `build/full_syri_phase1d2.log` |
| chr4 基线一致性 | `dev/syri_windows_phase1d2/chr4_regression.log` |
| Phase 1D-1 真实数据基线 | `dev/syri_phase1d1_clean/work/realsyri.*`、`run_metrics.json` |
