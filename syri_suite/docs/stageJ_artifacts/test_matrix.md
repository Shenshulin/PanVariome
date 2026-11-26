# 全量回归测试矩阵

生成时间：2026-11-10 17:43:00
R：R version 4.6.0 (2026-04-24 ucrt)
项目根：D:\syri\syri_suite

| 测试文件 | 通过 | 失败 | 跳过 | FAIL 行 | 退出码 | 结论 | 耗时(s) | 日志 |
|----------|------|------|------|---------|--------|------|---------|------|
| `test_external_tools.R` | 71 | 0 | 1 | 0 | 0 | PASS | 12.5 | `docs/stageJ_artifacts/logs/test_external_tools.log` |
| `test_hmmer_module.R` | 140 | 0 | 0 | 0 | 5 | PASS（退出时崩溃，环境） | 48 | `docs/stageJ_artifacts/logs/test_hmmer_module.log` |
| `test_i18n.R` | 61 | 0 | NA | 0 | 5 | PASS（退出时崩溃，环境） | 0.8 | `docs/stageJ_artifacts/logs/test_i18n.log` |
| `test_index.R` | 16 | 0 | NA | 0 | 5 | PASS（退出时崩溃，环境） | 1.1 | `docs/stageJ_artifacts/logs/test_index.log` |
| `test_merged.R` | 44 | 0 | NA | 0 | 5 | PASS（退出时崩溃，环境） | 45.1 | `docs/stageJ_artifacts/logs/test_merged.log` |
| `test_og_adapter.R` | 78 | 0 | NA | 0 | 0 | PASS | 2 | `docs/stageJ_artifacts/logs/test_og_adapter.log` |
| `test_og_family.R` | 118 | 0 | 0 | 0 | 0 | PASS | 3.7 | `docs/stageJ_artifacts/logs/test_og_family.log` |
| `test_og_local.R` | 63 | 0 | 1 | 0 | 5 | PASS（退出时崩溃，环境） | 18.8 | `docs/stageJ_artifacts/logs/test_og_local.log` |
| `test_og_task.R` | 36 | 0 | 0 | 0 | 0 | PASS | 42.4 | `docs/stageJ_artifacts/logs/test_og_task.log` |
| `test_og_validate.R` | 67 | 0 | NA | 0 | 0 | PASS | 1.8 | `docs/stageJ_artifacts/logs/test_og_validate.log` |
| `test_pg.R` | 68 | 0 | NA | 0 | 0 | PASS | 1.8 | `docs/stageJ_artifacts/logs/test_pg.log` |
| `test_pg_bridge.R` | 49 | 0 | NA | 0 | 0 | PASS | 0.5 | `docs/stageJ_artifacts/logs/test_pg_bridge.log` |
| `test_query.R` | 80 | 0 | NA | 0 | 5 | PASS（退出时崩溃，环境） | 3.3 | `docs/stageJ_artifacts/logs/test_query.log` |
| `test_real.R` | 31 | 0 | NA | 0 | 5 | PASS（退出时崩溃，环境） | 1.7 | `docs/stageJ_artifacts/logs/test_real.log` |
| `test_stageD_acceptance.R` | 19 | NA | NA | 0 | 0 | PASS | 11.3 | `docs/stageJ_artifacts/logs/test_stageD_acceptance.log` |
| `test_stageG_acceptance.R` | 126 | 0 | 0 | 0 | 5 | PASS（退出时崩溃，环境） | 173.3 | `docs/stageJ_artifacts/logs/test_stageG_acceptance.log` |
| `test_stageH_portable.R` | 37 | 0 | NA | 0 | 0 | PASS | 44.7 | `docs/stageJ_artifacts/logs/test_stageH_portable.log` |

**合计：通过 1104 / 失败 0 / 跳过 2，共 17 个测试文件，用时 6.9 分钟**

> 解析规则：汇总行 + `[FAIL]` 行数双重判定。`跳过` 多为环境相关（远端服务不可达、
> 可选依赖缺失），逐个在对应日志里能看到原因。

## 关于「退出时崩溃，环境」

本机 R 是 4.6.0，而 shiny / bslib / DT / ggplot2 / data.table / RSQLite 等包是按
4.6.1 编译的。凡是 `library(shiny)` 过的 Rscript 进程，在**所有断言跑完、汇总行
已打印之后**的退出收尾阶段会触发访问违规（Windows 退出码 139 / R 的 system2 报 5）。

最小复现（不含本项目任何代码）：

```bat
Rscript -e "library(shiny)"        :: 退出码 139
Rscript -e "cat('hi\n')"           :: 退出码 0
```

所以这类测试判为「断言全过、进程退出时崩」，不计为测试失败；日志里能看到完整的
PASS 行与汇总行。换到 R 4.6.1 运行时（或重装这些包）该现象即消失。
