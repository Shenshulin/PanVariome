# Manual API Probe — InterProScan / SMART 独立可行性测试

本目录与 PanHomo 正式业务代码**完全隔离**：

- 不 import `panvariome.homology.*` / `panvariome.integrations.domain_api_client`
- 不修改任何 `src/` 文件、GUI、项目配置、Domain Validation 状态机/缓存
- 只提交 FASTA 第一条真实蛋白质序列，每服务最多一次；不批量、不重试绕过限流

## 测试序列来源

默认文件（当前环境实际位置）：`D:/syri/Bna_westar.b1_proteins.fasta`

> 注意：用户描述为“当前项目目录下”，但该文件实际位于项目根目录
> `D:/syri/PanVariome_Python` 的上一级 `D:/syri`。脚本可用 `--fasta` 覆盖。

## 运行

```powershell
# 1) 检查 FASTA + 连通性 + SMART WSDL（不提交任何序列）
python tests/manual_api_probe/run_api_probe.py --probe-only

# 2) 若要实际提交 InterProScan 单条序列，先设置邮箱（不写死在代码里）
$env:INTERPRO_EMAIL = "your@email.com"
python tests/manual_api_probe/run_api_probe.py
```

- `INTERPRO_EMAIL` 未设置时：InterProScan 只跑连通性，提交阶段标记 `NOT_TESTED_EMAIL_MISSING`。
- InterProScan 返回 temporarily blocked / fair-use：立即停止，不重试。
- 请求超时/连接中断：标记 `SUBMISSION_UNKNOWN`，不自动重提。
- SMART：仅在 WSDL 有效 + SOAP operation 支持原始序列时才提交一次；否则标记对应状态。

## 输出

`tests/manual_api_probe/results/`

- `fasta_inspection.txt`
- `interproscan_report.json`
- `smart_report.json`
- `api_comparison.md`
- `interproscan_result.json`（仅 FINISHED 时）
- `interproscan_submit_response.txt`（原始 HTTP 响应）
