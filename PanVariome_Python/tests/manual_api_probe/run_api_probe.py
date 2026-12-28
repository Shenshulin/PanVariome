"""独立 API 探针入口：FASTA 检查 + InterProScan + SMART（不修改 PanHomo 正式代码）。"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from test_interproscan_api import ProbeReport as IPRScanReport, run as ipr_run  # noqa: E402
from test_smart_api import SmartReport, run_probe as smart_run  # noqa: E402

DEFAULT_FASTA = Path("D:/syri/Bna_westar.b1_proteins.fasta")
STD_AA = set("ACDEFGHIKLMNPQRSTVWY")
SPECIAL_AA = set("BXZJUO")


def inspect_fasta(path: Path, results: Path) -> tuple[str, str]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    heads = [(i, ln) for i, ln in enumerate(lines) if ln.startswith(">")]
    if not heads:
        raise SystemExit(f"FASTA 没有任何 '>' 记录：{path}")
    first_i, first_header = heads[0]
    end = heads[1][0] if len(heads) > 1 else len(lines)
    seq = "".join(lines[first_i + 1:end]).strip().upper()
    chars = set(seq)
    illegal = sorted(chars - STD_AA - SPECIAL_AA)
    special = sorted(chars & SPECIAL_AA)
    seq_id = first_header[1:].split()[0]

    text = (
        f"FASTA: {path}\n"
        f"Total records: {len(heads)}\n"
        f"First sequence ID: {seq_id}\n"
        f"First header: {first_header}\n"
        f"First sequence length: {len(seq)}\n"
        f"Character set (sorted): {''.join(sorted(chars))}\n"
        f"Special amino acid chars present: {''.join(special) if special else '(none)'}\n"
        f"Illegal chars present: {''.join(illegal) if illegal else '(none)'}\n"
        f"First 100 aa: {seq[:100]}\n"
        f"Last 50 aa: {seq[-50:]}\n"
    )
    (results / "fasta_inspection.txt").write_text(text, encoding="utf-8")
    print(text)

    if illegal:
        raise SystemExit(
            "第一条序列含非氨基酸字符：" + "".join(illegal)
            + "；按任务要求停止提交，不替换为虚构序列。")
    if not seq:
        raise SystemExit("第一条序列为空；按任务要求停止提交。")
    return seq_id, seq


def comparison_table(ipr: IPRScanReport, smart: SmartReport) -> str:
    rows = [
        ("API 地址可访问", ipr.connectivity, smart.connectivity),
        ("API 文档/WSDL", "REST 文档（见报告 details）", smart.api_response),
        ("原始 FASTA 序列提交", ipr.raw_sequence_submission, smart.raw_sequence_submission),
        ("Job ID 返回", "PASS" if ipr.job_id else ipr.raw_sequence_submission,
         smart.raw_sequence_submission),
        ("状态查询", ipr.job_status, smart.job_status),
        ("结果下载", ipr.result_download, smart.result_download),
        ("结构域 ID", ipr.domain_annotation, smart.domain_annotation),
        ("结构域起止位置", "PASS" if ipr.details.get("result", {}).get("contains_start_end") else "NOT_TESTED",
         smart.domain_annotation),
        ("结果格式", "json" if ipr.result_download == "PASS" else "NOT_TESTED",
         "NOT_TESTED"),
        ("是否适合 PanHomo 集成",
         "待评估（见交付说明）",
         "NO（未验证原始序列提交）" if smart.raw_sequence_submission.startswith("RAW_SEQUENCE")
         else "NOT_TESTED"),
    ]
    lines = ["| 测试项目 | InterProScan | SMART |", "|---|---|---|"]
    lines += [f"| {a} | {b} | {c} |" for a, b, c in rows]
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, default=DEFAULT_FASTA,
                        help="B1 蛋白 FASTA（默认 D:/syri/Bna_westar.b1_proteins.fasta）")
    parser.add_argument("--probe-only", action="store_true",
                        help="只做连通性/WSDL 检查，不提交任何序列")
    args = parser.parse_args()

    results = HERE / "results"
    results.mkdir(parents=True, exist_ok=True)

    _seq_id, seq = inspect_fasta(args.fasta, results)

    ipr = ipr_run(results, seq, probe_only=args.probe_only)
    (results / "interproscan_report.json").write_text(
        json.dumps(ipr.to_dict(), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    smart = smart_run(results)
    (results / "smart_report.json").write_text(
        json.dumps(smart.to_dict(), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    (results / "api_comparison.md").write_text(
        comparison_table(ipr, smart) + "\n", encoding="utf-8")

    print("\n=== InterProScan report ===")
    print(json.dumps(ipr.to_dict(), ensure_ascii=False, indent=2))
    print("\n=== SMART report ===")
    print(json.dumps(smart.to_dict(), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
