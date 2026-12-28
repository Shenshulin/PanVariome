"""示例数据集的守门测试。

这套数据是「新用户第一次点加载示例数据」的唯一入口，一旦 ID 对不上或
CDS 长度与蛋白长度不自洽，用户看到的就是一句 `id_mismatch` 报错。
所以这里既查结构自洽性，也真跑一次清洗并把关键数字钉死。
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
EX = ROOT / "data" / "examples" / "module_b"
GFF = EX / "example.gff3"
PEP = EX / "example.proteins.fasta"
META = EX / "metadata.json"


# =============================================================================
# 结构自洽
# =============================================================================
def _parse_gff() -> list[dict[str, str]]:
    rows = []
    for line in GFF.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        assert len(parts) == 9, f"不是 9 列：{line}"
        attrs = dict(
            kv.split("=", 1) for kv in parts[8].split(";") if "=" in kv
        )
        rows.append({"chrom": parts[0], "feat": parts[2].lower(),
                     "start": parts[3], "end": parts[4], "strand": parts[6],
                     "attr": parts[8], **attrs})
    return rows


def _parse_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    key = ""
    buf: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if key:
                seqs[key] = "".join(buf)
            key = line[1:].split()[0]
            buf = []
        elif line.strip():
            buf.append(line.strip())
    if key:
        seqs[key] = "".join(buf)
    return seqs


@pytest.fixture(scope="module")
def parts():
    rows = _parse_gff()
    genes = [r for r in rows if r["feat"] == "gene"]
    mrnas = [r for r in rows if r["feat"] == "mrna"]
    cds = [r for r in rows if r["feat"] == "cds"]
    prot = _parse_fasta(PEP)
    meta = json.loads(META.read_text(encoding="utf-8"))
    return genes, mrnas, cds, prot, meta


def test_files_exist():
    for p in (GFF, PEP, META, EX / "README.md",
              EX / "reference" / "family_reference.fasta",
              EX / "reference" / "Pkinase.hmm"):
        assert p.is_file(), p


def test_expected_counts(parts):
    genes, mrnas, cds, prot, meta = parts
    assert len(genes) == 10
    assert len(mrnas) == 12
    assert len(prot) == 12
    assert meta["counts"]["genes"] == 10
    assert meta["counts"]["transcripts"] == 12


def test_every_mrna_has_existing_gene_parent(parts):
    genes, mrnas, _cds, _prot, _meta = parts
    gene_ids = {g["ID"] for g in genes}
    for m in mrnas:
        assert "Parent" in m, m
        assert m["Parent"] in gene_ids, f"{m['ID']} 的 Parent 不存在"


def test_every_cds_has_existing_mrna_parent(parts):
    _genes, mrnas, cds, _prot, _meta = parts
    tx_ids = {m["ID"] for m in mrnas}
    for c in cds:
        assert c["Parent"] in tx_ids, f"CDS 的 Parent 不存在：{c['Parent']}"


def test_every_transcript_has_protein_record(parts):
    """FASTA 必须显式覆盖每条转录本，且不依赖记录顺序。"""
    _genes, mrnas, _cds, prot, _meta = parts
    tx_ids = {m["ID"] for m in mrnas}
    assert tx_ids == set(prot), f"缺少蛋白：{tx_ids - set(prot)}；多出：{set(prot) - tx_ids}"


def test_cds_length_matches_protein_length(parts):
    """CDS 总长必须 = 3 ×（去 `*` 后的蛋白长度）——长度自洽是这份数据的立身之本。"""
    _genes, _mrnas, cds, prot, _meta = parts
    per_tx: dict[str, int] = {}
    for c in cds:
        per_tx[c["Parent"]] = per_tx.get(c["Parent"], 0) + int(c["end"]) - int(c["start"]) + 1

    for tx, seq in prot.items():
        expect = 3 * len(seq.replace("*", ""))
        assert per_tx[tx] == expect, f"{tx}: CDS {per_tx[tx]} bp != 3×{len(seq.replace('*',''))}"


def test_transcript_within_gene_span(parts):
    """转录本区间不能超出所属基因。"""
    genes, mrnas, _cds, _prot, _meta = parts
    span = {g["ID"]: (int(g["start"]), int(g["end"]), g["chrom"]) for g in genes}
    for m in mrnas:
        gs, ge, gchr = span[m["Parent"]]
        assert gchr == m["chrom"]
        assert gs <= int(m["start"]) and int(m["end"]) <= ge


def test_negative_strand_exons_descending():
    """`-` 链外显子按坐标降序书写（GFF3 惯例）。"""
    by_tx: dict[str, list[int]] = {}
    for line in GFF.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        p = line.split("\t")
        if p[2].lower() != "exon":
            continue
        tx = re.search(r"Parent=([^;]+)", p[8]).group(1)
        by_tx.setdefault(tx, []).append(int(p[3]))
    # DEMO01G0030 在负链
    starts = by_tx["DEMO01T0030"]
    # 只有 1 个外显子时也允许（顺序无意义）
    assert starts == sorted(starts, reverse=True)


def test_coverage_matrix_targets_present(parts):
    _genes, _mrnas, _cds, _prot, meta = parts
    cov = meta["coverage_matrix"]
    assert cov["multi_transcript"] == ["DEMO01G0020", "DEMO01G0030"]
    assert "DEMO01G0050" in cov["internal_stop"]
    assert len(cov["pfam_positive"]) == 3


# =============================================================================
# 真跑一次清洗
# =============================================================================
@pytest.fixture(scope="module")
def clean_run(tmp_path_factory):
    from panvariome.homology.workflow import CleanConfig, run_clean

    out = tmp_path_factory.mktemp("demo_clean")
    res = run_clean(CleanConfig(pep=PEP, gff=GFF, out_dir=out, species="DemoBna"))
    return res


def test_clean_succeeds(clean_run):
    assert clean_run.ok, clean_run.error
    assert clean_run.report["matching"]["mode"] == "transcript"


def test_clean_key_numbers(clean_run):
    s = clean_run.stats
    assert clean_run.report["matching"]["n_matched"] == 12
    assert s["n_unmapped"] == 0
    assert s["n_selected"] == 9
    assert s["n_removed"] == 3
    assert s["n_tie_broken"] == 1


def test_clean_longest_transcript_chosen(clean_run):
    """G0020 必须选 147 aa，而不是 90 aa。"""
    import csv

    rows = list(csv.DictReader(
        open(clean_run.files["mapping"], encoding="utf-8"), delimiter="\t"))
    got = {r["Gene_ID"]: r["Transcript_ID"] for r in rows}
    assert got["DEMO01G0020"] == "DEMO01T0020"
    assert got["DEMO01G0030"] == "DEMO01T0030"


def test_clean_removed_reasons(clean_run):
    import csv

    rows = list(csv.DictReader(
        open(clean_run.files["removed"], encoding="utf-8"), delimiter="\t"))
    reasons = {r["Transcript_ID"]: r["Reason"] for r in rows}
    assert reasons["DEMO01T0021"] == "shorter_than_longest"
    assert reasons["DEMO01T0031"] == "tie_lost_by_id_order"
    assert reasons["DEMO01T0050"] == "internal_stop"


def test_cleaned_fasta_removes_terminal_star_keeps_x(clean_run):
    seqs = _parse_fasta(clean_run.files["proteins"])
    assert len(seqs) == 9
    assert "*" not in seqs["DEMO01T0040"]          # 末端终止符被去掉
    assert len(seqs["DEMO01T0040"]) == 536
    assert seqs["DEMO01T0060"].endswith("XXX")     # 模糊码保留
    assert "DEMO01T0050" not in seqs               # 内部终止符未入选


def test_report_written(clean_run):
    assert clean_run.files["report_json"].exists()
    assert clean_run.files["report_html"].exists()


# =============================================================================
# 参考文件
# =============================================================================
def test_reference_family_has_two_real_kinases():
    seqs = _parse_fasta(EX / "reference" / "family_reference.fasta")
    assert set(seqs) == {"AKT1_HUMAN", "SRC_HUMAN"}
    assert len(seqs["AKT1_HUMAN"]) == 480
    assert len(seqs["SRC_HUMAN"]) == 536


def test_pfam_model_is_pkinase():
    txt = (EX / "reference" / "Pkinase.hmm").read_text(encoding="utf-8", errors="replace")
    assert "ACC   PF00069.32" in txt
    assert "GA    31.7 31.7;" in txt
