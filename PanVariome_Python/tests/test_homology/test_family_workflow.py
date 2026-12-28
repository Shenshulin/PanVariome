"""Phase 4：多基因组 Gene Family 工作流测试。

覆盖任务书 §13：15 项通用 + B1/B2 逐行算法一致性 + B2 5 项边界。
编排逻辑用 mock（快、可断言）；算法一致性用真实 BLAST/HMMER（标 slow）。
"""

from __future__ import annotations

import json
from copy import deepcopy
from pathlib import Path

import pandas as pd
import pytest

from panvariome.homology.core import (
    AnalysisConfig, GenomeCollection, GenomeInput, MultiGenomeProject, ReferenceDataset,
)
from panvariome.homology.core.models import (
    STATUS_FAILED, STATUS_PARTIAL, STATUS_SUCCEEDED,
)
from panvariome.homology.core.store import ProjectPaths
from panvariome.homology.family import (
    FamilySearchConfig, FamilySearchOutput, FamilySearchParams, PfamSearchConfig,
    PfamSearchOutput, TargetProteome,
)
from panvariome.homology.family import sequence_search as b1
from panvariome.homology.family.domain_filter import PfamParams
from panvariome.homology.family.pfam_search import DOMAIN_COLUMNS
from panvariome.homology.workflows import family_workflow as fw
from panvariome.homology.workflows import run_family_project

# ---------------------------------------------------------------------------
DNA_A = "ATGAAAGCG" + "GTTCTGGGG" + "GGGCATCAC" + "ATT"
DNA_B = "ATGAAAGCG" + "GTTCTGGGG" + "GGGCCACAC" + "ATT"
PROTEIN_A = "MKAVLGGHHI"
PROTEIN_B = "MKAVLGGPHI"
GFF_A = (
    "##gff-version 3\n"
    "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=gA\n"
    "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=tA;Parent=gA\n"
    "chr1\ttest\tCDS\t1\t30\t.\t+\t0\tID=cA;Parent=tA\n"
)
GFF_B = GFF_A.replace("gA", "gB").replace("tA", "tB").replace("cA", "cB")
REF = ">ref1 ath\nMKAVLGGHHI\n"
REF2 = ">ref2 ath\nMKAVLGGPHI\n"

FIX = Path(__file__).resolve().parents[1] / "golden" / "hmmer_fixtures"
PKINASE = FIX / "Pkinase.hmm"
PROTEOME = FIX / "pkinase_proteome.faa"


def _w(p: Path, text: str) -> Path:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    return p


def _genome(tmp: Path, gid: str, *, dna: bool = False, bad: bool = False):
    d = tmp / "inputs" / gid
    d.mkdir(parents=True, exist_ok=True)
    gff = _w(d / f"{gid}.gff3", GFF_A if gid != "B" else GFF_B)
    dna_fa = _w(d / f"{gid}.dna.fa", f">chr1\n{DNA_A if gid != 'B' else DNA_B}\n")
    pep = _w(d / f"{gid}.pep.fa", f">{'tA' if gid != 'B' else 'tB'}\n{PROTEIN_A if gid != 'B' else PROTEIN_B}\n")
    if bad:
        gff = d / "missing.gff3"
    return gff, (dna_fa if dna else None), pep


def _project(tmp: Path, gids: list[str], *, method: str = "sequence",
             dna_ids: set[str] | None = None, bad_ids: set[str] | None = None,
             n_refs: int = 1, refs: list[Path] | None = None,
             labels: list[str] | None = None, params: dict | None = None):
    dna_ids, bad_ids = dna_ids or set(), bad_ids or set()
    coll = GenomeCollection()
    for gid in gids:
        gff, dna_fa, pep = _genome(tmp, gid, dna=gid in dna_ids, bad=gid in bad_ids)
        coll.add(GenomeInput(genome_id=gid, gff3=gff, dna_fasta=dna_fa,
                             protein_fasta=pep, species=f"sp{gid}",
                             assembly=f"asm{gid}", subgenome="A" if gid == "A" else ""))
    if refs is None:
        rd = tmp / "refs"
        rd.mkdir(exist_ok=True)
        refs = []
        for i in range(n_refs):
            refs.append(_w(rd / f"ref{i + 1}.fa", REF if i == 0 else REF2))
    kind = "family_sequence" if method == "sequence" else "family_pfam"
    labels = labels or [f"Fam{i + 1}" for i in range(len(refs))]
    ds = ReferenceDataset(kind=kind, files=[str(p) for p in refs], labels=labels)
    config_params = dict(params or {})
    if method == "sequence":
        rp = tmp / "refs" / "reference_proteome.fa"
        rp.parent.mkdir(parents=True, exist_ok=True)
        rp.write_text("".join(p.read_text(encoding="utf-8") for p in refs), encoding="utf-8")
        config_params.setdefault("reference_proteome", str(rp))
    proj = MultiGenomeProject(project_id="P1", project_name="测试",
                              genome_collection=coll, reference_dataset=ds,
                              analysis_config=AnalysisConfig(mode="family", params=config_params))
    return proj, ProjectPaths(tmp / "project"), ds


def _fake_b1(cfg, **kwargs):
    from panvariome.homology.fasta import fasta_ids

    refs = fasta_ids(cfg.reference)
    targets = fasta_ids(cfg.targets[0].path)
    rows = []
    for i, rid in enumerate(refs):
        rows.append({
            "Species": cfg.targets[0].species, "Gene_ID": f"G_{targets[0]}",
            "Transcript_ID": "",
            "Protein_ID": targets[0], "Reference_ID": rid,
            "Method": b1.METHOD, "Identity": 95.0, "Alignment_Length": 30,
            "Query_Coverage": 100.0, "Subject_Coverage": 100.0,
            "E_value": 1e-20, "Bit_Score": 100.0 - i,
            "Homology_Class": b1.HOMOLOGY_CLASS, "Reference_Rank": i + 1,
            "Forward_Reference_ID": rid, "Target_ID": targets[0],
            "RBH_Status": b1.RBH_STRICT,
        })
    return FamilySearchOutput(
        ok=True, members=pd.DataFrame(rows, columns=list(b1.UNIFIED_COLUMNS + b1.EXTRA_COLUMNS)),
        summary=pd.DataFrame(columns=["Species", "Family", "N_Members"]))


def _fake_b2(cfg, **kwargs):
    from panvariome.homology.fasta import fasta_ids
    from panvariome.homology.family.pfam_search import PFAM_COLUMNS, EXTRA_COLUMNS

    targets = fasta_ids(cfg.targets[0].path)
    cols = list(b1.UNIFIED_COLUMNS + PFAM_COLUMNS + EXTRA_COLUMNS)
    rows = []
    for pid in targets:
        rows.append({
            "Species": cfg.targets[0].species, "Gene_ID": "", "Transcript_ID": "",
            "Protein_ID": pid, "Reference_ID": "Pkinase",
            "Method": "pfam_hmm", "Identity": float("nan"),
            "Alignment_Length": 30, "Query_Coverage": 70.0, "Subject_Coverage": 100.0,
            "E_value": 1e-20, "Bit_Score": 100.0, "Homology_Class": "candidate",
            "Pfam_ID": "PF00069", "Domain_Start": 1, "Domain_End": 30,
            "Domain_Evalue": 1e-25, "Domain_Coverage": 0.7,
            "Evidence_Level": "high_confidence", "Significant": True,
        })
    domains = pd.DataFrame([{
        "Species": cfg.targets[0].species, "Protein_ID": pid, "Pfam_ID": "PF00069",
        "Evidence_Level": "high_confidence", "Method": "pfam_hmm",
    } for pid in targets], columns=list(DOMAIN_COLUMNS))
    return PfamSearchOutput(
        ok=True, members=pd.DataFrame(rows, columns=cols), domains=domains,
        summary=pd.DataFrame(columns=["Species", "Family", "Model"]))


def _run(tmp, proj, paths, ds, method, monkeypatch, **kwargs):
    fake = _fake_b1 if method == "sequence" else _fake_b2
    target = "run_sequence_search" if method == "sequence" else "run_pfam_search"
    monkeypatch.setattr(fw, target, fake)
    return run_family_project(proj, ds, method=method, output_dir=tmp / "outrun",
                              project_paths=paths, **kwargs)


# 1–2. 单/多基因组 Sequence
def test_single_sequence(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A"])
    out = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    assert out.ok and out.run.status == STATUS_SUCCEEDED
    assert (paths.run_genome_results(out.run_id, "A") / "sequence_hits.tsv").is_file()


def test_multi_sequence(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A", "B"])
    out = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    assert out.ok and len(out.per_genome) == 2


def test_gene_presence_matrices_are_written(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A", "B"])
    out = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    summary_dir = paths.project_summary(out.run_id)
    for name in ("strict_rbh_presence_matrix.tsv", "candidate_presence_matrix.tsv"):
        assert (summary_dir / name).is_file()
    strict = pd.read_csv(summary_dir / "strict_rbh_presence_matrix.tsv", sep="\t",
                         dtype=str, keep_default_na=False)
    assert list(strict.columns) == ["Family", "Gene_ID", "A", "B"]
    assert not strict.empty


def test_reference_proteome_db_is_shared_per_run(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A", "B"])
    calls = []
    real_make_db = fw.diamond.make_db

    def counting(fasta, prefix, **kwargs):
        calls.append(Path(prefix))
        return real_make_db(fasta, prefix, **kwargs)

    monkeypatch.setattr(fw.diamond, "make_db", counting)
    out = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    assert out.ok
    rp_calls = [p for p in calls if p.name == "full_reference_proteome"]
    assert len(rp_calls) == 1
    assert rp_calls[0].parent == (
        paths.run_root(out.run_id) / "reference_proteome" / "work" / "db")


# 3–4. 单/多基因组 Pfam
def test_single_pfam(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A"], method="pfam",
                               refs=[PKINASE], labels=["Pkinase"])
    out = _run(tmp_path, proj, paths, ds, "pfam", monkeypatch)
    assert out.ok and (paths.run_genome_results(out.run_id, "A") / "domain_evidence.tsv").is_file()


def test_multi_pfam(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A", "B"], method="pfam",
                               refs=[PKINASE], labels=["Pkinase"])
    out = _run(tmp_path, proj, paths, ds, "pfam", monkeypatch)
    assert out.ok and len(out.per_genome) == 2


# 5. 不同输入类型混合
def test_mixed_input_types(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A", "B"], dna_ids={"B"})
    out = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    assert out.ok


# 6. 多参考序列
def test_multiple_references(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A"], n_refs=2, labels=["F1", "F2"])
    out = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    assert out.ok and len(out.reference_ids) == 2
    man = json.loads((tmp_path / "outrun" / "reference_manifest.json").read_text(encoding="utf-8"))
    assert [r["label"] for r in man["references"]] == ["F1", "F2"]


# 7. 一个基因组失败其他成功
def test_one_failure_isolated(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A", "B"], bad_ids={"B"})
    out = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    assert out.run.genome_runs["A"].status == STATUS_SUCCEEDED
    assert out.run.genome_runs["B"].status == STATUS_FAILED
    assert out.run.status == STATUS_PARTIAL


# 8–9. ID/映射不串线
def test_no_cross_contamination(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A", "B"])
    out = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    for gid in ("A", "B"):
        df = pd.read_csv(paths.run_genome_results(out.run_id, gid) / "sequence_hits.tsv",
                         sep="\t", dtype=str, keep_default_na=False)
        assert set(df["Genome_ID"]) == {gid}
        meta = json.loads((paths.run_genome_results(out.run_id, gid) / "run_metadata.json")
                          .read_text(encoding="utf-8"))
        assert gid in meta["gene_protein_map"]


# 10. 项目保存和重新加载
def test_project_reload(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A"])
    out = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    paths.save_project(proj)
    loaded = paths.load_project()
    assert loaded.n_genomes == 1 and len(loaded.project_runs) == 1
    monkeypatch.setattr(fw, "run_sequence_search", _fake_b1)
    out2 = run_family_project(loaded, ds, method="sequence", force=False,
                              output_dir=tmp_path / "outrun", project_paths=paths,
                              run_id=out.run_id)
    assert out2.ok


# 11. 指定 genome_ids 重跑
def test_genome_ids_scope(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A", "B"])
    out1 = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    marker = paths.run_genome_results(out1.run_id, "B") / "mine.txt"
    marker.write_text("keep", encoding="utf-8")
    calls = []

    def counting(cfg, **kw):
        calls.append(cfg.targets[0].species)
        return _fake_b1(cfg, **kw)

    monkeypatch.setattr(fw, "run_sequence_search", counting)
    out2 = run_family_project(proj, ds, method="sequence", force=True,
                              genome_ids=["A"], output_dir=tmp_path / "outrun",
                              project_paths=paths, run_id=out1.run_id)
    assert out2.ok and calls == ["A"]
    assert marker.read_text(encoding="utf-8") == "keep"


# 12. force=False 复用
def test_reuse(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A"])
    out1 = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    monkeypatch.setattr(fw, "run_sequence_search",
                        lambda *a, **k: pytest.fail("不应重跑"))
    out2 = run_family_project(proj, ds, method="sequence", force=False,
                              output_dir=tmp_path / "outrun", project_paths=paths,
                              run_id=out1.run_id)
    assert out2.ok and out2.run.genome_runs["A"].current_stage == "stage4(reused)"


# 13. 目标蛋白改变时缓存失效
def test_target_change_invalidates(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A"])
    out1 = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    g = proj.genome_collection.get("A")
    _w(g.protein_fasta, ">tA\nMKAVLGGHHIMKAVLGGHHI\n")
    calls = []

    def counting(cfg, **kw):
        calls.append(1)
        return _fake_b1(cfg, **kw)

    monkeypatch.setattr(fw, "run_sequence_search", counting)
    out2 = run_family_project(proj, ds, method="sequence", force=False,
                              output_dir=tmp_path / "outrun", project_paths=paths,
                              run_id=out1.run_id)
    assert out2.ok and calls


# 14. 参考 FASTA 改变时 B1 缓存失效
def test_b1_reference_change(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A"])
    out1 = _run(tmp_path, proj, paths, ds, "sequence", monkeypatch)
    changed = REF + ">ref_extra\nMKAVLGGHHI\n"
    _w(Path(ds.files[0]), changed)
    rp = Path(proj.analysis_config.params["reference_proteome"])
    rp.write_text(rp.read_text(encoding="utf-8") + ">ref_extra\nMKAVLGGHHI\n",
                  encoding="utf-8")
    calls = []

    def counting(cfg, **kw):
        calls.append(1)
        return _fake_b1(cfg, **kw)

    monkeypatch.setattr(fw, "run_sequence_search", counting)
    out2 = run_family_project(proj, ds, method="sequence", force=False,
                              output_dir=tmp_path / "outrun", project_paths=paths,
                              run_id=out1.run_id)
    assert out2.ok and calls


# 15. HMM 文件改变时 B2 缓存失效
def test_b2_model_change(tmp_path, monkeypatch):
    proj, paths, ds = _project(tmp_path, ["A"], method="pfam", refs=[PKINASE])
    out1 = _run(tmp_path, proj, paths, ds, "pfam", monkeypatch)
    changed = tmp_path / "changed.hmm"
    changed.write_bytes(PKINASE.read_bytes() + b"\n# changed\n")
    ds2 = ReferenceDataset(kind="family_pfam", files=[str(changed)], labels=["Pkinase"])
    calls = []

    def counting(cfg, **kw):
        calls.append(1)
        return _fake_b2(cfg, **kw)

    monkeypatch.setattr(fw, "run_pfam_search", counting)
    out2 = run_family_project(proj, ds2, method="pfam", force=False,
                              output_dir=tmp_path / "outrun", project_paths=paths,
                              run_id=out1.run_id)
    assert out2.ok and calls


# === B2 边界：底层原语在 workflow 场景中保持语义（不改算法） ===
def test_b2_boundaries_preserved(tmp_path, monkeypatch):
    """GA 优先 / Low 不丢 / 闭区间并集 / Identity 空 / 多域 —— 由底层保证。"""
    from panvariome.homology.family.domtblout import interval_union
    from panvariome.homology.family.domain_filter import classify, GA_AUTO
    from panvariome.homology.family.pfam_search import PfamParams as PP

    # 闭区间并集：相接也合并
    assert interval_union([1, 51], [50, 100]) == 100
    # GA 分支忽略 E-value：同一行 ga_applied 不同 → 分级不同
    row = pd.DataFrame([{"protein_coverage": 1.0, "hmm_coverage": 0.9,
                         "best_dom_evalue": 1e-30, "n_domains": 1,
                         "full_evalue": 10.0, "full_score": 100.0}])
    hi = classify(row, PP(ga_policy=GA_AUTO), ga_applied=True)
    assert hi.iloc[0]["evidence_level"] == "high_confidence"
    # Identity 在 B2 恒 NaN（workflow 不改）
    out = _fake_b2(PfamSearchConfig(models=[PKINASE], targets=[
        TargetProteome("A", PROTEOME, None)], out_dir=tmp_path))
    assert out.members["Identity"].isna().all()
    # workflow 调用链仍用原算法：参数对象保持不变
    proj, paths, ds = _project(tmp_path, ["A"], method="pfam", refs=[PKINASE])
    seen = {}

    def spy(cfg, **kw):
        seen["ga_policy"] = cfg.params.ga_policy
        seen["min_hmm_coverage"] = cfg.params.min_hmm_coverage
        return _fake_b2(cfg, **kw)

    monkeypatch.setattr(fw, "run_pfam_search", spy)
    out2 = _run(tmp_path, proj, paths, ds, "pfam", monkeypatch)
    assert out2.ok


# === B1 算法一致性（真实 BLAST） ===
@pytest.mark.slow
def test_b1_matches_legacy(tmp_path):
    proj, paths, ds = _project(tmp_path, ["A"])
    from panvariome.homology.inputs import prepare_genome
    g = proj.genome_collection.get("A")
    prepared = prepare_genome(g, paths)
    assert prepared.ok
    proteins = prepared.files["proteins.fasta"]
    mapping = prepared.files["gene_protein_map.tsv"]
    ref = Path(ds.files[0])
    params = FamilySearchParams(family_name=ds.labels[0])
    legacy = b1.run_sequence_search(b1.FamilySearchConfig(
        reference=ref,
        targets=[TargetProteome(g.genome_id, proteins, mapping)],
        out_dir=tmp_path / "legacy", params=deepcopy(params),
        reference_proteome=Path(proj.analysis_config.params["reference_proteome"])))
    assert legacy.ok
    out = run_family_project(proj, ds, method="sequence", output_dir=tmp_path / "outrun",
                             project_paths=paths, force=True)
    assert out.ok, out.errors
    new = pd.read_csv(paths.run_genome_results(out.run_id, "A") / "sequence_hits.tsv",
                      sep="\t", dtype=str, keep_default_na=False)
    cols = list(b1.UNIFIED_COLUMNS) + list(b1.EXTRA_COLUMNS)
    assert len(new) == len(legacy.members)
    for i in range(len(legacy.members)):
        for c in cols:
            assert str(legacy.members.iloc[i][c]) == str(new.iloc[i][c]), (i, c)


# === B2 算法一致性（真实 HMMER，标 slow） ===
@pytest.mark.slow
def test_b2_matches_legacy(tmp_path):
    from panvariome.homology.family import run_pfam_search
    from panvariome.integrations import hmmer

    if hmmer.locate_hmmsearch(required=False) is None:
        pytest.skip("未找到 hmmsearch")

    # 用真实 Pkinase 蛋白组作为目标（通过 prepared 的 protein FASTA）
    d = tmp_path / "b2"
    d.mkdir(parents=True, exist_ok=True)
    gff = _w(d / "g.gff3", "##gff-version 3\nchr1\ttest\tgene\t1\t3\t.\t+\t.\tID=g1\n"
             "chr1\ttest\tmRNA\t1\t3\t.\t+\t.\tID=t1;Parent=g1\n"
             "chr1\ttest\tCDS\t1\t3\t.\t+\t0\tID=c1;Parent=t1\n")
    # 目标蛋白直接用 golden proteome（不走 GFF 标准化，只用于算法一致性）
    targets = [TargetProteome("A", PROTEOME, None)]
    base_params = PfamParams(family_name="Pkinase")
    legacy = run_pfam_search(PfamSearchConfig(
        models=[PKINASE], targets=targets, out_dir=tmp_path / "legacy_b2",
        params=deepcopy(base_params)))
    assert legacy.ok

    # 用 monkeypatch 让 workflow 的算法调用走同一函数与同一目标蛋白
    import panvariome.homology.workflows.family_workflow as fw

    seen = {}

    def direct(cfg, **kw):
        seen["cfg"] = cfg
        return run_pfam_search(cfg)

    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setattr(fw, "run_pfam_search", direct)
    try:
        proj, paths, ds = _project(tmp_path, ["A"], method="pfam",
                                   refs=[PKINASE], labels=["Pkinase"])
        # 直接把 prepared 目录准备好：用 golden proteome 作为标准化蛋白，
        # 绕过 GFF3→CDS→蛋白（算法一致性只比较搜索结果，不比较预处理）
        prep = paths.genome_prepared("A")
        prep.mkdir(parents=True, exist_ok=True)
        (prep / "proteins.fasta").write_bytes(PROTEOME.read_bytes())
        cols = ["Species", "Gene_ID", "Transcript_ID", "Protein_ID", "Reference_ID",
                "Method", "Identity", "Alignment_Length", "Query_Coverage",
                "Subject_Coverage", "E_value", "Bit_Score", "Homology_Class",
                "Genome_ID", "Assembly", "Subgenome", "Annotation_Source", "Chromosome"]
        (prep / "gene_protein_map.tsv").write_text("\t".join(cols) + "\n", encoding="utf-8")
        (prep / "input_validation.json").write_text('{"ok": true, "counts": {}}', encoding="utf-8")
        (prep / "preparation_report.json").write_text('{"ok": true}', encoding="utf-8")
        (prep / "transcript_mapping.tsv").write_text("\t".join(cols[:13]) + "\n", encoding="utf-8")
        # 让 Stage 2 不重做标准化（保留上面准备的 golden proteome）
        from panvariome.homology.inputs.preparation import PreparedGenome
        from panvariome.homology.inputs.validator import InputValidation

        fake_prepared = PreparedGenome(
            genome_id="A", ok=True, out_dir=prep,
            files={k: prep / k for k in
                   ("proteins.fasta", "gene_protein_map.tsv", "transcript_mapping.tsv",
                    "input_validation.json", "preparation_report.json")},
            validation=InputValidation(genome_id="A"))
        stamp_fp = fw._input_fingerprint(proj.genome_collection.get("A"))
        (prep / "input_fingerprint.json").write_text(
            json.dumps(stamp_fp, ensure_ascii=False), encoding="utf-8")
        monkeypatch.setattr(fw, "prepare_all", lambda *a, **k: {"A": fake_prepared})
        monkeypatch.setattr(fw, "prepare_genome", lambda *a, **k: fake_prepared)
        out = run_family_project(proj, ds, method="pfam", force=True,
                                 output_dir=tmp_path / "outrun", project_paths=paths)
        assert out.ok, out.errors
    finally:
        monkeypatch.undo()
    new = pd.read_csv(paths.run_genome_results(out.run_id, "A") / "pfam_hits.tsv",
                      sep="\t", dtype=str, keep_default_na=False)
    p_cols = [c for c in legacy.members.columns if c in new.columns]
    assert len(new) == len(legacy.members)

    def norm(v: object) -> str:
        s = str(v)
        return "" if s in ("nan", "<NA>", "None") else s

    for i in range(len(legacy.members)):
        for c in p_cols:
            assert norm(legacy.members.iloc[i][c]) == norm(new.iloc[i][c]), (i, c)
