"""MCScanX 共线性基因 Ka/Ks（NG86）测试。"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui import services_mcscanx as svc

from test_project_b1 import _multi_project


def _cds_pair() -> tuple[str, str]:
    base = ["GCT"] * 100
    other = list(base)
    for i in range(10):
        other[i] = "GCC"       # synonymous Ala
    for i in range(10, 12):
        other[i] = "GAT"       # nonsynonymous Ala -> Asp
    return "".join(base), "".join(other)


def test_pair_kaks_ng86_equal_length():
    a, b = _cds_pair()
    res = svc._pair_kaks(a, b)
    assert res["Status"] == "ok"
    assert res["Codon_Pairs"] == 100
    assert res["Ka"] > 0 and res["Ks"] > 0
    assert res["Ka_Ks"] == pytest.approx(res["Ka"] / res["Ks"])


def test_pair_kaks_handles_unequal_length_alignment():
    a, b = _cds_pair()
    # remove one codon from b -> requires protein-guided gapped alignment
    b_short = b[:90] + b[93:]
    res = svc._pair_kaks(a, b_short)
    assert res["Status"] in ("ok", "saturated")
    assert res["Codon_Pairs"] > 0


def test_parse_collinearity_pairs(tmp_path):
    path = tmp_path / "G1.collinearity"
    path.write_text(
        "## Alignment 0: score=100.0 e_value=1e-10 N=2 G1__chr1&G1__chr2 plus\n"
        "  0-  0:\tG1__p1\tG2__p2\t1e-50\n"
        "  0-  1:\tG1__p3\tG2__p4\t2e-60\n"
        "## Alignment 1: score=90.0 e_value=1e-08 N=1 G1__chr3&G1__chr4 minus\n"
        "  1-  0:\tG1__p5\tG1__p6\t3e-70\n",
        encoding="utf-8")
    frame = svc.parse_collinearity_pairs(path)
    assert len(frame) == 3
    assert frame["Block_ID"].tolist() == [0, 0, 1]
    assert frame.iloc[0]["Prefix_A"] == "G1__p1"
    assert frame.iloc[2]["Prefix_B"] == "G1__p6"


def test_compute_collinear_kaks_service(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    pids = {}
    for gid in ("G1", "G2"):
        mapping = pd.read_csv(
            root / "genomes" / gid / "prepared" / "gene_protein_map.tsv",
            sep="\t", dtype=str, keep_default_na=False)
        row = mapping.iloc[0]
        pids[gid] = (str(row["Gene_ID"]), str(row["Protein_ID"]))
    a, b = _cds_pair()
    for gid, seq in (("G1", a), ("G2", b)):
        cds = root / "genomes" / gid / "prepared" / "cds.fasta"
        cds.write_text(f">{pids[gid][1]}\n{seq}\n", encoding="utf-8")

    run_dir = root / "runs" / "MCScanX_kaks_test"
    results = run_dir / "results"
    results.mkdir(parents=True)
    (results / "gene_classification.tsv").write_text(
        "Genome\tGene_ID\tProtein_ID\tCode\tClass\n"
        f"G1\t{pids['G1'][0]}\t{pids['G1'][1]}\t4\tWGD/Segmental\n"
        f"G2\t{pids['G2'][0]}\t{pids['G2'][1]}\t4\tWGD/Segmental\n",
        encoding="utf-8")
    (results / "cross.collinearity").write_text(
        "## Alignment 0: score=100.0 e_value=1e-10 N=1 "
        f"G1__chr1&G2__chr1 plus\n"
        f"  0-  0:\tG1__{pids['G1'][1]}\tG2__{pids['G2'][1]}\t1e-50\n",
        encoding="utf-8")

    info = svc.compute_collinear_kaks(root, "MCScanX_kaks_test")
    assert info["ok"] is True
    assert info["n_pairs_total"] == 1
    assert info["n_computed"] == 1
    assert len(info["table"]) == 1
    row = info["table"].iloc[0]
    assert row["Genome_A"] == "G1" and row["Genome_B"] == "G2"
    assert row["Gene_A"] == pids["G1"][0] and row["Gene_B"] == pids["G2"][0]
    assert float(row["Ka"]) > 0 and float(row["Ks"]) > 0
    assert row["Method"] == "NG86" and row["Status"] == "ok"
    assert info["cds_genomes"] == ["G1", "G2"]


def test_compute_collinear_kaks_requires_cds(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    run_dir = root / "runs" / "MCScanX_no_cds"
    results = run_dir / "results"
    results.mkdir(parents=True)
    (results / "gene_classification.tsv").write_text(
        "Genome\tGene_ID\tProtein_ID\tCode\tClass\n"
        "G1\tgene1\tp1\t0\tSingleton\n",
        encoding="utf-8")
    (results / "G1.collinearity").write_text(
        "## Alignment 0: score=100.0 e_value=1e-10 N=1 G1__chr1&G1__chr2 plus\n"
        "  0-  0:\tG1__p1\tG1__p2\t1e-50\n",
        encoding="utf-8")
    with pytest.raises(PanVariomeError, match="CDS FASTA"):
        svc.compute_collinear_kaks(root, "MCScanX_no_cds")


def _family_kaks_fixture(tmp_path):
    from panvariome.gui import services_project_b1_outputs as b1_out

    _c, root, _r, _s, _p = _multi_project(tmp_path)
    a, b = _cds_pair()
    pids = {"G1": {"p1": a, "p2": b}, "G2": {"p3": b, "p4": a}}
    for gid, seqs in pids.items():
        cds = root / "genomes" / gid / "prepared" / "cds.fasta"
        cds.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()),
                       encoding="utf-8")

    run_dir = root / "runs" / "MCScanX_fam_test"
    results = run_dir / "results"
    results.mkdir(parents=True)
    (results / "gene_classification.tsv").write_text(
        "Genome\tGene_ID\tProtein_ID\tCode\tClass\n"
        "G1\tg1\tp1\t4\tWGD/Segmental\n"
        "G1\tg2\tp2\t0\tSingleton\n"
        "G2\tg3\tp3\t3\tTandem\n"
        "G2\tg4\tp4\t1\tDispersed\n",
        encoding="utf-8")
    (results / "cross.collinearity").write_text(
        "## Alignment 0: score=100.0 e_value=1e-10 N=3 G1__chr1&G2__chr1 plus\n"
        "  0-  0:\tG1__p1\tG2__p3\t1e-50\n"
        "  0-  1:\tG1__p1\tG1__p2\t1e-40\n"
        "  0-  2:\tG1__p1\tG2__p3\t1e-30\n"
        "## Alignment 1: score=90.0 e_value=1e-08 N=1 G2__chr1&G1__chr1 minus\n"
        "  1-  0:\tG2__p3\tG1__p1\t2e-20\n",
        encoding="utf-8")

    b1_root = root / "B1_family_out"
    fam_dir = b1_root / "B1Fam_run" / "filtered_candidates" / "FAM1"
    fam_dir.mkdir(parents=True)
    (fam_dir / "FAM1_G1.fa").write_text(">p1\nATGAAA\n", encoding="utf-8")
    (fam_dir / "FAM1_G2.fa").write_text(">p3\nATGAAA\n", encoding="utf-8")
    b1_out.save_b1_output_dir(root, b1_root)
    return root, b1_root


def test_query_family_collinear_kaks_only_family_pairs(tmp_path):
    root, _b1_root = _family_kaks_fixture(tmp_path)
    info = svc.query_family_collinear_kaks(
        root, "MCScanX_fam_test", "B1Fam_run", "FAM1")
    assert info["ok"] is True
    assert info["family"] == "FAM1"
    table = info["table"]
    assert len(table) == 3
    assert list(table.columns) == list(svc.FAMILY_KAKS_COLUMNS)
    assert set(table["Family"]) == {"FAM1"}
    assert set(table["Gene_A"]).isdisjoint({"g2"})
    assert set(table["Gene_B"]).isdisjoint({"g2"})
    assert set(table["Class_A"]) | set(table["Class_B"]) == {"WGD/Segmental", "Tandem"}
    assert info["n_family_members"] == 2
    assert info["n_family_genomes"] == 2
    assert info["n_pairs_mcscanx"] == 4
    assert info["n_pairs_family_raw"] == 3
    assert info["n_pairs_family_unique"] == 1
    assert info["n_computed"] == 3
    assert info["n_saturated"] == 0
    assert info["n_failed"] == 0
    assert info["cds_genomes"] == ["G1", "G2"]
    assert table.iloc[0]["Ka_Ks"] > 0


def test_query_family_collinear_kaks_rejects_all_families_and_missing_family(tmp_path):
    root, _b1_root = _family_kaks_fixture(tmp_path)
    with pytest.raises(PanVariomeError, match="specific family"):
        svc.query_family_collinear_kaks(root, "MCScanX_fam_test", "B1Fam_run", "All families")
    with pytest.raises(PanVariomeError, match="Family filtered directory not found"):
        svc.query_family_collinear_kaks(root, "MCScanX_fam_test", "B1Fam_run", "NOPE")


def test_load_run_prefix_map_legacy_inputs(tmp_path):
    run_dir = tmp_path / "run"
    inputs = run_dir / "inputs"
    inputs.mkdir(parents=True)
    (inputs / "mcscanx_input.id_map.tsv").write_text(
        "Prefix_ID\tGenome\tGene_ID\tProtein_ID\n"
        "G1__p1\tG1\tg1\tp1\n",
        encoding="utf-8")
    mapping = svc._load_run_prefix_map(run_dir)
    assert mapping["G1__p1"] == {"Genome": "G1", "Gene_ID": "g1", "Protein_ID": "p1"}


def test_compute_kaks_cache_hit_force_and_invalidation(tmp_path, monkeypatch):
    import sqlite3

    root, _b1_root = _family_kaks_fixture(tmp_path)
    real_pair = svc._pair_kaks
    calls: list[int] = []

    def counting(seq_a, seq_b):
        calls.append(1)
        return real_pair(seq_a, seq_b)

    monkeypatch.setattr(svc, "_pair_kaks", counting)

    first = svc.compute_collinear_kaks(root, "MCScanX_fam_test")
    assert first["from_cache"] is False
    assert calls
    cache_path = Path(first["cache_path"])
    assert cache_path.name == "collinear_gene_kaks.sqlite"
    assert cache_path.is_file()
    assert not list(cache_path.parent.glob(".collinear_gene_kaks*.tmp"))
    conn = sqlite3.connect(cache_path)
    try:
        tables = {r[0] for r in conn.execute(
            "SELECT name FROM sqlite_master WHERE type='table'")}
        assert {"kaks", "meta"} <= tables
        meta = dict(conn.execute("SELECT key, value FROM meta").fetchall())
        assert "fingerprint" in meta and meta["schema_version"] == "1"
    finally:
        conn.close()

    call_count = len(calls)
    second = svc.compute_collinear_kaks(root, "MCScanX_fam_test")
    assert second["from_cache"] is True
    assert len(calls) == call_count
    assert second["cache_created_at"] == first["cache_created_at"]
    assert second["n_computed"] == first["n_computed"]

    forced = svc.compute_collinear_kaks(root, "MCScanX_fam_test", force=True)
    assert forced["from_cache"] is False
    assert len(calls) > call_count

    # CDS change invalidates fingerprint and triggers recompute
    call_count = len(calls)
    cds = root / "genomes" / "G1" / "prepared" / "cds.fasta"
    cds.write_text(">p1\n" + _cds_pair()[1] + "\n>p2\n" + _cds_pair()[0] + "\n",
                   encoding="utf-8")
    changed = svc.compute_collinear_kaks(root, "MCScanX_fam_test")
    assert changed["from_cache"] is False
    assert len(calls) > call_count


def test_query_family_kaks_reads_whole_run_cache(tmp_path, monkeypatch):
    root, _b1_root = _family_kaks_fixture(tmp_path)
    first = svc.compute_collinear_kaks(root, "MCScanX_fam_test")
    assert first["from_cache"] is False

    def fail_pair(_a, _b):
        raise AssertionError("family query must not recompute Ka/Ks")

    monkeypatch.setattr(svc, "_pair_kaks", fail_pair)
    info = svc.query_family_collinear_kaks(
        root, "MCScanX_fam_test", "B1Fam_run", "FAM1")
    assert info["from_cache"] is True
    assert info["from_full_cache"] is True
    assert len(info["table"]) == 3
    assert info["n_pairs_family_raw"] == 3

    # Family membership changes are applied by filtering, without recompute
    (root / "B1_family_out" / "B1Fam_run" / "filtered_candidates" / "FAM1" /
     "FAM1_G2.fa").unlink()
    info2 = svc.query_family_collinear_kaks(
        root, "MCScanX_fam_test", "B1Fam_run", "FAM1")
    assert info2["from_cache"] is True
    assert info2["n_pairs_family_raw"] == 0
    assert info2["table"].empty


def test_write_kaks_cache_uses_memory_temp_store(tmp_path, monkeypatch):
    import sqlite3

    seen: list[str] = []
    real_connect = sqlite3.connect

    class ConnProxy:
        def __init__(self, conn):
            object.__setattr__(self, "_conn", conn)

        def execute(self, sql, *args, **kwargs):
            seen.append(str(sql))
            return self._conn.execute(sql, *args, **kwargs)

        def executemany(self, sql, *args, **kwargs):
            return self._conn.executemany(sql, *args, **kwargs)

        def __getattr__(self, name):
            return getattr(self._conn, name)

        def __setattr__(self, name, value):
            setattr(self._conn, name, value)

    table = pd.DataFrame([{
        "Block_ID": 0, "Genome_A": "G1", "Gene_A": "g1", "Protein_A": "p1",
        "Genome_B": "G2", "Gene_B": "g2", "Protein_B": "p2",
        "Ka": 0.01, "Ks": 0.05, "Ka_Ks": 0.2, "Codon_Pairs": 100,
        "Method": "NG86", "Status": "ok", "E_value": 1e-10,
        "Source_File": "cross.collinearity",
    }])
    cache_path = tmp_path / "kaks_cache.sqlite"
    with monkeypatch.context() as m:
        m.setattr(svc.sqlite3, "connect", lambda path: ConnProxy(real_connect(path)))
        svc._write_kaks_cache(cache_path, table, {
            "schema_version": 1, "fingerprint": "abc", "created_at": "now",
            "method": "NG86", "run_id": "R", "n_pairs_total": 1,
            "n_pairs_with_cds": 1, "n_computed": 1, "n_saturated": 0,
            "n_failed": 0, "n_skipped_missing_cds": 0,
            "n_skipped_missing_map": 0, "cds_genomes": ["G1", "G2"],
            "missing_cds_genomes": [], "warnings": [],
        })
    assert any("temp_store = MEMORY" in s for s in seen)
    assert any("cache_size = -262144" in s for s in seen)
    assert any("journal_mode = MEMORY" in s for s in seen)
    assert cache_path.is_file()
    assert not list(tmp_path.glob(".kaks_cache.sqlite*.tmp"))
    read, meta = svc._read_kaks_cache(cache_path)
    assert len(read) == 1 and meta["fingerprint"] == "abc"


def test_write_kaks_cache_large_table_round_trip(tmp_path):
    n = 20_000
    table = pd.DataFrame({
        "Block_ID": [i // 100 for i in range(n)],
        "Genome_A": ["G1"] * n,
        "Gene_A": [f"g{i}" for i in range(n)],
        "Protein_A": [f"p{i}" for i in range(n)],
        "Genome_B": ["G2"] * n,
        "Gene_B": [f"h{i}" for i in range(n)],
        "Protein_B": [f"q{i}" for i in range(n)],
        "Ka": [0.01] * n,
        "Ks": [0.05] * n,
        "Ka_Ks": [0.2] * n,
        "Codon_Pairs": [100] * n,
        "Method": ["NG86"] * n,
        "Status": ["ok"] * n,
        "E_value": [1e-10] * n,
        "Source_File": ["cross.collinearity"] * n,
    })
    cache_path = tmp_path / "large_kaks.sqlite"
    svc._write_kaks_cache(cache_path, table, {
        "schema_version": 1, "fingerprint": "large", "created_at": "now",
        "method": "NG86", "run_id": "R", "n_pairs_total": n,
        "n_pairs_with_cds": n, "n_computed": n, "n_saturated": 0,
        "n_failed": 0, "n_skipped_missing_cds": 0,
        "n_skipped_missing_map": 0, "cds_genomes": ["G1", "G2"],
        "missing_cds_genomes": [], "warnings": [],
    })
    read, _meta = svc._read_kaks_cache(cache_path)
    assert len(read) == n
    assert "g0" in set(read["Gene_A"]) and "g19999" in set(read["Gene_A"])
    assert not list(tmp_path.glob(".large_kaks.sqlite*.tmp"))


def _self_genome_fixture(tmp_path):
    _c, root, _r, _s, _p = _multi_project(tmp_path)
    a, b = _cds_pair()
    for gid, seqs in (
        ("G1", {"p1": a, "p2": b}),
        ("G2", {"p3": a, "p4": b}),
    ):
        (root / "genomes" / gid / "prepared" / "cds.fasta").write_text(
            "".join(f">{k}\n{v}\n" for k, v in seqs.items()), encoding="utf-8")
    run_dir = root / "runs" / "MCScanX_self_cache_run1"
    results = run_dir / "results"
    results.mkdir(parents=True)
    (results / "gene_classification.tsv").write_text(
        "Genome\tGene_ID\tProtein_ID\tCode\tClass\n"
        "G1\tg1\tp1\t4\tWGD/Segmental\n"
        "G1\tg2\tp2\t3\tTandem\n"
        "G2\tg3\tp3\t4\tWGD/Segmental\n"
        "G2\tg4\tp4\t3\tTandem\n", encoding="utf-8")
    (results / "cross.collinearity").write_text(
        "## Alignment 0: score=100.0 e_value=1e-10 N=1 G1__chr1&G1__chr2 plus\n"
        "  0-  0:\tG1__p1\tG1__p2\t1e-50\n"
        "## Alignment 1: score=100.0 e_value=1e-10 N=1 G2__chr1&G2__chr2 plus\n"
        "  1-  0:\tG2__p3\tG2__p4\t1e-40\n"
        "## Alignment 2: score=90.0 e_value=1e-08 N=1 G1__chr1&G2__chr1 plus\n"
        "  2-  0:\tG1__p1\tG2__p3\t1e-30\n", encoding="utf-8")
    return root, run_dir


def _clone_self_run(root: Path, run_id: str, *, block_offset: int = 5):
    run_dir = root / "runs" / run_id
    results = run_dir / "results"
    results.mkdir(parents=True)
    src = root / "runs" / "MCScanX_self_cache_run1" / "results"
    (results / "gene_classification.tsv").write_text(
        (src / "gene_classification.tsv").read_text(encoding="utf-8"), encoding="utf-8")
    (results / "run2.collinearity").write_text(
        f"## Alignment {block_offset}: score=100.0 e_value=1e-10 N=1 G1__chr1&G1__chr2 plus\n"
        "  0-  0:\tG1__p1\tG1__p2\t1e-50\n"
        f"## Alignment {block_offset + 1}: score=100.0 e_value=1e-10 N=1 G2__chr1&G2__chr2 plus\n"
        "  1-  0:\tG2__p3\tG2__p4\t1e-40\n"
        f"## Alignment {block_offset + 2}: score=90.0 e_value=1e-08 N=1 G1__chr1&G2__chr1 plus\n"
        "  2-  0:\tG1__p1\tG2__p3\t1e-30\n", encoding="utf-8")
    return run_dir


def test_self_kaks_cache_per_genome_reused_across_runs(tmp_path, monkeypatch):
    root, _run1 = _self_genome_fixture(tmp_path)
    real_pair = svc._pair_kaks
    calls: list[tuple[str, str]] = []

    def counting(a, b):
        calls.append((a[:9], b[:9]))
        return real_pair(a, b)

    monkeypatch.setattr(svc, "_pair_kaks", counting)
    first = svc.compute_collinear_kaks(root, "MCScanX_self_cache_run1")
    assert first["from_cache"] is False
    assert first["self_cache_genomes_hit"] == []
    assert first["self_cache_genomes_miss"] == ["G1", "G2"]
    assert len(calls) == 3
    cache_root = root / "cache" / "mcscanx_kaks" / "self"
    for gid in ("G1", "G2"):
        files = list((cache_root / gid).glob("*/collinear_gene_kaks.sqlite"))
        assert len(files) == 1
        assert first["self_cache_paths"][gid] == str(files[0])

    _clone_self_run(root, "MCScanX_self_cache_run2", block_offset=5)
    calls.clear()
    second = svc.compute_collinear_kaks(root, "MCScanX_self_cache_run2")
    assert second["from_cache"] is False
    assert second["self_cache_genomes_hit"] == ["G1", "G2"]
    assert second["self_cache_genomes_miss"] == []
    # Only cross pair G1__p1-G2__p3 needs computation
    assert len(calls) == 1
    row = second["table"].loc[
        second["table"]["Source_File"] == "run2.collinearity"]
    assert sorted(row["Block_ID"].tolist()) == [5, 6, 7]
    assert set(row["Source_File"]) == {"run2.collinearity"}

    # Change only G1 CDS: G1 self cache miss, G2 self cache still hits
    a, b = _cds_pair()
    (root / "genomes" / "G1" / "prepared" / "cds.fasta").write_text(
        f">p1\n{b}\n>p2\n{a}\n", encoding="utf-8")
    calls.clear()
    third = svc.compute_collinear_kaks(root, "MCScanX_self_cache_run2")
    assert third["self_cache_genomes_hit"] == ["G2"]
    assert third["self_cache_genomes_miss"] == ["G1"]
    # G1 self + cross G1-G2 recomputed; G2 self reused
    assert len(calls) == 2

    # Force recompute bypasses all shared caches
    calls.clear()
    forced = svc.compute_collinear_kaks(
        root, "MCScanX_self_cache_run2", force=True)
    assert forced["self_cache_genomes_hit"] == []
    assert forced["self_cache_genomes_miss"] == ["G1", "G2"]
    assert len(calls) == 3


def test_self_kaks_cache_write_failure_falls_back(tmp_path, monkeypatch):
    root, _run1 = _self_genome_fixture(tmp_path)

    def broken_write(*args, **kwargs):
        raise PanVariomeError("disk denied")

    monkeypatch.setattr(svc, "_write_self_kaks_cache", broken_write)
    info = svc.compute_collinear_kaks(root, "MCScanX_self_cache_run1")
    assert info["ok"] is True
    assert len(info["table"]) == 3
    assert any("Self Ka/Ks cache write failed" in w for w in info["warnings"])
    assert info["self_cache_genomes_miss"] == ["G1", "G2"]


def test_self_kaks_cache_invalid_file_recomputes(tmp_path, monkeypatch):
    root, _run1 = _self_genome_fixture(tmp_path)
    first = svc.compute_collinear_kaks(root, "MCScanX_self_cache_run1")
    g1_cache = Path(first["self_cache_paths"]["G1"])
    g1_cache.write_bytes(b"not a sqlite database")
    real_pair = svc._pair_kaks
    calls: list[int] = []

    def counting(a, b):
        calls.append(1)
        return real_pair(a, b)

    monkeypatch.setattr(svc, "_pair_kaks", counting)
    _clone_self_run(root, "MCScanX_self_cache_run3", block_offset=8)
    info = svc.compute_collinear_kaks(root, "MCScanX_self_cache_run3")
    assert info["self_cache_genomes_hit"] == ["G2"]
    assert info["self_cache_genomes_miss"] == ["G1"]
    assert len(calls) == 2
    assert g1_cache.is_file()
