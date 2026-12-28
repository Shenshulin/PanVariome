"""B1 Family QC 测试的共享夹具辅助（非测试用例；原 PySide6 面板测试已随 Qt 移除）。"""

from __future__ import annotations

from panvariome.gui import services_project_b1 as b1

FORWARD_HEADER = (
    "Species\tGenome_ID\tGene_ID\tProtein_ID\tFamily\tRBH_Status\t"
    "Alignment_Length\tIdentity\tE_value\n"
)
MEMBERS_HEADER = (
    "Species\tGenome_ID\tGene_ID\tProtein_ID\tFamily\tRBH_Status\t"
    "Alignment_Length\n"
)


def _build_run(root, run_id: str, *, families=("F3H",), genomes=("G1", "G2")) -> str:
    """构造一个含真实 family_members 产物的 B1 任务式运行（供 QC 测试复用）。"""
    payload = b1.build_b1_family_genome_tasks(
        root, list(families), list(genomes), run_id=run_id)
    created_at = "2026-12-05T10:00:00+00:00"
    payload["created_at"] = created_at
    rows_spec = (
        ("p1", "Strict_RBH", 50),
        ("p2", "Non_RBH_NonFamily", 60),
        ("p3", "Non_RBH_Family", 300),
    )
    for row in payload["tasks"]:
        fam = row["family_id"]
        gid = row["genome_id"]
        task_root = (b1.ProjectPaths(root).run_root(run_id) / "families" / fam / gid)
        results = task_root / "results"
        refs = task_root / "references" / fam
        (refs / "work" / "blast").mkdir(parents=True, exist_ok=True)
        results.mkdir(parents=True, exist_ok=True)

        (results / "sequence_hits.tsv").write_text(
            FORWARD_HEADER + "".join(
                f"{gid}\t{gid}\tg_{pid}\t{pid}\t{fam}\t{rbh}\t{aln}\t95.0\t1e-30\n"
                for pid, rbh, aln in rows_spec
            ), encoding="utf-8")
        (refs / "family_members.tsv").write_text(
            MEMBERS_HEADER + "".join(
                f"{gid}\t{gid}\tg_{pid}\t{pid}\t{fam}\t{rbh}\t{aln}\n"
                for pid, rbh, aln in rows_spec
            ), encoding="utf-8")
        (refs / "family_members.fasta").write_text(
            f">p1\n{'M' * 50}\n>p2\n{'K' * 60}\n>p3\n{'R' * 300}\n",
            encoding="utf-8")
        (refs / "work" / "blast" / f"{gid}.reverse.tsv").write_text(
            "p1\tAT1G51680\t90.0\t50\t50\t50\t100\t1e-30\t200\n"
            "p2\tAT2G37040\t80.0\t60\t60\t60\t100\t1e-20\t150\n",
            encoding="utf-8")

        row["status"] = "success"
        row["finished_at"] = created_at
        row["result_dir"] = str(results)
    b1._save_batch(root, run_id, payload)
    b1.write_b1_run_info(root, {
        "schema_version": 1, "kind": "B1Batch", "run_id": run_id,
        "status": "completed", "created_at": created_at,
        "completed_at": created_at, "error": None})
    return run_id
