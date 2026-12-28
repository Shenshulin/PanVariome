"""Phase 6.2：ProjectController / services_project 契约测试。"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from panvariome.core.exceptions import PanVariomeError
from panvariome.gui.controllers import ProjectController
from panvariome.homology.core.store import PREPARED_FILES, ProjectPaths

PROTEIN = "MKAVLGGHHI"
GFF = (
    "##gff-version 3\n"
    "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
    "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
    "chr1\ttest\tCDS\t1\t30\t.\t+\t0\tID=c1;Parent=t1\n"
)


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def _inputs(tmp_path: Path, tag: str = "G1") -> dict[str, Path]:
    d = tmp_path / "inputs" / tag
    gff = _write(d / f"{tag}.gff3", GFF)
    pep = _write(d / f"{tag}.pep.fa", f">t1\n{PROTEIN}\n")
    return {"gff3": gff, "protein_fasta": pep}


def _project(tmp_path: Path, genome_id: str = "G1") -> tuple[ProjectController, Path, dict[str, Path]]:
    root = tmp_path / "project"
    controller = ProjectController()
    controller.create_project("P1", root, "测试项目")
    files = _inputs(tmp_path, genome_id)
    controller.add_genome(genome_id=genome_id, gff3=files["gff3"],
                          protein_fasta=files["protein_fasta"], species="sp",
                          assembly="asm", subgenome="A")
    return controller, root, files


def test_create_project(tmp_path):
    root = tmp_path / "project"
    controller = ProjectController()
    payload = controller.create_project("P1", root, "Demo")
    assert controller.root == root.resolve()
    assert (root / "project.json").is_file()
    data = json.loads((root / "project.json").read_text(encoding="utf-8"))
    assert data["schema"] == "panhomo-project/1"
    assert data["root"] == str(root.resolve())
    assert payload["project"]["project_id"] == "P1"


def test_create_project_rejects_nonempty_directory(tmp_path):
    root = tmp_path / "project"
    root.mkdir()
    _write(root / "user.txt", "keep me")
    with pytest.raises(PanVariomeError, match="非空"):
        ProjectController().create_project("P1", root)


def test_open_project(tmp_path):
    controller, root, _ = _project(tmp_path)
    other = ProjectController()
    payload = other.open_project(root)
    assert payload["project"]["project_id"] == "P1"
    assert other.snapshot().genome_ids() == ["G1"]


def test_save_project(tmp_path):
    controller, root, files = _project(tmp_path)
    controller.add_genome(genome_id="G2", gff3=files["gff3"],
                          protein_fasta=files["protein_fasta"])
    assert controller.save_project()["ok"]
    reloaded = ProjectController().open_project(root)
    assert len(reloaded["project"]["genomes"]) == 2


def test_add_genome(tmp_path):
    controller, _root, _files = _project(tmp_path)
    assert controller.snapshot().genome_ids() == ["G1"]
    row = controller.snapshot().get("G1")
    assert row is not None
    assert row.input_validation == "valid"


def test_duplicate_genome_id_rejected(tmp_path):
    controller, _root, files = _project(tmp_path)
    with pytest.raises(PanVariomeError, match="重复"):
        controller.add_genome(genome_id="G1", gff3=files["gff3"],
                              protein_fasta=files["protein_fasta"])
    assert controller.snapshot().n_genomes == 1


def test_remove_genome_without_results(tmp_path):
    controller, _root, _files = _project(tmp_path)
    assert controller.remove_genome("G1")["ok"]
    assert controller.snapshot().genome_ids() == []


def test_remove_genome_with_results_rejected(tmp_path):
    controller, root, _files = _project(tmp_path)
    prepared = ProjectPaths(root).genome_prepared("G1")
    _write(prepared / "proteins.fasta", ">x\nAAA\n")
    with pytest.raises(PanVariomeError, match="禁止删除"):
        controller.remove_genome("G1")


def test_remove_genome_does_not_delete_disk_data(tmp_path):
    controller, root, _files = _project(tmp_path)
    prepared = ProjectPaths(root).genome_prepared("G1")
    marker = _write(prepared / "marker.txt", "keep")
    with pytest.raises(PanVariomeError):
        controller.remove_genome("G1")
    assert marker.is_file()


def test_invalid_project_rejected(tmp_path):
    root = tmp_path / "bad"
    _write(root / "project.json", "{not json")
    with pytest.raises(PanVariomeError, match="损坏"):
        ProjectController().open_project(root)


def test_invalid_input_rejected(tmp_path):
    controller, _root, files = _project(tmp_path)
    with pytest.raises(PanVariomeError, match="校验失败"):
        controller.add_genome(genome_id="G2", gff3=tmp_path / "missing.gff3",
                              protein_fasta=files["protein_fasta"])


def test_preparation_success(tmp_path):
    controller, root, _files = _project(tmp_path)
    result = controller.prepare(force=True)
    assert result["ok"]
    assert result["results"]["G1"]["ok"]
    directory = ProjectPaths(root).genome_prepared("G1")
    assert all((directory / name).is_file() for name in PREPARED_FILES)
    assert controller.snapshot().get("G1").preparation == "prepared"


def test_preparation_failure_is_structured(tmp_path):
    controller, root, files = _project(tmp_path)
    _write(files["gff3"], "")
    result = controller.prepare(force=True)
    assert not result["ok"]
    assert "G1" in result["errors"]
    assert controller.snapshot().get("G1").preparation == "failed"


def test_one_genome_failure_does_not_corrupt_other(tmp_path):
    controller, root, files = _project(tmp_path)
    second = _inputs(tmp_path, "G2")
    controller.add_genome(genome_id="G2", gff3=second["gff3"],
                          protein_fasta=second["protein_fasta"])
    _write(files["gff3"], "")
    result = controller.prepare(force=True)
    assert result["results"]["G2"]["ok"]
    assert not result["results"]["G1"]["ok"]
    snapshot = controller.snapshot()
    assert snapshot.get("G2").preparation == "prepared"
    assert snapshot.get("G1").preparation == "failed"


def test_project_reload_preserves_genome_list(tmp_path):
    controller, root, files = _project(tmp_path)
    controller.add_genome(genome_id="G2", gff3=files["gff3"],
                          protein_fasta=files["protein_fasta"])
    reloaded = ProjectController()
    reloaded.open_project(root)
    assert reloaded.snapshot().genome_ids() == ["G1", "G2"]


def test_project_root_and_paths_are_consistent(tmp_path):
    controller, root, _files = _project(tmp_path)
    data = json.loads((root / "project.json").read_text(encoding="utf-8"))
    assert data["root"] == str(controller.root)
    assert controller.snapshot().root == str(root.resolve())


def test_no_project_blocks_operations(tmp_path):
    controller = ProjectController()
    with pytest.raises(PanVariomeError, match="尚未"):
        controller.save_project()
    with pytest.raises(PanVariomeError, match="尚未"):
        controller.snapshot()
