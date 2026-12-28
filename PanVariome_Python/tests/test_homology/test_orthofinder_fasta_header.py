"""Phase 1.7：OrthoFinder staging FASTA header 标准化测试。"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from panvariome.integrations import orthofinder_input as of_input
from panvariome.integrations.orthofinder_exceptions import InputValidationError

WESTAR_HEADERS = [
    ">BnaA01T0021000WE  locus=westarv0_A01:1372829:1375291:- [translate_table: standard]",
    ">BnaA01T0094000WE  locus=westarv0_A01:6251205:6252627:+ [translate_table: standard]",
    ">BnaA01T0142400WE  locus=westarv0_A01:10984861:10991087:+ [translate_table: standard]",
    ">BnaA01T0147900WE  locus=westarv0_A01:11707514:11709197:- [translate_table: standard]",
    ">BnaA01T0242500WE  locus=westarv0_A01:27207649:27209206:+ [translate_table: standard]",
]
WESTAR_IDS = [
    "BnaA01T0021000WE", "BnaA01T0094000WE", "BnaA01T0142400WE",
    "BnaA01T0147900WE", "BnaA01T0242500WE",
]


def write_fasta(path: Path, records: list[tuple[str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f">{h}\n{s}\n" for h, s in records), encoding="utf-8")
    return path


def parse_staged(path: Path) -> tuple[list[str], list[str], list[str], list[str]]:
    return of_input._parse_fasta(path)  # type: ignore[attr-defined]


def test_header_only_gene_id() -> None:
    assert of_input.normalize_fasta_header(">gene001") == "gene001"


def test_header_single_space_description() -> None:
    assert of_input.normalize_fasta_header(">gene001 description=test") == "gene001"


def test_header_multiple_spaces_locus() -> None:
    assert of_input.normalize_fasta_header(
        ">gene002   locus=chrA01:100-200:+") == "gene002"


def test_header_tab_annotation() -> None:
    assert of_input.normalize_fasta_header(">gene003\t[annotation]") == "gene003"


def test_header_mixed_annotations() -> None:
    assert of_input.normalize_fasta_header(
        ">\tgene004  desc=x\tlocus=y:1-2:+ [translate_table: standard]") == "gene004"


def test_westar_five_headers_regression() -> None:
    assert [of_input.normalize_fasta_header(h) for h in WESTAR_HEADERS] == WESTAR_IDS


def test_empty_header_rejected() -> None:
    with pytest.raises(InputValidationError, match="缺少 gene ID"):
        of_input.normalize_fasta_header(">")
    with pytest.raises(InputValidationError, match="缺少 gene ID"):
        of_input.normalize_fasta_header(">   \t ")


def test_empty_fasta_rejected(tmp_path: Path) -> None:
    empty = tmp_path / "empty.fa"
    empty.write_text("", encoding="utf-8")
    with pytest.raises(InputValidationError, match="空文件|没有任何序列"):
        of_input.prepare_inputs([empty, write_fasta(tmp_path / "ok.fa", [("g", "ACDE")])],
                                tmp_path / "stage")


def test_standardized_duplicate_id_rejected(tmp_path: Path) -> None:
    a = write_fasta(tmp_path / "A.fa", [
        ("gene001 description=A", "MKKLL"),
        ("gene001 description=B", "MAAAA"),
    ])
    b = write_fasta(tmp_path / "B.fa", [("g2", "ACDE")])
    with pytest.raises(InputValidationError) as exc:
        of_input.prepare_inputs([a, b], tmp_path / "stage", species_names=["SpA", "SpB"])
    text = str(exc.value)
    assert "SpA" in text
    assert "gene001" in text
    assert str(a) in text
    assert "第 1 条与第 2 条" in text


def test_multiline_sequence_preserved_and_original_unchanged(tmp_path: Path) -> None:
    original = (
        ">gene001  locus=chr1:1-9:+\n"
        "ACDE\n"
        "FGHI\n"
        ">gene002 [annotation]\n"
        "mkllpq\n"
    )
    a = tmp_path / "A.fa"
    a.write_text(original, encoding="utf-8")
    a_bytes = a.read_bytes()
    b = write_fasta(tmp_path / "B.fa", [("other", "WYVV")])

    species = of_input.prepare_inputs([a, b], tmp_path / "stage",
                                      species_names=["SpA", "SpB"])
    ids, seqs, headers, _ = parse_staged(species[0].staged_fasta_path)

    assert ids == ["gene001", "gene002"]
    assert seqs == ["ACDEFGHI", "mkllpq"]
    assert headers == ["gene001", "gene002"]
    assert a.read_bytes() == a_bytes
    assert "locus" not in species[0].staged_fasta_path.read_text(encoding="utf-8")


def test_different_species_standardized_independently(tmp_path: Path) -> None:
    a = write_fasta(tmp_path / "A.fa", [
        ("gene001 desc=A", "ACDE"), ("shared locus=x:1-2:+", "MKLL")])
    b = write_fasta(tmp_path / "B.fa", [
        ("gene001 desc=B", "WYVV"), ("shared locus=y:3-4:-", "PQRS")])
    species = of_input.prepare_inputs([a, b], tmp_path / "stage",
                                      species_names=["SpA", "SpB"])
    manifest = json.loads((tmp_path / "stage" / "input_manifest.json").read_text(encoding="utf-8"))
    assert {s["species_id"]: s["gene_ids"] for s in manifest["species"]} == {
        "SpA": ["gene001", "shared"], "SpB": ["gene001", "shared"]}
    for s in species:
        assert all(line.startswith(">") and " " not in line for line in
                   s.staged_fasta_path.read_text(encoding="utf-8").splitlines()
                   if line.startswith(">"))


def test_manifest_keeps_original_headers_and_standardized_headers(tmp_path: Path) -> None:
    a = write_fasta(tmp_path / "A.fa", [("gene001  locus=x:1-2:+", "ACDE")])
    b = write_fasta(tmp_path / "B.fa", [("g2", "MKLL")])
    of_input.prepare_inputs([a, b], tmp_path / "stage", species_names=["SpA", "SpB"])
    manifest = json.loads((tmp_path / "stage" / "input_manifest.json").read_text(encoding="utf-8"))
    first = manifest["species"][0]
    assert first["gene_ids"] == ["gene001"]
    assert first["standardized_headers"] == [">gene001"]
    assert first["headers"] == ["gene001  locus=x:1-2:+"]

pytestmark = pytest.mark.homology
