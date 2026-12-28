"""Phase 1.8：Orthogroups.GeneCount.tsv 空白行格式测试。"""
from __future__ import annotations

import csv
from pathlib import Path

import pytest

from panvariome.integrations.orthofinder_result import normalize_gene_count_tsv

HEADER = "Orthogroup\tSpA\tSpB\tTotal"
ROWS = ["OG0000000\t12\t8\t20", "OG0000001\t10\t9\t19", "OG0000002\t8\t6\t14"]


def write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(text.encode("utf-8"))
    return path


def lines(path: Path) -> list[str]:
    return path.read_bytes().decode("utf-8").replace("\r\n", "\n").replace("\r", "\n").split("\n")


def table(path: Path) -> list[list[str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return [row for row in csv.reader(fh, delimiter="\t") if row]


def test_standard_tsv_unchanged(tmp_path: Path) -> None:
    text = "\n".join([HEADER, *ROWS]) + "\n"
    p = write(tmp_path / "GeneCount.tsv", text)
    before = p.read_bytes()
    result = normalize_gene_count_tsv(p)
    assert result == {"removed": 0, "changed": 0}
    assert p.read_bytes() == before


def test_one_blank_line_after_header_removed(tmp_path: Path) -> None:
    p = write(tmp_path / "GeneCount.tsv", HEADER + "\n\n" + ROWS[0] + "\n")
    result = normalize_gene_count_tsv(p)
    assert result["removed"] == 1
    assert lines(p) == [HEADER, ROWS[0], ""]


def test_multiple_blank_lines_between_rows_removed(tmp_path: Path) -> None:
    p = write(tmp_path / "GeneCount.tsv",
              HEADER + "\n\n\n" + ROWS[0] + "\n\n" + ROWS[1] + "\n")
    result = normalize_gene_count_tsv(p)
    assert result["removed"] == 3
    assert lines(p) == [HEADER, ROWS[0], ROWS[1], ""]


def test_trailing_blank_lines_removed(tmp_path: Path) -> None:
    p = write(tmp_path / "GeneCount.tsv", "\n".join([HEADER, *ROWS]) + "\n\n\n")
    result = normalize_gene_count_tsv(p)
    assert result["removed"] >= 2
    assert lines(p) == [HEADER, *ROWS, ""]


def test_crlf_style_preserved_and_blank_lines_removed(tmp_path: Path) -> None:
    p = write(tmp_path / "GeneCount.tsv", (HEADER + "\r\n\r\n" + ROWS[0] + "\r\n"))
    normalize_gene_count_tsv(p)
    data = p.read_bytes()
    assert b"\r\r\n" not in data
    assert data.count(b"\r\n") == 2
    assert data.decode("utf-8").splitlines() == [HEADER, ROWS[0]]


def test_lf_style_preserved_and_blank_lines_removed(tmp_path: Path) -> None:
    p = write(tmp_path / "GeneCount.tsv", HEADER + "\n\n" + ROWS[0] + "\n")
    normalize_gene_count_tsv(p)
    data = p.read_bytes()
    assert b"\r" not in data
    assert data.decode("utf-8").splitlines() == [HEADER, ROWS[0]]


def test_empty_file_unchanged(tmp_path: Path) -> None:
    p = write(tmp_path / "GeneCount.tsv", "")
    result = normalize_gene_count_tsv(p)
    assert result == {"removed": 0, "changed": 0}
    assert p.read_bytes() == b""


def test_header_only_unchanged(tmp_path: Path) -> None:
    p = write(tmp_path / "GeneCount.tsv", HEADER + "\n")
    before = p.read_bytes()
    result = normalize_gene_count_tsv(p)
    assert result == {"removed": 0, "changed": 0}
    assert p.read_bytes() == before


def test_empty_fields_are_kept(tmp_path: Path) -> None:
    row = "OG0000009\t\t3\t3"
    p = write(tmp_path / "GeneCount.tsv", HEADER + "\n\n" + row + "\n")
    normalize_gene_count_tsv(p)
    assert lines(p) == [HEADER, row, ""]
    assert table(p)[1] == ["OG0000009", "", "3", "3"]


def test_effective_og_rows_identical_before_after(tmp_path: Path) -> None:
    text = HEADER + "\n\n" + "\n".join(ROWS) + "\n\n"
    raw = tmp_path / "raw.tsv"
    before_table = table(write(raw, text))
    normalize_gene_count_tsv(raw)
    assert table(raw) == before_table
    assert not any(not line.strip() for line in lines(raw)[:-1])


def test_real_double_cr_pattern_removed(tmp_path: Path) -> None:
    p = write(tmp_path / "GeneCount.tsv", (HEADER + "\r\r\n" + ROWS[0] + "\r\r\n"))
    before_table = table(p)
    result = normalize_gene_count_tsv(p)
    assert result["removed"] == 2
    assert b"\r\r\n" not in p.read_bytes()
    assert table(p) == before_table
