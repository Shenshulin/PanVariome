"""MCScanX 结果解析：collinearity / gene_type。"""

from __future__ import annotations

import pandas as pd

from panvariome.gui import services_mcscanx as svc


COLLINEARITY = """############### Parameters ###############
# MATCH_SCORE: 50
# MATCH_SIZE: 5
############### Statistics ###############
# Number of collinear genes: 225, Percentage: 26.85
## Alignment 0: score=8871.0 e_value=0 N=188 G1__at1&G1__at1 plus
  0-  0:\tG1__p1\tG1__p9\t      0
  0-  1:\tG1__p2\tG1__p10\t  5e-41
## Alignment 1: score=2935.0 e_value=1.5e-136 N=64 G1__at1&G2__at2 minus
  0-  0:\tG1__p3\tG2__p4\t 2e-113
"""


def test_parse_collinearity(tmp_path):
    path = tmp_path / "x.collinearity"
    path.write_text(COLLINEARITY, encoding="utf-8")

    frame = svc.parse_collinearity(path)

    assert list(frame.columns) == [
        "Block_ID", "Genome_A", "Genome_B", "Chr_A", "Chr_B", "Orientation",
        "Score", "E_value", "Gene_Count", "First_A", "First_B"]
    assert len(frame) == 2
    first = frame.iloc[0]
    assert int(first["Block_ID"]) == 0
    assert first["Genome_A"] == "G1" and first["Chr_A"] == "at1"
    assert first["Genome_B"] == "G1" and first["Chr_B"] == "at1"
    assert first["Orientation"] == "plus"
    assert int(first["Gene_Count"]) == 188
    assert first["First_A"] == "G1__p1" and first["First_B"] == "G1__p9"
    assert frame.iloc[1]["Orientation"] == "minus"
    assert frame.iloc[1]["Genome_B"] == "G2" and frame.iloc[1]["Chr_B"] == "at2"


def test_parse_gene_type(tmp_path):
    path = tmp_path / "x.gene_type"
    path.write_text("G1__p1\t0\nG1__p2\t4\nG1__p3\t3\n", encoding="utf-8")

    frame = svc.parse_gene_type(path)

    assert list(frame["Class"]) == ["Singleton", "WGD/Segmental", "Tandem"]
    assert list(frame["Code"]) == [0, 4, 3]
