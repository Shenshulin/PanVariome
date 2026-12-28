"""Phase 1：B1 统一任务模型（B1Task）的兼容性测试。

只验证数据模型本身，不触碰执行引擎、缓存与结果目录：
A 旧 JSON 反序列化 → 新字段取默认值、旧字段原样恢复；
B 新 JSON 反序列化 → 新增字段可读；
C 序列化往返 → dict / JSON / 对象 三者一致；
D 旧类名兼容 → B1FamilyGenomeTask 与 B1Task 是同一个类型。
"""

from __future__ import annotations

import json

from panvariome.gui import services_project_b1 as b1

#: Phase 1 之前 b1_tasks.json 里真实存在的字段（顺序与旧类一致）。
LEGACY_TASK = {
    "task_id": "1a2b3c4d5e6f",
    "run_id": "B1Batch_20261203-231224-5b2d",
    "family_id": "4CL",
    "family_name": "4CL",
    "reference_fasta": r"C:\Users\SHENSH~1\Desktop\TT基因\4CL.fa",
    "genome_id": "Bna_westar",
    "target_proteome": r"D:\syri\test\genomes\Bna_westar\prepared\proteins.fasta",
    "status": "success",
    "started_at": "2026-12-03T15:12:24+00:00",
    "finished_at": "2026-12-03T15:12:31+00:00",
    "error": None,
    "result_dir": r"D:\syri\test\runs\B1Batch_x\families\4CL\Bna_westar\results",
    "log_path": r"D:\syri\test\runs\B1Batch_x\families\4CL\Bna_westar\logs",
    "cache_fingerprint": "9dd49f1e65b98a0fec5998d164a5a7ad943d0a28260bb9850e1ebc0b88ad07aa",
    "cache_reason": "published",
}


def test_legacy_json_deserializes_with_new_field_defaults():
    """A：旧 JSON（无 project_id / params）必须能读，且新字段取默认值。"""
    task = b1.B1Task.from_dict(LEGACY_TASK)

    for name, value in LEGACY_TASK.items():
        assert getattr(task, name) == value, name
    assert task.project_id == ""
    assert task.params == {}


def test_legacy_json_keeps_status_and_task_id():
    """A：状态值与 task_id 不得被改写。"""
    task = b1.B1Task.from_dict(LEGACY_TASK)
    assert task.status == "success"
    assert task.task_id == LEGACY_TASK["task_id"]
    assert task.started_at == LEGACY_TASK["started_at"]
    assert task.finished_at == LEGACY_TASK["finished_at"]


def test_legacy_json_without_optional_fields_uses_defaults():
    """A：连可选字段都缺的旧行，走默认值而不是 None。"""
    minimal = {k: LEGACY_TASK[k] for k in (
        "task_id", "run_id", "family_id", "family_name",
        "reference_fasta", "genome_id", "target_proteome")}
    task = b1.B1Task.from_dict(minimal)
    assert task.status == "pending"
    assert task.started_at is None
    assert task.cache_fingerprint is None
    assert task.project_id == ""
    assert task.params == {}


def test_missing_required_field_stays_tolerant():
    """A：缺必填字段沿用旧行为补 None，不抛 TypeError（旧文件仍能打开）。"""
    broken = dict(LEGACY_TASK)
    broken.pop("family_name")
    task = b1.B1Task.from_dict(broken)
    assert task.family_name is None


def test_unknown_field_is_ignored():
    """A：未知字段按项目现有 JSON 读取口径忽略，不影响已知字段。"""
    payload = dict(LEGACY_TASK, some_future_field="x")
    task = b1.B1Task.from_dict(payload)
    assert task.task_id == LEGACY_TASK["task_id"]
    assert not hasattr(task, "some_future_field")


def test_new_json_deserializes_project_id_and_params():
    """B：带 project_id / params 的新 JSON 能正确恢复。"""
    payload = dict(
        LEGACY_TASK,
        project_id="test",
        params={"evalue": 1e-5, "reverse_evalue": 1e-5, "threads": 2},
    )
    task = b1.B1Task.from_dict(payload)
    assert task.project_id == "test"
    assert task.params == {"evalue": 1e-5, "reverse_evalue": 1e-5, "threads": 2}
    assert task.family_id == "4CL"


def test_round_trip_through_dict_and_json():
    """C：B1Task → dict → JSON → B1Task 全字段一致。"""
    task = b1.B1Task.from_dict(dict(
        LEGACY_TASK, project_id="test", params={"evalue": 1e-5, "max_hsps": 1}))

    as_dict = task.to_dict()
    assert as_dict["project_id"] == "test"
    assert as_dict["params"] == {"evalue": 1e-5, "max_hsps": 1}
    assert as_dict["task_id"] == task.task_id

    restored = b1.B1Task.from_dict(json.loads(json.dumps(as_dict, ensure_ascii=False)))
    assert restored == task
    assert restored.to_dict() == as_dict


def test_round_trip_keeps_legacy_only_task_stable():
    """C：纯旧字段任务往返后不丢信息、不多出非默认值。"""
    task = b1.B1Task.from_dict(LEGACY_TASK)
    restored = b1.B1Task.from_dict(task.to_dict())
    assert restored == task
    assert restored.project_id == ""
    assert restored.params == {}


def test_params_default_is_not_shared_between_instances():
    """C：params 默认值必须是独立字典（不能共享可变默认值）。"""
    a = b1.B1Task.from_dict(LEGACY_TASK)
    b = b1.B1Task.from_dict(LEGACY_TASK)
    a.params["evalue"] = 1e-3
    assert b.params == {}


def test_legacy_class_name_is_alias():
    """D：旧类名仍可用，且与 B1Task 是同一个类型。"""
    assert b1.B1FamilyGenomeTask is b1.B1Task

    task = b1.B1FamilyGenomeTask(
        task_id="abc", run_id="RUN", family_id="F3H", family_name="F3H",
        reference_fasta="/tmp/f3h.fa", genome_id="G1", target_proteome="/tmp/g1.fa")
    assert isinstance(task, b1.B1Task)
    assert task.project_id == ""
    assert task.params == {}

    restored = b1.B1FamilyGenomeTask.from_dict(task.to_dict())
    assert restored == task
    assert type(restored) is b1.B1Task


def test_b1_task_is_exported():
    """D：两条 import 路径都在 __all__ 中，外部 `from ... import` 不受影响。"""
    assert "B1Task" in b1.__all__
    assert "B1FamilyGenomeTask" in b1.__all__
