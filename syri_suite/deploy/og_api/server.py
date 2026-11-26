#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
og_api -- OrthoFinder 在线计算的远端服务

设计约束（来自客户端与运维两侧的实际需要）：

  · 只依赖 Python 标准库。服务器上 Docker Hub 不可达、也没装 flask/fastapi，
    多一个依赖就多一个装不上的风险；这里用 http.server + ThreadingHTTPServer。
  · 不用 multipart 上传。客户端逐个物种 PUT 原始字节，服务端只处理 body，
    省掉一整块 multipart 解析代码（也省掉它出 bug 的可能）。
  · 每个任务一个独立目录，目录内自带 status.json / params.json / runner.log，
    应用重启、服务重启都不影响已完成任务的可读性。
  · 状态文件原子写（写 .tmp 再 rename），避免客户端读到半个 JSON。
  · 分阶段超时：整任务硬超时 + 心跳，不能让任务无限 running。

端点（全部挂在 /ortho 前缀下，由 nginx 反代到本进程）：

  GET  /ortho/health
  POST /ortho/jobs                        创建任务
  PUT  /ortho/jobs/<id>/files/<species>   上传单个 FASTA（原始字节）
  POST /ortho/jobs/<id>/submit            提交计算
  GET  /ortho/jobs/<id>                   查状态
  GET  /ortho/jobs/<id>/log?tail=200      看日志
  POST /ortho/jobs/<id>/cancel            取消
  GET  /ortho/jobs/<id>/result            下载结果 zip

鉴权：请求头 X-API-Token 或 Authorization: Bearer <token>
"""

import base64
import json
import os
import queue
import re
import shutil
import signal
import subprocess
import sys
import threading
import time
import uuid
import zipfile
from datetime import datetime, timezone
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse, parse_qs

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
JOBS_DIR = os.path.join(BASE_DIR, "jobs")

DEFAULT_CONFIG = {
    "token": "",
    "host": "127.0.0.1",
    "port": 8099,
    "slots": 2,
    "orthofinder_env": "/home/share/og/env",
    "max_seqs_per_file": 5000,
    "max_total_seqs": 30000,
    "max_file_bytes": 67108864,
    "job_timeout_sec": 1800,
    "min_free_gb": 1.0,
    "keep_days": 7,
    "max_species": 50,
}


def load_config():
    cfg = dict(DEFAULT_CONFIG)
    p = os.path.join(BASE_DIR, "config.json")
    if os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            cfg.update(json.load(f))
    return cfg


CONFIG = load_config()
TOKEN = CONFIG.get("token") or ""


# --------------------------------------------------------------------------- #
#  工具
# --------------------------------------------------------------------------- #

def now_iso():
    return datetime.now(timezone.utc).astimezone().strftime("%Y-%m-%dT%H:%M:%S%z")


def job_dir(job_id):
    return os.path.join(JOBS_DIR, job_id)


def status_path(job_id):
    return os.path.join(job_dir(job_id), "status.json")


def read_status(job_id):
    try:
        with open(status_path(job_id), encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return None


def write_status(job_id, st):
    """原子写：先写 .tmp 再 rename"""
    st["updated_at"] = now_iso()
    p = status_path(job_id)
    tmp = p + ".tmp"
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(st, f, ensure_ascii=False, indent=2)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, p)


def update_status(job_id, **kw):
    st = read_status(job_id) or {}
    st.update(kw)
    write_status(job_id, st)
    return st


def free_gb(path="/"):
    try:
        sv = os.statvfs(path)
        return sv.f_bavail * sv.f_frsize / (1024 ** 3)
    except Exception:
        return 999.0


def valid_species_name(name):
    return bool(re.fullmatch(r"[A-Za-z0-9._-]{1,40}", name or ""))


def log_line(job_id, msg):
    p = os.path.join(job_dir(job_id), "runner.log")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "a", encoding="utf-8") as f:
        f.write("[%s] %s\n" % (datetime.now().strftime("%H:%M:%S"), msg))


# --------------------------------------------------------------------------- #
#  FASTA 校验（服务端不信客户端，必须再查一次）
# --------------------------------------------------------------------------- #

def scan_fasta(path):
    """
    返回 dict(ok, n_seq, bytes, glued, errors)
    glued: '>' 的总出现次数 > 行首 '>' 的行数 —— 头粘连。
    实测这类文件会让 diamond makedb 停在 Loading sequences 静默挂死。
    """
    res = {"ok": False, "n_seq": 0, "bytes": 0, "glued": False, "errors": []}
    if not os.path.exists(path):
        res["errors"].append("文件不存在")
        return res
    size = os.path.getsize(path)
    res["bytes"] = size
    if size == 0:
        res["errors"].append("空文件")
        return res
    if size > CONFIG["max_file_bytes"]:
        res["errors"].append("文件超过 %d MB" % (CONFIG["max_file_bytes"] // (1024 * 1024)))
        return res

    n_hdr = 0
    n_gt = 0
    first = True
    glued_at = None
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for i, line in enumerate(f, 1):
            line = line.rstrip("\r\n")
            if first:
                first = False
                if not line.startswith(">"):
                    res["errors"].append("第 1 行不是以 '>' 开头，不是 FASTA")
            c = line.count(">")
            n_gt += c
            if line.startswith(">"):
                n_hdr += 1
            elif c > 0 and glued_at is None:
                glued_at = i

    res["n_seq"] = n_hdr
    if n_hdr == 0:
        res["errors"].append("没有任何序列记录")
    if n_gt > n_hdr:
        res["glued"] = True
        res["errors"].append(
            "FASTA 格式错误：第 %s 行出现未独占一行的 '>'（共 %d 处）。"
            "通常是用 cat 拼接多个文件时上游文件末尾缺换行符，"
            "diamond 建库会因此静默卡死。" % (glued_at, n_gt - n_hdr))
    if n_hdr > CONFIG["max_seqs_per_file"]:
        res["errors"].append("序列数 %d 超过单文件上限 %d"
                             % (n_hdr, CONFIG["max_seqs_per_file"]))
    res["ok"] = not res["errors"]
    return res


# --------------------------------------------------------------------------- #
#  任务执行
# --------------------------------------------------------------------------- #

TASK_QUEUE = queue.Queue()
RUNNING = {}          # job_id -> subprocess.Popen
RUNNING_LOCK = threading.Lock()


def build_command(job_id, st):
    env_dir = CONFIG["orthofinder_env"]
    inputs = os.path.join(job_dir(job_id), "inputs")
    out = os.path.join(job_dir(job_id), "out")
    threads = max(1, int(st.get("threads", 2)))
    return [
        os.path.join(env_dir, "bin", "python"),
        os.path.join(env_dir, "bin", "orthofinder"),
        "-f", inputs,
        "-o", out,
        "-t", str(threads),
        "-a", "1",            # 推断物种树（ASTER），结果里才会出现 Species_Tree
        "-S", "diamond",
    ]


## 按 OrthoFinder 实际 stdout 的出现顺序排列（实测日志见 docs/remote_compute_plan.md）
PHASE_PATTERNS = [
    (r"Starting OrthoFinder", "启动"),
    (r"Checking required programs", "环境检查"),
    (r"Dividing up work for BLAST", "切分比对任务"),
    (r"Running diamond all-versus-all", "序列比对"),
    (r"Done all-versus-all sequence search", "比对完成"),
    (r"Running OrthoFinder algorithm", "聚类分析"),
    (r"Ran MCL", "聚类完成"),
    (r"Writing orthogroups to file", "写正交群"),
    (r"Analysing Orthogroups", "下游分析"),
    (r"Inferring multiple sequence alignments", "多序列比对"),
]


def run_job(job_id):
    st = read_status(job_id) or {}
    env_dir = CONFIG["orthofinder_env"]
    inputs = os.path.join(job_dir(job_id), "inputs")
    out = os.path.join(job_dir(job_id), "out")
    logf = os.path.join(job_dir(job_id), "runner.log")

    update_status(job_id, state="running", phase="启动", started_at=now_iso(),
                  pid=None, message="正在启动 OrthoFinder")

    cmd = build_command(job_id, st)
    env = os.environ.copy()
    env["PATH"] = os.path.join(env_dir, "bin") + os.pathsep + env.get("PATH", "")
    # 关键：必须用 env 里的 python 解释 orthofinder 脚本。
    # bioconda 的 bin/orthofinder 的 shebang 是 #!/usr/bin/env python3，
    # 直接执行会用到系统 Python 3.8，报一个完全误导人的
    # "NameError: name 'Console' is not defined"（util.py 用 try/except 吞掉了 ImportError）。
    # 上面 build_command 已经显式用 env/bin/python，这里只是双保险。

    log_line(job_id, "CMD " + " ".join(cmd))
    try:
        with open(logf, "a", encoding="utf-8") as lf:
            lf.write("\n===== run %s =====\n" % now_iso())
            lf.flush()
            proc = subprocess.Popen(
                cmd, cwd=job_dir(job_id), env=env,
                stdout=lf, stderr=subprocess.STDOUT, start_new_session=True)
            with RUNNING_LOCK:
                RUNNING[job_id] = proc
            update_status(job_id, pid=proc.pid)

            deadline = time.time() + CONFIG["job_timeout_sec"]
            phase = "运行中"
            progress = 0.0
            while True:
                rc = proc.poll()
                if rc is not None:
                    break
                if time.time() > deadline:
                    log_line(job_id, "超时，终止进程组")
                    try:
                        os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                    except Exception:
                        pass
                    update_status(job_id, state="failed", phase="超时",
                                  message="超过 %d 秒未完成，已终止"
                                          % CONFIG["job_timeout_sec"],
                                  finished_at=now_iso())
                    return
                cur = read_status(job_id) or {}
                if cur.get("cancel_requested"):
                    log_line(job_id, "收到取消请求")
                    try:
                        os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
                    except Exception:
                        pass
                    time.sleep(2)
                    try:
                        os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                    except Exception:
                        pass
                    update_status(job_id, state="cancelled", phase="已取消",
                                  message="用户取消", finished_at=now_iso())
                    return

                # 从日志尾部提取粗粒度阶段与进度（仅用于展示，不解析内部格式）
                try:
                    newphase, prog = detect_phase(logf)
                    if newphase:
                        phase = newphase
                    if prog is not None:
                        progress = prog
                except Exception:
                    pass
                update_status(job_id, phase=phase, progress=progress)  # 同时刷新心跳
                time.sleep(5)

        rc = proc.returncode
        with RUNNING_LOCK:
            RUNNING.pop(job_id, None)

        if rc != 0:
            tail = tail_text(logf, 30)
            update_status(job_id, state="failed", phase="失败",
                          exit_code=rc, finished_at=now_iso(),
                          message="OrthoFinder 退出码 %d" % rc, log_tail=tail)
            return

        # 找 Results_* 目录
        results = None
        if os.path.isdir(out):
            cands = [d for d in os.listdir(out) if d.startswith("Results_")]
            if cands:
                cands.sort(key=lambda d: os.path.getmtime(os.path.join(out, d)), reverse=True)
                results = os.path.join(out, cands[0])
        if not results or not os.path.exists(
                os.path.join(results, "Orthogroups", "Orthogroups.GeneCount.tsv")):
            update_status(job_id, state="failed", phase="失败", finished_at=now_iso(),
                          message="运行结束但找不到 Orthogroups/Orthogroups.GeneCount.tsv")
            return

        n_og = max(0, sum(1 for _ in open(
            os.path.join(results, "Orthogroups", "Orthogroups.GeneCount.tsv"),
            encoding="utf-8", errors="replace")) - 1)

        update_status(job_id, state="done", phase="完成", finished_at=now_iso(),
                      results_dir=results, n_og=n_og,
                      message="完成：%d 个 orthogroup" % n_og, progress=1.0)
        log_line(job_id, "DONE %d OG" % n_og)

    except Exception as e:
        with RUNNING_LOCK:
            RUNNING.pop(job_id, None)
        update_status(job_id, state="failed", phase="异常", finished_at=now_iso(),
                      message="服务端异常：%s" % e)
        log_line(job_id, "EXC %r" % e)


def detect_phase(logf):
    """
    从日志尾部猜当前阶段（只用于展示，不解析内部格式）。

    必须按「最后一次出现在文本里的位置」判定，而不是按模式列表顺序：
    早就在日志里出现过的词会一直命中，导致整个运行过程都显示成同一个阶段。

    返回 (阶段名, 进度 0~1 或 None)
    """
    try:
        with open(logf, "rb") as f:
            f.seek(0, os.SEEK_END)
            size = f.tell()
            f.seek(max(0, size - 8000))
            tail = f.read().decode("utf-8", "replace")
    except Exception:
        return None, None

    best_pos, best_idx = -1, -1
    for idx, (pat, _name) in enumerate(PHASE_PATTERNS):
        last = None
        for m in re.finditer(pat, tail):
            last = m
        if last is not None and last.start() > best_pos:
            best_pos, best_idx = last.start(), idx
    if best_idx < 0:
        return None, None

    name = PHASE_PATTERNS[best_idx][1]
    # OrthoFinder 用 "Processing... ━━━ 151/151" 报阶段内进度，取最后一个
    prog = None
    ms = re.findall(r"Processing\S*\s+(\d+)/(\d+)", tail)
    if ms:
        done, total = int(ms[-1][0]), int(ms[-1][1])
        if total > 0:
            prog = done / total
    # 粗粒度总进度：阶段序号占比（阶段内进度只影响该阶段内部的显示）
    base = best_idx / max(1, len(PHASE_PATTERNS))
    step = (1.0 / max(1, len(PHASE_PATTERNS))) * (prog if prog is not None else 0.0)
    return name, round(min(0.99, base + step), 3)


def tail_text(path, n=100):
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            lines = f.readlines()
        return "".join(lines[-n:])
    except Exception:
        return ""


def worker_loop():
    while True:
        job_id = TASK_QUEUE.get()
        try:
            st = read_status(job_id)
            if st and st.get("state") == "cancelled":
                continue
            run_job(job_id)
        except Exception as e:
            log_line(job_id, "WORKER EXC %r" % e)
            update_status(job_id, state="failed", message="worker 异常：%s" % e)
        finally:
            TASK_QUEUE.task_done()


def cleanup_loop():
    """定期清理过期任务目录，只保留最近 keep_days 天"""
    while True:
        time.sleep(3600)
        try:
            cutoff = time.time() - CONFIG["keep_days"] * 86400
            for name in os.listdir(JOBS_DIR):
                p = os.path.join(JOBS_DIR, name)
                if not os.path.isdir(p):
                    continue
                st = read_status(name) or {}
                if st.get("state") in ("running", "queued"):
                    continue
                if os.path.getmtime(p) < cutoff:
                    shutil.rmtree(p, ignore_errors=True)
        except Exception:
            pass


# --------------------------------------------------------------------------- #
#  结果打包
# --------------------------------------------------------------------------- #

RESULT_FILES = [
    ("Orthogroups/Orthogroups.tsv", True),
    ("Orthogroups/Orthogroups.GeneCount.tsv", True),
    ("Orthogroups/Orthogroups_UnassignedGenes.tsv", True),
    ("Orthogroups/Orthogroups.txt", False),
    ("Species_Tree/SpeciesTree_rooted_node_labels.txt", True),
    ("Species_Tree/SpeciesTree_rooted.txt", False),
    ("Log.txt", False),
    ("Citation.txt", False),
]


def make_result_zip(job_id, dest):
    st = read_status(job_id) or {}
    rd = st.get("results_dir")
    if not rd or not os.path.isdir(rd):
        return False, "结果目录不存在"
    with zipfile.ZipFile(dest, "w", zipfile.ZIP_DEFLATED) as z:
        for rel, required in RESULT_FILES:
            p = os.path.join(rd, rel)
            if os.path.exists(p):
                z.write(p, rel)
            elif required:
                return False, "缺少必要文件：%s" % rel
        # HOG 层级文件（任意 .tsv）
        hog_dir = os.path.join(rd, "Phylogenetic_Hierarchical_Orthogroups")
        if os.path.isdir(hog_dir):
            for fn in os.listdir(hog_dir):
                if fn.endswith(".tsv"):
                    z.write(os.path.join(hog_dir, fn),
                            "Phylogenetic_Hierarchical_Orthogroups/" + fn)
        # 参数与状态
        for fn in ("params.json", "status.json"):
            p = os.path.join(job_dir(job_id), fn)
            if os.path.exists(p):
                z.write(p, fn)
    return True, ""


# --------------------------------------------------------------------------- #
#  HTTP
# --------------------------------------------------------------------------- #

class Handler(BaseHTTPRequestHandler):
    server_version = "og_api/1.0"
    protocol_version = "HTTP/1.1"

    def log_message(self, fmt, *args):
        sys.stderr.write("%s - %s\n" % (self.address_string(), fmt % args))

    # ---- 基础 ----
    def _send(self, code, body=b"", ctype="application/json; charset=utf-8", extra=None):
        if isinstance(body, str):
            body = body.encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _json(self, code, obj):
        self._send(code, json.dumps(obj, ensure_ascii=False), )

    def _err(self, code, msg):
        self._json(code, {"ok": False, "error": msg})

    def _auth(self):
        if not TOKEN:
            return True
        t = self.headers.get("X-API-Token", "")
        if not t:
            a = self.headers.get("Authorization", "")
            if a.lower().startswith("bearer "):
                t = a[7:].strip()
        return t == TOKEN

    def _body(self, limit=None):
        n = int(self.headers.get("Content-Length", "0") or 0)
        if limit is not None and n > limit:
            return None
        return self.rfile.read(n) if n else b""

    def _json_body(self):
        raw = self._body(limit=1024 * 1024)
        if not raw:
            return {}
        try:
            return json.loads(raw.decode("utf-8"))
        except Exception:
            return {}

    # ---- 路由 ----
    def do_GET(self):
        u = urlparse(self.path)
        p = u.path.rstrip("/") or "/"
        if not p.startswith("/ortho"):
            return self._err(404, "not found")
        p = p[len("/ortho"):] or "/"

        if p == "/health":
            return self._json(200, {
                "ok": True, "time": now_iso(),
                "slots": CONFIG["slots"], "running": len(RUNNING),
                "queued": TASK_QUEUE.qsize(),
                "free_gb": round(free_gb("/"), 2),
                "orthofinder_env": CONFIG["orthofinder_env"],
            })

        if not self._auth():
            return self._err(401, "unauthorized")

        m = re.fullmatch(r"/jobs/([A-Za-z0-9_-]{4,64})", p)
        if m:
            st = read_status(m.group(1))
            if not st:
                return self._err(404, "任务不存在")
            return self._json(200, {"ok": True, "job": st})

        m = re.fullmatch(r"/jobs/([A-Za-z0-9_-]{4,64})/log", p)
        if m:
            jid = m.group(1)
            if not os.path.isdir(job_dir(jid)):
                return self._err(404, "任务不存在")
            q = parse_qs(u.query)
            n = int((q.get("tail") or ["200"])[0])
            txt = tail_text(os.path.join(job_dir(jid), "runner.log"), n)
            return self._send(200, txt, "text/plain; charset=utf-8")

        m = re.fullmatch(r"/jobs/([A-Za-z0-9_-]{4,64})/result", p)
        if m:
            jid = m.group(1)
            st = read_status(jid)
            if not st:
                return self._err(404, "任务不存在")
            if st.get("state") != "done":
                return self._err(409, "任务未完成（当前：%s）" % st.get("state"))
            zp = os.path.join(job_dir(jid), "result.zip")
            if not os.path.exists(zp):
                ok, msg = make_result_zip(jid, zp)
                if not ok:
                    return self._err(500, msg)
            with open(zp, "rb") as f:
                data = f.read()
            return self._send(200, data, "application/zip", {
                "Content-Disposition": 'attachment; filename="%s_result.zip"' % jid})

        return self._err(404, "not found")

    def do_POST(self):
        u = urlparse(self.path)
        p = u.path.rstrip("/")
        if not p.startswith("/ortho"):
            return self._err(404, "not found")
        p = p[len("/ortho"):] or "/"

        if not self._auth():
            return self._err(401, "unauthorized")

        if p == "/jobs":
            return self._create_job()

        m = re.fullmatch(r"/jobs/([A-Za-z0-9_-]{4,64})/submit", p)
        if m:
            return self._submit_job(m.group(1))

        m = re.fullmatch(r"/jobs/([A-Za-z0-9_-]{4,64})/cancel", p)
        if m:
            jid = m.group(1)
            st = read_status(jid)
            if not st:
                return self._err(404, "任务不存在")
            if st.get("state") in ("done", "failed", "cancelled"):
                return self._json(200, {"ok": True, "job": st})
            update_status(jid, cancel_requested=True, message="已请求取消")
            return self._json(200, {"ok": True, "job": read_status(jid)})

        return self._err(404, "not found")

    def do_PUT(self):
        u = urlparse(self.path)
        p = u.path.rstrip("/")
        if not p.startswith("/ortho"):
            return self._err(404, "not found")
        p = p[len("/ortho"):] or "/"

        if not self._auth():
            return self._err(401, "unauthorized")

        m = re.fullmatch(r"/jobs/([A-Za-z0-9_-]{4,64})/files/([A-Za-z0-9._-]{1,40})", p)
        if not m:
            return self._err(404, "not found")
        jid, sp = m.group(1), m.group(2)
        st = read_status(jid)
        if not st:
            return self._err(404, "任务不存在")
        if st.get("state") != "created":
            return self._err(409, "任务已提交，不能再改文件")

        data = self._body(limit=CONFIG["max_file_bytes"])
        if data is None:
            return self._err(413, "文件超过上限 %d MB"
                             % (CONFIG["max_file_bytes"] // (1024 * 1024)))
        d = os.path.join(job_dir(jid), "inputs")
        os.makedirs(d, exist_ok=True)
        path = os.path.join(d, sp + ".faa")
        with open(path, "wb") as f:
            f.write(data)

        # 服务端复核（不信客户端）
        scan = scan_fasta(path)
        files = st.setdefault("files", {})
        files[sp] = {"bytes": scan["bytes"], "n_seq": scan["n_seq"], "ok": scan["ok"],
                     "errors": scan["errors"]}
        update_status(jid, files=files)
        if not scan["ok"]:
            return self._json(400, {"ok": False, "file": sp,
                                    "errors": scan["errors"], "n_seq": scan["n_seq"]})
        return self._json(200, {"ok": True, "file": sp, "n_seq": scan["n_seq"],
                                "bytes": scan["bytes"]})

    # ---- 业务 ----
    def _create_job(self):
        body = self._json_body()
        species = body.get("species") or []
        if not isinstance(species, list) or not species:
            return self._err(400, "species 必须是非空数组")
        if len(species) < 2:
            return self._err(400, "至少需要 2 个物种")
        if len(species) > CONFIG["max_species"]:
            return self._err(400, "物种数超过上限 %d" % CONFIG["max_species"])
        seen = set()
        for s in species:
            if not valid_species_name(str(s)):
                return self._err(400, "物种名不合法：%r" % s)
            if str(s).lower() in seen:
                return self._err(400, "物种名重复：%s" % s)
            seen.add(str(s).lower())

        if free_gb("/") < CONFIG["min_free_gb"]:
            return self._err(507, "服务器磁盘不足（剩余 %.1f GB）" % free_gb("/"))

        jid = time.strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:4]
        d = job_dir(jid)
        os.makedirs(os.path.join(d, "inputs"), exist_ok=True)

        threads = body.get("threads", 2)
        try:
            threads = max(1, min(int(threads), 8))
        except Exception:
            threads = 2

        params = {
            "species": [str(s) for s in species],
            "threads": threads,
            "input_scope": body.get("input_scope", "gene_family"),
            "client": body.get("client", ""),
            "created_at": now_iso(),
        }
        with open(os.path.join(d, "params.json"), "w", encoding="utf-8") as f:
            json.dump(params, f, ensure_ascii=False, indent=2)

        write_status(jid, {
            "id": jid, "state": "created", "phase": "已创建",
            "created_at": now_iso(), "species": params["species"],
            "threads": threads, "input_scope": params["input_scope"],
            "files": {}, "message": "请上传各物种 FASTA 后提交",
            "total_seqs": 0,
        })
        return self._json(200, {"ok": True, "job_id": jid,
                                "upload_urls": {
                                    s: "/ortho/jobs/%s/files/%s" % (jid, s)
                                    for s in params["species"]}})

    def _submit_job(self, jid):
        st = read_status(jid)
        if not st:
            return self._err(404, "任务不存在")
        if st.get("state") != "created":
            return self._err(409, "任务状态为 %s，不能重复提交" % st.get("state"))

        files = st.get("files") or {}
        missing = [s for s in st["species"] if s not in files]
        if missing:
            return self._err(400, "以下物种还没有上传文件：%s" % ", ".join(missing))
        bad = {s: v["errors"] for s, v in files.items() if not v.get("ok")}
        if bad:
            return self._json(400, {"ok": False, "error": "有文件未通过校验",
                                    "details": bad})

        total = sum(v.get("n_seq", 0) for v in files.values())
        if total > CONFIG["max_total_seqs"]:
            return self._err(400, "序列总数 %d 超过上限 %d"
                             % (total, CONFIG["max_total_seqs"]))

        update_status(jid, state="queued", phase="排队中",
                      message="已提交，等待计算槽位", total_seqs=total,
                      submitted_at=now_iso())
        TASK_QUEUE.put(jid)
        return self._json(200, {"ok": True, "job": read_status(jid),
                                "queued": TASK_QUEUE.qsize()})

    def do_DELETE(self):
        u = urlparse(self.path)
        p = u.path.rstrip("/")
        if not p.startswith("/ortho"):
            return self._err(404, "not found")
        p = p[len("/ortho"):] or "/"
        if not self._auth():
            return self._err(401, "unauthorized")
        m = re.fullmatch(r"/jobs/([A-Za-z0-9_-]{4,64})", p)
        if not m:
            return self._err(404, "not found")
        jid = m.group(1)
        st = read_status(jid)
        if not st:
            return self._err(404, "任务不存在")
        if st.get("state") in ("running", "queued"):
            return self._err(409, "任务正在运行，请先取消")
        shutil.rmtree(job_dir(jid), ignore_errors=True)
        return self._json(200, {"ok": True})


def main():
    os.makedirs(JOBS_DIR, exist_ok=True)
    if not TOKEN:
        sys.stderr.write("警告：config.json 里没有设置 token，服务将对所有请求开放\n")

    # 接管遗留的 running 任务：进程已不存在 → 标记 stalled
    for name in os.listdir(JOBS_DIR):
        p = os.path.join(JOBS_DIR, name)
        if not os.path.isdir(p):
            continue
        st = read_status(name)
        if not st:
            continue
        if st.get("state") in ("running", "queued"):
            pid = st.get("pid")
            alive = False
            if pid:
                try:
                    os.kill(int(pid), 0)
                    alive = True
                except Exception:
                    alive = False
            if not alive:
                update_status(name, state="failed", phase="中断",
                              message="服务重启，该任务已中断（进程不存在）")

    for _ in range(int(CONFIG["slots"])):
        threading.Thread(target=worker_loop, daemon=True).start()
    threading.Thread(target=cleanup_loop, daemon=True).start()

    srv = ThreadingHTTPServer((CONFIG["host"], int(CONFIG["port"])), Handler)
    sys.stderr.write("og_api listening on %s:%s (slots=%d)\n"
                     % (CONFIG["host"], CONFIG["port"], CONFIG["slots"]))
    srv.serve_forever()


if __name__ == "__main__":
    main()
