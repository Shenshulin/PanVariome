# -*- coding: utf-8 -*-
"""阶段 4 验收：用 Chrome DevTools Protocol 驱动无头 Chrome，逐页点击并取证。

为什么不用 playwright / selenium：本机 pip 无外网装不上，所以这里手写一个极简
WebSocket 客户端直接说 CDP，依赖只有标准库。

用法：
    python tests/cdp_smoke.py                  # 默认 http://127.0.0.1:7802/
    python tests/cdp_smoke.py URL --shots DIR  # 顺手存截图

每页取证：可见文本长度 / 表格数与行数 / SVG 数 / renderPlot 图片是否真的解码成功 /
下载按钮数；另外汇总全站 console error、未捕获异常、失败请求。
有需要先点按钮才出数的页面（基因查询、结构变异明细）会先做一遍交互。

退出码：有硬错误 -> 1。
"""

import base64
import json
import os
import re
import socket
import struct
import subprocess
import sys
import time
import urllib.request

CHROME = r"C:\Program Files\Google\Chrome\Application\chrome.exe"
DBG_PORT = 9333
GENE_ID = "BnaA01G0001000ZS"   # 已确认 ±2kb 内有 SV 命中，能查出东西


# --------------------------------------------------------------------------- #
# 极简 WebSocket 客户端（文本帧 + 分片重组，够 CDP 用）
# --------------------------------------------------------------------------- #
class WS:
    def __init__(self, url):
        assert url.startswith("ws://"), url
        hostport, path = url[5:].split("/", 1)
        host, port = hostport.split(":")
        self.sock = socket.create_connection((host, int(port)), timeout=60)
        self.sock.settimeout(60)
        key = base64.b64encode(os.urandom(16)).decode()
        req = ("GET /%s HTTP/1.1\r\nHost: %s\r\nUpgrade: websocket\r\n"
               "Connection: Upgrade\r\nSec-WebSocket-Key: %s\r\n"
               "Sec-WebSocket-Version: 13\r\n\r\n" % (path, hostport, key))
        self.sock.sendall(req.encode())
        buf = b""
        while b"\r\n\r\n" not in buf:
            chunk = self.sock.recv(4096)
            if not chunk:
                raise RuntimeError("ws handshake closed")
            buf += chunk
        head, self.buf = buf.split(b"\r\n\r\n", 1)
        if b"101" not in head.split(b"\r\n")[0]:
            raise RuntimeError("ws handshake failed: %r" % head[:200])

    def _read(self, n):
        while len(self.buf) < n:
            chunk = self.sock.recv(65536)
            if not chunk:
                raise RuntimeError("ws closed")
            self.buf += chunk
        out, self.buf = self.buf[:n], self.buf[n:]
        return out

    def send(self, text):
        data = text.encode()
        mask = os.urandom(4)
        n = len(data)
        if n < 126:
            hdr = struct.pack("!BB", 0x81, 0x80 | n)
        elif n < 65536:
            hdr = struct.pack("!BBH", 0x81, 0x80 | 126, n)
        else:
            hdr = struct.pack("!BBQ", 0x81, 0x80 | 127, n)
        self.sock.sendall(hdr + mask + bytes(b ^ mask[i % 4] for i, b in enumerate(data)))

    def recv(self):
        parts = []
        while True:
            b1, b2 = self._read(2)
            fin, op, ln = b1 & 0x80, b1 & 0x0F, b2 & 0x7F
            if ln == 126:
                ln = struct.unpack("!H", self._read(2))[0]
            elif ln == 127:
                ln = struct.unpack("!Q", self._read(8))[0]
            payload = self._read(ln) if ln else b""
            if op == 0x8:
                raise RuntimeError("ws close frame")
            if op == 0x9:
                continue
            parts.append(payload)
            if fin:
                return b"".join(parts).decode("utf-8", "replace")

    def close(self):
        try:
            self.sock.close()
        except Exception:
            pass


class CDP:
    def __init__(self, ws_url):
        self.ws = WS(ws_url)
        self.mid = 0
        self.events = []

    def call(self, method, params=None, timeout=120):
        self.mid += 1
        mid = self.mid
        self.ws.send(json.dumps({"id": mid, "method": method, "params": params or {}}))
        t0 = time.time()
        while True:
            if time.time() - t0 > timeout:
                raise RuntimeError("cdp timeout on %s" % method)
            msg = json.loads(self.ws.recv())
            if msg.get("id") == mid:
                if "error" in msg:
                    raise RuntimeError("%s -> %s" % (method, msg["error"]))
                return msg.get("result", {})
            self.events.append(msg)

    def pump(self, seconds=0.6):
        try:
            self.ws.sock.settimeout(seconds)
        except Exception:
            return
        t0 = time.time()
        while time.time() - t0 < seconds:
            try:
                self.events.append(json.loads(self.ws.recv()))
            except (socket.timeout, OSError):
                break
        try:
            self.ws.sock.settimeout(60)
        except Exception:
            pass

    def js(self, expr, timeout=120):
        r = self.call("Runtime.evaluate", {
            "expression": expr, "returnByValue": True, "awaitPromise": True,
        }, timeout=timeout)
        if r.get("exceptionDetails"):
            return {"__error__": json.dumps(r["exceptionDetails"])[:500]}
        return r.get("result", {}).get("value")


# --------------------------------------------------------------------------- #
def start_chrome(url, profile, extra_args=None):
    try:
        os.remove(os.path.join(profile, "DevToolsActivePort"))
    except OSError:
        pass
    args = [CHROME, "--headless=new", "--disable-gpu", "--no-first-run",
            "--no-default-browser-check", "--disable-extensions",
            "--remote-debugging-port=%d" % DBG_PORT,
            "--user-data-dir=%s" % profile,
            "--window-size=1680,1100", "--hide-scrollbars"]
    args += list(extra_args or [])
    args.append(url)
    p = subprocess.Popen(args, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    ws_url = None
    for _ in range(100):
        time.sleep(0.25)
        try:
            with urllib.request.urlopen(
                    "http://127.0.0.1:%d/json/list" % DBG_PORT, timeout=3) as r:
                targets = json.load(r)
        except Exception:
            continue
        for t in targets:
            if t.get("type") == "page" and t.get("webSocketDebuggerUrl") \
                    and not t.get("url", "").startswith("about:"):
                ws_url = t["webSocketDebuggerUrl"]
                break
        if ws_url:
            break
    if not ws_url:
        p.kill()
        raise RuntimeError("chrome 起来了但拿不到 page target")
    return p, ws_url


# 取「当前真正可见的顶层面板」：由激活的顶级导航项 href 定位，避免抓到更深一层的空面板
JS_ROOT = """
(() => {
  const a = [...document.querySelectorAll('ul.navbar-nav > li > a.nav-link')]
      .find(x => x.classList.contains('active'));
  const id = a && (a.getAttribute('href') || '').replace(/^#/, '');
  const el = id ? document.getElementById(id) : null;
  return window.__root = el;
})()
"""

PAGE_PROBE = r"""
(() => {
  const root = window.__root || document.body;
  // 本层面板内的可见子页签 / 内容：用「最近的 .tab-pane 祖先就是 root」判定归属
  const own = (el) => {
    const pane = el.closest('.tab-pane');
    if (!pane || pane === root) return true;
    return pane.parentElement && pane.parentElement.closest('.tab-pane') === root;
  };
  const text = (root.innerText || '').replace(/[ \t]+/g, ' ').trim();
  const visTables = [...root.querySelectorAll('table')].filter(t => t.offsetParent !== null);
  let rows = 0;
  visTables.forEach(t => {
    rows += [...t.querySelectorAll('tbody tr')].filter(tr => !tr.querySelector('.dataTables_empty')).length;
  });
  // 隐藏页签里的表格也算「数据有没有流过来」——bslib 只是 CSS 隐藏，Shiny 照样渲染
  const allTables = root.querySelectorAll('table');
  let rowsAll = 0;
  allTables.forEach(t => {
    rowsAll += [...t.querySelectorAll('tbody tr')].filter(tr => !tr.querySelector('.dataTables_empty')).length;
  });
  const imgs = [...root.querySelectorAll('img')].filter(i => i.offsetParent !== null);
  let imgOk = 0, imgBad = 0;
  imgs.forEach(i => {
    if (/plot|svg|leaflet/i.test(i.className) || i.closest('.shiny-plot-output, .html-widget'))
      (i.naturalWidth > 0 ? imgOk++ : imgBad++);
  });
  const svgs = [...root.querySelectorAll('svg')].filter(s => s.offsetParent !== null).length;
  const dl = [...root.querySelectorAll('a[download], .shiny-download-link')]
      .filter(a => a.offsetParent !== null).length;
  return {
    nav: (() => { const a = [...document.querySelectorAll('ul.navbar-nav > li > a.nav-link')]
                     .find(x => x.classList.contains('active')); return a ? a.innerText.trim() : '?'; })(),
    sub: (() => { const a = [...root.querySelectorAll('a.nav-link')]
                     .filter(x => x.classList.contains('active') && own(x)).pop();
                  return a ? a.innerText.trim() : ''; })(),
    textLen: text.length,
    tables: visTables.length, rows,
    tablesAll: allTables.length, rowsAll,
    svgs, imgOk, imgBad, dl,
    busy: !!document.querySelector('html.shiny-busy'),
    errText: /could not find function|Error in |object '[^']*' not found|argument "[^"]*" is missing|subscript out of bounds|non-numeric argument|unable to find an inherited method|Failed to compute/i.test(text)
  };
})()
"""


def wait_idle(cdp, max_wait=150, freeze_need=5, min_elapsed=5.0, need_imgs=True):
    """等到「渲染结果稳定」而不是等 shiny-busy 消失。

    为什么不用 shiny-busy：⑧ 在线计算页有轮询型输出，html.shiny-busy 会一直闪，
    按 busy 判定会永远等下去（实测卡满 180 s）。
    为什么还要 min_elapsed：DT 服务端表格是「先出表壳、再异步补行」，首屏实测
    1.5 s 时只有 239 字 / 0 行，4.5 s 才到 1774 字 / 30 行。光看"稳定"会在
    空壳阶段就判完成。所以要求：至少 5 s 且连续 5 次探测 (文本, 表数, 行数, 图数)
    都不再变化。
    返回最后一次探测结果；超时返回 None。
    """
    prev, same, last = None, 0, None
    t0 = time.time()
    while time.time() - t0 < max_wait:
        info = cdp.js(PAGE_PROBE)
        if not isinstance(info, dict) or "__error__" in info:
            time.sleep(0.5)
            continue
        last = info
        key = (info["textLen"], info["tablesAll"], info["rowsAll"], info["imgOk"])
        if info["textLen"] > 0 and key == prev and time.time() - t0 >= min_elapsed:
            same += 1
            if same >= freeze_need and (not need_imgs or info["imgBad"] == 0):
                info["elapsed"] = round(time.time() - t0, 1)
                return info
        else:
            same = 0
        prev = key
        time.sleep(0.6)
    return last


def own_tabs(cdp):
    return cdp.js("""
    (() => {
      const root = window.__root;
      const own = (el) => {
        const pane = el.closest('.tab-pane');
        if (!pane || pane === root) return true;
        return pane.parentElement && pane.parentElement.closest('.tab-pane') === root;
      };
      const out = [];
      root.querySelectorAll('a.nav-link').forEach(a => {
        const t = (a.innerText || '').trim();
        if (t && own(a) && !out.includes(t)) out.push(t);
      });
      return out;
    })()
    """) or []


def click_nav(cdp, text):
    return cdp.js("""
    (() => {
      const root = window.__root;
      const own = (el) => {
        const pane = el.closest('.tab-pane');
        if (!pane || pane === root) return true;
        return pane.parentElement && pane.parentElement.closest('.tab-pane') === root;
      };
      const txt = %s;
      const links = [...root.querySelectorAll('a.nav-link')]
          .filter(a => own(a) && (a.innerText || '').trim() === txt);
      if (!links.length) return 'NOTFOUND';
      links[links.length - 1].click();
      return 'OK';
    })()
    """ % json.dumps(text))


def click_top(cdp, text):
    return cdp.js("""
    (() => {
      const a = [...document.querySelectorAll('ul.navbar-nav > li > a.nav-link')]
          .find(x => (x.innerText || '').trim() === %s);
      if (!a) return 'NOTFOUND';
      a.click(); return 'OK';
    })()
    """ % json.dumps(text))


def set_textarea(cdp, sel, value):
    return cdp.js("""
    (() => {
      const el = document.querySelector(%s);
      if (!el) return 'NOTFOUND';
      const v = %s;
      const setter = Object.getOwnPropertyDescriptor(window.HTMLTextAreaElement.prototype, 'value').set;
      setter.call(el, v);
      el.dispatchEvent(new Event('input', {bubbles: true}));
      el.dispatchEvent(new Event('change', {bubbles: true}));
      return 'OK';
    })()
    """ % (json.dumps(sel), json.dumps(value)))


def click_btn(cdp, sel):
    return cdp.js("""
    (() => {
      const el = document.querySelector(%s);
      if (!el) return 'NOTFOUND';
      el.click(); return 'OK';
    })()
    """ % json.dumps(sel))


def set_shiny_input(cdp, id_, expr_value_js):
    """用 Shiny.setInputValue 直接给控件赋值（selectize 之类用 DOM 改不动的）。"""
    return cdp.js("""
    (() => {
      if (!window.Shiny || !Shiny.setInputValue) return 'NOSHINY';
      const v = %s;
      if (v === null || v === undefined || v === '') return 'NOVAL';
      Shiny.setInputValue(%s, v, {priority: 'event'});
      return 'OK:' + v;
    })()
    """ % (expr_value_js, json.dumps(id_)))


# 需要先交互才出数的页面
def act(cdp, sub):
    if sub == "基因查询":
        a = set_textarea(cdp, "textarea#gene_id", GENE_ID)
        time.sleep(0.3)
        b = click_btn(cdp, "#gene_query")
        return "填 %s(%s) 点查询(%s)" % (GENE_ID, a, b)
    if sub == "结构变异明细":
        return "点加载明细(%s)" % click_btn(cdp, "#detail_load_a")
    if sub == "⑤ 多状态 OG 关联":
        return "点运行关联分析(%s)" % click_btn(cdp, "#run_multi")
    if sub == "⑥ 双状态 OG 关联":
        return "点运行差异检验(%s)" % click_btn(cdp, "#run_two")
    if sub == "⑦ 单 OG 检索":
        og = cdp.js("(document.querySelector('#og_pick option') || {}).value || ''")
        if not og:
            return "没有可选的 OG"
        return "选 OG(%s) → %s" % (og, set_shiny_input(cdp, "og_pick", json.dumps(og)))
    return ""


def console_errors(cdp):
    out = []
    for e in cdp.events:
        m = e.get("method")
        if m == "Runtime.consoleAPICalled" and e["params"].get("type") == "error":
            txt = " ".join(str(a.get("value") or a.get("description") or "")
                           for a in e["params"].get("args", []))
            out.append(("console", txt[:300]))
        elif m == "Runtime.exceptionThrown":
            d = e["params"].get("exceptionDetails", {})
            out.append(("uncaught", (str(d.get("text")) + " " +
                        str((d.get("exception") or {}).get("description"))[:250]).strip()))
        elif m == "Log.entryAdded":
            en = e["params"]["entry"]
            if en.get("level") == "error":
                out.append(("log", "%s @ %s" % (str(en.get("text"))[:160],
                                                str(en.get("url", ""))[:120])))
        elif m == "Network.loadingFailed":
            out.append(("net", str(e["params"].get("errorText"))[:160]))
    return out


JS_DLS = r"""
(async () => {
  const root = window.__root || document.body;
  const links = [...root.querySelectorAll('a.shiny-download-link, a[download]')]
      .filter(a => a.offsetParent !== null);
  const out = [];
  for (const a of links.slice(0, 12)) {
    const label = (a.innerText || a.getAttribute('title') || '').trim().slice(0, 26);
    const href = a.getAttribute('href');
    if (!href) { out.push({label, size: -1}); continue; }
    try {
      const r = await fetch(href, {cache: 'no-store'});
      const buf = await r.arrayBuffer();
      out.push({label, status: r.status, size: buf.byteLength,
                head: new TextDecoder('utf-8').decode(buf.slice(0, 60)).replace(/\s+/g, ' ')});
    } catch (e) {
      out.push({label, size: -2, err: String(e).slice(0, 90)});
    }
  }
  return out;
})()
"""


def downloads(cdp, name, fails):
    """真去 fetch 每个下载链接 —— 只看按钮在不在是不够的，内容函数可能抛错。"""
    res = cdp.js(JS_DLS, timeout=180)
    if not isinstance(res, list):
        print("     [下载] 探测失败 %s" % res)
        return
    for d in res:
        size = d.get("size")
        flag = ""
        if size is None or size == 0 or size == -2:
            flag = "  <<< 空/失败"
            fails.append("%s 下载「%s」size=%s %s"
                         % (name, d.get("label"), size, d.get("err", "")))
        elif size == -1:
            flag = "  <<< 未就绪（无 href）"
            fails.append("%s 下载「%s」未就绪：按钮没有 href，说明对应输出没渲染"
                         % (name, d.get("label")))
        print("     [下载] %-26s %7s B  %s%s"
              % (d.get("label"), size if size is not None else "?",
                 (d.get("head") or "")[:34], flag))


def main():
    args = [a for a in sys.argv[1:]]
    url = "http://127.0.0.1:7802/"
    for a in args:
        if a.startswith("http"):
            url = a
    shots = None
    if "--shots" in args:
        shots = args[args.index("--shots") + 1]
        os.makedirs(shots, exist_ok=True)

    profile = os.path.join(os.environ.get("TEMP", "."), "cdp_profile_syri")
    proc, ws_url = start_chrome(url, profile)
    cdp = CDP(ws_url)
    fails, report = [], []
    try:
        for d in ("Runtime", "Log", "Network", "Page"):
            cdp.call(d + ".enable")
        if not wait_idle(cdp):
            print("!! 首屏没渲染出来")
            fails.append("首屏未渲染")

        def snap(name, shot=None, info=None):
            if info is None:
                cdp.pump(0.4)
                info = cdp.js(PAGE_PROBE)
            if not isinstance(info, dict) or "__error__" in info:
                fails.append("%s: probe %s" % (name, info))
                print("  %-30s PROBE-FAIL %s" % (name, info))
                return info
            info["name"] = name
            report.append(info)
            flags = []
            if info["errText"]:
                flags.append("!!页内报错")
            if info["imgBad"]:
                flags.append("!!图%d张没画出来" % info["imgBad"])
            if info.get("tablesAll") and info.get("rowsAll") == 0:
                flags.append("!!表格有壳无行")
            print("  %-28s %5.1fs 文本%-5d 表%d/行%-6d 图ok=%-2d 下载=%-2d %s"
                  % (name, info.get("elapsed", -1), info["textLen"],
                     info.get("tablesAll", 0), info.get("rowsAll", 0),
                     info["imgOk"], info["dl"], " ".join(flags)))
            if info["errText"] or info["imgBad"]:
                fails.append("%s: %s" % (name, ",".join(flags)))
            elif info.get("tablesAll") and info.get("rowsAll") == 0:
                fails.append("%s: 表格有壳无行" % name)
            if shot and shots:
                png = cdp.call("Page.captureScreenshot", {"format": "png"})["data"]
                with open(os.path.join(shots, shot + ".png"), "wb") as f:
                    f.write(base64.b64decode(png))
            if info.get("dl"):
                downloads(cdp, name, fails)
            return info

        print("== ① 已有油菜数据 ==")
        cdp.js(JS_ROOT)
        snap("existing / 首屏", "01_dashboard", wait_idle(cdp))
        subs = own_tabs(cdp)
        print("   子页签:", subs)
        for i, t in enumerate(subs):
            if click_nav(cdp, t) != "OK":
                fails.append("点不到子页签 " + t)
                continue
            info = wait_idle(cdp)
            note = act(cdp, t)
            if note:
                print("     动作:", note)
                info = wait_idle(cdp)
            snap("existing / " + t, "%02d_%s" % (i + 2, re.sub(r"\W+", "_", t)), info)

        print("== ⑦ 泛基因组分析 ==")
        if click_top(cdp, "泛基因组分析") != "OK":
            fails.append("点不到顶级页签 泛基因组分析")
        else:
            cdp.js(JS_ROOT)
            snap("pangenome / 首屏", "10_pg_first", wait_idle(cdp))
            pg = own_tabs(cdp)
            print("   子页签:", pg)
            for i, t in enumerate(pg):
                if click_nav(cdp, t) != "OK":
                    fails.append("点不到子页签 " + t)
                    continue
                info = wait_idle(cdp)
                note = act(cdp, t)
                if note:
                    print("     动作:", note)
                    info = wait_idle(cdp)
                snap("pangenome / " + t,
                     "1%d_pg_%s" % (i + 1, re.sub(r"\W+", "_", t)), info)

        errs = console_errors(cdp)
        print("\n== 控制台 / 网络 ==")
        if not errs:
            print("   干净：无 error、无未捕获异常、无失败请求")
        seen = set()
        for kind, msg in errs:
            if "favicon" in msg.lower():
                continue
            if msg[:100] in seen:
                continue
            seen.add(msg[:100])
            print("   - [%s] %s" % (kind, msg))
        hard = [m for k, m in errs if "favicon" not in m.lower()]
        if hard:
            fails.append("控制台/网络错误 %d 条" % len(hard))

    finally:
        try:
            cdp.ws.close()
        except Exception:
            pass
        proc.terminate()

    print("\n==== 结论 ====")
    if fails:
        print("待查 %d 项：" % len(fails))
        for f in fails:
            print("   *", f)
        return 1
    print("全部通过：%d 个视图，无报错" % len(report))
    return 0


if __name__ == "__main__":
    sys.exit(main())
