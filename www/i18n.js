/* =============================================================================
 *  i18n.js  --  在线版的界面语言切换（中文 / English）
 *
 *  为什么在浏览器端做，而不是在 Shiny 里做：
 *    · 这个应用的界面是启动时一次性构建的静态 HTML，服务端没有「按语言重建 UI」
 *      的入口；在服务端做要改 500 多处字符串，风险远大于收益。
 *    · 更要紧的一条：图（PNG / ggiraph SVG）是服务端用英文画好的，必须保持英文。
 *      在 DOM 上翻译时只要**跳过 <svg> 与 <img>**，图里的文字天然不动。
 *
 *  做法：
 *    · 词典 = www/i18n.zh.js（英文原文 -> 中文），键就是英文原文本身；
 *    · 遍历文本节点（跳过 svg/canvas/script/style/pre/code/.no-i18n），
 *      整节点命中词典才替换，保留前后空白；
 *    · 英文原文记在 WeakMap 里，切回英文时原样还原（不是再翻一次）；
 *    · MutationObserver 盯住后续由 Shiny 渲染出来的内容（表格、通知、结果卡）；
 *    · 动态文案（"Showing 1 to 15 of 15 entries" 之类）走 PATTERNS 正则。
 *
 *  对外接口：SyriLang.set('zh'|'en') / SyriLang.get() / SyriLang.toggle()
 *  语言优先级：?lang= 参数 > localStorage > 浏览器语言（zh 开头用中文）
 * ========================================================================== */
(function () {
  "use strict";

  var DICT = window.SYRI_I18N_ZH || {};
  var STORE_KEY = "syri.lang";

  /* 动态文案：整节点匹配，$1..$n 取分组 */
  var PATTERNS = [
    [/^Showing (\d[\d,]*) to (\d[\d,]*) of ([\d,]+) entries$/, "显示第 $1–$2 条，共 $3 条"],
    [/^Matching records: ([\d,]+) \(showing at most (\d+) rows\)$/, "匹配记录：$1（最多显示 $2 行）"],
    [/^(\d+) types? selected\.$/, "已选 $1 类。"],
    [/^(.+): activate to sort column ascending$/, "$1：点击按升序排列"],
    [/^(.+): activate to sort column descending$/, "$1：点击按降序排列"],
    [/^Compute service OK \((.*)\), (.*) free slots?\.$/, "计算服务正常（$1），空闲槽位 $2 个。"],
    [/^(\d[\d,]*) files? selected$/, "已选 $1 个文件"],
    [/^(\d[\d,]*) items? selected$/, "已选 $1 项"],

    /* 泛基因组数据页的对齐提示：后面还跟着一串基因组名，只能用正则 */
    [/^(\d+) of the (\d+) genomes in the GeneCount table have trait records; the OG matrix keeps these (\d+) and the association pages \(⑥–⑦\) run on them\.$/,
      "共 $2 个基因组中有 $1 个带性状记录；OG 矩阵保留这 $3 个，⑥–⑦ 关联页跑在它们上面。"],
    [/^(\d+) OGs have zero copies in all (\d+) genomes of the OG matrix and were dropped: they occur only in genomes outside the trait table, so they say nothing about these (\d+)\.$/,
      "有 $1 个 OG 在这 $2 个基因组里一个拷贝都没有，已剔除：它们只出现在性状表以外的基因组上，对这 $3 个基因组没有信息量。"],
    [/^The remaining (\d+) have no trait record, so they count towards pages ③–⑤ only: (.*)$/,
      "其余 $1 个没有性状记录，只计入 ③–⑤ 页：$2"],
    [/^In the trait table but not in the GeneCount table \(nothing to match, check the spelling\): (.*)$/,
      "在性状表里、但 GeneCount 表里没有（对不上，请检查拼写）：$1"],
    [/^Trait table not loaded: the OG matrix currently keeps all genomes of the GeneCount table, and the association pages \(⑥–⑦\) need a trait table to run\.$/,
      "未载入性状表：OG 矩阵暂保留 GeneCount 表的全部基因组，⑥–⑦ 关联页需要性状表才能运行。"]
  ];

  /* sprintf 模板转出来的正则（见 _i18n/build_i18n.py，随词典一起生成） */
  var TPL = (window.SYRI_I18N_PAT || []).map(function (p) {
    try { return [new RegExp(p[0]), p[1]]; } catch (e) { return null; }
  }).filter(Boolean);

  var SKIP_TAG = {
    SCRIPT: 1, STYLE: 1, NOSCRIPT: 1, TEXTAREA: 1, CODE: 1, PRE: 1,
    SVG: 1, CANVAS: 1, KBD: 1, SAMP: 1
  };

  var lang = "en";
  var busy = false;               // observer 回调期间不重复进入
  var origText = new WeakMap();   // 文本节点 -> 英文原文
  var lastWrite = new WeakMap();  // 文本节点 -> 我们最后写入的内容
  var origAttr = new WeakMap();   // 元素 -> {属性名: 英文原文}
  var writtenAttr = new WeakMap();// 元素 -> {属性名: 我们最后写入的内容}

  /* ---- 基础工具 --------------------------------------------------------- */

  function lookup(s) {
    if (!s) return null;
    if (Object.prototype.hasOwnProperty.call(DICT, s)) return DICT[s];
    var i, m;
    for (i = 0; i < PATTERNS.length; i++) {
      m = s.match(PATTERNS[i][0]);
      if (m) return fill(PATTERNS[i][1], m);
    }
    for (i = 0; i < TPL.length; i++) {
      m = s.match(TPL[i][0]);
      if (m) return fill(TPL[i][1], m);
    }
    return null;
  }

  function fill(tpl, m) {
    return tpl.replace(/\$(\d)/g, function (_, d) {
      return m[Number(d)] == null ? "" : m[Number(d)];
    });
  }

  /* 长段落里带换行/缩进，词典键是压平空白的版本，所以两级查找 */
  function lookupFlat(s) {
    var hit = lookup(s);
    if (hit) return hit;
    var flat = s.replace(/\s+/g, " ").trim();
    return flat === s ? null : lookup(flat);
  }

  /* 节点是否在「不许碰」的区域里（图、脚本、输入框、显式标记） */
  function blocked(el) {
    while (el && el.nodeType === 1) {
      if (SKIP_TAG[el.tagName]) return true;
      if (el.hasAttribute("data-i18n-keep")) return true;
      var cls = el.className;
      if (typeof cls === "string" && cls.indexOf("no-i18n") !== -1) return true;
      el = el.parentElement;
    }
    return false;
  }

  /* 用中文替换掉英文原文里那一段（保留前后空白 / 换行） */
  function swap(en, core, out) {
    return en.replace(core, function () { return out; });
  }

  /* ---- 文本节点 --------------------------------------------------------- */

  function applyText(node) {
    var cur = node.nodeValue;
    if (!cur || !/\S/.test(cur)) return;

    var en = origText.get(node);
    if (en === undefined || (cur !== en && cur !== lastWrite.get(node))) {
      /* 第一次见，或被 Shiny 换成了新内容 —— 当前值就是新的英文原文 */
      en = cur;
      origText.set(node, en);
    }

    if (lang === "en") {
      if (cur !== en) {
        node.nodeValue = en;
        lastWrite.set(node, en);
      }
      return;
    }

    var core = en.trim();
    if (!/[A-Za-z]/.test(core)) return;          /* 纯数字 / 纯符号不动 */
    var out = lookupFlat(core);
    if (!out) return;

    var next = swap(en, core, out);
    if (cur !== next) {
      node.nodeValue = next;
      lastWrite.set(node, next);
    }
  }

  /* ---- 属性（placeholder / title）--------------------------------------- */

  var ATTRS = ["placeholder", "title"];

  function applyAttrs(el) {
    var store = origAttr.get(el);
    if (!store) { store = {}; origAttr.set(el, store); }
    var wrote = writtenAttr.get(el);
    if (!wrote) { wrote = {}; writtenAttr.set(el, wrote); }

    for (var i = 0; i < ATTRS.length; i++) {
      var a = ATTRS[i];
      if (!el.hasAttribute(a)) continue;
      var cur = el.getAttribute(a);
      if (!(a in store)) {
        store[a] = cur;
      } else if (wrote[a] !== undefined && cur !== wrote[a]) {
        store[a] = cur;                          /* 外部改了，以新的英文为准 */
      }
      var en = store[a];

      if (lang === "en") {
        if (cur !== en) { el.setAttribute(a, en); wrote[a] = en; }
        continue;
      }
      var core = (en || "").trim();
      if (!core || !/[A-Za-z]/.test(core)) continue;
      var out = lookupFlat(core);
      if (!out) continue;
      var v = swap(en, core, out);
      if (cur !== v) { el.setAttribute(a, v); wrote[a] = v; }
    }
  }

  /* ---- 遍历 ------------------------------------------------------------- */

  function walk(root) {
    if (!root) return;
    if (root.nodeType === 3) {
      if (!blocked(root.parentElement)) applyText(root);
      return;
    }
    var el = (root.nodeType === 1) ? root : document.body;
    if (!el || blocked(el)) return;

    if (el.hasAttribute && (el.hasAttribute("placeholder") || el.hasAttribute("title"))) {
      applyAttrs(el);
    }
    var withAttr = el.querySelectorAll("[placeholder],[title]");
    for (var i = 0; i < withAttr.length; i++) {
      if (!blocked(withAttr[i])) applyAttrs(withAttr[i]);
    }

    var tw = document.createTreeWalker(el, NodeFilter.SHOW_TEXT, null);
    var n;
    while ((n = tw.nextNode())) {
      if (!blocked(n.parentElement)) applyText(n);
    }
  }

  /* ---- 观察动态内容 ----------------------------------------------------- */

  var obs = new MutationObserver(function (muts) {
    if (busy || lang !== "zh") return;
    busy = true;
    try {
      for (var i = 0; i < muts.length; i++) {
        var m = muts[i];
        if (m.type === "characterData") {
          var nd = m.target;
          if (!nd || blocked(nd.parentElement)) continue;
          if (lastWrite.get(nd) === nd.nodeValue) continue;  /* 自己写的，别当外部更新 */
          origText["delete"](nd);                            /* Shiny 换了新英文 */
          applyText(nd);
        } else if (m.addedNodes && m.addedNodes.length) {
          for (var j = 0; j < m.addedNodes.length; j++) walk(m.addedNodes[j]);
        }
      }
    } finally {
      busy = false;
    }
  });

  /* ---- 语言切换 --------------------------------------------------------- */

  var origTitle = null;

  function applyTitle() {
    if (origTitle === null) origTitle = document.title || "";
    if (!origTitle) return;
    if (lang === "en") { if (document.title !== origTitle) document.title = origTitle; return; }
    var out = lookupFlat(origTitle.trim());
    if (out) document.title = out;
  }

  function syncSwitcher() {
    var btns = document.querySelectorAll(".lang-btn");
    for (var i = 0; i < btns.length; i++) {
      var on = btns[i].getAttribute("data-lang") === lang;
      btns[i].classList.toggle("active", on);
      btns[i].setAttribute("aria-pressed", on ? "true" : "false");
    }
  }

  function apply(next) {
    lang = (next === "zh") ? "zh" : "en";
    document.documentElement.setAttribute("lang", lang === "zh" ? "zh-CN" : "en");
    document.body.setAttribute("data-lang", lang);

    /* 页脚访客统计由 /stats/map.js 渲染，它按容器的 data-lang 选语言 */
    var visit = document.getElementById("syri-visit");
    if (visit) visit.setAttribute("data-lang", lang);

    walk(document.body);
    applyTitle();
    syncSwitcher();
    try { localStorage.setItem(STORE_KEY, lang); } catch (e) { /* 隐私模式 */ }
  }

  function initial() {
    try {
      var q = new URLSearchParams(window.location.search).get("lang");
      if (q === "zh" || q === "en") return q;
      var s = localStorage.getItem(STORE_KEY);
      if (s === "zh" || s === "en") return s;
    } catch (e) { /* ignore */ }
    var nav = (navigator.language || navigator.userLanguage || "").toLowerCase();
    return nav.indexOf("zh") === 0 ? "zh" : "en";
  }

  window.SyriLang = {
    get: function () { return lang; },
    set: function (l) { apply(l); },
    toggle: function () { apply(lang === "zh" ? "en" : "zh"); }
  };

  function boot() {
    apply(initial());
    obs.observe(document.body, { childList: true, subtree: true, characterData: true });
    /* Shiny 连上之后会再刷一轮输入控件（selectize 等），补一次 */
    document.addEventListener("shiny:connected", function () {
      setTimeout(function () { walk(document.body); }, 300);
    });
    document.addEventListener("shiny:value", function () {
      if (lang === "zh") setTimeout(function () { walk(document.body); }, 0);
    });
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", boot);
  } else {
    boot();
  }
})();
