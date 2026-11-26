/* =============================================================================
 *  i18n.js  --  本地版的界面语言切换（中文 / English）
 *
 *  与在线版的关系：同一个思路，方向相反。
 *    · 在线版默认英文，词典是「英文原文 -> 中文」；
 *    · 本地版默认中文，词典是「中文原文 -> 英文」（www/i18n.en.js）。
 *  因此这里把「切到 zh」当作「还原原文」，「切到 en」当作「替换成英文」，
 *  其余机制（跳过图、WeakMap 记原文、MutationObserver 盯动态内容）完全一样。
 *
 *  为什么在浏览器端做：
 *    · 界面是启动时一次性构建的静态 HTML，服务端没有「按语言重建 UI」的入口；
 *    · 更要紧的是图（PNG / ggiraph SVG）由服务端用英文画好，必须保持英文。
 *      在 DOM 上翻译时跳过 <svg> / <canvas> / <img>，图里的字天然不动。
 *
 *  三条覆盖不到整句时的兜底：
 *    1. 压平空白再查一次（长段落里的换行与缩进）；
 *    2. 同一文本节点里塞了多段（htmltools 用换行拼接子节点）就按换行切开逐段翻；
 *    3. DataTables 的列头提示是「列名: activate to sort column ascending」，
 *       翻前半截、后半截原样保留。
 *
 *  对外接口：SyriLang.set('zh'|'en') / SyriLang.get() / SyriLang.toggle()
 *  语言优先级：?lang= 参数 > localStorage > 默认中文
 *  （本地版不给「浏览器语言」投票权：这台机器默认就该是中文界面。）
 * ========================================================================== */
(function () {
  "use strict";

  var DICT = window.SYRI_I18N_EN || {};
  var STORE_KEY = "syri.lang";

  /* DataTables 的列头提示：中文列名 + 英文后缀，只能拆开处理 */
  var DT_SORT = /^(.+?): (activate to sort column (?:ascending|descending))$/;

  /* sprintf 模板转出来的正则（见 _i18n/build_suite_i18n.py，随词典一起生成） */
  var TPL = (window.SYRI_I18N_PAT_EN || []).map(function (p) {
    try { return [new RegExp(p[0]), p[1]]; } catch (e) { return null; }
  }).filter(Boolean);

  var SKIP_TAG = {
    SCRIPT: 1, STYLE: 1, NOSCRIPT: 1, TEXTAREA: 1, CODE: 1, PRE: 1,
    SVG: 1, CANVAS: 1, KBD: 1, SAMP: 1
  };

  var CJK = /[\u4e00-\u9fff\u3000-\u303f\uff00-\uffef]/;

  var lang = "zh";
  var busy = false;                // observer 回调期间不重复进入
  var origText = new WeakMap();    // 文本节点 -> 中文原文
  var lastWrite = new WeakMap();   // 文本节点 -> 我们最后写入的内容
  var origAttr = new WeakMap();    // 元素 -> {属性名: 中文原文}
  var writtenAttr = new WeakMap(); // 元素 -> {属性名: 我们最后写入的内容}

  /* ---- 基础工具 --------------------------------------------------------- */

  function lookup(s) {
    if (!s) return null;
    if (Object.prototype.hasOwnProperty.call(DICT, s)) return DICT[s];

    var m = s.match(DT_SORT);
    if (m) {
      var head = lookup(m[1]);
      if (head) return head + ": " + m[2];
    }

    var i;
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

  /* 用英文替换掉中文原文里那一段（保留前后空白 / 换行） */
  function swap(zh, core, out) {
    return zh.replace(core, function () { return out; });
  }

  /* 同一节点里有多段时逐段翻：贪心取最长命中
   *
   * 为什么不能简单地按换行切：R 源码里的长字符串本身就带换行缩进，一个段落
   * 在 DOM 里是「多行 + 缩进」的一个文本节点；而 htmltools 又把同一元素的
   * 多个子节点用换行拼在同一个节点里。两种换行长得一样，只能靠「谁在词典里」
   * 来定边界：
   *   pieces = 文本块与空白块交替；对每个文本块，从最远处往回试
   *   （把中间空白压成单个空格后查词典），命中就整段替换，否则原样保留。
   */
  function segment(raw) {
    var pieces = raw.split(/(\s+)/);
    if (pieces.length < 3) return null;

    var grown = false, out = [], i = 0;
    while (i < pieces.length) {
      if (i % 2 === 1) { out.push(pieces[i]); i++; continue; }   /* 空白原样 */

      var hit = null, j = i;
      for (var k = i; k < pieces.length; k += 2) {
        var cand = pieces.slice(i, k + 1).join("").replace(/\s+/g, " ").trim();
        if (cand.length > 600) break;                 /* 别把整页拼进来 */
        var got = lookup(cand);
        if (got) { hit = got; j = k; }                /* 记最长的那个 */
      }
      if (hit) {
        out.push(hit);
        grown = true;
        i = j + 1;
      } else {
        out.push(pieces[i]);
        i++;
      }
    }
    return grown ? out.join("") : null;
  }

  function translate(raw) {
    var core = (raw || "").trim();
    if (!core || !CJK.test(core)) return null;
    var out = lookupFlat(core);
    if (out) return swap(raw, core, out);
    return segment(raw);
  }

  /* ---- 文本节点 --------------------------------------------------------- */

  function applyText(node) {
    var cur = node.nodeValue;
    if (!cur || !/\S/.test(cur)) return;

    var zh = origText.get(node);
    if (zh === undefined || (cur !== zh && cur !== lastWrite.get(node))) {
      /* 第一次见，或被 Shiny 换成了新内容 —— 当前值就是新的中文原文 */
      zh = cur;
      origText.set(node, zh);
    }

    if (lang === "zh") {
      if (cur !== zh) {
        node.nodeValue = zh;
        lastWrite.set(node, zh);
      }
      return;
    }

    var next = translate(zh);
    if (!next || next === zh) return;
    if (cur !== next) {
      node.nodeValue = next;
      lastWrite.set(node, next);
    }
  }

  /* ---- 属性（placeholder / title / aria-label）-------------------------- */

  var ATTRS = ["placeholder", "title", "aria-label"];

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
        store[a] = cur;                          /* 外部改了，以新的中文为准 */
      }
      var zh = store[a];

      if (lang === "zh") {
        if (cur !== zh) { el.setAttribute(a, zh); wrote[a] = zh; }
        continue;
      }
      var next = translate(zh);
      if (!next || next === zh) continue;
      if (cur !== next) { el.setAttribute(a, next); wrote[a] = next; }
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

    if (el.hasAttribute && (el.hasAttribute("placeholder") ||
                            el.hasAttribute("title") ||
                            el.hasAttribute("aria-label"))) {
      applyAttrs(el);
    }
    var withAttr = el.querySelectorAll("[placeholder],[title],[aria-label]");
    for (var i = 0; i < withAttr.length; i++) {
      /* 判 blocked 要看父元素：<textarea> / <canvas> 自己的内容不翻，
         但它们的 placeholder / aria-label 是给人读的，应该翻 */
      if (!blocked(withAttr[i].parentElement)) applyAttrs(withAttr[i]);
    }

    var tw = document.createTreeWalker(el, NodeFilter.SHOW_TEXT, null);
    var n;
    while ((n = tw.nextNode())) {
      if (!blocked(n.parentElement)) applyText(n);
    }
  }

  /* ---- 观察动态内容 ----------------------------------------------------- */

  var obs = new MutationObserver(function (muts) {
    if (busy || lang !== "en") return;
    busy = true;
    try {
      for (var i = 0; i < muts.length; i++) {
        var m = muts[i];
        if (m.type === "attributes") {
          /* DataTables 画完表才写 title / aria-label 的排序提示 */
          if (!blocked(m.target.parentElement)) applyAttrs(m.target);
        } else if (m.type === "characterData") {
          var nd = m.target;
          if (!nd || blocked(nd.parentElement)) continue;
          if (lastWrite.get(nd) === nd.nodeValue) continue;  /* 自己写的，别当外部更新 */
          origText["delete"](nd);                            /* Shiny 换了新中文 */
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
    if (lang === "zh") { if (document.title !== origTitle) document.title = origTitle; return; }
    var out = translate(origTitle);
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
    lang = (next === "en") ? "en" : "zh";
    document.documentElement.setAttribute("lang", lang === "en" ? "en" : "zh-CN");
    document.body.setAttribute("data-lang", lang);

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
    return "zh";
  }

  window.SyriLang = {
    get: function () { return lang; },
    set: function (l) { apply(l); },
    toggle: function () { apply(lang === "en" ? "zh" : "en"); }
  };

  function boot() {
    apply(initial());
    obs.observe(document.body, {
      childList: true, subtree: true, characterData: true,
      attributes: true, attributeFilter: ["placeholder", "title", "aria-label"]
    });
    /* Shiny 连上之后会再刷一轮输入控件（selectize 等），补一次 */
    document.addEventListener("shiny:connected", function () {
      setTimeout(function () { walk(document.body); }, 300);
    });
    document.addEventListener("shiny:value", function () {
      if (lang === "en") setTimeout(function () { walk(document.body); }, 0);
    });
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", boot);
  } else {
    boot();
  }
})();
