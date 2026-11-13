/* =====================================================================
   TetonFlow :: www/tetondavis.js

   Client half of the idle watchdog, plus a few small conveniences.

   The server owns the decision to shut down (R/00_session.R); the browser
   only reports "someone is here" and renders the farewell notice. Doing
   it this way means a forgotten tab cannot keep the app alive, and a
   closed laptop cannot make the app think it is still in use.
   ===================================================================== */
(function () {
  "use strict";

  var PING_MS = 30000;          // report interaction at most this often
  var cfg = { limit_min: 1440, warn_min: 10, enabled: true };
  var lastPing = 0;
  var lastLocalActivity = Date.now();
  var warnShown = false;

  /* ---------------------------------------------------------------
     Activity reporting
     --------------------------------------------------------------- */
  function ping() {
    var now = Date.now();
    lastLocalActivity = now;
    if (warnShown) { hideWarn(); }
    if (now - lastPing < PING_MS) return;
    lastPing = now;
    if (window.Shiny && Shiny.setInputValue) {
      Shiny.setInputValue(".cd_ping", now, { priority: "event" });
    }
  }

  ["mousedown", "mousemove", "keydown", "wheel", "touchstart", "scroll"]
    .forEach(function (ev) {
      document.addEventListener(ev, ping, { passive: true, capture: true });
    });

  // A tab coming back to the foreground is activity worth reporting at once.
  document.addEventListener("visibilitychange", function () {
    if (!document.hidden) { lastPing = 0; ping(); }
  });

  /* ---------------------------------------------------------------
     Local countdown warning.

     Purely advisory: it tells a user who has been reading for a long
     time that the app is about to close, so they can click once and
     keep it. The authoritative timer is on the server.
     --------------------------------------------------------------- */
  function ensureWarn() {
    var el = document.getElementById("cd-idle-warn");
    if (el) return el;
    el = document.createElement("div");
    el.id = "cd-idle-warn";
    el.className = "cd-idle-warn";
    el.setAttribute("role", "status");
    document.body.appendChild(el);
    return el;
  }
  function hideWarn() {
    var el = document.getElementById("cd-idle-warn");
    if (el) el.classList.remove("cd-visible");
    warnShown = false;
  }
  function showWarn(minsLeft) {
    var el = ensureWarn();
    el.innerHTML =
      '<strong>Still there?</strong> TetonFlow closes after ' +
      fmtDur(cfg.limit_min) + ' of inactivity. ' +
      'Roughly ' + Math.max(1, Math.round(minsLeft)) + ' min left &mdash; ' +
      'move the mouse or click anything to reset the timer.';
    el.classList.add("cd-visible");
    warnShown = true;
  }

  function fmtDur(mins) {
    if (mins >= 1440) {
      var d = Math.round(mins / 1440);
      return d + (d === 1 ? " day" : " days");
    }
    if (mins >= 60) {
      var h = Math.round(mins / 60);
      return h + (h === 1 ? " hour" : " hours");
    }
    return Math.round(mins) + " min";
  }

  setInterval(function () {
    if (!cfg.enabled) return;
    var idleMin = (Date.now() - lastLocalActivity) / 60000;
    var left = cfg.limit_min - idleMin;
    if (left <= cfg.warn_min && left > 0) showWarn(left);
  }, 30000);

  /* ---------------------------------------------------------------
     Server messages
     --------------------------------------------------------------- */
  function esc(s) {
    return String(s === undefined || s === null ? "" : s)
      .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  }

  function onShiny(fn) {
    if (window.Shiny && Shiny.addCustomMessageHandler) fn();
    else document.addEventListener("shiny:connected", fn, { once: true });
  }

  onShiny(function () {
    Shiny.addCustomMessageHandler("cd_idle_config", function (m) {
      if (!m) return;
      cfg.limit_min = m.limit_min || cfg.limit_min;
      cfg.warn_min  = m.warn_min  || cfg.warn_min;
      cfg.enabled   = (m.enabled !== false);
      lastLocalActivity = Date.now();
    });

    /* The farewell notice. Covers the whole page, because the app behind
       it is no longer live and letting a user keep clicking a dead UI is
       worse than saying plainly that it closed. */
    Shiny.addCustomMessageHandler("cd_shutdown", function (m) {
      m = m || {};
      hideWarn();
      cfg.enabled = false;
      var ov = document.createElement("div");
      ov.className = "cd-shutdown-overlay";
      ov.innerHTML =
        '<div class="cd-shutdown-card">' +
          '<div class="cd-shutdown-mark">' + esc(m.app || "TetonFlow") + '</div>' +
          '<h1>' + esc(m.title || "TetonFlow has closed") + '</h1>' +
          '<p class="cd-shutdown-body">' + esc(m.body) + '</p>' +
          '<p class="cd-shutdown-hint">' + esc(m.hint) + '</p>' +
          (m.restart ? '<pre class="cd-shutdown-cmd">' + esc(m.restart) + '</pre>' : '') +
          '<p class="cd-shutdown-meta">' +
            (m.visits ? 'visitor #' + esc(m.visits) + ' &nbsp;&middot;&nbsp; ' : '') +
            (m.uptime ? 'uptime ' + esc(m.uptime) : '') +
          '</p>' +
        '</div>';
      document.body.appendChild(ov);
      requestAnimationFrame(function () { ov.classList.add("cd-visible"); });
    });

    // Report once at connect so the server's clock starts from a real
    // interaction rather than from app startup.
    lastPing = 0; ping();
  });

  /* ---------------------------------------------------------------
     Shiny's own disconnect screen. Replaced so an idle shutdown does
     not flash the grey "Disconnected from the server" box over the
     notice we just rendered.
     --------------------------------------------------------------- */
  document.addEventListener("shiny:disconnected", function () {
    if (document.querySelector(".cd-shutdown-overlay")) {
      var d = document.getElementById("shiny-disconnected-overlay");
      if (d) d.remove();
    }
  });

  /* ---------------------------------------------------------------
     Run Log: click timings, the Current Run and Progress boxes, the
     header indicator, the sidebar badge and the live console (server
     half: R/00_console.R; page: R/mod_runlog.R).

     Every action-button click is reported as input `cd_click`, with the
     page's settings at that moment, from the same input batch as the
     button's own value. The server answers with cd_action_start when it
     begins the work and cd_action_done when it has finished everything
     the click set off; console lines arrive as cd_console while the work
     is still running -- custom messages are written to the websocket at
     once, unlike outputs. The console is a plain element (#cd-live-console),
     not a Shiny output, so nothing greys it out while a step runs.

     Cancel running analysis: the server sends the session's cancel URL
     (cd_cancel_url) and says when a cancelable run starts and ends
     (cd_cancelable); the button posts to the URL, and the run stops at its
     next safe point (R/00_console.R).
     --------------------------------------------------------------- */
  var CONSOLE_MAX = 5000;       // lines kept in the browser; the download has all
  // The console's colour per level; the same table as CD_CONSOLE_CLASS
  // in R/00_console.R (tests/test_runlog.R checks they agree).
  var LEVEL_CLASS = { CLICK: "click", DOWNLOAD: "click", DONE: "success", FAIL: "error", ERROR: "error",
                      WARN: "warning", CANCEL: "warning", MSG: "message", NOTE: "message", PROGRESS: "event",
                      NAV: "nav", SESSION: "nav", INFO: "out", OUT: "out" };
  var clickN = 0;
  var running = null;           // { n, label, tab, started, t0, params } once the server has started it
  var waiting = {};             // n -> { label, tab, params } clicked, not yet started
  var lastDone = null;
  var lastParams = null;
  var lastPct = null;           // the last value the step's progress notification showed
  var ticker = null;
  var clearedT = "";            // Clear screen: lines stamped up to this time are hidden
  var cancelUrl = null;         // the session's cancel URL (cd_cancel_url)
  var cancelable = false;       // a run the Cancel button can stop is going (cd_cancelable)
  var cancelPending = false;    // Cancel pressed, the run has not stopped yet

  function pad2(n) { return (n < 10 ? "0" : "") + n; }
  function clockOf(s) { return String(s || "").replace(/^\d{4}-\d{2}-\d{2} /, ""); }
  function elapsedOf(ms) {
    var s = Math.max(0, Math.round(ms / 1000));
    return pad2(Math.floor(s / 60)) + ":" + pad2(s % 60);
  }
  function activeTab() {
    // A tab inside a sidebar group is a sub-item: its group is marked
    // active too, and comes first in the page, so look for the sub-item first.
    var a = document.querySelector(".sidebar-menu .treeview-menu li.active > a") ||
            document.querySelector(".sidebar-menu li.active > a");
    return a ? menuText(a) : "";
  }
  function menuText(a) {
    var c = a.cloneNode(true);    // without the Run Log badge ("Run Log done")
    c.querySelectorAll(".cd-runlog-badge, .pull-right-container").forEach(function (b) { b.remove(); });
    return c.textContent.replace(/\s+/g, " ").trim();
  }
  // The page a button sits on, by its menu name: the tab pane that holds
  // the button (shiny-tab-<name>) is the page. Read from the button, not
  // from the sidebar's highlight, which can name the group ("Cytoprofiling
  // Analysis") instead of the page inside it.
  function tabOf(b) {
    var pane = b && b.closest ? b.closest(".tab-pane[id^='shiny-tab-']") : null;
    if (!pane) return "";
    var name = pane.id.replace(/^shiny-tab-/, "");
    var a = document.querySelector('.sidebar-menu a[data-value="' + name + '"]');
    return a ? menuText(a) : "";
  }
  function setText(id, txt) { var e = document.getElementById(id); if (e && e.textContent !== txt) e.textContent = txt; }

  // The page's settings at a click, as "label = value" -- what the user
  // sees: an option's text, not its code. Visible inputs of the button's
  // page only; buttons, uploads and tables are not settings.
  function shownValue(el) {
    if (el.tagName === "SELECT") {
      return Array.from(el.selectedOptions || []).map(function (o) { return o.text; }).join(", ");
    }
    if (el.classList.contains("shiny-input-radiogroup") || el.classList.contains("shiny-input-checkboxgroup")) {
      return Array.from(el.querySelectorAll("input:checked")).map(function (i) {
        var l = i.closest("label"); return l ? l.textContent.replace(/\s+/g, " ").trim() : i.value;
      }).join(", ");
    }
    if (el.type === "checkbox") return el.checked ? "yes" : "no";
    return String(el.value == null ? "" : el.value);
  }
  function labelOf(el, pane) {
    var l = document.getElementById(el.id + "-label");
    if (!l && window.CSS && CSS.escape) l = pane.querySelector('label[for="' + CSS.escape(el.id) + '"]');
    if (!l && el.type === "checkbox") l = el.closest("label");
    return l ? l.textContent.replace(/\s+/g, " ").trim() : "";
  }
  function paramsOf(b) {
    var pane = b.closest ? b.closest(".tab-pane") : null;
    if (!pane) return [];
    var out = [];
    pane.querySelectorAll(".shiny-bound-input").forEach(function (el) {
      // Visible on the page: judged by the control's container, since a
      // selectize menu hides its own <select> and shows a widget beside it.
      var box = el.closest(".shiny-input-container") || el;
      if (out.length >= 40 || !el.id || box.offsetParent === null) return;
      if (el.classList.contains("action-button") || el.type === "file" || el.closest(".datatables") ||
          el.closest(".modal")) return;
      var lab = labelOf(el, pane), v = shownValue(el);
      if (!lab || v === "") return;
      if (v.length > 80) v = v.slice(0, 77) + "...";
      out.push(lab + " = " + v);
    });
    return out;
  }

  // The step's own progress notification (bottom right), if it shows one:
  // its value in percent (null while it has none) and its text.
  function shinyProgress() {
    var ps = document.querySelectorAll(".shiny-progress-notification");
    if (!ps.length) return null;
    var p = ps[ps.length - 1], track = p.querySelector(".progress"), bar = p.querySelector(".progress-bar");
    var pct = null;
    if (bar && track && track.style.display !== "none") {
      var w = parseFloat(bar.style.width);
      if (isFinite(w)) pct = Math.max(0, Math.min(100, Math.round(w)));
    }
    var t = function (s) { var e = p.querySelector(s); return e ? e.textContent.trim() : ""; };
    return { pct: pct, text: [t(".progress-message"), t(".progress-detail")].filter(Boolean).join(" -- ") };
  }
  function setBar(state, pct, label) {
    var bar = document.getElementById("cd-rl-bar");
    if (!bar) return;
    var wrap = bar.closest(".cd-run-progress");
    if (wrap) wrap.setAttribute("data-state", state);
    bar.classList.remove("progress-bar-info", "progress-bar-success", "progress-bar-danger",
                         "progress-bar-striped", "active");
    if (state === "running") bar.classList.add("progress-bar-striped", "active");
    else if (state === "completed") bar.classList.add("progress-bar-success");
    else if (state === "failed") bar.classList.add("progress-bar-danger");
    else bar.classList.add("progress-bar-info");
    bar.style.width = pct + "%";
    bar.setAttribute("aria-valuenow", String(pct));
    if (bar.textContent !== label) bar.textContent = label;
  }
  // The sidebar's Run Log item: running, done or failed (www/tetondavis.css).
  function setBadge(state) {
    var a = document.querySelector('.sidebar-menu a[data-value="runlog"]');
    if (!a) return;
    var b = a.querySelector(".cd-runlog-badge");
    if (!state) { if (b) b.remove(); return; }
    if (!b) { b = document.createElement("span"); a.appendChild(b); }
    b.className = "cd-runlog-badge " + (state === "stopped" ? "failed" : state);
    if (b.textContent !== state) b.textContent = state;
  }
  var badgeState = null;

  function setStatus(cls, header, body) {
    var ind = document.getElementById("cd-run-indicator");
    if (ind) {
      ind.className = "cd-run-indicator sr-only " + cls;   // read aloud; seen as the Run Log badge
      ind.innerHTML = header;
    }
    var now = document.getElementById("cd-run-now");
    if (now) {
      now.className = "cd-run-now sr-only " + cls;
      now.innerHTML = body;
    }
  }
  function showParams(p) {
    setText("cd-rl-params", p && p.length ? p.join("\n") : "No parameters captured yet.");
  }
  function render() {
    if (running) {
      var el = elapsedOf(Date.now() - running.t0);
      var sp = shinyProgress();
      if (sp && sp.pct !== null) lastPct = sp.pct;
      setStatus("cd-busy",
        "Running: " + esc(running.label) + " &middot; " + el,
        "<strong>Running:</strong> " + esc(running.label) +
        (running.tab ? " (" + esc(running.tab) + ")" : "") +
        " &mdash; started " + esc(clockOf(running.started)) + ", " + el + " elapsed.");
      setText("cd-rl-section", running.tab || "-"); setText("cd-rl-action", running.label);
      setText("cd-rl-status", "Running"); setText("cd-rl-started", running.started || "");
      setText("cd-rl-finished", "");
      setText("cd-rl-detail", running.label + " is running: " + el + " elapsed." +
              (sp && sp.text ? "\n" + sp.text : ""));
      if (lastPct !== null) setBar("running", lastPct, lastPct + "%");
      else setBar("running", 100, "running");
      badgeState = "running"; setBadge(badgeState);
      return;
    }
    var nWait = Object.keys(waiting).length;
    if (nWait) {
      // Clicked, not yet started by the server: already this action's run,
      // not the last one's result.
      var w = waiting[Object.keys(waiting)[0]];
      setStatus("cd-busy", "Waiting: " + esc(w.label),
        "<strong>Waiting:</strong> " + esc(w.label) + " is queued behind the step in progress.");
      setText("cd-rl-section", w.tab || "-"); setText("cd-rl-action", w.label);
      setText("cd-rl-status", "Waiting to start"); setText("cd-rl-started", ""); setText("cd-rl-finished", "");
      setText("cd-rl-detail", w.label + " is waiting for the server to start it.");
      showParams(w.params);
      setBar("running", 100, "waiting");
      badgeState = "running"; setBadge(badgeState);
      return;
    }
    if (lastDone) {
      var cancelled = lastDone.outcome === "cancelled";
      var failed = lastDone.outcome === "failed" || cancelled;
      var head = cancelled ? "Cancelled" : (failed ? "Failed" : "Completed");
      setStatus(failed ? "cd-failed" : "cd-idle",
        (failed ? head + ": " : "Idle &middot; last: ") + esc(lastDone.label),
        "<strong>" + (failed ? head + "." : "Idle.") + "</strong> Last action: " +
        esc(lastDone.label) + (lastDone.tab ? " (" + esc(lastDone.tab) + ")" : "") +
        " &mdash; " + esc(lastDone.outcome) + " at " + esc(clockOf(lastDone.completed)) +
        " after " + esc(lastDone.duration) + "." +
        (lastDone.note ? "<br/>" + esc(lastDone.note) : ""));
      setText("cd-rl-section", lastDone.tab || "-"); setText("cd-rl-action", lastDone.label);
      setText("cd-rl-status", head);
      setText("cd-rl-started", lastDone.started || ""); setText("cd-rl-finished", lastDone.completed || "");
      setText("cd-rl-detail", head + ": " + lastDone.label + ", after " +
              lastDone.duration + "." + (lastDone.note ? "\n" + lastDone.note : ""));
      setBar(failed ? "failed" : "completed", failed ? (lastPct === null ? 100 : lastPct) : 100,
             cancelled ? "cancelled" : (failed ? "failed" : "100%"));
      badgeState = cancelled ? "stopped" : (failed ? "failed" : "done"); setBadge(badgeState);
      return;
    }
    setStatus("cd-idle", "Idle", "<strong>Idle.</strong> Nothing has run in this session yet.");
  }

  // A click is reported from the button's OWN value change, not from the
  // click event. Shiny sends inputs on a microtask, and for a real mouse
  // click the browser runs microtasks between a capture-phase click
  // listener and the button's handler: the click record went in one
  // message and the button's value in the next, so the server closed the
  // action before the work had started and every click read 0.0 s
  // (WebDriver clicks, dispatched from script, batch both, which is why a
  // headless check did not see it). Here the record is queued inside the
  // button's own setInput call, before its value, and the two are sent in
  // one message. `val` lets the server wait for the value if they ever do
  // arrive apart (R/00_console.R).
  $(document).on("shiny:inputchanged", function (e) {
    var b = e.el;
    if (!b || !b.id || e.name !== b.id) return;
    if (!(b.classList && b.classList.contains("action-button"))) return;
    // A shinyWidgets download button is an action button wrapping the
    // download link; the download is timed where it runs (cd_log_download).
    if (b.querySelector && b.querySelector(".shiny-download-link")) return;
    if (!(window.Shiny && Shiny.setInputValue)) return;
    var v = Number(e.value);
    if (!(v > 0) || b.__cdVal === v) return;   // binding sends 0; a resend is not a click
    b.__cdVal = v;
    clickN += 1;
    var label = (b.textContent || "").replace(/\s+/g, " ").trim() || b.id;
    var tab = tabOf(b) || activeTab();
    var params = [];
    try { params = paramsOf(b); } catch (err) { params = []; }
    waiting[clickN] = { label: label, tab: tab, params: params };
    Shiny.setInputValue("cd_click", { n: clickN, id: b.id, label: label, tab: tab,
                                      t: Date.now(), val: v, bound: true, params: params });
    render();
  });

  // ---- the console ---------------------------------------------------
  function consoles() { return document.querySelectorAll("[data-cd-console]"); }
  function countLines() {
    var c = document.querySelector("[data-cd-console]");
    var n = c ? c.querySelectorAll(".cl:not(.cl-cleared)").length : 0;
    setText("cd-console-count", n + (n === 1 ? " line" : " lines"));
  }
  function applyCleared(root) {
    if (!clearedT) return;
    root.querySelectorAll(".cl[data-t]").forEach(function (l) {
      if (l.getAttribute("data-t") <= clearedT) l.classList.add("cl-cleared");
    });
  }
  function followOn() { var f = document.getElementById("cd-console-follow"); return !f || f.checked; }
  // One message from the server is a batch of lines ({entries: [...]}),
  // each {t, level, text}; an older single-line message is a batch of one.
  function appendConsole(m) {
    var es = (m && m.entries) ? m.entries : [m];
    consoles().forEach(function (c) {
      var frag = document.createDocumentFragment();
      es.forEach(function (e) {
        if (!e) return;
        var d = document.createElement("div");
        d.className = "cl cl-" + (LEVEL_CLASS[String(e.level || "").toUpperCase()] || "log");
        if (e.t) d.setAttribute("data-t", e.t);
        d.textContent = "[" + (e.t || "") + "] [" + (e.level || "") + "] " + (e.text || "");
        frag.appendChild(d);
      });
      c.appendChild(frag);
      // keep the browser's copy bounded; the full log is a download
      var extra = c.childElementCount - CONSOLE_MAX;
      while (extra-- > 0 && c.firstChild) c.removeChild(c.firstChild);
      if (followOn()) c.scrollTop = c.scrollHeight;
    });
    countLines();
  }

  // ---- Cancel running analysis -----------------------------------------
  function setCancel() {
    var btn = document.getElementById("cd-cancel-run");
    if (!btn) return;
    var can = cancelable && !!cancelUrl;
    if (!can) cancelPending = false;
    btn.disabled = !can || cancelPending;
    var lab = btn.querySelector(".cd-cancel-label");
    if (lab) lab.textContent = cancelPending ? "Cancelling..." : "Cancel running analysis";
    if (!can) {
      var n = document.querySelector(".cd-cancel-note");
      if (n && n.getAttribute("data-keep") !== "1") n.textContent = "";
    }
  }
  function cancelNote(txt, keep) {
    var n = document.querySelector(".cd-cancel-note");
    if (!n) return;
    n.textContent = txt;
    if (keep) n.setAttribute("data-keep", "1"); else n.removeAttribute("data-keep");
  }
  function requestCancel() {
    if (!cancelUrl || !cancelable || cancelPending) return;
    cancelPending = true;
    setCancel();
    cancelNote("Cancel requested: the run stops at its next safe point (a single long calculation " +
               "finishes first). Nothing from this run is applied; earlier results are kept.");
    var url = cancelUrl + (cancelUrl.indexOf("?") === -1 ? "?" : "&") + "t=" + Date.now();
    var failed = function () {
      cancelPending = false; setCancel();
      cancelNote("The cancel request could not be sent; try again.");
    };
    var done = function (r) {
      if (r && r.running === false) {
        cancelPending = false; setCancel();
        cancelNote("Nothing that can be cancelled is running now.");
      }
    };
    if (window.fetch) {
      window.fetch(url, { method: "POST", cache: "no-store", credentials: "same-origin" })
        .then(function (r) { if (!r.ok) { failed(); return null; } return r.json().catch(function () { return null; }); },
              failed)
        .then(function (j) { if (j) done(j); });
    } else {
      $.ajax({ url: url, type: "POST", cache: false, dataType: "json", success: done, error: failed });
    }
  }
  $(document).on("click", "#cd-cancel-run", requestCancel);

  onShiny(function () {
    Shiny.addCustomMessageHandler("cd_console", function (m) {
      if (!m) return;
      appendConsole(m);
      if (running) render();      // the progress notification moves with the lines
    });
    Shiny.addCustomMessageHandler("cd_action_start", function (m) {
      if (!m) return;
      var w = waiting[m.n];
      delete waiting[m.n];
      lastPct = null;
      running = { n: m.n, label: m.label, tab: m.tab, started: m.started, t0: Date.now(),
                  params: (w && w.params) || m.params || [] };
      lastParams = running.params; showParams(lastParams);
      if (!ticker) ticker = setInterval(render, 1000);
      render();
    });
    Shiny.addCustomMessageHandler("cd_action_done", function (m) {
      if (!m) return;
      delete waiting[m.n];
      // a download finishing does not end a click that is still running
      if (m.kind !== "download" && running && running.n === m.n) running = null;
      lastDone = m;
      if (!running && ticker) { clearInterval(ticker); ticker = null; }
      if (m.outcome === "cancelled")
        cancelNote("Cancelled: " + (m.label || "the run") + ". Nothing from it was applied; earlier results are kept.", true);
      render();
    });
    Shiny.addCustomMessageHandler("cd_cancel_url", function (m) {
      cancelUrl = (m && m.url) ? m.url : null;
      setCancel();
    });
    Shiny.addCustomMessageHandler("cd_cancelable", function (m) {
      cancelable = !!(m && m.on);
      if (cancelable) cancelNote("", false);
      setCancel();
    });
  });

  // Bulk Downloads: the page's own bar and status while the ZIP is built
  // (R/mod_export.R), as GeomxFlow's.
  onShiny(function () {
    Shiny.addCustomMessageHandler("cd_bulk_progress", function (m) {
      if (!m) return;
      var bar = document.getElementById(m.bar), st = document.getElementById(m.status);
      var pct = Math.max(0, Math.min(100, Number(m.percent) || 0));
      if (bar) {
        bar.classList.remove("progress-bar-info", "progress-bar-success", "progress-bar-danger",
                             "progress-bar-striped", "active");
        if (m.state === "running") bar.classList.add("progress-bar-striped", "active");
        else if (m.state === "completed") bar.classList.add("progress-bar-success");
        else if (m.state === "failed" || m.state === "cancelled") bar.classList.add("progress-bar-danger");
        else bar.classList.add("progress-bar-info");
        bar.style.width = pct + "%";
        bar.setAttribute("aria-valuenow", String(Math.floor(pct)));
        bar.textContent = m.state === "cancelled" ? "cancelled" : Math.floor(pct) + "%";
      }
      if (st) {
        var head = { running: "Running", completed: "Completed", failed: "Failed",
                     cancelled: "Cancelled" }[m.state] || "Idle";
        var fin = m.state === "completed" || m.state === "failed" || m.state === "cancelled";
        st.textContent = head + "\n" + (m.text || "") + (fin ? "\nFinished at: " + (m.at || "") : "");
      }
    });
  });

  // The toolbar: wrapping, the filter, Clear screen.
  $(document).on("change", "#cd-console-wrap", function () {
    var on = this.checked;
    consoles().forEach(function (c) { c.classList.toggle("nowrap", !on); });
  });
  $(document).on("change", "#cd-console-filter", function () {
    var v = this.value;
    consoles().forEach(function (c) {
      c.classList.remove("filter-actions", "filter-issues");
      if (v !== "all") c.classList.add("filter-" + v);
    });
  });
  $(document).on("click", "#cd-console-clear", function () {
    var c = document.querySelector("[data-cd-console]");
    if (!c) return;
    c.querySelectorAll(".cl[data-t]").forEach(function (l) {
      var t = l.getAttribute("data-t"); if (t > clearedT) clearedT = t;
    });
    applyCleared(c);
    c.querySelectorAll(".cl:not([data-t])").forEach(function (l) { l.classList.add("cl-cleared"); });
    countLines();
  });
  // The sidebar is redrawn by the server now and then (data loaded, a
  // tab appears): put the Run Log badge back on it. Shiny raises
  // shiny:value through jQuery, so it is listened to through jQuery.
  $(document).on("shiny:value", function (e) {
    if (e.target && e.target.id === "menu") setTimeout(function () { setBadge(badgeState); setCancel(); }, 0);
  });
  // Opening the Run Log page shows the newest line.
  $(document).on("shown.bs.tab", 'a[data-value="runlog"]', function () {
    setTimeout(function () { consoles().forEach(function (c) { if (followOn()) c.scrollTop = c.scrollHeight; }); }, 50);
  });

  /* ---------------------------------------------------------------
     Small conveniences
     --------------------------------------------------------------- */
  // Copy a citation / command block on click.
  document.addEventListener("click", function (e) {
    var t = e.target.closest ? e.target.closest("[data-cd-copy]") : null;
    if (!t) return;
    var txt = t.getAttribute("data-cd-copy") || t.textContent;
    if (navigator.clipboard) {
      navigator.clipboard.writeText(txt).then(function () {
        t.classList.add("cd-copied");
        setTimeout(function () { t.classList.remove("cd-copied"); }, 1200);
      });
    }
  });

  /* ---------------------------------------------------------------
     Sample sheet editing (R/mod_data.R, inside .cd-sheet).

     DT's cell editor opens on a double-click and saves only when it
     loses focus; Enter did nothing, and typing went after the old text.
     Here a single click opens a cell with its text selected, so typing
     replaces it; Enter saves and opens the cell below (Shift+Enter the
     one above), Tab the next editable cell to the right (Shift+Tab left),
     Esc cancels. A paste of more than one cell -- a column or block from
     a spreadsheet, or a table with a Well column -- is sent to the server
     as <table id>_paste with the cell it landed on (cd_sheet_paste()).
     Locked columns (td.cd-locked) never open.
     --------------------------------------------------------------- */
  function sheetEditor(el) {
    return el && el.tagName === "INPUT" && el.closest ? el.closest(".cd-sheet td") : null;
  }
  function sheetOpen(td) {
    if (!td || td.classList.contains("cd-locked")) return null;
    var inp = td.querySelector("input");
    if (!inp) { $(td).trigger("dblclick"); inp = td.querySelector("input"); }
    if (inp) {
      if (inp.dataset.cdOrig === undefined) inp.dataset.cdOrig = inp.value;
      inp.focus(); inp.select();
      if (td.scrollIntoView) td.scrollIntoView({ block: "nearest", inline: "nearest" });
    }
    return inp;
  }
  function sheetNext(tr, col, dir) {
    var c = col + dir;
    while (tr) {
      while (c >= 0 && c < tr.children.length) {
        if (!tr.children[c].classList.contains("cd-locked")) return tr.children[c];
        c += dir;
      }
      tr = dir > 0 ? tr.nextElementSibling : tr.previousElementSibling;
      c = dir > 0 ? 0 : (tr ? tr.children.length - 1 : -1);
    }
    return null;
  }
  $(document).on("click", ".cd-sheet table.dataTable tbody td", function (e) {
    if (e.target !== this) return;               // a click inside an open editor
    sheetOpen(this);
  });
  document.addEventListener("focusin", function (e) {
    var td = sheetEditor(e.target);
    if (!td) return;
    var inp = e.target;
    if (inp.dataset.cdOrig === undefined) inp.dataset.cdOrig = inp.value;
    try { inp.select(); } catch (x) {}
  }, true);
  // Capture phase, so this runs before DT's own blur handler, which
  // replaces the editor with the saved value (and so detaches it: a
  // focusout listener would never see it).
  document.addEventListener("blur", function (e) {
    var td = sheetEditor(e.target);
    if (!td) return;
    var inp = e.target, orig = inp.dataset.cdOrig, val = inp.value;
    if (orig !== undefined && val !== orig) td.classList.add("cd-edited");
  }, true);
  document.addEventListener("keydown", function (e) {
    var td = sheetEditor(e.target);
    if (!td) return;
    var inp = e.target, tr = td.parentElement;
    var col = Array.prototype.indexOf.call(tr.children, td);
    var next = null;
    if (e.key === "Enter") {
      var tr2 = e.shiftKey ? tr.previousElementSibling : tr.nextElementSibling;
      next = tr2 ? tr2.children[col] : null;
    } else if (e.key === "Tab") {
      next = sheetNext(tr, col, e.shiftKey ? -1 : 1);
    } else if (e.key === "Escape") {
      if (inp.dataset.cdOrig !== undefined) inp.value = inp.dataset.cdOrig;
      e.preventDefault(); inp.blur(); return;
    } else {
      return;
    }
    e.preventDefault(); e.stopPropagation();
    inp.blur();                                   // DT saves on blur
    if (next) sheetOpen(next);
  }, true);
  document.addEventListener("paste", function (e) {
    var td = sheetEditor(e.target);
    if (!td) return;
    var cd = e.clipboardData || window.clipboardData;
    var txt = cd ? cd.getData("text") : "";
    if (!txt || !/[\t\n\r]/.test(txt.replace(/[\r\n]+$/, ""))) return;   // one value: typed as usual
    e.preventDefault();
    var inp = e.target, out = td.closest(".html-widget-output");
    var api = $(td).closest("table").DataTable(), idx = api.cell(td).index();
    if (inp.dataset.cdOrig !== undefined) inp.value = inp.dataset.cdOrig;
    inp.blur();
    if (out && out.id && window.Shiny && Shiny.setInputValue)
      Shiny.setInputValue(out.id + "_paste", { row: idx.row + 1, col: idx.column, text: txt,
                                                n: Date.now() }, { priority: "event" });
  }, true);

  /* ---------------------------------------------------------------
     Run panels: a box that holds a run button (.cd-run) and is not a
     figure or table box is a settings box: blue, as the boxes the page
     layout puts on the left (www/tetondavis.css). Set as a class, and
     redone when the server draws new UI -- several run buttons sit in
     panels drawn after the page loads.
     --------------------------------------------------------------- */
  var runMarkPending = false;
  function markRunBoxes() {
    runMarkPending = false;
    var boxes = document.querySelectorAll(".box");
    for (var i = 0; i < boxes.length; i++) {
      var b = boxes[i], cl = b.classList;
      var has = !!b.querySelector(".cd-run") && !cl.contains("cd-box-figure") && !cl.contains("cd-box-table");
      if (has !== cl.contains("cd-run-box")) cl.toggle("cd-run-box", has);
      // A box the server drew (R/00_layout.R colours the page's own): a
      // figure orange, a table green.
      if (!has && !cl.contains("cd-box-figure") && !cl.contains("cd-box-table") && !cl.contains("cd-box-settings") &&
          !cl.contains("cd-box-kind-seen")) {
        if (b.querySelector(".shiny-plot-output, .shiny-image-output")) cl.add("cd-box-figure");
        else if (b.querySelector(".datatables, table.shiny-table")) cl.add("cd-box-table");
        if (b.querySelector(".shiny-plot-output, .shiny-image-output, .datatables, table.shiny-table"))
          cl.add("cd-box-kind-seen");
      }
    }
    labelBoxToggles();
    fitSettings();
  }
  function queueRunMark() {
    if (runMarkPending) return;
    runMarkPending = true;
    setTimeout(markRunBoxes, 60);
  }
  $(document).on("shiny:connected shiny:value shiny:bound", queueRunMark);
  $(queueRunMark);

  /* ---------------------------------------------------------------
     The show / hide button of every box, as in GeomxFlow: "Hide" or
     "Show" on hover and to a screen reader, and a box shown again draws
     its figures and tables anew (they were drawn while it was hidden).
     --------------------------------------------------------------- */
  function labelBoxToggles() {
    var t = document.querySelectorAll('.box .btn-box-tool[data-widget="collapse"]');
    for (var i = 0; i < t.length; i++) {
      var hidden = t[i].closest(".box").classList.contains("collapsed-box");
      var want = hidden ? "Show" : "Hide";
      if (t[i].getAttribute("title") !== want) { t[i].setAttribute("title", want); t[i].setAttribute("aria-label", want); }
    }
  }
  $(document).on("click", '.box .btn-box-tool[data-widget="collapse"]', function () {
    var box = $(this).closest(".box");
    window.setTimeout(function () {
      labelBoxToggles();
      box.trigger("shown");
      $(window).trigger("resize");
      fitSettings();
    }, 600);
  });

  /* ---------------------------------------------------------------
     The settings column (R/00_layout.R) stays in view while its results
     scroll -- when it fits the window; a taller one scrolls with the
     page, so none of it is out of reach.
     --------------------------------------------------------------- */
  var fitPending = false;
  function fitSettings() {
    if (fitPending) return;
    fitPending = true;
    window.requestAnimationFrame(function () {
      fitPending = false;
      var room = window.innerHeight - 80;
      var cols = document.querySelectorAll(".cd-settings-col");
      for (var i = 0; i < cols.length; i++) {
        var c = cols[i], res = c.parentNode.querySelector(".cd-results-col");
        var fits = c.offsetHeight > 0 && c.offsetHeight < room && res && res.offsetHeight > c.offsetHeight + 40;
        if (fits !== c.classList.contains("cd-sticky")) c.classList.toggle("cd-sticky", fits);
      }
    });
  }
  $(window).on("resize", fitSettings);
  $(document).on("shown.bs.tab shown", fitSettings);
  $(document).on("shiny:value", function () { setTimeout(fitSettings, 120); });
})();
