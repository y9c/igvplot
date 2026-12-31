/* igvplot documentation interactive behaviours */
(function () {
  "use strict";

  // 1. Light / Dark theme toggle
  var root = document.documentElement;
  var themeBtn = document.getElementById("theme-toggle");
  var SUN_SVG =
    '<svg width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><circle cx="12" cy="12" r="4"/><path d="M12 2v2M12 20v2M4.93 4.93l1.41 1.41M17.66 17.66l1.41 1.41M2 12h2M20 12h2M4.93 19.07l1.41-1.41M17.66 6.34l1.41-1.41"/></svg>';
  var MOON_SVG =
    '<svg width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M21 12.79A9 9 0 1 1 11.21 3 7 7 0 0 0 21 12.79z"/></svg>';

  function currentTheme() {
    var attr = root.getAttribute("data-theme");
    if (attr === "dark" || attr === "light") return attr;
    return window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches
      ? "dark"
      : "light";
  }

  function applyTheme(t) {
    root.setAttribute("data-theme", t);
    try { localStorage.setItem("igvplot-theme", t); } catch (e) {}
    if (themeBtn) {
      themeBtn.innerHTML = t === "dark" ? SUN_SVG : MOON_SVG;
      themeBtn.setAttribute("aria-label", t === "dark" ? "Switch to light theme" : "Switch to dark theme");
    }
  }

  applyTheme(currentTheme());
  if (themeBtn) {
    themeBtn.addEventListener("click", function () {
      applyTheme(currentTheme() === "dark" ? "light" : "dark");
    });
  }

  // 2. Mobile navigation drawer
  var navToggle = document.getElementById("nav-toggle");
  var siteNav = document.querySelector(".site-nav");
  if (navToggle && siteNav) {
    navToggle.addEventListener("click", function () {
      var open = siteNav.classList.toggle("open");
      navToggle.setAttribute("aria-expanded", String(open));
    });
    document.addEventListener("click", function (ev) {
      if (siteNav.classList.contains("open") && !siteNav.contains(ev.target) && !navToggle.contains(ev.target)) {
        siteNav.classList.remove("open");
        navToggle.setAttribute("aria-expanded", "false");
      }
    });
  }

  // 3. Reading progress bar
  var progressBar = document.getElementById("read-progress");
  function updateProgress() {
    if (!progressBar) return;
    var scrollTop = window.scrollY || document.documentElement.scrollTop;
    var docH = document.documentElement.scrollHeight - window.innerHeight;
    var pct = docH > 0 ? Math.min(100, Math.max(0, (scrollTop / docH) * 100)) : 0;
    progressBar.style.width = pct + "%";
  }
  window.addEventListener("scroll", updateProgress, { passive: true });
  updateProgress();

  // 4. Copy buttons on code blocks
  document.querySelectorAll(".code-wrap .copy-btn").forEach(function (btn) {
    btn.addEventListener("click", function () {
      var pre = btn.parentElement.querySelector("pre");
      if (!pre) return;
      var text = pre.textContent || "";
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(text).then(function () {
          btn.textContent = "Copied";
          setTimeout(function () { btn.textContent = "Copy"; }, 1400);
        });
      }
    });
  });

  // 5. Client-side search (keyboard shortcut '/')
  var searchInput = document.getElementById("site-search");
  var searchResults = document.getElementById("site-search-results");
  var indexData = window.IGVPLOT_SEARCH_INDEX || [];

  function renderSearch(q) {
    if (!searchResults) return;
    var query = q.trim().toLowerCase();
    if (!query) {
      searchResults.hidden = true;
      searchResults.innerHTML = "";
      return;
    }
    var hits = indexData.filter(function (item) {
      var hay = (item.title + " " + item.section + " " + item.keywords).toLowerCase();
      return hay.indexOf(query) !== -1;
    }).slice(0, 10);

    if (!hits.length) {
      searchResults.innerHTML = '<div class="search-result-item"><span class="search-result-meta">No matches</span></div>';
    } else {
      searchResults.innerHTML = hits.map(function (h) {
        return (
          '<a class="search-result-item" href="' + h.url + '">' +
          '<span class="search-result-title">' + h.title + "</span>" +
          '<span class="search-result-meta">' + h.section + "</span>" +
          "</a>"
        );
      }).join("");
    }
    searchResults.hidden = false;
  }

  if (searchInput && searchResults) {
    searchInput.addEventListener("input", function () { renderSearch(searchInput.value); });
    document.addEventListener("keydown", function (ev) {
      if (ev.key === "/" && document.activeElement !== searchInput &&
          !/INPUT|TEXTAREA|SELECT/.test(document.activeElement.tagName)) {
        ev.preventDefault();
        searchInput.focus();
      } else if (ev.key === "Escape") {
        searchResults.hidden = true;
        searchInput.blur();
      }
    });
    document.addEventListener("click", function (ev) {
      if (!searchInput.contains(ev.target) && !searchResults.contains(ev.target)) {
        searchResults.hidden = true;
      }
    });
  }

  // 6. Gallery category filter
  var filterBtns = document.querySelectorAll(".filter-btn");
  var galleryItems = document.querySelectorAll(".gallery-item");
  if (filterBtns.length && galleryItems.length) {
    filterBtns.forEach(function (btn) {
      btn.addEventListener("click", function () {
        var cat = btn.getAttribute("data-cat");
        filterBtns.forEach(function (b) { b.classList.toggle("active", b === btn); });
        galleryItems.forEach(function (item) {
          var itemCat = item.getAttribute("data-cat");
          item.hidden = cat !== "all" && itemCat !== cat;
        });
      });
    });
  }

  // 7. Image lightbox zoom (supports thumbnail -> full-res via data-full)
  var lightbox = document.getElementById("lightbox");
  var lightboxImg = document.getElementById("lightbox-img");
  var lightboxCap = document.getElementById("lightbox-caption");
  if (lightbox && lightboxImg) {
    document.querySelectorAll("img[data-zoomable]").forEach(function (img) {
      img.addEventListener("click", function () {
        lightboxImg.src = img.getAttribute("data-full") || img.src;
        lightboxImg.alt = img.alt || "";
        if (lightboxCap) lightboxCap.textContent = img.getAttribute("data-caption") || img.alt || "";
        lightbox.hidden = false;
      });
    });
    lightbox.addEventListener("click", function () { lightbox.hidden = true; });
    document.addEventListener("keydown", function (ev) {
      if (ev.key === "Escape" && !lightbox.hidden) lightbox.hidden = true;
    });
  }

  // 8. Copy-for-AI (.md) buttons (fetches llms.txt once and copies to clipboard)
  var llmsCache = null;
  function copyLlmsMd(btn) {
    function doCopy(text) {
      if (!navigator.clipboard || !navigator.clipboard.writeText) return;
      navigator.clipboard.writeText(text).then(function () {
        var label = btn.querySelector("span");
        var orig = label ? label.textContent : btn.textContent;
        btn.classList.add("copied");
        if (label) label.textContent = "Copied .md";
        else btn.textContent = "Copied .md";
        setTimeout(function () {
          btn.classList.remove("copied");
          if (label) label.textContent = orig;
          else btn.textContent = orig;
        }, 1600);
      });
    }
    if (llmsCache !== null) {
      doCopy(llmsCache);
      return;
    }
    fetch("llms.txt")
      .then(function (r) { return r.text(); })
      .then(function (txt) { llmsCache = txt; doCopy(txt); })
      .catch(function () {});
  }
  document.querySelectorAll("[data-copy-ai]").forEach(function (btn) {
    btn.addEventListener("click", function () { copyLlmsMd(btn); });
  });

  // 9. Interactive Hero Showcase switcher
  var showcaseImg = document.getElementById("showcase-img");
  var showcaseCap = document.getElementById("showcase-cap");
  var showcaseFile = document.getElementById("showcase-file");
  var showcaseTabs = document.querySelectorAll(".showcase-tab");
  if (showcaseImg && showcaseTabs.length) {
    showcaseTabs.forEach(function (tab) {
      tab.addEventListener("click", function () {
        showcaseTabs.forEach(function (t) {
          t.classList.toggle("active", t === tab);
          t.setAttribute("aria-selected", String(t === tab));
        });
        var src = tab.getAttribute("data-src");
        var cap = tab.getAttribute("data-cap") || "";
        var fname = tab.getAttribute("data-file") || "";
        showcaseImg.src = src;
        showcaseImg.setAttribute("data-full", src);
        showcaseImg.setAttribute("data-caption", cap);
        if (showcaseCap) showcaseCap.textContent = cap;
        if (showcaseFile) showcaseFile.textContent = fname;
      });
    });
  }

  // 10. Quick-Start Code Tabs
  document.querySelectorAll(".code-tabs").forEach(function (bar) {
    var group = bar.getAttribute("data-group");
    var tabs = bar.querySelectorAll(".code-tab");
    var panels = document.querySelectorAll('.code-panel[data-group="' + group + '"]');
    tabs.forEach(function (tab) {
      tab.addEventListener("click", function () {
        var target = tab.getAttribute("data-tab");
        tabs.forEach(function (t) { t.classList.toggle("active", t === tab); });
        panels.forEach(function (p) { p.hidden = p.getAttribute("data-tab") !== target; });
      });
    });
  });

  // 8. Right TOC scroll-spy
  var tocLinks = Array.from(document.querySelectorAll(".toc-list a"));
  if (tocLinks.length) {
    var headings = tocLinks.map(function (a) {
      var id = a.getAttribute("href").replace(/^#/, "");
      return document.getElementById(id);
    }).filter(Boolean);

    function updateToc() {
      var y = window.scrollY + 110;
      var activeId = headings.length ? headings[0].id : "";
      for (var i = 0; i < headings.length; i++) {
        if (headings[i].offsetTop <= y) activeId = headings[i].id;
      }
      tocLinks.forEach(function (a) {
        a.classList.toggle("active", a.getAttribute("href") === "#" + activeId);
      });
    }
    window.addEventListener("scroll", updateToc, { passive: true });
    updateToc();
  }
})();
