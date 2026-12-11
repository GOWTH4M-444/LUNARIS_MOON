// www/stars.js
// Atmospheric shooting-star canvas for Overview, spring nav-pill slider,
// instant zero-latency tab transitions, and Moon-selection multi-panel choreography.

(function () {
  let starCanvas = null;
  let starCtx = null;
  let stars = [];
  let meteors = [];
  let starRaf = null;
  let lastSpawn = 0;

  function isOverviewActive() {
    const vo = document.getElementById("view_overview");
    return vo && vo.classList.contains("active");
  }

  function resizeStarCanvas() {
    if (!starCanvas) return;
    const parent = document.getElementById("view_overview");
    const w = parent ? parent.clientWidth : window.innerWidth;
    const h = parent ? Math.max(parent.clientHeight, window.innerHeight - 96) : window.innerHeight;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    starCanvas.width = Math.max(1, Math.floor(w * dpr));
    starCanvas.height = Math.max(1, Math.floor(h * dpr));
    starCanvas.style.width = w + "px";
    starCanvas.style.height = h + "px";
    if (starCtx) starCtx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { w: w, h: h };
  }

  function seedStars(w, h) {
    stars = [];
    const count = Math.min(120, Math.max(64, Math.floor((w * h) / 10500)));
    for (let i = 0; i < count; i++) {
      stars.push({
        x: Math.random() * w,
        y: Math.random() * h,
        r: 0.9 + Math.random() * 1.6,
        vy: 0.14 + Math.random() * 0.28,
        vx: -0.07 + Math.random() * 0.04,
        phase: Math.random() * Math.PI * 2,
        speed: 0.02 + Math.random() * 0.03,
        warm: Math.random() < 0.58
      });
    }
  }

  function spawnMeteor(w, h) {
    const startX = w * (0.12 + Math.random() * 0.88);
    const startY = -14 + Math.random() * (h * 0.34);
    const speed = 5.6 + Math.random() * 4.4;
    const angle = (132 + (Math.random() - 0.5) * 16) * (Math.PI / 180);
    meteors.push({
      x: startX,
      y: startY,
      vx: Math.cos(angle) * speed,
      vy: Math.sin(angle) * speed,
      len: 115 + Math.random() * 120,
      life: 0,
      maxLife: 65 + Math.floor(Math.random() * 40),
      width: 1.8 + Math.random() * 1.5,
      gold: Math.random() < 0.80
    });
  }

  function stepStars(ts) {
    if (!isOverviewActive() || !starCanvas || !starCtx) {
      starRaf = null;
      return;
    }
    starRaf = requestAnimationFrame(stepStars);

    const w = starCanvas.clientWidth || window.innerWidth;
    const h = starCanvas.clientHeight || window.innerHeight;
    if (w <= 0 || h <= 0) return;

    starCtx.clearRect(0, 0, w, h);

    for (let i = 0; i < stars.length; i++) {
      const s = stars[i];
      s.phase += s.speed;
      s.x += s.vx;
      s.y += s.vy;
      if (s.y > h + 6) { s.y = -4; s.x = Math.random() * w; }
      if (s.x < -6) s.x = w + 4;
      if (s.x > w + 6) s.x = -4;

      const tw = 0.24 + 0.48 * (0.5 + 0.5 * Math.sin(s.phase));
      starCtx.fillStyle = s.warm
        ? "rgba(217, 119, 6, " + (tw * 0.70).toFixed(3) + ")"
        : "rgba(120, 113, 108, " + (tw * 0.55).toFixed(3) + ")";
      starCtx.beginPath();
      starCtx.arc(s.x, s.y, s.r, 0, Math.PI * 2);
      starCtx.fill();
    }

    if (!lastSpawn || ts - lastSpawn > 920 + Math.random() * 620) {
      spawnMeteor(w, h);
      if (Math.random() < 0.45) spawnMeteor(w, h);
      lastSpawn = ts;
    }

    for (let j = meteors.length - 1; j >= 0; j--) {
      const m = meteors[j];
      m.x += m.vx;
      m.y += m.vy;
      m.life += 1;

      const p = m.life / m.maxLife;
      const env = p < 0.2 ? p / 0.2 : (1 - p) / 0.8;
      const a = Math.max(0, Math.min(1, env));

      const spd = Math.hypot(m.vx, m.vy) || 1;
      const tailX = m.x - (m.vx / spd) * m.len;
      const tailY = m.y - (m.vy / spd) * m.len;

      const grad = starCtx.createLinearGradient(tailX, tailY, m.x, m.y);
      if (m.gold) {
        grad.addColorStop(0, "rgba(234, 88, 12, 0)");
        grad.addColorStop(0.50, "rgba(217, 119, 6, " + (0.52 * a).toFixed(3) + ")");
        grad.addColorStop(1, "rgba(234, 88, 12, " + (0.95 * a).toFixed(3) + ")");
      } else {
        grad.addColorStop(0, "rgba(87, 82, 75, 0)");
        grad.addColorStop(0.55, "rgba(120, 113, 108, " + (0.42 * a).toFixed(3) + ")");
        grad.addColorStop(1, "rgba(28, 25, 23, " + (0.80 * a).toFixed(3) + ")");
      }

      starCtx.strokeStyle = grad;
      starCtx.lineWidth = m.width;
      starCtx.lineCap = "round";
      starCtx.beginPath();
      starCtx.moveTo(tailX, tailY);
      starCtx.lineTo(m.x, m.y);
      starCtx.stroke();

      starCtx.fillStyle = "rgba(255, 250, 240, " + (0.96 * a).toFixed(3) + ")";
      starCtx.beginPath();
      starCtx.arc(m.x, m.y, m.width * 1.15, 0, Math.PI * 2);
      starCtx.fill();

      if (m.life >= m.maxLife || m.y > h + 80 || m.x < -120) {
        meteors.splice(j, 1);
      }
    }
  }

  function ensureStarLoop() {
    if (!starCanvas) {
      starCanvas = document.getElementById("overview-starfield-canvas");
      if (starCanvas) starCtx = starCanvas.getContext("2d");
    }
    if (!starCanvas || !starCtx) return;
    if (isOverviewActive()) {
      const dims = resizeStarCanvas();
      if (dims && stars.length === 0) {
        seedStars(dims.w, dims.h);
        spawnMeteor(dims.w, dims.h);
        spawnMeteor(dims.w, dims.h);
        spawnMeteor(dims.w, dims.h);
        for (let pre = 0; pre < 14; pre++) {
          for (let m of meteors) { m.x += m.vx; m.y += m.vy; m.life += 1; }
        }
      }
      if (starRaf === null) {
        starRaf = requestAnimationFrame(stepStars);
      }
    }
  }

  function updateNavSlider() {
    const track = document.querySelector(".lunaris-nav-pills");
    const slider = document.querySelector(".lunaris-nav-slider");
    const activeBtn = document.querySelector(".lunaris-nav-btn.active");
    if (!track || !slider || !activeBtn) return;

    const tr = track.getBoundingClientRect();
    const br = activeBtn.getBoundingClientRect();
    if (br.width <= 0) return;
    track.classList.add("slider-ready");
    slider.style.width = br.width.toFixed(1) + "px";
    slider.style.transform = "translateX(" + (br.left - tr.left - 4).toFixed(1) + "px)";
    slider.style.opacity = "1";
  }

  window.lunarisSwitchView = function (view) {
    if (!view) return;
    if (view !== "atlas" && typeof window.lunarisEndTour === "function") {
      window.lunarisEndTour();
    }
    document.querySelectorAll(".lunaris-nav-btn").forEach(function (b) {
      b.classList.toggle("active", b.getAttribute("data-target") === view);
    });
    document.querySelectorAll(".view-pane").forEach(function (p) {
      p.classList.toggle("active", p.id === "view_" + view);
    });
    const targetPane = document.getElementById("view_" + view);
    if (targetPane && window.jQuery) {
      window.jQuery(targetPane).trigger("shown");
    }
    window.scrollTo({ top: 0, behavior: "smooth" });
    setTimeout(updateNavSlider, 20);
    setTimeout(ensureStarLoop, 30);
    if (view === "atlas") {
      setTimeout(function () { window.dispatchEvent(new Event("resize")); }, 60);
    }
    if (window.Shiny && typeof Shiny.setInputValue === "function") {
      Shiny.setInputValue("active_view", view, { priority: "event" });
    }
  };

  function pulseElement(sel, cls, durMs) {
    const el = document.querySelector(sel);
    if (!el) return;
    el.classList.remove(cls);
    void el.offsetWidth;
    el.classList.add(cls);
    setTimeout(function () { el.classList.remove(cls); }, durMs || 900);
  }

  function registerUiChoreography() {
    document.addEventListener("click", function (ev) {
      const btn = ev.target.closest(".lunaris-nav-btn, .jump-view-btn");
      if (!btn) return;
      const target = btn.getAttribute("data-target");
      if (target) window.lunarisSwitchView(target);
    });

    if (window.Shiny && typeof Shiny.addCustomMessageHandler === "function") {
      Shiny.addCustomMessageHandler("sync_site_transition", function (msg) {
        // Coordinated cascade moving Spotlight Dossier, Leaderboard, Telemetry Pill, and Nav across active crater
        pulseElement(".lunaris-header-telemetry", "site-sync-flash", 950);
        pulseElement(".spotlight-card", "spotlight-morph", 850);
        pulseElement(".inspector-ledger-card", "panel-sync-pulse", 850);
        pulseElement(".ephemeris-ticker-bar", "site-sync-flash", 850);
        pulseElement(".lunaris-nav-pills", "nav-target-ripple", 850);

        const navBadge = document.getElementById("nav_synced_site_badge");
        if (navBadge && msg && msg.label) {
          navBadge.textContent = msg.label;
        }
        const autoFollowEl = document.getElementById("follow_to_ephemeris");
        const atlasActive = document.getElementById("view_atlas")?.classList.contains("active");
        if (Boolean((msg && msg.auto_jump_ephemeris) || (atlasActive && autoFollowEl && autoFollowEl.checked))) {
          setTimeout(function () {
            window.lunarisSwitchView("ephemeris");
          }, 680);
        }
      });

      Shiny.addCustomMessageHandler("sync_nav_slider", function (msg) {
        setTimeout(updateNavSlider, 20);
        setTimeout(ensureStarLoop, 30);
      });
    }

    const vo = document.getElementById("view_overview");
    if (vo && typeof MutationObserver !== "undefined") {
      const mo = new MutationObserver(function () { ensureStarLoop(); });
      mo.observe(vo, { attributes: true, attributeFilter: ["class"] });
    }

    window.addEventListener("resize", function () {
      if (isOverviewActive()) resizeStarCanvas();
      updateNavSlider();
    });
    if (window.jQuery) {
      window.jQuery(document).on("shiny:connected", function () {
        const activePane = document.querySelector(".view-pane.active");
        if (activePane) {
          window.jQuery(activePane).trigger("shown");
          const activeId = activePane.id.replace(/^view_/, "");
          if (activeId && window.Shiny && typeof Shiny.setInputValue === "function") {
            Shiny.setInputValue("active_view", activeId, { priority: "event" });
          }
        }
      });
    }
  }

  document.addEventListener("DOMContentLoaded", function () {
    registerUiChoreography();
    setTimeout(ensureStarLoop, 120);
    setTimeout(updateNavSlider, 160);
    setTimeout(updateNavSlider, 550);
  });
})();
