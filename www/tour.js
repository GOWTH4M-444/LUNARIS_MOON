// www/tour.js
// Interactive 6-step guided Demo Tour for I · Terrain & Atlas.
// Highlights each control cluster with non-blocking glass coachmarks and live state demonstrations.

(function () {
  const STEPS = [
    {
      title: "1 · Polar Layer & Weight Synthesizer",
      body: "Switch between Composite Score (0–100), LOLA 80 m Flat Ground (< θ_max), Long-Term Sunlight, Earth in View, or Natural Hillshade. Adjust slope limits and weight sliders (w1, w2, w3)—rankings update cleanly and remain isolated from mission dates.",
      target: ".atlas-left-dock",
      pos: "right",
      action: function () {
        if (window.neuronGlobeCamera) window.neuronGlobeCamera("pole");
      }
    },
    {
      title: "2 · Interactive 3D LROC Moon & Polar Cap",
      body: "Drag to rotate, scroll to zoom, or click any glowing orange sanctuary pin (or any raw terrain point inside -80° to -90° S) to compute its absolute landing score live. Switch between South Pole and Full Globe views at any time.",
      target: ".atlas-camera-bar",
      pos: "bottom",
      action: function () {
        if (window.neuronGlobeCamera) window.neuronGlobeCamera("pole");
      }
    },
    {
      title: "3 · Moving Active Sanctuary Dossier",
      body: "Whenever you click a site on the Moon, this entire Dossier slides into alignment—animating the 0–100 score ring gauge, updating all 6 geomorphology & visibility tiles, and rewriting the technical terrain justification.",
      target: ".spotlight-card",
      pos: "left",
      action: function () {
        const btnM = document.getElementById("btn_dossier_metrics");
        if (btnM) btnM.click();
        if (window.Shiny && typeof Shiny.setInputValue === "function") {
          Shiny.setInputValue("cmp_site_click", "Malapert_Massif_Top", { priority: "event" });
        }
      }
    },
    {
      title: "4 · USGS Artemis III 1 km Region Grid",
      body: "Flip directly to USGS 1 km Grid inside the Dossier to evaluate every 1 km mission cell across official Artemis III shapefiles using the exact same score_site() engine—guaranteeing 0.000° map/table/region score parity.",
      target: ".spotlight-card",
      pos: "left",
      action: function () {
        const btnR = document.getElementById("btn_dossier_region");
        if (btnR) btnR.click();
      }
    },
    {
      title: "5 · Polar Ranking Ledger & Robustness",
      body: "Compare top polar sanctuaries side-by-side along with the 275-scenario robustness winner check (55 weight triples × 5 slope thresholds) and the real-time horizon clearance preview curve below.",
      target: ".inspector-ledger-card",
      pos: "left",
      action: function () {
        const btnM = document.getElementById("btn_dossier_metrics");
        if (btnM) btnM.click();
        if (window.Shiny && typeof Shiny.setInputValue === "function") {
          Shiny.setInputValue("cmp_site_click", "Mons_Mouton_Plateau_High", { priority: "event" });
        }
      }
    },
    {
      title: "6 · Ephemeris Ticker & Auto-Follow",
      body: "Monitor instantaneous Sun duty cycle and Earth link status without cluttering the Moon pole, toggle 'Auto-open II · Ephemeris on pick' to jump straight to timing windows on click, or click Open Ephemeris anytime.",
      target: ".ephemeris-ticker-bar",
      pos: "top",
      action: function () {}
    }
  ];

  let curStep = -1;
  let cardEl = null;
  let activeTargetEl = null;

  function ensureCard() {
    if (cardEl) return cardEl;
    cardEl = document.createElement("div");
    cardEl.id = "lunaris-tour-card";
    cardEl.className = "tour-coachmark";
    cardEl.style.display = "none";
    const host = document.getElementById("view_atlas") || document.body;
    host.appendChild(cardEl);
    return cardEl;
  }

  function clearHighlight() {
    if (activeTargetEl) {
      activeTargetEl.classList.remove("tour-highlight-ring");
      activeTargetEl = null;
    }
    document.querySelectorAll(".tour-highlight-ring").forEach(function (el) {
      el.classList.remove("tour-highlight-ring");
    });
  }

  function positionCard(targetEl, prefPos) {
    const card = ensureCard();
    const vw = window.innerWidth;
    const vh = window.innerHeight;
    const cw = 330;
    const ch = card.offsetHeight || 200;

    if (!targetEl) {
      card.style.left = Math.max(20, (vw - cw) / 2) + "px";
      card.style.top = Math.max(90, (vh - ch) / 2) + "px";
      return;
    }
    const r = targetEl.getBoundingClientRect();
    let left = r.left;
    let top = r.bottom + 14;

    if (prefPos === "right") {
      left = r.right + 16;
      top = Math.max(82, r.top + 18);
    } else if (prefPos === "left") {
      left = r.left - cw - 16;
      top = Math.max(82, Math.min(r.top + 12, vh - ch - 24));
    } else if (prefPos === "top") {
      left = Math.max(20, Math.min(r.left, vw - cw - 20));
      top = Math.max(82, r.top - ch - 16);
    } else if (prefPos === "bottom") {
      left = Math.max(20, Math.min(r.left, vw - cw - 20));
      top = r.bottom + 14;
    }

    left = Math.max(16, Math.min(left, vw - cw - 16));
    top = Math.max(76, Math.min(top, vh - ch - 16));
    card.style.left = left.toFixed(0) + "px";
    card.style.top = top.toFixed(0) + "px";
  }

  function renderStep(idx) {
    const va = document.getElementById("view_atlas");
    if (!va || !va.classList.contains("active") || idx < 0 || idx >= STEPS.length) {
      endTour();
      return;
    }
    curStep = idx;
    const st = STEPS[idx];
    clearHighlight();

    if (typeof st.action === "function") st.action();

    const targetEl = document.querySelector(st.target);
    if (targetEl) {
      activeTargetEl = targetEl;
      targetEl.classList.add("tour-highlight-ring");
    }

    const card = ensureCard();
    const isFirst = idx === 0;
    const isLast = idx === STEPS.length - 1;
    card.innerHTML =
      '<div class="tour-head">' +
        '<span class="tour-kicker">ATLAS GUIDED TOUR · STEP ' + (idx + 1) + ' / ' + STEPS.length + '</span>' +
        '<button type="button" id="tour_btn_close" class="tour-close" aria-label="Close">×</button>' +
      '</div>' +
      '<h4 class="tour-title">' + st.title + '</h4>' +
      '<p class="tour-body">' + st.body + '</p>' +
      '<div class="tour-foot">' +
        '<button type="button" id="tour_btn_prev" class="btn-luxury-outline" style="padding:6px 12px;font-size:11.5px;"' + (isFirst ? ' disabled' : '') + '>← Prev</button>' +
        '<button type="button" id="tour_btn_next" class="btn-luxury-primary" style="padding:6px 14px;font-size:11.5px;">' + (isLast ? 'Finish Tour ✓' : 'Next →') + '</button>' +
      '</div>';

    card.style.display = "block";
    positionCard(targetEl, st.pos);

    document.getElementById("tour_btn_close").onclick = endTour;
    document.getElementById("tour_btn_prev").onclick = function () { renderStep(curStep - 1); };
    document.getElementById("tour_btn_next").onclick = function () {
      if (curStep >= STEPS.length - 1) endTour();
      else renderStep(curStep + 1);
    };
  }

  function startTour() {
    if (window.lunarisSwitchView) {
      const va = document.getElementById("view_atlas");
      if (va && !va.classList.contains("active")) {
        window.lunarisSwitchView("atlas");
        setTimeout(function () { renderStep(0); }, 380);
        return;
      }
    }
    renderStep(0);
  }

  function endTour() {
    curStep = -1;
    clearHighlight();
    if (cardEl) cardEl.style.display = "none";
  }

  window.lunarisStartTour = startTour;
  window.lunarisEndTour = endTour;

  document.addEventListener("DOMContentLoaded", function () {
    const va = document.getElementById("view_atlas");
    if (va && typeof MutationObserver !== "undefined") {
      const mo = new MutationObserver(function () {
        if (!va.classList.contains("active")) {
          endTour();
        }
      });
      mo.observe(va, { attributes: true, attributeFilter: ["class"] });
    }
  });

  document.addEventListener("click", function (ev) {
    if (ev.target.closest("#btn_demo_tour, #btn_overview_tour")) {
      startTour();
    } else if (ev.target.closest(".lunaris-nav-btn")) {
      const btn = ev.target.closest(".lunaris-nav-btn");
      if (btn && btn.getAttribute("data-target") !== "atlas") endTour();
    }
  });
})();
