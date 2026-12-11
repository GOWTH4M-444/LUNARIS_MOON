// www/globe.js
// Display-only three.js 3D lunar studio globe with curved South Polar data cap,
// polar graticule, and 3D-projected floating site pills.
// Zero scientific calculations are performed in JavaScript.

(function () {
  let scene, camera, renderer, controls;
  let moonMesh, polarCapMesh, markerGroup, selectedPin, selectedRing, pulseRing, sunLight, earthArrow;
  let pinLayerEl = null;
  let pinRecords = [];
  let degreeTicks = [];
  let pointerDownPos = null;
  let raycaster = null;
  let isInitialized = false;
  let camAnim = null;
  let activeSiteId = null;
  let pulsePhase = 0;
  let beaconPhase = 0;

  const MOON_RADIUS = 1.0;
  const R_MOON_KM = 1737.4;
  const CAP_LIM_KM = 304.0;

  function latLonToVec3(latDeg, lonDeg, radius) {
    const r = radius === undefined ? MOON_RADIUS : radius;
    const u = (lonDeg + 180.0) / 360.0;
    const v = (latDeg + 90.0) / 180.0;
    const phi = u * 2.0 * Math.PI;
    const theta = (1.0 - v) * Math.PI;
    return new THREE.Vector3(
      -r * Math.cos(phi) * Math.sin(theta),
       r * Math.cos(theta),
       r * Math.sin(phi) * Math.sin(theta)
    );
  }

  // Build curved spherical cap geometry (-90 to -80 deg) with exact South Polar Stereographic UVs
  function buildSouthPolarCapGeometry(rCap, rings, segs) {
    const positions = [];
    const normals = [];
    const uvs = [];
    const indices = [];

    for (let i = 0; i <= rings; i++) {
      const latDeg = -90.0 + (10.0 * i) / rings;
      const latRad = (latDeg * Math.PI) / 180.0;
      const rhoKm = (2.0 * R_MOON_KM * Math.cos(latRad)) / (1.0 - Math.sin(latRad));

      for (let j = 0; j <= segs; j++) {
        const lonDeg = -180.0 + (360.0 * j) / segs;
        const lonRad = (lonDeg * Math.PI) / 180.0;

        const p = latLonToVec3(latDeg, lonDeg, rCap);
        positions.push(p.x, p.y, p.z);
        const n = p.clone().normalize();
        normals.push(n.x, n.y, n.z);

        const xPs = rhoKm * Math.sin(lonRad);
        const yPs = rhoKm * Math.cos(lonRad);
        const texU = 0.5 + xPs / (2.0 * CAP_LIM_KM);
        const texV = 0.5 + yPs / (2.0 * CAP_LIM_KM);
        uvs.push(texU, texV);
      }
    }

    const rowStride = segs + 1;
    for (let i = 0; i < rings; i++) {
      for (let j = 0; j < segs; j++) {
        const a = i * rowStride + j;
        const b = a + rowStride;
        const c = b + 1;
        const d = a + 1;
        indices.push(a, d, b);
        indices.push(b, d, c);
      }
    }

    const geo = new THREE.BufferGeometry();
    geo.setIndex(indices);
    geo.setAttribute("position", new THREE.Float32BufferAttribute(positions, 3));
    geo.setAttribute("normal", new THREE.Float32BufferAttribute(normals, 3));
    geo.setAttribute("uv", new THREE.Float32BufferAttribute(uvs, 2));
    return geo;
  }

  function animateCameraTo(targetPos, targetLookAt) {
    if (!camera) return;
    camAnim = {
      startPos: camera.position.clone(),
      endPos: targetPos,
      startTarget: controls ? controls.target.clone() : new THREE.Vector3(0, 0, 0),
      endTarget: targetLookAt || (controls ? controls.target.clone() : new THREE.Vector3(0, 0, 0)),
      t: 0
    };
  }

  function setSouthPoleView() {
    // Frame south polar cap cleanly in the open left-center stage (left 262px / right 412px HUD corridor)
    animateCameraTo(new THREE.Vector3(0.18, -2.02, 0.24), new THREE.Vector3(0.10, -0.05, -0.02));
  }

  function setFullGlobeView() {
    // Full lunar disk framed cleanly above bottom ticker bar with crisp margins
    animateCameraTo(new THREE.Vector3(1.42, -1.42, 3.85), new THREE.Vector3(0.12, -0.14, 0.0));
  }

  function zoomCamera(factor) {
    if (!camera) return;
    const curLen = camera.position.length();
    const nextLen = Math.min(Math.max(curLen * factor, 1.22), 5.2);
    const dir = camera.position.clone().normalize();
    animateCameraTo(dir.multiplyScalar(nextLen));
  }

  function clearGroup(grp) {
    while (grp.children.length > 0) {
      const ch = grp.children[0];
      if (ch.geometry) ch.geometry.dispose();
      if (ch.material) ch.material.dispose();
      grp.remove(ch);
    }
  }

  function updateSelectedMarker(latDeg, lonDeg) {
    if (!isInitialized) return;
    const pos = latLonToVec3(latDeg, lonDeg, MOON_RADIUS * 1.006);
    selectedPin.position.copy(pos);
    selectedPin.visible = true;

    const ringPos = latLonToVec3(latDeg, lonDeg, MOON_RADIUS * 1.0045);
    selectedRing.position.copy(ringPos);
    selectedRing.lookAt(ringPos.clone().multiplyScalar(2));
    selectedRing.visible = true;

    if (pulseRing) {
      const pulsePos = latLonToVec3(latDeg, lonDeg, MOON_RADIUS * 1.0052);
      pulseRing.position.copy(pulsePos);
      pulseRing.lookAt(pulsePos.clone().multiplyScalar(2));
      pulseRing.visible = true;
      pulsePhase = 0;
    }
  }

  function rebuildDomPins() {
    if (!pinLayerEl) return;
    pinLayerEl.innerHTML = "";

    // Build degree tick elements around 80S ring
    degreeTicks.forEach(function (dt) {
      const el = document.createElement("div");
      el.style.position = "absolute";
      el.style.transform = "translate(-50%, -50%)";
      el.style.fontFamily = "'JetBrains Mono', monospace";
      el.style.fontSize = "10px";
      el.style.fontWeight = "600";
      el.style.color = "rgba(87, 82, 75, 0.85)";
      el.style.textShadow = "0 1px 3px rgba(255,255,255,0.9)";
      el.textContent = dt.label;
      pinLayerEl.appendChild(el);
      dt.el = el;
    });

    pinRecords.forEach(function (rec) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "globe-pin" +
        (rec.is_historical ? " historical" : "") +
        (activeSiteId && rec.site_id === activeSiteId ? " selected" : "");
      const dot = document.createElement("span");
      dot.className = "globe-pin-dot";
      const lbl = document.createElement("span");
      lbl.textContent = rec.short_label || rec.site_id;
      btn.appendChild(dot);
      btn.appendChild(lbl);

      btn.addEventListener("click", function (ev) {
        ev.stopPropagation();
        activeSiteId = rec.site_id;
        updateSelectedMarker(rec.lat_deg, rec.lon_deg);
        if (window.Shiny && typeof Shiny.setInputValue === "function") {
          Shiny.setInputValue("globe_pin_click", {
            site_id: rec.site_id,
            lat_deg: rec.lat_deg,
            lon_deg: rec.lon_deg,
            is_historical: Boolean(rec.is_historical),
            nonce: Date.now()
          }, { priority: "event" });
        }
      });
      btn.addEventListener("dblclick", function (ev) {
        ev.stopPropagation();
        if (window.Shiny && typeof Shiny.setInputValue === "function") {
          Shiny.setInputValue("globe_pin_dblclick", {
            site_id: rec.site_id,
            lat_deg: rec.lat_deg,
            lon_deg: rec.lon_deg,
            nonce: Date.now()
          }, { priority: "event" });
        }
      });
      pinLayerEl.appendChild(btn);
      rec.el = btn;
    });
  }

  function projectToScreen() {
    if (!isInitialized || !renderer || !camera || !pinLayerEl) return;
    const w = renderer.domElement.clientWidth;
    const h = renderer.domElement.clientHeight;
    if (w <= 0 || h <= 0) return;
    const camDir = camera.position.clone().normalize();

    const placeElement = function (el, worldVec, minDot) {
      const nVec = worldVec.clone().normalize();
      const dot = nVec.dot(camDir);
      if (dot < minDot) {
        el.style.display = "none";
        return;
      }
      const p = worldVec.clone().project(camera);
      if (p.z > 1) {
        el.style.display = "none";
        return;
      }
      const sx = (p.x * 0.5 + 0.5) * w;
      const sy = (-p.y * 0.5 + 0.5) * h;
      if (sx < 10 || sx > w - 10 || sy < 10 || sy > h - 10) {
        el.style.display = "none";
        return;
      }
      el.style.display = "inline-flex";
      el.style.left = sx.toFixed(1) + "px";
      el.style.top = sy.toFixed(1) + "px";
      el.style.opacity = dot < minDot + 0.15 ? "0.55" : "1";
    };

    degreeTicks.forEach(function (dt) {
      if (dt.el) placeElement(dt.el, dt.pos, 0.25);
    });

    // Compute raw screen positions first, then gently spread close clustered pins vertically
    const activePins = [];
    pinRecords.forEach(function (rec) {
      if (!rec.el) return;
      const isSel = activeSiteId && rec.site_id === activeSiteId;
      const nextClass = "globe-pin" +
        (rec.is_historical ? " historical" : "") +
        (isSel ? " selected" : "");
      if (rec.el.className !== nextClass) rec.el.className = nextClass;

      const nVec = rec.pos.clone().normalize();
      const dot = nVec.dot(camDir);
      if (dot < 0.18) {
        rec.el.style.display = "none";
        if (rec.mesh) rec.mesh.visible = false;
        return;
      }
      const p = rec.pos.clone().project(camera);
      if (p.z > 1) {
        rec.el.style.display = "none";
        if (rec.mesh) rec.mesh.visible = false;
        return;
      }
      const sx = (p.x * 0.5 + 0.5) * w;
      const sy = (-p.y * 0.5 + 0.5) * h;
      // Keep floating pins inside the open center corridor between Left Deck (280px) & Right Inspector (430px)
      if (w > 1100 && (sx < 312 || sx > w - 458 || sy < 30 || sy > h - 118)) {
        rec.el.style.display = "none";
        if (rec.mesh) rec.mesh.visible = false;
        return;
      }
      if (sx < 10 || sx > w - 10 || sy < 10 || sy > h - 10) {
        rec.el.style.display = "none";
        if (rec.mesh) rec.mesh.visible = false;
        return;
      }
      if (rec.mesh) rec.mesh.visible = true;
      activePins.push({ rec: rec, sx: sx, sy: sy, dot: dot, isSel: isSel });
    });

    // Sort priority: selected first, then top-to-bottom so nearby pins separate gracefully
    activePins.sort(function (a, b) {
      if (a.isSel !== b.isSel) return a.isSel ? -1 : 1;
      return a.sy - b.sy;
    });
    const placed = [];
    activePins.forEach(function (item) {
      let px = item.sx;
      let py = item.sy;
      for (let k = 0; k < placed.length; k++) {
        const o = placed[k];
        if (Math.abs(px - o.sx) < 108 && Math.abs(py - o.sy) < 24) {
          py = py >= o.sy ? o.sy + 24 : o.sy - 24;
        }
      }
      placed.push({ sx: px, sy: py });
      item.rec.el.style.display = "inline-flex";
      item.rec.el.style.left = px.toFixed(1) + "px";
      item.rec.el.style.top = py.toFixed(1) + "px";
      item.rec.el.style.opacity = item.dot < 0.33 ? "0.60" : "1";
    });
  }

  function isAtlasActive() {
    const va = document.getElementById("view_atlas");
    return !va || va.classList.contains("active");
  }

  function initGlobe() {
    const container = document.getElementById("moon-globe-container");
    if (!container || isInitialized) return;
    pinLayerEl = document.getElementById("globe-pin-layer");

    if (typeof THREE === "undefined") {
      container.innerHTML =
        "<div style='padding:32px;color:#57524b;font-size:13px;text-align:center;margin-top:80px;'>3D globe requires Three.js (offline fallback active). Use the Site Comparison table and Timing workspace.</div>";
      return;
    }

    const w = container.clientWidth || 960;
    const h = container.clientHeight || 750;

    scene = new THREE.Scene();

    camera = new THREE.PerspectiveCamera(34, w / h, 0.05, 50);
    camera.position.set(0.18, -2.02, 0.24);

    try {
      renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, powerPreference: "high-performance" });
    } catch (e) {
      container.innerHTML =
        "<div style='padding:32px;color:#57524b;font-size:13px;text-align:center;margin-top:80px;'>WebGL unavailable in this browser; site metrics and timing views remain active.</div>";
      return;
    }

    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    renderer.setSize(w, h);
    renderer.setClearColor(0x000000, 0);
    container.innerHTML = "";
    container.appendChild(renderer.domElement);

    if (typeof THREE.OrbitControls !== "undefined") {
      controls = new THREE.OrbitControls(camera, renderer.domElement);
      controls.enableDamping = true;
      controls.dampingFactor = 0.08;
      controls.enablePan = false;
      controls.minDistance = 1.22;
      controls.maxDistance = 5.2;
      controls.target.set(0.10, -0.05, -0.02);
    }

    // Bright alabaster studio lighting so craters and relief read crisply against beige UI
    const hemi = new THREE.HemisphereLight(0xfffefb, 0xd6cfc0, 1.05);
    scene.add(hemi);

    sunLight = new THREE.DirectionalLight(0xfff8eb, 1.15);
    sunLight.position.set(3.5, -1.2, 2.5);
    scene.add(sunLight);

    const rimFill = new THREE.DirectionalLight(0xfef3c7, 0.35);
    rimFill.position.set(-3.0, -2.0, -1.5);
    scene.add(rimFill);

    // Moon Sphere with LROC mosaic + tactile bump relief
    const sphereGeo = new THREE.SphereGeometry(MOON_RADIUS, 128, 96);
    const texLoader = new THREE.TextureLoader();
    const moonTex = texLoader.load("moon_texture.jpg");
    const sphereMat = new THREE.MeshStandardMaterial({
      map: moonTex,
      bumpMap: moonTex,
      bumpScale: 0.018,
      roughness: 0.90,
      metalness: 0.03
    });
    moonMesh = new THREE.Mesh(sphereGeo, sphereMat);
    scene.add(moonMesh);

    // Curved South Polar Data Cap (-90 to -80 deg)
    const capGeo = buildSouthPolarCapGeometry(MOON_RADIUS * 1.0018, 48, 128);
    const capMat = new THREE.MeshBasicMaterial({
      transparent: true,
      opacity: 0.84,
      depthWrite: false,
      side: THREE.DoubleSide
    });
    polarCapMesh = new THREE.Mesh(capGeo, capMat);
    polarCapMesh.visible = false;
    scene.add(polarCapMesh);

    // Subtle polar rings (-80 deg and -85 deg) + radial spokes
    [-80, -85].forEach(function (latRing) {
      const pts = [];
      for (let lon = -180; lon <= 180; lon += 3) {
        pts.push(latLonToVec3(latRing, lon, MOON_RADIUS * 1.0028));
      }
      const geo = new THREE.BufferGeometry().setFromPoints(pts);
      const mat = new THREE.LineBasicMaterial({
        color: latRing === -80 ? 0xea580c : 0x57524b,
        transparent: true,
        opacity: latRing === -80 ? 0.55 : 0.25
      });
      scene.add(new THREE.Line(geo, mat));
    });

    degreeTicks = [];
    for (let lon = 0; lon < 360; lon += 60) {
      const p0 = latLonToVec3(-89.8, lon, MOON_RADIUS * 1.0025);
      const p1 = latLonToVec3(-80.0, lon, MOON_RADIUS * 1.0025);
      const spkGeo = new THREE.BufferGeometry().setFromPoints([p0, p1]);
      scene.add(new THREE.Line(spkGeo, new THREE.LineBasicMaterial({
        color: 0x57524b, transparent: true, opacity: 0.22
      })));
      degreeTicks.push({
        label: lon + "° E",
        pos: latLonToVec3(-79.1, lon > 180 ? lon - 360 : lon, MOON_RADIUS * 1.005)
      });
    }

    markerGroup = new THREE.Group();
    scene.add(markerGroup);

    selectedPin = new THREE.Mesh(
      new THREE.SphereGeometry(0.011, 16, 16),
      new THREE.MeshBasicMaterial({ color: 0xea580c })
    );
    selectedPin.visible = false;
    scene.add(selectedPin);

    selectedRing = new THREE.Mesh(
      new THREE.RingGeometry(0.016, 0.024, 32),
      new THREE.MeshBasicMaterial({ color: 0xffffff, side: THREE.DoubleSide })
    );
    selectedRing.visible = false;
    scene.add(selectedRing);

    pulseRing = new THREE.Mesh(
      new THREE.RingGeometry(0.020, 0.032, 36),
      new THREE.MeshBasicMaterial({ color: 0xea580c, transparent: true, opacity: 0.9, side: THREE.DoubleSide })
    );
    pulseRing.visible = false;
    scene.add(pulseRing);

    const earthGeo = new THREE.BufferGeometry().setFromPoints([
      new THREE.Vector3(0, 0, 0),
      new THREE.Vector3(1.3, 0, 0)
    ]);
    earthArrow = new THREE.Line(
      earthGeo,
      new THREE.LineBasicMaterial({ color: 0x0f766e, transparent: true, opacity: 0.45 })
    );
    earthArrow.visible = false;
    scene.add(earthArrow);

    raycaster = new THREE.Raycaster();

    renderer.domElement.addEventListener("pointerdown", function (ev) {
      pointerDownPos = { x: ev.clientX, y: ev.clientY };
    });

    renderer.domElement.addEventListener("pointerup", function (ev) {
      if (!pointerDownPos) return;
      const dx = ev.clientX - pointerDownPos.x;
      const dy = ev.clientY - pointerDownPos.y;
      pointerDownPos = null;
      if (Math.hypot(dx, dy) > 5) return;

      const rect = renderer.domElement.getBoundingClientRect();
      const mouse = new THREE.Vector2(
        ((ev.clientX - rect.left) / rect.width) * 2 - 1,
        -((ev.clientY - rect.top) / rect.height) * 2 + 1
      );
      raycaster.setFromCamera(mouse, camera);
      const hits = raycaster.intersectObject(moonMesh, false);
      if (hits.length > 0 && hits[0].uv) {
        const uv = hits[0].uv;
        const lonDeg = uv.x * 360.0 - 180.0;
        const latDeg = uv.y * 180.0 - 90.0;
        activeSiteId = null;
        updateSelectedMarker(latDeg, lonDeg);
        if (window.Shiny && typeof Shiny.setInputValue === "function") {
          Shiny.setInputValue("globe_click", {
            lat_deg: Number(latDeg.toFixed(5)),
            lon_deg: Number(lonDeg.toFixed(5)),
            nonce: Date.now()
          }, { priority: "event" });
        }
      }
    });

    const ro = new ResizeObserver(function () {
      if (!renderer || !camera || !container) return;
      const cw = container.clientWidth || 960;
      const ch = container.clientHeight || 750;
      camera.aspect = cw / ch;
      camera.updateProjectionMatrix();
      renderer.setSize(cw, ch);
    });
    ro.observe(container);

    isInitialized = true;
    rebuildDomPins();
    const va = document.getElementById("view_atlas");
    if (va && typeof MutationObserver !== "undefined") {
      const mo = new MutationObserver(function () {
        if (isAtlasActive()) {
          const cw = container.clientWidth || 960;
          const ch = container.clientHeight || 750;
          if (cw > 0 && ch > 0) {
            camera.aspect = cw / ch;
            camera.updateProjectionMatrix();
            renderer.setSize(cw, ch);
          }
          renderOnce();
          ensureLoopRunning();
        }
      });
      mo.observe(va, { attributes: true, attributeFilter: ["class"] });
    }
    if (isAtlasActive()) animate();
  }

  let rafId = null;

  function renderOnce() {
    if (!isInitialized) return;
    if (camAnim) {
      camAnim.t += 0.065;
      const alpha = Math.min(camAnim.t, 1.0);
      const ease = 1 - Math.pow(1 - alpha, 3);
      camera.position.lerpVectors(camAnim.startPos, camAnim.endPos, ease);
      if (controls && camAnim.startTarget && camAnim.endTarget) {
        controls.target.lerpVectors(camAnim.startTarget, camAnim.endTarget, ease);
      }
      if (alpha >= 1.0) camAnim = null;
    }
    // Live sonar lock-on pulse & subtle glowing crater beacon animation
    beaconPhase += 0.07;
    if (selectedRing && selectedRing.visible) {
      const s = 1.0 + 0.14 * Math.sin(beaconPhase);
      selectedRing.scale.set(s, s, 1);
    }
    if (pulseRing && pulseRing.visible) {
      pulsePhase = (pulsePhase + 0.022) % 1.0;
      const ps = 0.8 + pulsePhase * 3.1;
      pulseRing.scale.set(ps, ps, 1);
      pulseRing.material.opacity = (1.0 - pulsePhase) * 0.88;
    }
    if (controls) controls.update();
    if (renderer && scene && camera) {
      renderer.render(scene, camera);
      projectToScreen();
    }
  }

  function animate() {
    if (!isAtlasActive()) {
      rafId = null;
      return;
    }
    rafId = requestAnimationFrame(animate);
    renderOnce();
  }

  function ensureLoopRunning() {
    if (isInitialized && isAtlasActive() && rafId === null) {
      animate();
    }
  }

  function registerHandlers() {
    if (!window.Shiny || typeof Shiny.addCustomMessageHandler !== "function") return;

    Shiny.addCustomMessageHandler("globe_set_sites", function (sites) {
      initGlobe();
      if (!isInitialized || !markerGroup) return;
      if (!Array.isArray(sites)) return;
      const sig = sites.map(function (s) { return s.site_id + ":" + (s.is_historical ? "1" : "0"); }).join("|");
      if (sig === pinRecords._sig) return;
      clearGroup(markerGroup);
      pinRecords = [];
      pinRecords._sig = sig;

      sites.forEach(function (s) {
        const col = s.is_historical ? 0x18181b : 0xea580c;
        const pin = new THREE.Mesh(
          new THREE.SphereGeometry(s.is_historical ? 0.007 : 0.0085, 12, 12),
          new THREE.MeshBasicMaterial({ color: col })
        );
        const pos = latLonToVec3(s.lat_deg, s.lon_deg, MOON_RADIUS * 1.0045);
        pin.position.copy(pos);
        markerGroup.add(pin);
        pinRecords.push({
          site_id: s.site_id,
          short_label: s.short_label || s.site_id,
          lat_deg: s.lat_deg,
          lon_deg: s.lon_deg,
          is_historical: Boolean(s.is_historical),
          mesh: pin,
          pos: latLonToVec3(s.lat_deg, s.lon_deg, MOON_RADIUS * 1.009)
        });
      });
      rebuildDomPins();
    });

    Shiny.addCustomMessageHandler("globe_set_polar_overlay", function (msg) {
      initGlobe();
      if (!isInitialized || !polarCapMesh) return;
      if (!msg || !msg.data_uri) {
        polarCapMesh.visible = false;
        return;
      }
      const img = new Image();
      img.onload = function () {
        const tex = new THREE.Texture(img);
        tex.needsUpdate = true;
        tex.minFilter = THREE.LinearFilter;
        tex.magFilter = THREE.LinearFilter;
        if (polarCapMesh.material.map) polarCapMesh.material.map.dispose();
        polarCapMesh.material.map = tex;
        polarCapMesh.material.opacity = msg.opacity !== undefined ? Number(msg.opacity) : 0.86;
        polarCapMesh.material.needsUpdate = true;
        polarCapMesh.visible = true;
      };
      img.src = msg.data_uri;
    });

    Shiny.addCustomMessageHandler("globe_select_point", function (msg) {
      initGlobe();
      if (!msg || msg.lat_deg === undefined) return;
      activeSiteId = msg.site_id || null;
      updateSelectedMarker(Number(msg.lat_deg), Number(msg.lon_deg));
      if (msg.fly) {
        const surfVec = latLonToVec3(Number(msg.lat_deg), Number(msg.lon_deg), 1.0);
        const curLen = camera.position.length();
        if (curLen < 2.8) {
          // Smoothly glide camera focus toward clicked lunar site while keeping center-corridor framing
          const camX = 0.16 + surfVec.x * 0.90;
          const camZ = 0.24 + surfVec.z * 0.90;
          const endPos = new THREE.Vector3(camX, -2.00, camZ).normalize().multiplyScalar(Math.max(curLen, 1.98));
          const endTgt = new THREE.Vector3(0.10 + surfVec.x * 0.26, -0.05, surfVec.z * 0.26 - 0.02);
          animateCameraTo(endPos, endTgt);
        } else {
          const dir = surfVec.clone().normalize();
          animateCameraTo(dir.multiplyScalar(Math.min(Math.max(curLen, 2.8), 3.72)), new THREE.Vector3(0.14, -0.03, 0.0));
        }
      }
    });

    Shiny.addCustomMessageHandler("globe_set_ephem_vectors", function (msg) {
      initGlobe();
      if (!isInitialized || !msg) return;
      if (msg.sun_lat !== undefined && msg.sun_lon !== undefined && sunLight) {
        sunLight.position.copy(latLonToVec3(Number(msg.sun_lat), Number(msg.sun_lon), 4.5));
      }
      if (msg.earth_lat !== undefined && msg.earth_lon !== undefined && earthArrow) {
        earthArrow.geometry.setFromPoints([
          latLonToVec3(Number(msg.earth_lat), Number(msg.earth_lon), MOON_RADIUS * 1.02),
          latLonToVec3(Number(msg.earth_lat), Number(msg.earth_lon), MOON_RADIUS * 1.32)
        ]);
        earthArrow.visible = true;
      }
    });

    window.neuronGlobeCamera = function (action) {
      initGlobe();
      if (!isInitialized || !action) return;
      if (action === "pole") setSouthPoleView();
      else if (action === "globe") setFullGlobeView();
      else if (action === "zoom_in") zoomCamera(0.82);
      else if (action === "zoom_out") zoomCamera(1.22);
      ensureLoopRunning();
    };

    Shiny.addCustomMessageHandler("globe_camera_action", function (msg) {
      if (!msg || !msg.action) return;
      window.neuronGlobeCamera(msg.action);
    });
  }

  registerHandlers();
  document.addEventListener("DOMContentLoaded", function () {
    setTimeout(initGlobe, 200);
  });
})();
