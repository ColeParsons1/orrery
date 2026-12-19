"""Self-contained HTML/canvas playback of recorded scenario runs.

:func:`write_html` embeds one or more runs (from
:func:`orrery.scenarios.run`) as JSON inside a single ``orbit.html`` with
no external dependencies: play/pause, speed, scrubbing, trails, zoom (AU
scale bar, mouse wheel, drag to pan), centring on a body, an inertial or
co-rotating frame, a legend and an energy-drift chart.
"""

import json

__all__ = ["render_html", "write_html"]


def _payload(runs):
    clean = []
    for r in runs:
        clean.append({k: v for k, v in r.items() if not k.startswith("_")})
    text = json.dumps(clean, separators=(",", ":"))
    return text.replace("</", "<\\/")


def render_html(runs, title="orrery"):
    return _TEMPLATE.replace("__TITLE__", title).replace(
        "__DATA__", _payload(runs))


def write_html(path, runs, title="orrery"):
    html = render_html(runs, title)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(html)
    return len(html.encode("utf-8"))


_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
  :root { --bg:#0a0d16; --panel:#131827; --line:#252c42; --text:#d6dcea; --dim:#8a93ab; --accent:#ffcf5c; }
  * { box-sizing: border-box; }
  body { margin:0; background:var(--bg); color:var(--text); font:14px/1.45 system-ui,-apple-system,Segoe UI,sans-serif; }
  header { padding:14px 20px 6px; display:flex; flex-wrap:wrap; align-items:baseline; gap:14px; }
  h1 { font-size:20px; margin:0; font-weight:600; letter-spacing:.02em; }
  h1 span { color:var(--accent); }
  #desc { color:var(--dim); padding:0 20px 8px; max-width:1100px; }
  .wrap { display:grid; grid-template-columns: minmax(0,1fr) 280px; gap:14px; padding:0 20px 20px; }
  @media (max-width: 900px) { .wrap { grid-template-columns: 1fr; } }
  #stage { position:relative; background:#05070d; border:1px solid var(--line); border-radius:10px; overflow:hidden; }
  canvas#view { display:block; width:100%; height:68vh; min-height:420px; cursor:grab; }
  canvas#view.drag { cursor:grabbing; }
  #hud { position:absolute; left:12px; top:10px; font:12px/1.5 ui-monospace,Menlo,monospace; color:#b8c1d8; pointer-events:none; }
  #event { position:absolute; right:14px; top:10px; color:var(--accent); font-weight:600; opacity:0; transition:opacity .4s; }
  aside { background:var(--panel); border:1px solid var(--line); border-radius:10px; padding:12px 14px; }
  aside h2 { font-size:12px; text-transform:uppercase; letter-spacing:.08em; color:var(--dim); margin:14px 0 6px; font-weight:600; }
  aside h2:first-child { margin-top:0; }
  label { display:flex; align-items:center; justify-content:space-between; gap:8px; margin:5px 0; }
  select, button, input[type=range] { font:inherit; color:var(--text); background:#1b2133; border:1px solid var(--line); border-radius:6px; padding:3px 6px; }
  input[type=range] { padding:0; width:150px; accent-color: var(--accent); }
  button { cursor:pointer; padding:5px 12px; }
  button.primary { background:var(--accent); color:#1a1405; border-color:var(--accent); font-weight:600; min-width:78px; }
  .row { display:flex; gap:8px; align-items:center; margin:6px 0; }
  #scrub { width:100%; }
  .legend div { display:flex; align-items:center; gap:8px; margin:2px 0; }
  .dot { width:10px; height:10px; border-radius:50%; display:inline-block; }
  #energy { width:100%; height:90px; display:block; background:#0d111c; border-radius:6px; }
  .stat { font:12px/1.6 ui-monospace,Menlo,monospace; color:#b8c1d8; }
  footer { color:var(--dim); font-size:12px; padding:0 20px 20px; }
</style>
</head>
<body>
<header>
  <h1><span>orrery</span> &middot; N-body playback</h1>
  <label style="margin:0">Scenario <select id="scenario"></select></label>
</header>
<div id="desc"></div>
<div class="wrap">
  <div id="stage">
    <canvas id="view"></canvas>
    <div id="hud"></div>
    <div id="event"></div>
  </div>
  <aside>
    <h2>Playback</h2>
    <div class="row"><button id="play" class="primary">Pause</button><button id="reset">Reset view</button></div>
    <input id="scrub" type="range" min="0" max="0" value="0">
    <label>Speed <select id="speed">
      <option value="0.25">0.25&times;</option><option value="0.5">0.5&times;</option>
      <option value="1" selected>1&times;</option><option value="2">2&times;</option>
      <option value="4">4&times;</option><option value="8">8&times;</option><option value="16">16&times;</option></select></label>
    <h2>View</h2>
    <label>Zoom <input id="zoom" type="range" min="-9" max="6" step="0.01"></label>
    <label>Centre <select id="center"></select></label>
    <label>Frame <select id="frame"></select></label>
    <label>Trails <input id="trails" type="checkbox" checked></label>
    <label>Trail length <select id="traillen">
      <option value="60">short</option><option value="250" selected>medium</option>
      <option value="1000">long</option><option value="100000">full</option></select></label>
    <h2>Bodies</h2>
    <div class="legend" id="legend"></div>
    <h2>Readout</h2>
    <label>Body <select id="probe"></select></label>
    <div class="stat" id="readout"></div>
    <h2>Energy drift |&Delta;E/E&#8320;|</h2>
    <canvas id="energy"></canvas>
    <div class="stat" id="stats"></div>
  </aside>
</div>
<footer>Mouse wheel zooms, drag pans. Positions are projected onto the J2000 ecliptic plane. Generated by orrery (pure-Python symplectic N-body integrator).</footer>
<script>
const RUNS = __DATA__;
const $ = id => document.getElementById(id);
const cv = $("view"), ctx = cv.getContext("2d");
const ecv = $("energy"), ectx = ecv.getContext("2d");
let run, frame = 0, playing = true, acc = 0, last = 0;
let viewAU = 2, panX = 0, panY = 0;

RUNS.forEach((r, i) => { const o = document.createElement("option"); o.value = i; o.textContent = r.title; $("scenario").appendChild(o); });

function load(i) {
  run = RUNS[i]; frame = 0; acc = 0;
  $("desc").textContent = run.description;
  $("scrub").max = run.frames.length - 1;
  const c = $("center"), f = $("frame");
  c.innerHTML = '<option value="-1">barycentre</option>';
  f.innerHTML = '<option value="-1">inertial</option>';
  $("legend").innerHTML = "";
  const pr = $("probe"); pr.innerHTML = "";
  run.bodies.forEach((b, k) => { if (b.name !== "Sun") pr.insertAdjacentHTML("beforeend", `<option value="${k}">${b.name}</option>`); });
  computeRanges();
  run.bodies.forEach((b, k) => {
    c.insertAdjacentHTML("beforeend", `<option value="${k}">${b.name}</option>`);
    if (b.massive && b.name !== "Sun") f.insertAdjacentHTML("beforeend", `<option value="${k}">rotating with ${b.name}</option>`);
    $("legend").insertAdjacentHTML("beforeend", `<div><span class="dot" style="background:${b.color}"></span>${b.name}${b.massive ? "" : " <span style='color:#8a93ab'>(test particle)</span>"}</div>`);
  });
  f.value = "-1";
  if (run.frame) { const k = run.bodies.findIndex(b => b.name === run.frame); if (k >= 0) f.value = String(k); }
  resetView();
  const s = run.stats;
  const span = run.units === "dimensionless" ? `${(s.days / run.notes.period).toFixed(1)} periods` : `${(s.days/365.25).toFixed(1)} yr`;
  $("stats").innerHTML = `integrator ${run.integrator}, dt ${run.dt}${run.units === "dimensionless" ? "" : " d"}<br>steps ${s.steps.toLocaleString()} over ${span}<br>`+
    `final &Delta;E/E ${s.energy_drift.toExponential(2)}<br>&Delta;p ${s.momentum_drift.toExponential(1)}, &Delta;L ${s.angular_momentum_drift.toExponential(1)}`;
  drawEnergy();
}
// Distance of body k from the Sun (or the origin if there is none).
function sunIndex() { return run.bodies.findIndex(b => b.name === "Sun"); }
function dist(fr, k) {
  const p = pos(fr, k), si = sunIndex(), o = si >= 0 ? pos(fr, si) : [0, 0];
  return Math.hypot(p[0] - o[0], p[1] - o[1]);
}
function computeRanges() {
  run._ranges = run.bodies.map((b, k) => {
    let lo = Infinity, hi = 0;
    for (let fr = 0; fr < run.frames.length; fr++) { const d = dist(fr, k); if (d < lo) lo = d; if (d > hi) hi = d; }
    return [lo, hi];
  });
}
// In-plane speed from neighbouring frames (AU per time unit).
function speed(fr, k) {
  const a = Math.max(0, fr - 1), b = Math.min(run.frames.length - 1, fr + 1);
  if (a === b) return 0;
  const p = pos(a, k), q = pos(b, k), si = sunIndex();
  let dx = q[0] - p[0], dy = q[1] - p[1];
  if (si >= 0) { const sp = pos(a, si), sq = pos(b, si); dx -= sq[0] - sp[0]; dy -= sq[1] - sp[1]; }
  return Math.hypot(dx, dy) / (run.times[b] - run.times[a]);
}
function drawReadout() {
  const k = +$("probe").value;
  if (!(k >= 0) || !run.bodies[k]) { $("readout").innerHTML = ""; return; }
  const ref = sunIndex() >= 0 ? "Sun" : "centre", units = run.units === "dimensionless";
  const d = dist(frame, k), v = speed(frame, k), r = run._ranges[k];
  const vtxt = units ? v.toFixed(3) + " units" : (v * 149597870.7 / 86400).toFixed(2) + " km/s";
  $("readout").innerHTML = `${run.bodies[k].name}: ${d.toFixed(4)} ${units ? "" : "AU "}from ${ref}<br>` +
    `in-plane speed ${vtxt}<br>range over run ${r[0].toFixed(3)} &ndash; ${r[1].toFixed(3)}${units ? "" : " AU"}`;
}
function resetView() { viewAU = run.view_au; panX = panY = 0; $("zoom").value = Math.log2(viewAU); }

function pos(fr, k) { const row = run.frames[fr]; return [row[2*k] / run.scale, row[2*k+1] / run.scale]; }
function transformFor(fr) {
  const c = +$("center").value, f = +$("frame").value;
  const o = c >= 0 ? pos(fr, c) : [0, 0];
  let ang = 0;
  if (f >= 0) { const p = pos(fr, f); let dx = p[0] - o[0], dy = p[1] - o[1]; if (Math.hypot(dx, dy) < 1e-9) { dx = p[0]; dy = p[1]; } ang = Math.atan2(dy, dx); }
  const ca = Math.cos(-ang), sa = Math.sin(-ang);
  return (x, y) => { const dx = x - o[0], dy = y - o[1]; return [dx * ca - dy * sa, dx * sa + dy * ca]; };
}
function resize() {
  const dpr = window.devicePixelRatio || 1;
  cv.width = cv.clientWidth * dpr; cv.height = cv.clientHeight * dpr;
  ecv.width = ecv.clientWidth * dpr; ecv.height = ecv.clientHeight * dpr;
  drawEnergy();
}
function toScreen(p) {
  const s = Math.min(cv.width, cv.height) / 2 / viewAU;
  return [cv.width / 2 + (p[0] - panX) * s, cv.height / 2 - (p[1] - panY) * s];
}
function niceAU(x) { const p = Math.pow(10, Math.floor(Math.log10(x))); for (const m of [1, 2, 5, 10]) if (m * p >= x) return m * p; return 10 * p; }

function draw() {
  const dpr = window.devicePixelRatio || 1;
  ctx.fillStyle = "#05070d"; ctx.fillRect(0, 0, cv.width, cv.height);
  const s = Math.min(cv.width, cv.height) / 2 / viewAU;
  // 1 AU reference rings around the origin of the view
  ctx.strokeStyle = "rgba(120,135,170,0.13)"; ctx.lineWidth = dpr;
  const ring = niceAU(viewAU / 3);
  const o = toScreen([0, 0]);
  for (let r = ring; r <= viewAU * 3; r += ring) { ctx.beginPath(); ctx.arc(o[0], o[1], r * s, 0, 2 * Math.PI); ctx.stroke(); }
  const T = transformFor(frame);
  // trails
  if ($("trails").checked) {
    const len = +$("traillen").value, start = Math.max(0, frame - len);
    const tf = []; for (let fr = start; fr <= frame; fr++) tf.push(transformFor(fr));
    run.bodies.forEach((b, k) => {
      ctx.strokeStyle = b.color; ctx.globalAlpha = 0.55; ctx.lineWidth = 1.2 * dpr; ctx.beginPath();
      for (let fr = start; fr <= frame; fr++) {
        const p = pos(fr, k), q = toScreen(tf[fr - start](p[0], p[1]));
        if (fr === start) ctx.moveTo(q[0], q[1]); else ctx.lineTo(q[0], q[1]);
      }
      ctx.stroke(); ctx.globalAlpha = 1;
    });
  }
  // bodies
  ctx.font = `${12 * dpr}px system-ui, sans-serif`;
  run.bodies.forEach((b, k) => {
    const p = pos(frame, k), q = toScreen(T(p[0], p[1]));
    if (b.name === "Sun") { const g = ctx.createRadialGradient(q[0], q[1], 0, q[0], q[1], 22 * dpr); g.addColorStop(0, "rgba(255,210,94,0.55)"); g.addColorStop(1, "rgba(255,210,94,0)"); ctx.fillStyle = g; ctx.beginPath(); ctx.arc(q[0], q[1], 22 * dpr, 0, 2 * Math.PI); ctx.fill(); }
    ctx.fillStyle = b.color; ctx.beginPath(); ctx.arc(q[0], q[1], b.radius * dpr, 0, 2 * Math.PI); ctx.fill();
    ctx.fillStyle = "rgba(214,220,234,0.85)"; ctx.fillText(b.name, q[0] + (b.radius + 4) * dpr, q[1] - (b.radius + 2) * dpr);
  });
  // scale bar
  const bar = niceAU(viewAU / 4), px = bar * s, x0 = 16 * dpr, y0 = cv.height - 18 * dpr;
  ctx.strokeStyle = "#d6dcea"; ctx.lineWidth = 2 * dpr; ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x0 + px, y0);
  ctx.moveTo(x0, y0 - 5 * dpr); ctx.lineTo(x0, y0 + 5 * dpr); ctx.moveTo(x0 + px, y0 - 5 * dpr); ctx.lineTo(x0 + px, y0 + 5 * dpr); ctx.stroke();
  ctx.fillStyle = "#d6dcea"; ctx.fillText(run.units === "dimensionless" ? `${bar}` : `${bar} AU`, x0 + px + 8 * dpr, y0 + 4 * dpr);
  // HUD
  const t = run.times[frame];
  let when = run.units === "dimensionless"
    ? `t = ${t.toFixed(3)}  (${(t / run.notes.period).toFixed(2)} periods)`
    : `day ${t.toFixed(1)}  (${(t / 365.25).toFixed(2)} yr)`;
  if (run.start) { const d = new Date(Date.parse(run.start + "Z") + t * 86400000); when = d.toISOString().slice(0, 10) + "  \u00b7  " + when; }
  $("hud").innerHTML = `${when}<br>&Delta;E/E\u2080 = ${run.energy[frame].toExponential(2)}<br>frame ${$("frame").selectedOptions[0].textContent}`;
  const ev = run.burns.filter(bn => t >= bn.t && t - bn.t < 40);
  $("event").style.opacity = ev.length ? 1 : 0; if (ev.length) $("event").textContent = "\u25b2 " + ev[0].label;
  $("scrub").value = frame;
  drawReadout();
  drawEnergyCursor();
}
function drawEnergy() {
  if (!run) return;
  const w = ecv.width, h = ecv.height; ectx.clearRect(0, 0, w, h);
  const nz = run.energy.filter(e => e !== 0).map(e => Math.log10(Math.abs(e)));
  const lo = nz.length ? Math.floor(Math.min(...nz)) : -16;
  const hi = Math.max(lo + 1, nz.length ? Math.ceil(Math.max(...nz)) : -15);
  const vals = run.energy.map(e => e === 0 ? lo : Math.max(lo, Math.log10(Math.abs(e))));
  ectx.strokeStyle = "#ffcf5c"; ectx.lineWidth = 1.2 * (window.devicePixelRatio || 1); ectx.beginPath();
  vals.forEach((v, i) => { const x = i / Math.max(1, vals.length - 1) * w, y = h - 6 - (v - lo) / (hi - lo) * (h - 18); if (i) ectx.lineTo(x, y); else ectx.moveTo(x, y); });
  ectx.stroke();
  ectx.fillStyle = "#8a93ab"; ectx.font = `${10 * (window.devicePixelRatio || 1)}px ui-monospace, monospace`;
  ectx.fillText(`1e${hi.toFixed(0)}`, 4, 12 * (window.devicePixelRatio || 1)); ectx.fillText(`1e${lo.toFixed(0)}`, 4, h - 4);
  ecv._base = ectx.getImageData(0, 0, w, h);
}
function drawEnergyCursor() {
  if (!ecv._base) return; ectx.putImageData(ecv._base, 0, 0);
  const x = frame / Math.max(1, run.frames.length - 1) * ecv.width;
  ectx.strokeStyle = "rgba(214,220,234,0.6)"; ectx.beginPath(); ectx.moveTo(x, 0); ectx.lineTo(x, ecv.height); ectx.stroke();
}
function tick(ts) {
  const dt = last ? Math.min(100, ts - last) : 16; last = ts;
  if (playing) { acc += dt / 1000 * 30 * +$("speed").value; while (acc >= 1) { acc -= 1; frame = (frame + 1) % run.frames.length; } }
  draw(); requestAnimationFrame(tick);
}
$("scenario").onchange = e => load(+e.target.value);
$("play").onclick = () => { playing = !playing; $("play").textContent = playing ? "Pause" : "Play"; };
$("reset").onclick = resetView;
$("scrub").oninput = e => { frame = +e.target.value; };
$("zoom").oninput = e => { viewAU = Math.pow(2, +e.target.value); };
$("center").onchange = () => { panX = panY = 0; };
cv.addEventListener("wheel", e => { e.preventDefault(); viewAU *= Math.exp(e.deltaY * 0.0015); viewAU = Math.min(16 * 2 ** 4, Math.max(0.002, viewAU)); $("zoom").value = Math.log2(viewAU); }, { passive: false });
let dragging = null;
cv.addEventListener("mousedown", e => { dragging = [e.clientX, e.clientY, panX, panY]; cv.classList.add("drag"); });
window.addEventListener("mouseup", () => { dragging = null; cv.classList.remove("drag"); });
window.addEventListener("mousemove", e => { if (!dragging) return; const dpr = window.devicePixelRatio || 1; const s = Math.min(cv.width, cv.height) / 2 / viewAU / dpr; panX = dragging[2] - (e.clientX - dragging[0]) / s; panY = dragging[3] + (e.clientY - dragging[1]) / s; });
window.addEventListener("resize", resize);
window.addEventListener("keydown", e => { if (e.code === "Space" && e.target.tagName !== "SELECT") { e.preventDefault(); $("play").click(); } });
load(0); resize(); requestAnimationFrame(tick);
</script>
</body>
</html>
"""
