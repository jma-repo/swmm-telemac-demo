"""Write a single self-contained HTML viewer for the TELEMAC results.

No internet needed during the talk: the mesh, the results (quantised to
bytes) and a hillshade PNG are embedded in the file as base64, and a small
vanilla-JavaScript canvas renderer draws the triangles.
  - time slider + play/pause
  - colour by water depth or speed
  - hover readout (nearest mesh node), click anywhere to plot its time series
"""
import base64
import io
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import PowerNorm, to_hex

from chi_demo.telemac_plots import DAM, hillshade_image, frame_indices

DEPTH_MAX = 60.0     # m, quantised to 256 levels  (~0.24 m step)
SPEED_MAX = 25.0     # m/s, quantised to 256 levels (~0.1 m/s step)


def _b64(arr):
    return base64.b64encode(np.ascontiguousarray(arr).tobytes()).decode("ascii")


def _lut(cmap, norm):
    """256 hex colours, one per quantised byte value."""
    values = np.linspace(norm.vmin, norm.vmax, 256)
    return [to_hex(plt.get_cmap(cmap)(norm(v))) for v in values]


def _hillshade_png(res):
    shade, extent = hillshade_image(res, nx=1400)
    g = shade.filled(0.0)[::-1]                       # PNG rows go top -> bottom
    rgba = np.dstack([g, g, g, (~np.ma.getmaskarray(shade))[::-1].astype(float)])  # transparent off-mesh
    buf = io.BytesIO()
    plt.imsave(buf, rgba, format="png")
    return base64.b64encode(buf.getvalue()).decode("ascii"), extent


def write_viewer(res, cfg, path, max_frames=101):
    frames = frame_indices(len(res.times_s), max_frames)
    depth_q = np.clip(res.depth[frames] / DEPTH_MAX * 255, 0, 255).round().astype(np.uint8)
    speed_q = np.clip(res.speed[frames] / SPEED_MAX * 255, 0, 255).round().astype(np.uint8)
    if cfg["render"].get("backdrop") == "satellite":       # Sentinel-2, already in mesh frame
        from chi_demo.georef import cached_satellite
        from chi_demo.telemac_plots import VIEW
        extent = (*VIEW["xlim"], *VIEW["ylim"])
        rgb, _ = cached_satellite(res, cfg, extent)
        buf = io.BytesIO()
        plt.imsave(buf, rgb, format="jpeg", pil_kwargs={"quality": 85})
        png = base64.b64encode(buf.getvalue()).decode("ascii")
    else:
        png, extent = _hillshade_png(res)
    payload = {
        "n_nodes": len(res.x), "n_frames": len(frames),
        "x": _b64(res.x.astype(np.float32)), "y": _b64(res.y.astype(np.float32)),
        "bed": _b64(res.bottom.astype(np.float32)),
        "tri": _b64(res.triangles.astype(np.uint16 if len(res.x) < 65536 else np.uint32)),
        "tri_u32": len(res.x) >= 65536,
        "depth": _b64(depth_q), "speed": _b64(speed_q),
        "times": [float(t) for t in res.times_s[frames]],
        "depth_max": DEPTH_MAX, "speed_max": SPEED_MAX,
        "dry": cfg["render"]["dry_threshold"],
        "lut_depth": _lut("YlGnBu", PowerNorm(0.5, 0, DEPTH_MAX)),
        "lut_speed": _lut("magma_r", plt.Normalize(0, SPEED_MAX)),
        "hillshade": png, "extent": list(map(float, extent)),
        "dam": DAM.tolist(),
        "gauges": [{"name": p["name"], "x": p["x"], "y": p["y"]}
                   for p in cfg["telemac"]["observation_points"]],
    }
    html = TEMPLATE.replace("/*__DATA__*/", json.dumps(payload))
    path.write_text(html, encoding="utf-8")
    print(f"  wrote {path} ({path.stat().st_size / 1e6:.1f} MB)")


TEMPLATE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Malpasset Flood Viewer</title>
<style>
:root { --bg:#f7f7f5; --panel:#ffffff; --text:#191919; --muted:#666666; --line:#dddddd;
        --accent:#257de0; --s1:#257de0; --s2:#f47230; --s3:#00b894; --pin:#6a4ce2; color-scheme:light; }
@media (prefers-color-scheme: dark) { :root:not([data-theme="light"]) {
  --bg:#141414; --panel:#1e1e1e; --text:#efefef; --muted:#9c9c9c; --line:#333333;
  --accent:#338ced; --s1:#338ced; --s2:#e76624; --s3:#00a888; --pin:#9887ef; color-scheme:dark; } }
:root[data-theme="dark"] { --bg:#141414; --panel:#1e1e1e; --text:#efefef; --muted:#9c9c9c; --line:#333333;
  --accent:#338ced; --s1:#338ced; --s2:#e76624; --s3:#00a888; --pin:#9887ef; color-scheme:dark; }
* { box-sizing:border-box; }
body { margin:0; background:var(--bg); color:var(--text); font:14px/1.4 system-ui, -apple-system, "Segoe UI", sans-serif; }
header { padding:14px 16px 4px; }
h1 { font-size:18px; margin:0 0 2px; }
.sub { color:var(--muted); font-size:13px; }
main { display:grid; grid-template-columns: minmax(0,3fr) minmax(260px,1fr); gap:12px; padding:8px 16px 16px; }
@media (max-width: 820px) { main { grid-template-columns: minmax(0,1fr); } }
.card { background:var(--panel); border:1px solid var(--line); border-radius:10px; padding:10px; min-width:0; }
.controls { display:flex; flex-wrap:wrap; gap:10px; align-items:center; margin-bottom:8px; }
button, select { font:inherit; color:var(--text); background:var(--bg); border:1px solid var(--line);
  border-radius:6px; padding:4px 10px; cursor:pointer; }
input[type=range] { flex:1; min-width:140px; accent-color:var(--accent); }
#clock { font-variant-numeric: tabular-nums; min-width:110px; font-weight:600; }
.wrap { position:relative; width:100%; }
canvas { display:block; width:100%; }
#tip { position:absolute; pointer-events:none; background:var(--panel); color:var(--text);
  border:1px solid var(--line); border-radius:6px; padding:6px 8px; font-size:12px; display:none;
  box-shadow:0 2px 8px rgba(0,0,0,.15); white-space:nowrap; font-variant-numeric: tabular-nums; }
#legend { display:flex; align-items:center; gap:8px; font-size:12px; color:var(--muted); margin-top:6px; }
#bar { height:10px; flex:1; max-width:260px; border-radius:3px; }
.series-key { display:flex; flex-wrap:wrap; gap:4px 12px; font-size:12px; margin:4px 0 6px; }
.series-key span::before { content:""; display:inline-block; width:10px; height:10px; border-radius:2px;
  margin-right:5px; vertical-align:-1px; background:var(--c); }
.note { color:var(--muted); font-size:12px; margin-top:8px; }
</style></head>
<body>
<header>
  <h1>Malpasset dam-break (2 Dec 1959) &mdash; openTELEMAC-2D results</h1>
  <div class="sub">26,000-triangle unstructured mesh &middot; NERD scheme &middot; 4,000 s simulated. Hover for values, click to plot a point. Imagery: contains modified Copernicus Sentinel data 2023.</div>
</header>
<main>
  <section class="card">
    <div class="controls">
      <button id="play" aria-label="Play or pause">&#9654; Play</button>
      <input id="slider" type="range" min="0" value="0" aria-label="Time step">
      <span id="clock">t = 0 s</span>
      <select id="var" aria-label="Variable"><option value="depth">Water depth</option><option value="speed">Speed</option></select>
      <button id="theme" aria-label="Toggle theme">&#9680;</button>
    </div>
    <div class="wrap"><canvas id="map"></canvas><div id="tip"></div></div>
    <div id="legend"><span id="lmin">0</span><canvas id="bar" width="256" height="1"></canvas><span id="lmax"></span></div>
  </section>
  <aside class="card">
    <strong id="tsTitle">Water level at gauges (m)</strong>
    <div class="series-key" id="key"></div>
    <canvas id="ts" height="260"></canvas>
    <div class="note">Gauges P6/P10/P14 are from the 1964 EDF physical model used in the official TELEMAC validation case. Click the map to add your own point (purple).</div>
  </aside>
</main>
<script>
const D = /*__DATA__*/;
const dec = (s, T) => { const b = atob(s), u = new Uint8Array(b.length); for (let i=0;i<b.length;i++) u[i]=b.charCodeAt(i); return new T(u.buffer); };
const X = dec(D.x, Float32Array), Y = dec(D.y, Float32Array), BED = dec(D.bed, Float32Array);
const TRI = dec(D.tri, D.tri_u32 ? Uint32Array : Uint16Array);
const DEPTH = dec(D.depth, Uint8Array), SPEED = dec(D.speed, Uint8Array);
const N = D.n_nodes, F = D.n_frames, NT = TRI.length / 3;
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const map = document.getElementById('map'), ctx = map.getContext('2d');
const ts = document.getElementById('ts'), tctx = ts.getContext('2d');
const slider = document.getElementById('slider'); slider.max = F - 1;
const hill = new Image(); hill.src = 'data:image/' + (D.hillshade.startsWith('/9j/') ? 'jpeg' : 'png') + ';base64,' + D.hillshade;
const [ex0, ex1, ey0, ey1] = D.extent;
let frame = 0, playing = false, variable = 'depth', pinned = null, sx, sy, ox, oy, W, H;

function depthAt(k, i) { return DEPTH[k*N+i] / 255 * D.depth_max; }
function speedAt(k, i) { return SPEED[k*N+i] / 255 * D.speed_max; }
function toPx(x, y) { return [ox + (x - ex0) * sx, oy + (ey1 - y) * sy]; }

function resize() {
  const w = map.clientWidth, dpr = window.devicePixelRatio || 1;
  W = w; H = Math.round(w * (ey1 - ey0) / (ex1 - ex0));
  map.width = W * dpr; map.height = H * dpr; map.style.height = H + 'px';
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  sx = sy = W / (ex1 - ex0); ox = 0; oy = 0;
  const tw = ts.clientWidth; ts.width = tw * dpr; ts.height = 260 * dpr; ts.style.height = '260px';
  tctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  draw();
}

function draw() {
  ctx.clearRect(0, 0, W, H);
  if (hill.complete) { ctx.globalAlpha = 0.9; ctx.drawImage(hill, 0, 0, W, H); ctx.globalAlpha = 1; }
  const lut = variable === 'depth' ? D.lut_depth : D.lut_speed;
  const src = variable === 'depth' ? DEPTH : SPEED, base = frame * N, dryQ = D.dry / D.depth_max * 255;
  for (let t = 0; t < NT; t++) {
    const a = TRI[3*t], b = TRI[3*t+1], c = TRI[3*t+2];
    const ha = DEPTH[base+a], hb = DEPTH[base+b], hc = DEPTH[base+c];
    if ((ha + hb + hc) / 3 <= dryQ) continue;                // dry -> show terrain
    const q = Math.round((src[base+a] + src[base+b] + src[base+c]) / 3);
    const [x1, y1] = toPx(X[a], Y[a]), [x2, y2] = toPx(X[b], Y[b]), [x3, y3] = toPx(X[c], Y[c]);
    ctx.fillStyle = lut[q]; ctx.strokeStyle = lut[q]; ctx.lineWidth = 0.6;
    ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x2, y2); ctx.lineTo(x3, y3); ctx.closePath(); ctx.fill(); ctx.stroke();
  }
  ctx.strokeStyle = '#ec4647'; ctx.lineWidth = 4; ctx.beginPath();
  D.dam.forEach(([x, y], i) => { const [px, py] = toPx(x, y); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }); ctx.stroke();
  const cols = [css('--s1'), css('--s2'), css('--s3')];
  D.gauges.forEach((g, i) => marker(g.x, g.y, cols[i], g.name.split(' ')[0]));
  if (pinned) marker(X[pinned], Y[pinned], css('--pin'), 'your point');
  const t = D.times[frame];
  document.getElementById('clock').textContent = `t = ${Math.floor(t/60)} min ${String(Math.round(t%60)).padStart(2,'0')} s`;
  drawSeries();
}

function marker(x, y, col, label) {
  const [px, py] = toPx(x, y);
  ctx.beginPath(); ctx.arc(px, py, 6, 0, 2*Math.PI); ctx.fillStyle = col; ctx.fill();
  ctx.lineWidth = 2; ctx.strokeStyle = '#ffffff'; ctx.stroke();
  ctx.font = '600 12px system-ui, sans-serif'; ctx.fillStyle = '#191919';
  ctx.fillText(label, px + 9, py - 8);
}

function nearest(x, y) {
  let best = 0, bd = Infinity;
  for (let i = 0; i < N; i++) { const d = (X[i]-x)**2 + (Y[i]-y)**2; if (d < bd) { bd = d; best = i; } }
  return best;
}

const gaugeNodes = D.gauges.map(g => nearest(g.x, g.y));

function drawSeries() {
  const w = ts.clientWidth, h = 260, L = 44, R = 10, T = 10, B = 28;
  tctx.clearRect(0, 0, w, h);
  const nodes = [...gaugeNodes], cols = [css('--s1'), css('--s2'), css('--s3')];
  const names = D.gauges.map(g => g.name.split(' ')[0]);
  if (pinned !== null) { nodes.push(pinned); cols.push(css('--pin')); names.push('your point'); }
  const series = nodes.map(i => Array.from({length: F}, (_, k) => BED[i] + depthAt(k, i)));
  const all = series.flat(), lo = Math.floor(Math.min(...all) / 10) * 10, hi = Math.ceil(Math.max(...all) / 10) * 10;
  const tx = k => L + (w - L - R) * D.times[k] / D.times[F-1], ty = v => T + (h - T - B) * (1 - (v - lo) / (hi - lo || 1));
  tctx.strokeStyle = css('--line'); tctx.fillStyle = css('--muted'); tctx.font = '11px system-ui'; tctx.lineWidth = 1;
  for (let v = lo; v <= hi; v += Math.max(10, Math.round((hi - lo) / 50) * 10)) {
    tctx.beginPath(); tctx.moveTo(L, ty(v)); tctx.lineTo(w - R, ty(v)); tctx.stroke(); tctx.fillText(v, 6, ty(v) + 4);
  }
  for (let m = 0; m <= D.times[F-1] / 60; m += 10) { const x = L + (w-L-R) * m*60 / D.times[F-1]; tctx.fillText(m + ' min', x - 12, h - 8); }
  series.forEach((s, j) => {
    tctx.strokeStyle = cols[j]; tctx.lineWidth = 2; tctx.beginPath();
    s.forEach((v, k) => k ? tctx.lineTo(tx(k), ty(v)) : tctx.moveTo(tx(k), ty(v))); tctx.stroke();
    tctx.beginPath(); tctx.arc(tx(frame), ty(s[frame]), 4.5, 0, 2*Math.PI); tctx.fillStyle = cols[j]; tctx.fill();
    tctx.strokeStyle = css('--panel'); tctx.lineWidth = 2; tctx.stroke();
  });
  tctx.strokeStyle = css('--text'); tctx.lineWidth = 1; tctx.beginPath(); tctx.moveTo(tx(frame), T); tctx.lineTo(tx(frame), h - B); tctx.stroke();
  document.getElementById('key').innerHTML = names.map((n, j) => `<span style="--c:${cols[j]}">${n}</span>`).join('');
}

function legend() {
  const lut = variable === 'depth' ? D.lut_depth : D.lut_speed, bar = document.getElementById('bar').getContext('2d');
  lut.forEach((c, i) => { bar.fillStyle = c; bar.fillRect(i, 0, 1, 1); });
  document.getElementById('lmax').textContent = variable === 'depth' ? `${D.depth_max} m depth (sqrt scale)` : `${D.speed_max} m/s`;
}

const tip = document.getElementById('tip');
map.addEventListener('mousemove', e => {
  const r = map.getBoundingClientRect(), x = ex0 + (e.clientX - r.left) / sx, y = ey1 - (e.clientY - r.top) / sy;
  const i = nearest(x, y), d = depthAt(frame, i);
  tip.style.display = 'block';
  tip.style.left = Math.min(e.clientX - r.left + 14, r.width - 170) + 'px'; tip.style.top = (e.clientY - r.top + 14) + 'px';
  tip.innerHTML = `depth <b>${d.toFixed(1)} m</b><br>speed <b>${speedAt(frame, i).toFixed(1)} m/s</b><br>bed ${BED[i].toFixed(1)} m &middot; WSE ${(BED[i]+d).toFixed(1)} m`;
});
map.addEventListener('mouseleave', () => tip.style.display = 'none');
map.addEventListener('click', e => {
  const r = map.getBoundingClientRect();
  pinned = nearest(ex0 + (e.clientX - r.left) / sx, ey1 - (e.clientY - r.top) / sy); draw();
});
slider.addEventListener('input', () => { frame = +slider.value; draw(); });
document.getElementById('var').addEventListener('change', e => { variable = e.target.value; legend(); draw(); });
document.getElementById('theme').addEventListener('click', () => {
  const root = document.documentElement, dark = root.dataset.theme ? root.dataset.theme === 'dark' : matchMedia('(prefers-color-scheme: dark)').matches;
  root.dataset.theme = dark ? 'light' : 'dark'; draw();
});
const playBtn = document.getElementById('play');
let timer = null;
playBtn.addEventListener('click', () => {
  playing = !playing; playBtn.innerHTML = playing ? '&#10073;&#10073; Pause' : '&#9654; Play';
  if (playing) timer = setInterval(() => { frame = (frame + 1) % F; slider.value = frame; draw(); }, 110);
  else clearInterval(timer);
});
hill.onload = draw;
window.addEventListener('resize', resize);
legend(); resize();
</script>
</body></html>
"""
