//! Static CSS and JavaScript embedded in every HTML report (no external
//! dependencies, works offline and from `file://`).

pub const CSS: &str = r#"
:root{
  --bg:#f4f5f7;--card:#fff;--card2:#f1f3f5;--border:#d5dae1;--grid:rgba(0,0,0,.07);
  --text:#1a1f2e;--muted:#5b6472;--accent:#1a5fa8;--accent2:#145090;
  --green:#1a7a3e;--green-bg:#e9f6ee;--yellow:#8a6100;--yellow-bg:#fdf6e3;--red:#a11d1d;--red-bg:#fdf0f0;
  --zone-bad:rgba(220,53,69,.07);--zone-mid:rgba(255,193,7,.09);--zone-good:rgba(25,135,84,.06);
  --c1:#1a5fa8;--c2:#d9480f;--c3:#2b8a3e;--c4:#c2255c;--c5:#7048e8;--c6:#0b7285;--c7:#e67700;--c8:#5c940d;
  --cA:#2b8a3e;--cC:#1a5fa8;--cG:#e67700;--cT:#c92a2a;--cN:#868e96;
  --shadow:0 1px 3px rgba(0,0,0,.06);
}
[data-theme=dark]{
  --bg:#12161c;--card:#1a2029;--card2:#222a35;--border:#323c4a;--grid:rgba(255,255,255,.07);
  --text:#e6e9ef;--muted:#9aa5b4;--accent:#5aa2f0;--accent2:#7ab6f5;
  --green:#51cf66;--green-bg:#16301f;--yellow:#fcc419;--yellow-bg:#332a10;--red:#ff6b6b;--red-bg:#3a1a1a;
  --zone-bad:rgba(255,107,107,.08);--zone-mid:rgba(252,196,25,.07);--zone-good:rgba(81,207,102,.06);
  --c1:#5aa2f0;--c2:#ff8a50;--c3:#51cf66;--c4:#f06595;--c5:#9775fa;--c6:#3bc9db;--c7:#ffa94d;--c8:#a9e34b;
  --cA:#51cf66;--cC:#5aa2f0;--cG:#ffa94d;--cT:#ff6b6b;--cN:#adb5bd;
  --shadow:none;
}
*{box-sizing:border-box;margin:0;padding:0}
html{scroll-behavior:smooth}
body{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,Arial,sans-serif;background:var(--bg);color:var(--text);line-height:1.6;font-size:14px}
code,.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace}
a{color:var(--accent);text-decoration:none}a:hover{text-decoration:underline}
.layout{display:grid;grid-template-columns:230px minmax(0,1fr);min-height:100vh}
nav.side{position:sticky;top:0;height:100vh;overflow:auto;background:var(--card);border-right:1px solid var(--border);padding:18px 14px;font-size:13px}
nav.side .brand{font-weight:800;font-size:16px;margin-bottom:2px}
nav.side .brand span{color:var(--accent)}
nav.side .ver{color:var(--muted);font-size:11px;margin-bottom:14px}
nav.side h4{font-size:10px;text-transform:uppercase;letter-spacing:.08em;color:var(--muted);margin:14px 0 6px}
nav.side a{display:flex;gap:6px;align-items:center;padding:3px 6px;border-radius:5px;color:var(--text)}
nav.side a:hover{background:var(--card2);text-decoration:none}
nav.side a.sub{padding-left:18px;color:var(--muted);font-size:12px}
main{padding:28px 36px;max-width:1500px;width:100%}
@media(max-width:900px){.layout{grid-template-columns:1fr}nav.side{display:none}main{padding:16px}}
@media print{nav.side,.no-print{display:none!important}.layout{display:block}main{padding:0}.section,.chart-box{break-inside:avoid}body{background:#fff}}
h1{font-size:23px;font-weight:800;letter-spacing:-.3px}
h2{font-size:17px;font-weight:700;margin:4px 0 12px}
h3{font-size:11px;font-weight:700;color:var(--muted);text-transform:uppercase;letter-spacing:.07em}
.header{display:flex;justify-content:space-between;align-items:flex-start;gap:12px;flex-wrap:wrap;padding-bottom:16px;margin-bottom:22px;border-bottom:1px solid var(--border)}
.meta{color:var(--muted);font-size:12px;margin-top:4px;display:flex;gap:14px;flex-wrap:wrap}
.actions{display:flex;gap:8px}
.btn{display:inline-flex;align-items:center;gap:5px;padding:6px 12px;border-radius:6px;border:1px solid var(--border);background:var(--card);color:var(--text);font-size:12px;font-weight:600;cursor:pointer}
.btn:hover{background:var(--card2)}
.section{background:var(--card);border:1px solid var(--border);border-radius:10px;margin-bottom:26px;box-shadow:var(--shadow);overflow:hidden}
.section-head{background:var(--card2);padding:12px 18px;border-bottom:1px solid var(--border);display:flex;justify-content:space-between;align-items:center;gap:10px;flex-wrap:wrap}
.section-head .fname{font-weight:700;font-size:15px}
.section-head .fpath{font-size:11px;color:var(--muted)}
.section-body{padding:18px}
.pill{display:inline-block;padding:1px 8px;border-radius:10px;font-size:11px;font-weight:700;border:1px solid var(--border);background:var(--card);color:var(--muted)}
.modules{display:flex;flex-wrap:wrap;gap:6px;margin-bottom:16px}
.badge{display:inline-flex;align-items:center;gap:5px;padding:3px 9px;border-radius:5px;border:1px solid var(--border);font-size:11px;font-weight:600;background:var(--card2);color:var(--text)}
.badge.pass{background:var(--green-bg);border-color:var(--green)}.badge.pass .i{color:var(--green)}
.badge.warn{background:var(--yellow-bg);border-color:var(--yellow)}.badge.warn .i{color:var(--yellow)}
.badge.fail{background:var(--red-bg);border-color:var(--red)}.badge.fail .i{color:var(--red)}
.cards{display:grid;grid-template-columns:repeat(auto-fill,minmax(150px,1fr));gap:10px;margin-bottom:18px}
.card{background:var(--card2);border:1px solid var(--border);border-radius:8px;padding:10px 12px}
.card .l{font-size:10px;font-weight:700;color:var(--muted);text-transform:uppercase;letter-spacing:.06em}
.card .v{font-size:18px;font-weight:700;font-family:ui-monospace,Menlo,Consolas,monospace;margin-top:2px}
.card .s{font-size:11px;color:var(--muted)}
.v.pass,.pass-t{color:var(--green)}.v.warn,.warn-t{color:var(--yellow)}.v.fail,.fail-t{color:var(--red)}
.grid2{display:grid;grid-template-columns:repeat(auto-fit,minmax(420px,1fr));gap:14px;margin-bottom:14px}
@media(max-width:600px){.grid2{grid-template-columns:1fr}}
.chart-box{background:var(--card);border:1px solid var(--border);border-radius:8px;padding:12px 14px;min-width:0}
.chart-head{display:flex;justify-content:space-between;align-items:center;gap:8px;margin-bottom:6px}
.chart-head .tools{display:flex;gap:4px}
.tbtn{padding:2px 7px;border-radius:4px;border:1px solid var(--border);background:var(--card2);color:var(--muted);font-size:10px;font-weight:700;cursor:pointer}
.tbtn:hover{color:var(--text)}
.chart{position:relative;width:100%}
.chart canvas{display:block;width:100%}
.note{font-size:11.5px;color:var(--muted);margin-top:6px;line-height:1.5}
.tip{position:absolute;pointer-events:none;background:var(--card);border:1px solid var(--border);border-radius:6px;padding:6px 8px;font-size:11px;box-shadow:0 4px 14px rgba(0,0,0,.15);white-space:nowrap;z-index:5;display:none}
.tip b{display:block;margin-bottom:2px}
.tip i{display:inline-block;width:9px;height:9px;border-radius:2px;margin-right:5px;vertical-align:-1px}
table.t{width:100%;border-collapse:collapse;font-size:12.5px}
table.t th{background:var(--card2);color:var(--muted);font-size:10.5px;text-transform:uppercase;letter-spacing:.05em;text-align:left;padding:7px 9px;border:1px solid var(--border);cursor:pointer;user-select:none}
table.t td{padding:6px 9px;border:1px solid var(--border)}
table.t td.num,table.t th.num{text-align:right;font-variant-numeric:tabular-nums}
table.t tr:hover td{background:var(--card2)}
.seq{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:11px;word-break:break-all;color:var(--accent)}
.scroll{overflow:auto;max-height:420px}
.sugg{border-left:3px solid var(--accent);background:var(--card2);padding:10px 14px;border-radius:0 8px 8px 0;margin-bottom:16px}
.sugg li{list-style:none;margin:3px 0;font-size:13px}
.sugg code{background:var(--card);border:1px solid var(--border);padding:1px 6px;border-radius:4px}
.hbar{height:10px;border-radius:5px;background:var(--card2);overflow:hidden;border:1px solid var(--border)}
.hbar>div{height:100%}
.matrix td.st{text-align:center;font-size:13px}
.footer{color:var(--muted);text-align:center;font-size:12px;padding:20px 0 6px}
.empty{color:var(--muted);font-style:italic;padding:18px 0}
"#;

/// Minimal dependency-free canvas chart renderer. Every chart is described by
/// a JSON spec produced on the Rust side (see `report::html`).
pub const JS: &str = r#"
(function(){
'use strict';
var RD = JSON.parse(document.getElementById('bfq-data').textContent);
var root = document.documentElement;
function cv(n){ return getComputedStyle(root).getPropertyValue(n).trim(); }
var PAL = ['--c1','--c2','--c3','--c4','--c5','--c6','--c7','--c8'];
function color(c, i){
  if (c === undefined || c === null) return cv(PAL[i % PAL.length]);
  if (typeof c === 'number') return cv(PAL[c % PAL.length]);
  if (c.charAt(0) === '-') return cv(c);
  return c;
}
function alpha(col, a){
  if (col.charAt(0) === '#' && col.length === 7) {
    var r = parseInt(col.substr(1,2),16), g = parseInt(col.substr(3,2),16), b = parseInt(col.substr(5,2),16);
    return 'rgba('+r+','+g+','+b+','+a+')';
  }
  return col;
}
function fmt(v, d){
  if (v === null || v === undefined || isNaN(v)) return '–';
  var a = Math.abs(v);
  if (a >= 1e9) return (v/1e9).toFixed(1)+'G';
  if (a >= 1e6) return (v/1e6).toFixed(1)+'M';
  if (a >= 1e4) return (v/1e3).toFixed(0)+'k';
  if (a >= 1e3) return (v/1e3).toFixed(1)+'k';
  if (d !== undefined) return v.toFixed(d);
  if (Number.isInteger(v)) return String(v);
  return a >= 100 ? v.toFixed(0) : a >= 10 ? v.toFixed(1) : v.toFixed(2);
}
function niceStep(range, n){
  var raw = range / Math.max(n,1), mag = Math.pow(10, Math.floor(Math.log10(raw))), r = raw / mag;
  return (r <= 1 ? 1 : r <= 2 ? 2 : r <= 2.5 ? 2.5 : r <= 5 ? 5 : 10) * mag;
}
function ticks(min, max, n){
  if (max <= min) return [min];
  var s = niceStep(max-min, n), out = [];
  for (var v = Math.ceil(min/s)*s; v <= max + s*1e-9; v += s) out.push(+v.toFixed(10));
  return out;
}
function logTicks(min, max){
  var out = [];
  for (var e = Math.floor(Math.log10(Math.max(min,1))); Math.pow(10,e) <= max*1.0001; e++) out.push(Math.pow(10,e));
  return out;
}

function Chart(el, spec){
  this.el = el; this.spec = spec;
  this.cv = document.createElement('canvas'); el.appendChild(this.cv);
  this.tip = document.createElement('div'); this.tip.className = 'tip'; el.appendChild(this.tip);
  var self = this;
  this.cv.addEventListener('mousemove', function(e){ self.hover(e); });
  this.cv.addEventListener('mouseleave', function(){ self.hx = null; self.tip.style.display='none'; self.draw(); });
  this.draw();
}
Chart.prototype.series = function(){ return this.spec.series || []; };
Chart.prototype.domain = function(){
  var s = this.spec, xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
  this.series().forEach(function(se){
    (se.data||[]).forEach(function(p){
      if (p[0] < xmin) xmin = p[0]; if (p[0] > xmax) xmax = p[0];
      for (var k = 1; k < p.length; k++) { if (p[k] < ymin) ymin = p[k]; if (p[k] > ymax) ymax = p[k]; }
    });
  });
  if (s.cat) { xmin = -0.5; xmax = s.cat.length - 0.5; }
  else if (this.series().some(function(se){ return se.type === 'bar'; })) {
    var st = this.barStep(); xmin -= st/2; xmax += st/2;
  }
  if (!isFinite(xmin)) { xmin = 0; xmax = 1; }
  if (xmax === xmin) { xmax = xmin + 1; }
  var y = s.y || {}, x = s.x || {};
  if (y.min !== undefined) ymin = y.min; else ymin = Math.min(0, isFinite(ymin) ? ymin : 0);
  if (y.max !== undefined) ymax = y.max; else ymax = isFinite(ymax) ? (ymax <= ymin ? ymin + 1 : ymax * 1.06) : 1;
  if (x.min !== undefined) xmin = x.min; if (x.max !== undefined) xmax = x.max;
  if (x.log) { xmin = Math.max(xmin, 1); }
  return {xmin:xmin, xmax:xmax, ymin:ymin, ymax:ymax};
};
Chart.prototype.barStep = function(){
  var st = Infinity;
  this.series().forEach(function(se){
    if (se.type !== 'bar') return;
    for (var i = 1; i < se.data.length; i++) { var d = se.data[i][0]-se.data[i-1][0]; if (d > 0 && d < st) st = d; }
  });
  return isFinite(st) ? st : 1;
};
Chart.prototype.draw = function(){
  var s = this.spec, c = this.cv, dpr = window.devicePixelRatio || 1;
  var W = this.el.clientWidth || 600, H = s.height || 250;
  c.width = W*dpr; c.height = H*dpr; c.style.height = H+'px';
  var g = c.getContext('2d'); g.setTransform(dpr,0,0,dpr,0,0);
  g.clearRect(0,0,W,H);
  var text = cv('--text'), muted = cv('--muted'), grid = cv('--grid');
  if (s.kind === 'hbar') return this.drawHbar(g, W, H);
  if (s.kind === 'grid') return this.drawGrid(g, W, H);
  var series = this.series(), legend = series.filter(function(se){ return se.name && !se.nolegend; });
  var pad = {t: legend.length > 1 ? 26 : 12, r: 14, b: 38, l: 52};
  var pw = W-pad.l-pad.r, ph = H-pad.t-pad.b, d = this.domain(), x = s.x || {}, y = s.y || {};
  var X = x.log
    ? function(v){ var a = Math.log10(d.xmin), b = Math.log10(d.xmax); return pad.l + (Math.log10(Math.max(v,d.xmin))-a)/(b-a||1)*pw; }
    : function(v){ return pad.l + (v-d.xmin)/(d.xmax-d.xmin)*pw; };
  var Y = function(v){ return pad.t + (1-(Math.min(Math.max(v,d.ymin),d.ymax)-d.ymin)/(d.ymax-d.ymin))*ph; };
  this.geo = {pad:pad, pw:pw, ph:ph, d:d, X:X, Y:Y, W:W, H:H};
  (s.zones||[]).forEach(function(z){ g.fillStyle = color(z[2]); var a = Y(z[1]), b = Y(z[0]); g.fillRect(pad.l, a, pw, b-a); });
  // grid + y labels
  g.font = '11px ui-monospace,Menlo,Consolas,monospace'; g.lineWidth = 1;
  var yt = ticks(d.ymin, d.ymax, Math.max(3, Math.floor(ph/45)));
  g.textAlign = 'right'; g.fillStyle = muted;
  yt.forEach(function(v){ var yy = Math.round(Y(v))+.5; g.strokeStyle = grid; g.beginPath(); g.moveTo(pad.l,yy); g.lineTo(pad.l+pw,yy); g.stroke(); g.fillText(fmt(v)+(y.unit||''), pad.l-5, yy+4); });
  (s.hlines||[]).forEach(function(h){ var yy = Math.round(Y(h[0]))+.5; g.setLineDash([4,4]); g.strokeStyle = color(h[1]||'--muted'); g.beginPath(); g.moveTo(pad.l,yy); g.lineTo(pad.l+pw,yy); g.stroke(); g.setLineDash([]); });
  // x labels
  g.textAlign = 'center'; g.fillStyle = muted;
  if (s.cat) {
    var lw = 0; s.cat.forEach(function(l){ lw = Math.max(lw, g.measureText(l).width); });
    var every = Math.max(1, Math.ceil(s.cat.length * (lw + 10) / pw));
    s.cat.forEach(function(lbl, i){ if (i % every === 0) g.fillText(lbl, X(i), pad.t+ph+15); });
  } else {
    var xt = x.log ? logTicks(d.xmin, d.xmax) : ticks(d.xmin, d.xmax, Math.max(3, Math.floor(pw/70)));
    xt.forEach(function(v){ var xx = X(v); if (xx < pad.l-1 || xx > pad.l+pw+1) return; g.fillText(fmt(v)+(x.unit||''), xx, pad.t+ph+15); });
  }
  if (x.label) g.fillText(x.label, pad.l+pw/2, H-4);
  if (y.label) { g.save(); g.translate(11, pad.t+ph/2); g.rotate(-Math.PI/2); g.fillText(y.label, 0, 0); g.restore(); }
  // series
  var bars = series.filter(function(se){ return se.type === 'bar'; }), nb = bars.length, bstep = s.cat ? 1 : this.barStep();
  g.save(); g.beginPath(); g.rect(pad.l, pad.t-1, pw, ph+2); g.clip();
  series.forEach(function(se, si){
    var col = color(se.color, si), data = se.data || [];
    if (!data.length) return;
    if (se.type === 'band') {
      g.beginPath();
      data.forEach(function(p,i){ var xx = X(p[0]), yy = Y(p[2]); i ? g.lineTo(xx,yy) : g.moveTo(xx,yy); });
      for (var i = data.length-1; i >= 0; i--) g.lineTo(X(data[i][0]), Y(data[i][1]));
      g.closePath(); g.fillStyle = alpha(col, se.opacity || .18); g.fill();
    } else if (se.type === 'bar') {
      var bi = bars.indexOf(se), full = Math.abs(X(d.xmin + bstep) - X(d.xmin)) * .82, bw = Math.max(1, full / nb);
      data.forEach(function(p, i){
        var x0 = X(p[0]) - full/2 + bi*bw, y0 = Y(Math.max(p[1], d.ymin)), y1 = Y(Math.max(d.ymin, 0));
        g.fillStyle = se.colors ? color(se.colors[i]) : alpha(col, se.opacity || .8);
        g.fillRect(x0, Math.min(y0,y1), Math.max(1, bw - (nb > 1 ? 1 : 0)), Math.abs(y1-y0));
      });
    } else if (se.type === 'scatter') {
      g.fillStyle = alpha(col, se.opacity || .45);
      data.forEach(function(p){ g.beginPath(); g.arc(X(p[0]), Y(p[1]), se.r || 2, 0, 6.283); g.fill(); });
    } else {
      if (se.fill) {
        g.beginPath(); data.forEach(function(p,i){ var xx = X(p[0]), yy = Y(p[1]); i ? g.lineTo(xx,yy) : g.moveTo(xx,yy); });
        g.lineTo(X(data[data.length-1][0]), Y(Math.max(d.ymin,0))); g.lineTo(X(data[0][0]), Y(Math.max(d.ymin,0))); g.closePath();
        g.fillStyle = alpha(col, .12); g.fill();
      }
      g.beginPath(); g.setLineDash(se.dash ? [5,4] : []);
      data.forEach(function(p,i){ var xx = X(p[0]), yy = Y(p[1]); i ? g.lineTo(xx,yy) : g.moveTo(xx,yy); });
      g.strokeStyle = col; g.lineWidth = se.width || 1.8; g.stroke(); g.setLineDash([]);
      if (data.length === 1) { g.fillStyle = col; g.beginPath(); g.arc(X(data[0][0]), Y(data[0][1]), 3, 0, 6.283); g.fill(); }
    }
  });
  g.restore();
  // axes
  g.strokeStyle = muted; g.beginPath(); g.moveTo(pad.l+.5, pad.t); g.lineTo(pad.l+.5, pad.t+ph+.5); g.lineTo(pad.l+pw, pad.t+ph+.5); g.stroke();
  // legend
  if (legend.length > 1) {
    var lx = pad.l; g.textAlign = 'left'; g.font = '11px -apple-system,Segoe UI,Arial,sans-serif';
    legend.forEach(function(se){
      var col = color(se.color, series.indexOf(se)), w = g.measureText(se.name).width;
      if (lx + w + 26 > W) return;
      g.fillStyle = se.type === 'band' ? alpha(col, .3) : col;
      if (se.dash) { g.fillRect(lx, 8, 5, 3); g.fillRect(lx+8, 8, 5, 3); } else g.fillRect(lx, 7, 13, se.type === 'line' || !se.type ? 3 : 8);
      g.fillStyle = text; g.fillText(se.name, lx+17, 12); lx += w + 30;
    });
  }
  // hover marker
  if (this.hx !== null && this.hx !== undefined && !s.cat) {
    var hx = X(this.hx); g.strokeStyle = alpha(muted, .6); g.setLineDash([2,3]); g.beginPath(); g.moveTo(hx, pad.t); g.lineTo(hx, pad.t+ph); g.stroke(); g.setLineDash([]);
  }
};
Chart.prototype.hover = function(e){
  var s = this.spec, geo = this.geo; if (!geo || s.kind) return this.hoverOther(e);
  var r = this.cv.getBoundingClientRect(), mx = e.clientX - r.left, my = e.clientY - r.top;
  if (mx < geo.pad.l || mx > geo.pad.l + geo.pw) { this.tip.style.display = 'none'; return; }
  var d = geo.d, xv = (s.x && s.x.log)
    ? Math.pow(10, Math.log10(d.xmin) + (mx-geo.pad.l)/geo.pw*(Math.log10(d.xmax)-Math.log10(d.xmin)))
    : d.xmin + (mx-geo.pad.l)/geo.pw*(d.xmax-d.xmin);
  var rows = [], best = null, self = this;
  this.series().forEach(function(se, si){
    var data = se.data || []; if (!data.length || se.notip) return;
    if (se.type === 'scatter') {
      var bd = Infinity, bp = null;
      data.forEach(function(p){ var dx = geo.X(p[0])-mx, dy = geo.Y(p[1])-my, dd = dx*dx+dy*dy; if (dd < bd) { bd = dd; bp = p; } });
      if (bp && bd < 100) { best = bp[0]; rows.push([color(se.color, si), (se.name||'') , fmt(bp[0])+', '+fmt(bp[1])]); }
      return;
    }
    var lo = 0, hi = data.length-1;
    while (hi - lo > 1) { var mid = (lo+hi)>>1; if (data[mid][0] < xv) lo = mid; else hi = mid; }
    var p = Math.abs(data[lo][0]-xv) <= Math.abs(data[hi][0]-xv) ? data[lo] : data[hi];
    if (s.cat) p = data.filter(function(q){ return q[0] === Math.round(xv); })[0];
    if (!p) return;
    if (best === null) best = p[0];
    var v = se.type === 'band' ? fmt(p[1], s.tipDigits)+' – '+fmt(p[2], s.tipDigits) : fmt(p[1], s.tipDigits);
    rows.push([color(se.color, si), se.name || '', v + (s.y && s.y.unit ? s.y.unit : '')]);
  });
  if (!rows.length) { this.tip.style.display = 'none'; return; }
  this.hx = s.cat ? null : best; this.draw();
  var xl = s.cat ? s.cat[Math.round(xv)] : ((s.x && s.x.tipLabel ? s.x.tipLabel + ' ' : '') + fmt(best) + (s.x && s.x.unit ? s.x.unit : ''));
  this.tip.innerHTML = '<b>' + esc(String(xl)) + '</b>' + rows.map(function(r){ return '<div><i style="background:'+r[0]+'"></i>' + esc(r[1]) + (r[1] ? ': ' : '') + r[2] + '</div>'; }).join('');
  this.place(mx, my);
};
Chart.prototype.place = function(mx, my){
  var t = this.tip; t.style.display = 'block';
  var w = t.offsetWidth, W = this.el.clientWidth;
  t.style.left = (mx + 14 + w > W ? mx - w - 14 : mx + 14) + 'px';
  t.style.top = Math.max(0, my - 10) + 'px';
};
Chart.prototype.drawHbar = function(g, W, H){
  var s = this.spec, rows = s.rows || [], muted = cv('--muted'), text = cv('--text');
  var rh = 22, h = Math.max(40, rows.length * rh + 10); if (H !== h) { this.spec.height = h; return this.draw(); }
  g.font = '11.5px ui-monospace,Menlo,Consolas,monospace';
  var lw = 0; rows.forEach(function(r){ lw = Math.max(lw, g.measureText(r[0]).width); });
  var vw = 0; rows.forEach(function(r){ vw = Math.max(vw, g.measureText(r[3] || fmt(r[1])).width); });
  var pad = {l: Math.min(lw + 14, W*0.45), r: Math.min(vw + 12, W*0.35)}, pw = W - pad.l - pad.r, max = 0;
  rows.forEach(function(r){ if (r[1] > max) max = r[1]; });
  this.rowsGeo = {rh: rh};
  rows.forEach(function(r, i){
    var y = 5 + i*rh, w = max ? r[1]/max*pw : 0;
    g.fillStyle = color(r[2] !== undefined ? r[2] : 0, 0); g.globalAlpha = .8; g.fillRect(pad.l, y+3, Math.max(1,w), rh-8); g.globalAlpha = 1;
    g.fillStyle = text; g.textAlign = 'right'; g.fillText(r[0], pad.l-6, y+rh/2+3);
    g.fillStyle = muted; g.textAlign = 'left'; g.fillText(r[3] || fmt(r[1]), pad.l+w+5, y+rh/2+3);
  });
};
Chart.prototype.drawGrid = function(g, W, H){
  var s = this.spec, cols = s.cols, rows = Math.ceil(s.values.length / cols), cw = (W-20)/cols, ch = Math.min(18, cw);
  var h = rows*ch + 24; if (H !== h) { this.spec.height = h; return this.draw(); }
  var max = Math.max.apply(null, s.values.concat([1])), c1 = color(s.color || 0);
  this.gridGeo = {cw:cw, ch:ch};
  s.values.forEach(function(v, i){
    var x = 10 + (i%cols)*cw, y = 4 + Math.floor(i/cols)*ch;
    g.fillStyle = v ? alpha(c1, .15 + .85*v/max) : cv('--card2'); g.fillRect(x+.5, y+.5, cw-1, ch-1);
  });
  g.fillStyle = cv('--muted'); g.font = '11px -apple-system,Segoe UI,Arial,sans-serif'; g.textAlign = 'left';
  g.fillText(s.legend || '', 10, h-6);
};
Chart.prototype.hoverOther = function(e){
  var s = this.spec, r = this.cv.getBoundingClientRect(), mx = e.clientX - r.left, my = e.clientY - r.top, html = null;
  if (s.kind === 'hbar' && this.rowsGeo) {
    var row = s.rows[Math.floor((my-5)/this.rowsGeo.rh)];
    if (row) html = '<b>' + esc(row[0]) + '</b>' + esc(row[4] || row[3] || fmt(row[1]));
  } else if (s.kind === 'grid' && this.gridGeo) {
    var cx = Math.floor((mx-10)/this.gridGeo.cw), cy = Math.floor((my-4)/this.gridGeo.ch), i = cy*s.cols + cx;
    if (cx >= 0 && cx < s.cols && i < s.values.length) html = '<b>' + esc((s.cellLabel||'#') + ' ' + (i+1)) + '</b>' + fmt(s.values[i]) + ' ' + esc(s.unit||'');
  }
  if (!html) { this.tip.style.display = 'none'; return; }
  this.tip.innerHTML = html; this.place(mx, my);
};
Chart.prototype.csv = function(){
  var s = this.spec, out = [];
  if (s.kind === 'hbar') { out.push('label,value'); s.rows.forEach(function(r){ out.push('"'+r[0]+'",'+r[1]); }); }
  else if (s.kind === 'grid') { out.push('cell,value'); s.values.forEach(function(v,i){ out.push((i+1)+','+v); }); }
  else this.series().forEach(function(se){
    out.push('# ' + (se.name || 'series'));
    (se.data||[]).forEach(function(p){ var row = p.slice(); if (s.cat) row[0] = s.cat[row[0]]; out.push(row.join(',')); });
  });
  return out.join('\n') + '\n';
};
function esc(t){ return String(t).replace(/[&<>"]/g, function(c){ return {'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]; }); }
function download(name, href){ var a = document.createElement('a'); a.download = name; a.href = href; document.body.appendChild(a); a.click(); a.remove(); }

var charts = {};
document.querySelectorAll('[data-chart]').forEach(function(el){
  var spec = RD.charts[el.getAttribute('data-chart')]; if (!spec) return;
  try { charts[el.getAttribute('data-chart')] = new Chart(el, spec); } catch (err) { el.textContent = 'chart error: ' + err; }
});
function redrawAll(){ Object.keys(charts).forEach(function(k){ charts[k].draw(); }); }
var rt; window.addEventListener('resize', function(){ clearTimeout(rt); rt = setTimeout(redrawAll, 120); });
document.addEventListener('click', function(e){
  var b = e.target.closest('[data-act]'); if (!b) return;
  var act = b.getAttribute('data-act'), id = b.getAttribute('data-id');
  if (act === 'png' && charts[id]) download(id + '.png', charts[id].cv.toDataURL('image/png'));
  if (act === 'csv' && charts[id]) download(id + '.csv', URL.createObjectURL(new Blob([charts[id].csv()], {type:'text/csv'})));
  if (act === 'print') window.print();
  if (act === 'json') download((RD.stem || 'report') + '.json', URL.createObjectURL(new Blob([JSON.stringify(RD.summary, null, 2)], {type:'application/json'})));
  if (act === 'theme') {
    var dark = root.getAttribute('data-theme') !== 'dark';
    root.setAttribute('data-theme', dark ? 'dark' : 'light');
    try { localStorage.setItem('bfq-theme', dark ? 'dark' : 'light'); } catch (_) {}
    redrawAll();
  }
});
// sortable tables
document.querySelectorAll('table.t.sortable th').forEach(function(th){
  th.addEventListener('click', function(){
    var tb = th.closest('table').tBodies[0], idx = Array.prototype.indexOf.call(th.parentNode.children, th), asc = th.dataset.asc !== '1';
    th.dataset.asc = asc ? '1' : '0';
    Array.prototype.slice.call(tb.rows).sort(function(a, b){
      var x = a.cells[idx].getAttribute('data-v') || a.cells[idx].textContent, y = b.cells[idx].getAttribute('data-v') || b.cells[idx].textContent;
      var nx = parseFloat(x), ny = parseFloat(y), c = (!isNaN(nx) && !isNaN(ny)) ? nx - ny : x.localeCompare(y);
      return asc ? c : -c;
    }).forEach(function(r){ tb.appendChild(r); });
  });
});
})();
"#;

/// Applies the saved / preferred theme before first paint (avoids a flash).
pub const THEME_BOOT: &str = r#"(function(){try{var t=localStorage.getItem('bfq-theme');if(!t&&window.matchMedia&&matchMedia('(prefers-color-scheme: dark)').matches)t='dark';if(t)document.documentElement.setAttribute('data-theme',t);}catch(e){}})();"#;
