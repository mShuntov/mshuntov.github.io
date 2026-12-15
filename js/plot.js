// plot.js — minimal log/linear plotting on a 2D canvas, styled for dark panels.

const SUP = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };
export const pow10 = (e) => '10' + String(e).split('').map((c) => SUP[c] || c).join('');

export class Plot {
  constructor(canvas, o) {
    this.cv = canvas;
    this.ctx = canvas.getContext('2d');
    this.o = Object.assign({
      x: [0, 1], y: [0, 1], logx: false, logy: false, xlabel: '', ylabel: '',
      m: { l: 48, r: 12, t: 10, b: 36 }, ink: '#c9c3b4', grid: 'rgba(255,255,255,0.07)', axis: 'rgba(255,255,255,0.28)',
      font: '"JetBrains Mono", ui-monospace, monospace', xticks: null, yticks: null,
    }, o);
    this.resize();
    if (window.ResizeObserver) new ResizeObserver(() => { this.resize(); if (this.ondraw) this.ondraw(); }).observe(canvas);
  }
  resize() {
    const dpr = Math.min(window.devicePixelRatio || 1, 2), r = this.cv.getBoundingClientRect();
    this.W = Math.max(10, r.width); this.H = Math.max(10, r.height);
    this.cv.width = Math.round(this.W * dpr); this.cv.height = Math.round(this.H * dpr);
    this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  }
  tx(x) {
    const { x: [a, b], logx, m } = this.o;
    const f = logx ? (Math.log10(x) - Math.log10(a)) / (Math.log10(b) - Math.log10(a)) : (x - a) / (b - a);
    return m.l + f * (this.W - m.l - m.r);
  }
  ty(y) {
    const { y: [a, b], logy, m } = this.o;
    const f = logy ? (Math.log10(y) - Math.log10(a)) / (Math.log10(b) - Math.log10(a)) : (y - a) / (b - a);
    return this.H - m.b - f * (this.H - m.t - m.b);
  }
  clear() { this.ctx.clearRect(0, 0, this.W, this.H); }
  clip(fn) {
    const c = this.ctx, m = this.o.m;
    c.save(); c.beginPath(); c.rect(m.l, m.t, this.W - m.l - m.r, this.H - m.t - m.b); c.clip();
    fn(); c.restore();
  }
  ticks(axis) {
    const o = this.o, [a, b] = axis === 'x' ? o.x : o.y, log = axis === 'x' ? o.logx : o.logy;
    const given = axis === 'x' ? o.xticks : o.yticks;
    if (given) return given;
    if (log) {
      const out = [];
      for (let e = Math.ceil(Math.log10(a) - 1e-9); e <= Math.floor(Math.log10(b) + 1e-9); e++) out.push([Math.pow(10, e), pow10(e)]);
      return out;
    }
    const span = b - a, raw = span / 5, mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const st = [1, 2, 2.5, 5, 10].map((s) => s * mag).find((s) => span / s <= 6);
    const out = [];
    for (let v = Math.ceil(a / st) * st; v <= b + 1e-9; v += st) out.push([v, +v.toFixed(6) + '']);
    return out;
  }
  axes() {
    const c = this.ctx, o = this.o, m = o.m, W = this.W, H = this.H;
    c.save();
    c.font = `10px ${o.font}`;
    c.strokeStyle = o.grid; c.lineWidth = 1;
    const xt = this.ticks('x'), yt = this.ticks('y');
    for (const [v] of xt) { const x = Math.round(this.tx(v)) + 0.5; c.beginPath(); c.moveTo(x, m.t); c.lineTo(x, H - m.b); c.stroke(); }
    for (const [v] of yt) { const y = Math.round(this.ty(v)) + 0.5; c.beginPath(); c.moveTo(m.l, y); c.lineTo(W - m.r, y); c.stroke(); }
    // minor log ticks
    c.strokeStyle = o.axis;
    if (o.logx) for (let e = Math.floor(Math.log10(o.x[0])); e < Math.log10(o.x[1]); e++) for (let k = 2; k < 10; k++) {
      const v = k * Math.pow(10, e); if (v < o.x[0] || v > o.x[1]) continue;
      const x = Math.round(this.tx(v)) + 0.5; c.beginPath(); c.moveTo(x, H - m.b); c.lineTo(x, H - m.b - 3); c.stroke();
    }
    if (o.logy) for (let e = Math.floor(Math.log10(o.y[0])); e < Math.log10(o.y[1]); e++) for (let k = 2; k < 10; k++) {
      const v = k * Math.pow(10, e); if (v < o.y[0] || v > o.y[1]) continue;
      const y = Math.round(this.ty(v)) + 0.5; c.beginPath(); c.moveTo(m.l, y); c.lineTo(m.l + 3, y); c.stroke();
    }
    c.strokeRect(m.l + 0.5, m.t + 0.5, W - m.l - m.r - 1, H - m.t - m.b - 1);
    c.fillStyle = o.ink;
    c.textAlign = 'center'; c.textBaseline = 'top';
    for (const [v, s] of xt) c.fillText(s, this.tx(v), H - m.b + 5);
    c.textAlign = 'right'; c.textBaseline = 'middle';
    for (const [v, s] of yt) c.fillText(s, m.l - 5, this.ty(v));
    c.font = `11px ${o.font}`;
    c.textAlign = 'center'; c.textBaseline = 'bottom';
    c.fillText(o.xlabel, m.l + (W - m.l - m.r) / 2, H - 2);
    c.save(); c.translate(12, m.t + (H - m.t - m.b) / 2); c.rotate(-Math.PI / 2);
    c.textBaseline = 'middle'; c.fillText(o.ylabel, 0, 0); c.restore();
    c.restore();
  }
  line(xs, ys, s = {}) {
    const c = this.ctx;
    this.clip(() => {
      c.strokeStyle = s.color || '#fff'; c.lineWidth = s.width || 1.5; c.globalAlpha = s.alpha ?? 1;
      c.setLineDash(s.dash || []);
      c.beginPath(); let pen = false;
      for (let i = 0; i < xs.length; i++) {
        const ok = ys[i] != null && isFinite(ys[i]) && (!this.o.logy || ys[i] > 0);
        if (!ok) { pen = false; continue; }
        const X = this.tx(xs[i]), Y = this.ty(ys[i]);
        if (pen) c.lineTo(X, Y); else { c.moveTo(X, Y); pen = true; }
      }
      c.stroke();
    });
  }
  band(xs, lo, hi, s = {}) {
    const c = this.ctx;
    this.clip(() => {
      c.fillStyle = s.color || '#fff'; c.globalAlpha = s.alpha ?? 0.25;
      c.beginPath();
      xs.forEach((x, i) => (i ? c.lineTo(this.tx(x), this.ty(hi[i])) : c.moveTo(this.tx(x), this.ty(hi[i]))));
      for (let i = xs.length - 1; i >= 0; i--) c.lineTo(this.tx(xs[i]), this.ty(lo[i]));
      c.closePath(); c.fill();
    });
  }
  points(xs, ys, s = {}) {
    const c = this.ctx, r = s.r || 3;
    this.clip(() => {
      c.globalAlpha = s.alpha ?? 1;
      for (let i = 0; i < xs.length; i++) {
        if (ys[i] == null || !isFinite(ys[i]) || (this.o.logy && ys[i] <= 0)) continue;
        const X = this.tx(xs[i]), Y = this.ty(ys[i]);
        if (s.err) {
          const [lo, hi] = s.err[i];
          c.strokeStyle = s.color; c.lineWidth = 1;
          c.beginPath(); c.moveTo(X, this.ty(Math.max(lo, this.o.logy ? this.o.y[0] : lo))); c.lineTo(X, this.ty(hi)); c.stroke();
        }
        c.beginPath(); c.arc(X, Y, r, 0, 2 * Math.PI);
        if (s.open) { c.strokeStyle = s.color; c.lineWidth = 1.3; c.fillStyle = s.bg || '#0b0d14'; c.fill(); c.stroke(); }
        else { c.fillStyle = s.color; c.fill(); }
      }
    });
  }
  label(x, y, text, s = {}) {
    const c = this.ctx;
    c.save();
    c.font = `${s.size || 10}px ${this.o.font}`; c.fillStyle = s.color || this.o.ink;
    c.textAlign = s.align || 'left'; c.textBaseline = s.base || 'middle'; c.globalAlpha = s.alpha ?? 1;
    c.fillText(text, s.px ? x : this.tx(x), s.px ? y : this.ty(y));
    c.restore();
  }
}

// redshift colour ramp (low z warm -> high z cool)
const RAMP = ['#F8CB66', '#F18E4C', '#DC5872', '#A84FBE', '#6C62EE', '#4FA6F2'];
export function zColor(z, zmax = 11) {
  const t = Math.max(0, Math.min(1, Math.log1p(z) / Math.log1p(zmax))) * (RAMP.length - 1);
  const i = Math.min(RAMP.length - 2, Math.floor(t)), f = t - i;
  const a = RAMP[i].match(/\w\w/g).map((h) => parseInt(h, 16)), b = RAMP[i + 1].match(/\w\w/g).map((h) => parseInt(h, 16));
  return `rgb(${a.map((v, k) => Math.round(v + (b[k] - v) * f)).join(',')})`;
}
