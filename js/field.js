// field.js — WebGL2 renderer for a projected N-body slab plus galaxy sprites.
//
// Dark-matter particles are splatted additively into an offscreen (float when
// available) buffer, then tone-mapped with an asinh stretch and a colour ramp,
// which gives the familiar look of a simulation density projection. Galaxies are
// drawn on top as additive glowing sprites. Positions are in h^-1 Mpc.
// Particle positions for two snapshots are bound at once and blended in the
// vertex shader, so scrubbing through cosmic time costs nothing on the CPU.

const VS_PART = `#version 300 es
in vec2 a_pa; in vec2 a_pb;
uniform float u_t; uniform vec3 u_view; uniform vec2 u_res; uniform float u_size;
void main(){
  vec2 p = mix(a_pa, a_pb, u_t);
  vec2 s = (p - u_view.xy) / u_view.z;              // view.z = half-width in Mpc
  gl_Position = vec4(s.x, s.y * u_res.x / u_res.y, 0.0, 1.0);
  gl_PointSize = u_size;
}`;
const FS_PART = `#version 300 es
precision mediump float;
uniform float u_w; out vec4 o;
void main(){
  vec2 d = gl_PointCoord - 0.5; float r2 = dot(d,d) * 4.0;
  if (r2 > 1.0) discard;
  o = vec4(u_w * exp(-3.0 * r2));
}`;
const VS_QUAD = `#version 300 es
in vec2 a_p; out vec2 v_uv;
void main(){ v_uv = a_p * 0.5 + 0.5; gl_Position = vec4(a_p, 0.0, 1.0); }`;
const FS_TONE = `#version 300 es
precision highp float;
in vec2 v_uv; uniform sampler2D u_tex; uniform float u_gain; uniform float u_bright;
uniform vec3 u_c0; uniform vec3 u_c1; uniform vec3 u_c2; uniform vec3 u_c3;
out vec4 o;
void main(){
  float d = texture(u_tex, v_uv).r;
  float x = clamp(asinh(d * u_gain) / asinh(u_gain * 40.0), 0.0, 1.0);
  vec3 c = x < 0.33 ? mix(u_c0, u_c1, x / 0.33)
         : x < 0.7 ? mix(u_c1, u_c2, (x - 0.33) / 0.37)
                   : mix(u_c2, u_c3, (x - 0.7) / 0.3);
  o = vec4(c * u_bright, 1.0);
}`;
const VS_GAL = `#version 300 es
in vec2 a_p; in float a_s; in vec4 a_c;
uniform vec3 u_view; uniform vec2 u_res; uniform float u_scale; uniform float u_dpr;
out vec4 v_c;
void main(){
  vec2 s = (a_p - u_view.xy) / u_view.z;
  gl_Position = vec4(s.x, s.y * u_res.x / u_res.y, 0.0, 1.0);
  gl_PointSize = max(2.0 * u_dpr, a_s * u_scale);
  v_c = a_c;
}`;
const FS_GAL = `#version 300 es
precision mediump float;
in vec4 v_c; uniform float u_alpha; out vec4 o;
void main(){
  vec2 d = gl_PointCoord - 0.5; float r2 = dot(d,d) * 4.0;
  if (r2 > 1.0) discard;
  float core = exp(-18.0 * r2);
  float halo = exp(-4.0 * r2) * 0.55;
  vec3 c = mix(v_c.rgb, vec3(1.0, 0.97, 0.9), core * 0.65);
  o = vec4(c * (core + halo) * v_c.a * u_alpha, 1.0);
}`;

function compile(gl, type, src) {
  const s = gl.createShader(type);
  gl.shaderSource(s, src);
  gl.compileShader(s);
  if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
  return s;
}
function program(gl, vs, fs) {
  const p = gl.createProgram();
  gl.attachShader(p, compile(gl, gl.VERTEX_SHADER, vs));
  gl.attachShader(p, compile(gl, gl.FRAGMENT_SHADER, fs));
  gl.linkProgram(p);
  if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
  const u = {}, a = {};
  const nu = gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS);
  for (let i = 0; i < nu; i++) { const n = gl.getActiveUniform(p, i).name; u[n] = gl.getUniformLocation(p, n); }
  const na = gl.getProgramParameter(p, gl.ACTIVE_ATTRIBUTES);
  for (let i = 0; i < na; i++) { const n = gl.getActiveAttrib(p, i).name; a[n] = gl.getAttribLocation(p, n); }
  return { p, u, a };
}
const hex = (h) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16) / 255);

export const RAMPS = {
  ice: ['#03050b', '#16305e', '#5f9fd6', '#f2f6ff'],
  ember: ['#05040a', '#3a1d4a', '#c9603a', '#ffe9b8'],
  dim: ['#04060c', '#0e1a33', '#2b4a74', '#8fb0d8'],
};

export class Field {
  constructor(canvas, opts = {}) {
    this.canvas = canvas;
    const gl = canvas.getContext('webgl2', { antialias: false, premultipliedAlpha: false, alpha: false });
    if (!gl) throw new Error('WebGL2 is not available');
    this.gl = gl;
    this.floatOK = !!gl.getExtension('EXT_color_buffer_float');
    gl.getExtension('EXT_float_blend');
    this.pPart = program(gl, VS_PART, FS_PART);
    this.pTone = program(gl, VS_QUAD, FS_TONE);
    this.pGal = program(gl, VS_GAL, FS_GAL);
    this.quad = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, this.quad);
    gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 1, -1, -1, 1, 1, 1]), gl.STATIC_DRAW);
    this.snapBufs = [];
    this.nPart = 0;
    this.snapA = 0; this.snapB = 0; this.mix = 0;
    this.galBuf = gl.createBuffer(); this.nGal = 0;
    this.view = { cx: 80, cy: 80, w: 160 };        // centre and full width in Mpc
    this.offset = { x: 0, y: 0 };                  // screen-fraction shift of the centre
    this.dmAlpha = 1; this.galAlpha = 1; this.galScale = 1;
    this.ramp = opts.ramp || RAMPS.ice;
    this.gain = opts.gain || 1.0;
    this.onresize = null;
    this.dirty = true;
    this._fbo = null;
    this.resize();
    new ResizeObserver(() => { this.resize(); this.dirty = true; }).observe(canvas);
    const loop = () => { if (this.dirty) { this.dirty = false; this.draw(); } requestAnimationFrame(loop); };
    requestAnimationFrame(loop);
  }

  resize() {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const r = this.canvas.getBoundingClientRect();
    const w = Math.max(1, Math.round(r.width * dpr)), h = Math.max(1, Math.round(r.height * dpr));
    if (w === this.canvas.width && h === this.canvas.height && this._fbo) return;
    this.canvas.width = w; this.canvas.height = h;
    this.dpr = dpr; this.cssW = r.width; this.cssH = r.height;
    const gl = this.gl;
    if (this._fbo) { gl.deleteFramebuffer(this._fbo); gl.deleteTexture(this._tex); }
    this._tex = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, this._tex);
    if (this.floatOK) gl.texImage2D(gl.TEXTURE_2D, 0, gl.R16F, w, h, 0, gl.RED, gl.HALF_FLOAT, null);
    else gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, w, h, 0, gl.RGBA, gl.UNSIGNED_BYTE, null);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
    this._fbo = gl.createFramebuffer();
    gl.bindFramebuffer(gl.FRAMEBUFFER, this._fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, this._tex, 0);
    if (gl.checkFramebufferStatus(gl.FRAMEBUFFER) !== gl.FRAMEBUFFER_COMPLETE && this.floatOK) {
      this.floatOK = false; this._fbo = null; return this.resize();
    }
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    if (this.onresize) this.onresize();
  }

  setSnapshots(list) {           // list of Float32Array [x0,y0,x1,y1,...]
    const gl = this.gl;
    this.snapBufs.forEach((b) => gl.deleteBuffer(b));
    this.snapBufs = list.map((arr) => {
      const b = gl.createBuffer();
      gl.bindBuffer(gl.ARRAY_BUFFER, b);
      gl.bufferData(gl.ARRAY_BUFFER, arr, gl.STATIC_DRAW);
      return b;
    });
    this.nPart = list.length ? list[0].length / 2 : 0;
    this.dirty = true;
  }
  setTime(a, b, t) { this.snapA = a; this.snapB = b; this.mix = t; this.dirty = true; }

  // galaxies: Float32Array with 7 floats each: x, y, size(px at scale 1), r, g, b, a
  setGalaxies(arr) {
    const gl = this.gl;
    gl.bindBuffer(gl.ARRAY_BUFFER, this.galBuf);
    gl.bufferData(gl.ARRAY_BUFFER, arr, gl.DYNAMIC_DRAW);
    this.nGal = arr.length / 7;
    this.dirty = true;
  }

  // world <-> screen (CSS px)
  halfW() { return this.view.w / 2; }
  toScreen(x, y) {
    const hw = this.halfW(), cx = this.view.cx, cy = this.view.cy;
    const sx = ((x - cx) / hw) * 0.5 * this.cssW + this.cssW / 2;
    const sy = this.cssH / 2 - ((y - cy) / hw) * 0.5 * this.cssW;
    return [sx, sy];
  }
  toWorld(sx, sy) {
    const hw = this.halfW();
    return [this.view.cx + ((sx - this.cssW / 2) / (0.5 * this.cssW)) * hw,
            this.view.cy - ((sy - this.cssH / 2) / (0.5 * this.cssW)) * hw];
  }
  pxPerMpc() { return this.cssW / this.view.w; }

  draw() {
    const gl = this.gl, W = this.canvas.width, H = this.canvas.height;
    const view = [this.view.cx, this.view.cy, this.halfW()];
    // ---- pass 1: particle density
    gl.bindFramebuffer(gl.FRAMEBUFFER, this._fbo);
    gl.viewport(0, 0, W, H);
    gl.clearColor(0, 0, 0, 0);
    gl.clear(gl.COLOR_BUFFER_BIT);
    const ppm = this.pxPerMpc() * this.dpr;
    if (this.nPart && this.dmAlpha > 0.001) {
      const P = this.pPart;
      gl.useProgram(P.p);
      gl.enable(gl.BLEND);
      gl.blendFunc(gl.ONE, gl.ONE);
      const bind = (loc, buf) => {
        gl.bindBuffer(gl.ARRAY_BUFFER, buf);
        gl.enableVertexAttribArray(loc);
        gl.vertexAttribPointer(loc, 2, gl.FLOAT, false, 0, 0);
      };
      bind(P.a.a_pa, this.snapBufs[this.snapA]);
      bind(P.a.a_pb, this.snapBufs[this.snapB]);
      // splat size grows gently with zoom; weight keeps surface brightness stable
      const size = Math.max(1.5 * this.dpr, Math.min(7 * this.dpr, 0.12 * ppm));
      const wgt = (this.floatOK ? 1.0 : 0.02) * Math.min(1, 4 / (size * size)) * 2.2;
      gl.uniform1f(P.u.u_t, this.mix);
      gl.uniform3fv(P.u.u_view, view);
      gl.uniform2f(P.u.u_res, W, H);
      gl.uniform1f(P.u.u_size, size);
      gl.uniform1f(P.u.u_w, wgt);
      gl.drawArrays(gl.POINTS, 0, this.nPart);
      gl.disableVertexAttribArray(P.a.a_pa);
      gl.disableVertexAttribArray(P.a.a_pb);
      this._wgt = wgt; this._size = size;
    }
    // ---- pass 2: tone map to screen
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    gl.viewport(0, 0, W, H);
    gl.disable(gl.BLEND);
    const T = this.pTone;
    gl.useProgram(T.p);
    gl.activeTexture(gl.TEXTURE0);
    gl.bindTexture(gl.TEXTURE_2D, this._tex);
    gl.uniform1i(T.u.u_tex, 0);
    // normalise so the mean density maps to a fixed level whatever the zoom
    const meanPerPix = (this.nPart / (160 * 160)) / (ppm * ppm) * (this._wgt || 1) * (this._size || 1) ** 2 * 0.35;
    gl.uniform1f(T.u.u_gain, this.gain / Math.max(1e-6, meanPerPix) * (this.floatOK ? 1 : 1));
    gl.uniform1f(T.u.u_bright, this.dmAlpha);
    const r = this.ramp.map(hex);
    gl.uniform3fv(T.u.u_c0, r[0]); gl.uniform3fv(T.u.u_c1, r[1]);
    gl.uniform3fv(T.u.u_c2, r[2]); gl.uniform3fv(T.u.u_c3, r[3]);
    gl.bindBuffer(gl.ARRAY_BUFFER, this.quad);
    gl.enableVertexAttribArray(T.a.a_p);
    gl.vertexAttribPointer(T.a.a_p, 2, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4);
    gl.disableVertexAttribArray(T.a.a_p);
    // ---- pass 3: galaxies
    if (this.nGal && this.galAlpha > 0.001) {
      const G = this.pGal;
      gl.useProgram(G.p);
      gl.enable(gl.BLEND);
      gl.blendFunc(gl.ONE, gl.ONE);
      gl.bindBuffer(gl.ARRAY_BUFFER, this.galBuf);
      const st = 7 * 4;
      gl.enableVertexAttribArray(G.a.a_p); gl.vertexAttribPointer(G.a.a_p, 2, gl.FLOAT, false, st, 0);
      gl.enableVertexAttribArray(G.a.a_s); gl.vertexAttribPointer(G.a.a_s, 1, gl.FLOAT, false, st, 8);
      gl.enableVertexAttribArray(G.a.a_c); gl.vertexAttribPointer(G.a.a_c, 4, gl.FLOAT, false, st, 12);
      gl.uniform3fv(G.u.u_view, view);
      gl.uniform2f(G.u.u_res, W, H);
      gl.uniform1f(G.u.u_scale, this.dpr * this.galScale * Math.pow(this.pxPerMpc() / 6, 0.5));
      gl.uniform1f(G.u.u_dpr, this.dpr);
      gl.uniform1f(G.u.u_alpha, this.galAlpha);
      gl.drawArrays(gl.POINTS, 0, this.nGal);
      gl.disableVertexAttribArray(G.a.a_p); gl.disableVertexAttribArray(G.a.a_s); gl.disableVertexAttribArray(G.a.a_c);
      gl.disable(gl.BLEND);
    }
    if (this.afterDraw) this.afterDraw();
  }

  // Mouse/touch pan and zoom (used by the sandbox)
  enableInteraction(bounds = { x0: -20, x1: 180, wmin: 4, wmax: 200 }) {
    const c = this.canvas;
    const clamp = () => {
      this.view.w = Math.max(bounds.wmin, Math.min(bounds.wmax, this.view.w));
      this.view.cx = Math.max(bounds.x0, Math.min(bounds.x1, this.view.cx));
      this.view.cy = Math.max(bounds.x0, Math.min(bounds.x1, this.view.cy));
      this.dirty = true;
      if (this.onview) this.onview();
    };
    const zoomAt = (sx, sy, f) => {
      const [wx, wy] = this.toWorld(sx, sy);
      this.view.w /= f;
      clamp();
      const [nx, ny] = this.toWorld(sx, sy);
      this.view.cx += wx - nx; this.view.cy += wy - ny;
      clamp();
    };
    this.zoomBy = (f) => zoomAt(this.cssW / 2, this.cssH / 2, f);
    c.addEventListener('wheel', (e) => {
      e.preventDefault();
      const r = c.getBoundingClientRect();
      zoomAt(e.clientX - r.left, e.clientY - r.top, Math.exp(-e.deltaY * 0.0015));
    }, { passive: false });
    const pts = new Map();
    let last = null;
    c.addEventListener('pointerdown', (e) => { c.setPointerCapture(e.pointerId); pts.set(e.pointerId, [e.clientX, e.clientY]); last = null; });
    c.addEventListener('pointermove', (e) => {
      if (!pts.has(e.pointerId)) return;
      const prev = pts.get(e.pointerId);
      pts.set(e.pointerId, [e.clientX, e.clientY]);
      if (pts.size === 1) {
        const s = this.view.w / this.cssW;
        this.view.cx -= (e.clientX - prev[0]) * s;
        this.view.cy += (e.clientY - prev[1]) * s;
        clamp();
      } else if (pts.size === 2) {
        const [a, b] = [...pts.values()];
        const d = Math.hypot(a[0] - b[0], a[1] - b[1]);
        const r = c.getBoundingClientRect();
        if (last) zoomAt((a[0] + b[0]) / 2 - r.left, (a[1] + b[1]) / 2 - r.top, d / last);
        last = d;
      }
    });
    const up = (e) => { pts.delete(e.pointerId); last = null; };
    c.addEventListener('pointerup', up);
    c.addEventListener('pointercancel', up);
  }
}

// ---------------------------------------------------------------- data loading
export async function fetchBin(url, onprogress) {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`${url}: ${res.status}`);
  const total = +res.headers.get('content-length') || 0;
  if (!res.body || !total || !onprogress) return res.arrayBuffer();
  const reader = res.body.getReader();
  const chunks = []; let got = 0;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    chunks.push(value); got += value.length;
    onprogress(Math.min(1, got / total));
  }
  const out = new Uint8Array(got); let o = 0;
  for (const c of chunks) { out.set(c, o); o += c.length; }
  return out.buffer;
}

// Decode slab.bin -> array of Float32Array per snapshot, ordered like meta.snaps
// (high z first). Trajectories are unwrapped (no periodic jumps between snapshots).
export function decodeSlab(buf, meta) {
  const n = meta.nsub, L = meta.L;
  const order = meta.slab_encoding.order;      // z=0 first, then increasing z
  const base = new Uint16Array(buf, 0, 2 * n);
  const step = 0.08;
  const out = {};
  let cur = new Float32Array(2 * n);
  for (let i = 0; i < 2 * n; i++) cur[i] = (base[i] / 65535) * L;
  out[order[0]] = cur;
  let off = 4 * n;
  for (let k = 1; k < order.length; k++) {
    const d = new Int8Array(buf, off, 2 * n);
    const nxt = new Float32Array(2 * n);
    for (let i = 0; i < 2 * n; i++) nxt[i] = cur[i] + d[i] * step;
    out[order[k]] = nxt; cur = nxt; off += 2 * n;
  }
  return meta.snaps.map((z) => out[z]);
}

export function decodeSlabHalos(buf, meta) {
  const L = meta.L, res = {};
  let off = 0;
  meta.halos_slab.z.forEach((z, k) => {
    const n = meta.halos_slab.n[k];
    const a = new Uint16Array(buf, off, 3 * n);
    const x = new Float32Array(n), y = new Float32Array(n), m = new Float32Array(n);
    for (let i = 0; i < n; i++) {
      x[i] = (a[3 * i] / 65535) * L; y[i] = (a[3 * i + 1] / 65535) * L; m[i] = (a[3 * i + 2] / 65535) * 6 + 10;
    }
    res[z] = { x, y, lgM: m, n };
    off += 6 * n;
  });
  return res;
}
