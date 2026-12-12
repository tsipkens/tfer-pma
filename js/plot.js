/* Minimal SVG line plot for the transfer functions: animated updates, hover read-out and charge-state tags.
   Usage:
     const plot = new PMAPlot(el);
     plot.set({ x, series: { '1C': Float64Array, ... }, visible: { '1C': true, ... }, zs: [1, 2, 3] });
*/
class PMAPlot {
  static NS = 'http://www.w3.org/2000/svg';

  static SERIES = [   // drawing order; the CSS custom property gives the colour in either theme
    { id: '1S',      label: 'Case 1S',            v: '--s-1s',      cls: '' },
    { id: '1C',      label: 'Case 1C',            v: '--s-1c',      cls: '' },
    { id: 'W1',      label: 'Case W1',            v: '--s-W1',      cls: 'thin' },
    { id: 'W1_diff', label: 'Case W1 + diff.',    v: '--s-W1_diff', cls: 'thin dash' },
    { id: '1C_diff', label: 'Case 1C + diff.',    v: '--s-1c_diff', cls: 'dash' },
  ];

  constructor(host) {
    this.host = host;
    this.m = { l: 8, r: 8, t: 24, b: 38 };
    this.data = null;          // { x, series, visible, zs }
    this.shown = {};           // currently drawn y arrays (tweened)
    this.shownMax = 1;
    this.raf = 0;
    this.build();
    new ResizeObserver(() => this.layout()).observe(host);
    this.layout();
  }

  el(tag, attrs = {}, parent = this.svg) {
    const n = document.createElementNS(PMAPlot.NS, tag);
    for (const k in attrs) n.setAttribute(k, attrs[k]);
    parent?.appendChild(n);
    return n;
  }

  build() {
    this.svg = this.el('svg', { class: 'plot-svg', role: 'img', 'aria-label': 'Transfer function against the mass ratio m over m star' }, null);
    this.host.appendChild(this.svg);
    this.gGrid = this.el('g', { class: 'grid' });
    this.gAxes = this.el('g');
    this.area = this.el('path', { class: 'area' });
    this.lines = {};
    for (const s of PMAPlot.SERIES) {
      this.lines[s.id] = this.el('path', { class: 'line ' + s.cls, stroke: `var(${s.v})` });
    }
    this.gTags = this.el('g');
    this.cross = this.el('line', { class: 'cross' });
    this.dots = {};
    for (const s of PMAPlot.SERIES) this.dots[s.id] = this.el('circle', { class: 'dot', r: 4.5, fill: `var(${s.v})` });
    this.hit = this.el('rect', { class: 'hit' });

    this.tip = document.createElement('div');
    this.tip.className = 'tip';
    this.tip.setAttribute('aria-hidden', 'true');
    this.host.appendChild(this.tip);

    this.hit.addEventListener('pointermove', e => this.hover(e));
    this.hit.addEventListener('pointerdown', e => this.hover(e));
    this.hit.addEventListener('pointerleave', () => this.host.classList.remove('hover'));
  }

  layout() {
    const w = Math.max(260, this.host.clientWidth);
    // taller on narrow screens, but never more than ~60% of the viewport height
    const narrow = w < 520;
    const cap = Math.max(260, Math.min(narrow ? 480 : 500, window.innerHeight * 0.62));
    const h = Math.round(Math.min(cap, Math.max(260, w * (narrow ? 0.95 : 0.56))));
    this.w = w; this.h = h;
    this.svg.setAttribute('viewBox', `0 0 ${w} ${h}`);
    this.svg.setAttribute('height', h);
    this.hit.setAttribute('x', this.m.l); this.hit.setAttribute('y', this.m.t);
    this.hit.setAttribute('width', w - this.m.l - this.m.r);
    this.hit.setAttribute('height', h - this.m.t - this.m.b);
    this.draw();
  }

  /* ---------- scales ---------- */

  sx(v) { return this.m.l + v / this.xMax * (this.w - this.m.l - this.m.r); }
  sy(v) { return this.h - this.m.b - v / this.shownMax * (this.h - this.m.t - this.m.b); }

  static fmt(v) {
    if (v === 0) return '0';
    return Math.abs(v) < 0.01 ? v.toExponential(1) : +v.toPrecision(3) + '';
  }

  /* Largest value over the visible series (or over all series if none are visible). */
  static peak(series, visible, any = true) {
    let mx = 0;
    for (const id in series) if (visible[id]) for (const v of series[id]) if (v > mx) mx = v;
    if (!mx && any) for (const id in series) for (const v of series[id]) if (v > mx) mx = v;
    return mx;
  }

  // no y-axis: scale so the peak sits just below the charge-state tags
  targetMax() {
    const mx = PMAPlot.peak(this.data.series, this.data.visible);
    return mx > 0 ? mx * 1.12 : 1;
  }

  /* ---------- updates ---------- */

  set(data, animate = true) {
    const first = !this.data;
    this.data = data;
    this.xMax = data.x[data.x.length - 1];
    const to = {}, target = this.targetMax();
    for (const id in data.series) to[id] = data.series[id];

    const from = {};
    for (const id in to) {
      const prev = this.shown[id];
      from[id] = prev && prev.length === to[id].length ? Float64Array.from(prev) : to[id];
    }
    const fromMax = first ? target : this.shownMax;
    cancelAnimationFrame(this.raf);

    const reduce = matchMedia('(prefers-reduced-motion: reduce)').matches;
    if (!animate || reduce || first) {
      this.shown = to; this.shownMax = target; this.draw(); return;
    }
    const t0 = performance.now(), dur = 320;
    const step = now => {
      const u = Math.min(1, (now - t0) / dur), k = 1 - (1 - u) ** 3;   // ease-out cubic
      const cur = {};
      for (const id in to) {
        const a = from[id], b = to[id], o = new Float64Array(b.length);
        for (let i = 0; i < b.length; i++) o[i] = a[i] + (b[i] - a[i]) * k;
        cur[id] = o;
      }
      this.shown = cur;
      this.shownMax = fromMax + (target - fromMax) * k;
      this.draw();
      if (u < 1) this.raf = requestAnimationFrame(step);
      else { this.shown = to; this.shownMax = target; }
    };
    this.raf = requestAnimationFrame(step);
  }

  /* Show or hide a series (and rescale) without recomputing. */
  setVisible(visible) {
    if (!this.data) return;
    this.data.visible = visible;
    this.set(this.data, true);
  }

  setZs(zs) {
    if (!this.data) return;
    this.data.zs = zs;
    this.drawTags();
  }

  /* ---------- drawing ---------- */

  draw() {
    if (!this.data) return;
    const { x, visible } = this.data, { l, r, t, b } = this.m, w = this.w, h = this.h;

    // x-axis only; the y-scale is conveyed by a labelled line at the peak value
    let g = '', a = '';
    const xt = Math.floor(this.xMax);
    for (let v = 0; v <= xt; v++) a += `<text class="tick-x" x="${this.sx(v)}" y="${h - b + 18}">${v}</text>`;
    a += `<line class="axis" x1="${l}" x2="${w - r}" y1="${h - b}" y2="${h - b}"/>`;
    a += `<text class="tick-x" x="${(l + w - r) / 2}" y="${h - 6}">m / m*</text>`;
    const pk = PMAPlot.peak(this.shown, visible, false);
    if (pk > 0) {
      const y = this.sy(pk);
      g += `<line class="peak" x1="${l}" x2="${w - r}" y1="${y}" y2="${y}"/>`;
      a += `<text class="peak-label" x="${l + 2}" y="${y + 15}">max ${PMAPlot.fmt(pk)}</text>`;
    }
    this.svg.setAttribute('aria-label', `Transfer function against the mass ratio m over m star${pk > 0 ? `, maximum ${PMAPlot.fmt(pk)}` : ''}`);
    this.gGrid.innerHTML = g;
    this.gAxes.innerHTML = a;

    // lines
    for (const s of PMAPlot.SERIES) {
      const y = this.shown[s.id], node = this.lines[s.id];
      const on = !!(y && visible[s.id]);
      node.classList.toggle('off', !on);
      if (y) node.setAttribute('d', this.path(x, y));
    }
    const yc = this.shown['1C_diff'];
    const showArea = yc && visible['1C_diff'];
    this.area.classList.toggle('off', !showArea);
    if (yc) this.area.setAttribute('d', this.path(x, yc) + `L${this.sx(x[x.length - 1])} ${this.sy(0)}L${this.sx(x[0])} ${this.sy(0)}Z`);
    this.drawTags();
  }

  path(x, y) {
    let d = '';
    for (let i = 0; i < x.length; i++) d += (i ? 'L' : 'M') + this.sx(x[i]).toFixed(1) + ' ' + this.sy(y[i]).toFixed(1);
    return d;
  }

  drawTags() {
    const zs = new Set(this.data.zs || []);
    const old = new Map([...this.gTags.children].map(n => [n.dataset.z, n]));
    for (let z = 1; z <= 4; z++) {
      if (z > this.xMax) continue;
      let n = old.get(String(z));
      if (!n) {
        n = this.el('g', { class: 'ztag', 'data-z': z }, this.gTags);
        this.el('line', {}, n); this.el('rect', { width: 26, height: 20, rx: 6 }, n); this.el('text', {}, n);
        n.lastChild.textContent = '+' + z;
      }
      n.classList.toggle('off', !zs.has(z));
      const cx = this.sx(z), top = this.m.t - 2;
      n.firstChild.setAttribute('x1', cx); n.firstChild.setAttribute('x2', cx);
      n.firstChild.setAttribute('y1', top + 20); n.firstChild.setAttribute('y2', this.h - this.m.b);
      const rect = n.children[1], txt = n.children[2];
      rect.setAttribute('x', cx - 13); rect.setAttribute('y', top);
      txt.setAttribute('x', cx); txt.setAttribute('y', top + 10.5);
    }
  }

  /* ---------- hover ---------- */

  hover(e) {
    if (!this.data) return;
    const box = this.svg.getBoundingClientRect();
    const px = (e.clientX - box.left) * (this.w / box.width);
    const { x, visible, series } = this.data;
    const xv = Math.min(this.xMax, Math.max(0, (px - this.m.l) / (this.w - this.m.l - this.m.r) * this.xMax));
    // x is uniformly spaced
    const i = Math.max(0, Math.min(x.length - 1, Math.round((xv - x[0]) / (x[x.length - 1] - x[0]) * (x.length - 1))));
    const cx = this.sx(x[i]);
    this.cross.setAttribute('x1', cx); this.cross.setAttribute('x2', cx);
    this.cross.setAttribute('y1', this.m.t); this.cross.setAttribute('y2', this.h - this.m.b);

    let rows = '';
    for (const s of PMAPlot.SERIES) {
      const dot = this.dots[s.id], y = series[s.id];
      const on = !!(y && visible[s.id]);
      dot.style.display = on ? '' : 'none';
      if (!on) continue;
      dot.setAttribute('cx', cx); dot.setAttribute('cy', this.sy(y[i]));
      rows += `<div class="r" style="--sw:var(${s.v})"><span><i></i>${s.label}</span><b>${PMAPlot.fmt(y[i])}</b></div>`;
    }
    this.tip.innerHTML = `<div class="t">m / m* = ${PMAPlot.fmt(x[i])}</div>${rows}`;
    const tw = this.tip.offsetWidth, th = this.tip.offsetHeight;
    let left = cx + 14;
    if (left + tw > this.w) left = cx - tw - 14;
    this.tip.style.left = Math.max(0, left) + 'px';
    this.tip.style.top = Math.max(0, this.m.t + 6) + 'px';
    this.host.classList.add('hover');
  }
}
