/* tfer-pma interface: reads the inputs, evaluates PMA transfer functions and feeds the plot. */
(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const $$ = (sel, root = document) => [...root.querySelectorAll(sel)];

  const N = 601;
  const X = Float64Array.from({ length: N }, (_, i) => 1e-5 + (4.7 - 1e-5) * i / (N - 1));
  const CASES = ['1S', '1C', '1C_diff', 'W1', 'W1_diff'];
  const SECOND = {
    Rm:    { label: 'Resolution',    unit: '',      digits: 4 },
    V:     { label: 'Voltage',       unit: 'V',     digits: 4 },
    omega: { label: 'Angular speed', unit: 'rad/s', digits: 4 },
    Vomega: { label: 'Angular speed', unit: 'rad/s', digits: 4 },   // first field is then the voltage
  };

  const PRESETS = {
    apm:    { w: 1,      Q: 0.5, r1: 10, r2: 10.3, L: 20, Dm: 2.48, rho: 510, mode: 'Rm', second: 5,    m: 0.01 },
    cpma:   { w: 0.9696, Q: 3,   r1: 6,  r2: 6.1,  L: 20, Dm: 2.48, rho: 510, mode: 'Rm', second: 5,    m: 0.01 },
    ehara:  { w: 1,      Q: 0.5, r1: 10, r2: 10.3, L: 20, Dm: 3,    rho: 1000, mode: 'V', second: 1000, m: 47.995, show: ['1S'] },
    olfert: { w: 0.945,  Q: 0.5, r1: 10, r2: 10.3, L: 20, Dm: 3,    rho: 1000, mode: 'V', second: 10,   m: 0.07675, show: ['1S'] },
  };

  const FIELDS = ['m', 'second', 'r1', 'r2', 'L', 'Q', 'w', 'Dm', 'rho'];
  const input = Object.fromEntries(FIELDS.map(id => [id, $(id)]));
  const plot = new PMAPlot($('plot'));

  const state = {
    mode: 'Rm',
    charging: false,
    visible: Object.fromEntries($$('#keys .key').map(b => [b.dataset.id, b.getAttribute('aria-pressed') === 'true'])),
    zs: new Set($$('#zs .z').filter(b => b.getAttribute('aria-pressed') === 'true').map(b => +b.dataset.z)),
    sp: null,
  };

  /* ---------- formatting ---------- */

  const sig = (v, n = 4) => (Number.isFinite(v) ? +v.toPrecision(n) : '');
  const show = (v, n = 4) => {
    if (!Number.isFinite(v)) return '-';
    if (v !== 0 && (Math.abs(v) >= 1e5 || Math.abs(v) < 1e-2)) return v.toExponential(n - 1).replace('e+', 'e');
    return String(+v.toPrecision(n));
  };

  /* ---------- reading and validating inputs ---------- */

  function read() {
    const v = {};
    for (const id of FIELDS) v[id] = input[id].value.trim() === '' ? NaN : Number(input[id].value);
    return v;
  }

  function validate(v) {
    const bad = new Set();
    let msg = '';
    const flag = (ids, text) => { ids.forEach(i => bad.add(i)); msg ||= text; };
    for (const id of FIELDS) if (!(v[id] > 0)) flag([id], 'Enter a positive number in each field.');
    if (!bad.size && v.r1 >= v.r2) flag(['r1', 'r2'], 'The inner radius must be smaller than the outer radius.');
    return { bad, msg };
  }

  function setError(bad, msg) {
    for (const id of FIELDS) { if (bad.has(id)) input[id].setAttribute('aria-invalid', 'true'); else input[id].removeAttribute('aria-invalid'); }
    const err = $('error');
    err.textContent = msg;
    err.hidden = !msg;
  }

  /* ---------- evaluation ---------- */

  function compute(animate = true) {
    const v = read(), { bad, msg } = validate(v);
    setError(bad, msg);
    if (bad.size) return;

    let sp, prop;
    try {
      prop = PMA.createProp();
      Object.assign(prop, { r1: v.r1 / 100, r2: v.r2 / 100, L: v.L / 100, Q: v.Q / 1000 / 60, omega_hat: v.w });
      PMA.derive(prop);
      PMA.massMobility(prop, v.rho, v.Dm);
      if (state.mode === 'Vomega') {
        // V is proportional to m* at fixed speed, so one trial setpoint fixes m*
        const m0 = 1e-20, trial = PMA.setpoint(prop, m0, 'omega', v.second);
        sp = PMA.setpoint(prop, m0 * v.m / trial.V, 'omega', v.second);
      } else {
        sp = PMA.setpoint(prop, v.m * 1e-18, state.mode, v.second);
      }
      if (![sp.V, sp.omega, sp.Rm].every(Number.isFinite)) throw new Error('nonfinite');
    } catch (e) {
      setError(new Set(['second']), 'No solution for these conditions. Try a different setpoint or geometry.');
      return;
    }
    state.sp = sp;

    // Case W1 is only exact for omega2/omega1 = 1.
    const w1ok = Math.abs(v.w - 1) < 1e-9;
    for (const id of ['W1', 'W1_diff']) {
      const b = document.querySelector(`#keys .key[data-id="${id}"]`);
      b.setAttribute('aria-disabled', String(!w1ok));
    }

    const mVec = X.map(x => x * sp.m_star);
    const zList = [...state.zs];
    const series = {};
    for (const c of CASES) {
      if ((c === 'W1' || c === 'W1_diff') && !w1ok) continue;
      series[c] = PMA.curves(c, sp, prop, mVec, zList, { charging: state.charging });
    }
    plot.set({ x: X, series, visible: effective(w1ok), zs: [...state.zs] }, animate);
    state.w1ok = w1ok;

    outputs(sp, prop);
  }

  const effective = (w1ok = state.w1ok) => {
    const o = { ...state.visible };
    if (!w1ok) { o.W1 = false; o.W1_diff = false; }
    return o;
  };

  /* a readout that changes swaps straight to its new value with a short fade-in */
  const still = matchMedia('(prefers-reduced-motion: reduce)');
  function swap(el, text) {
    if (el.textContent === text) return;
    el.textContent = text;
    if (!still.matches) el.animate([{ opacity: 0, transform: 'translateY(4px)' }, { opacity: 1, transform: 'none' }], { duration: 200, easing: 'ease-out' });
  }

  function outputs(sp, prop) {
    swap($('out-m'), show(sp.m_star * 1e18));
    swap($('out-omega'), show(sp.omega));
    swap($('out-rpm'), Math.round(sp.omega * 60 / (2 * Math.PI)).toLocaleString('en') + ' rpm');
    swap($('out-V'), show(sp.V));
    swap($('out-Rm'), show(sp.Rm));
    const rows = [...state.zs].sort().filter(z => z > 0).map(z => {
      const m = z * sp.m_star;
      const d = (m / prop.m0) ** (1 / prop.Dm);
      return `<tr><td>+${z}</td><td>${show(m * 1e18)}</td><td>${show(d)}</td><td>${show(m / PMA.E)}</td></tr>`;
    });
    $('out-table').innerHTML = rows.join('') || '<tr><td colspan="4">Select a charge state</td></tr>';
  }

  /* ---------- setpoint mode ---------- */

  function setMode(mode, convert = true) {
    const vo = mode === 'Vomega', sp = state.sp;
    if (convert && sp && Number.isFinite(sp[vo ? 'omega' : mode])) {
      input.m.value = sig(vo ? sp.V : sp.m_star * 1e18, 4);
      input.second.value = sig(sp[vo ? 'omega' : mode], SECOND[mode].digits);
    }
    state.mode = mode;
    $('m-label').textContent = vo ? 'Voltage' : 'Mass, m*';
    $('m-unit').textContent = vo ? 'V' : 'fg';
    $$('#modes button').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.mode === mode)));
    $('second-label').textContent = SECOND[mode].label;
    const u = $('second-unit');
    u.textContent = SECOND[mode].unit;
    $('second-wrap').classList.toggle('no-unit', !SECOND[mode].unit);
  }

  $('modes').addEventListener('click', e => {
    const b = e.target.closest('button');
    if (!b || b.dataset.mode === state.mode) return;
    if (validate(read()).bad.size === 0) compute(false);   // refresh sp for conversion
    setMode(b.dataset.mode);
    compute();
  });

  /* ---------- presets ---------- */

  $('presets').addEventListener('click', e => {
    const b = e.target.closest('button');
    if (!b) return;
    const p = PRESETS[b.dataset.preset];
    for (const id of ['r1', 'r2', 'L', 'Q', 'w', 'Dm', 'rho', 'm']) input[id].value = p[id];
    input.second.value = p.second;
    setMode(p.mode, false);
    state.visible['1S'] = !!p.show?.includes('1S');
    syncKeys();
    $$('#presets .chip').forEach(c => c.setAttribute('aria-pressed', String(c === b)));
    compute();
  });

  function syncKeys() {
    $$('#keys .key').forEach(k => k.setAttribute('aria-pressed', String(state.visible[k.dataset.id])));
  }

  /* ---------- toggles ---------- */

  $('keys').addEventListener('click', e => {
    const b = e.target.closest('.key');
    if (!b || b.getAttribute('aria-disabled') === 'true') return;
    state.visible[b.dataset.id] = !state.visible[b.dataset.id];
    syncKeys();
    plot.setVisible(effective());
  });

  $('zs').addEventListener('click', e => {
    const b = e.target.closest('.z');
    if (!b) return;
    const z = +b.dataset.z, on = b.getAttribute('aria-pressed') !== 'true';
    b.setAttribute('aria-pressed', String(on));
    on ? state.zs.add(z) : state.zs.delete(z);
    compute();
  });

  $('charging').addEventListener('click', e => {
    const on = e.currentTarget.getAttribute('aria-checked') !== 'true';
    e.currentTarget.setAttribute('aria-checked', String(on));
    state.charging = on;
    compute();
  });

  /* ---------- live input (coalesced to one evaluation per frame) ---------- */

  let queued = false;
  const schedule = () => {
    if (queued) return;
    queued = true;
    requestAnimationFrame(() => { queued = false; compute(false); });
  };
  for (const id of FIELDS) {
    input[id].addEventListener('input', () => { $$('#presets .chip').forEach(c => c.setAttribute('aria-pressed', 'false')); schedule(); });
  }

  /* ---------- start ---------- */

  setMode('Rm', false);
  const d = PRESETS.cpma;
  for (const id of ['r1', 'r2', 'L', 'Q', 'w', 'Dm', 'rho', 'm']) input[id].value = d[id];
  input.second.value = d.second;
  compute(false);
})();
