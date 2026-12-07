/* TFER_PMA: transfer functions of particle mass analyzers (APM and CPMA).
   Physics follows Sipkens, Olfert and Rogak, Aerosol Sci. Technol. 54 (2020), 111-127.
   Dependency-free: erf and the resolution solver are included, so math.js and optimization-js are no longer needed.

   Usage:
     const prop = PMA.createProp();
     PMA.massMobility(prop, 510, 2.48);                       // rho_eff,100 [kg/m3] and Dm
     const sp = PMA.setpoint(prop, 0.01e-18, 'Rm', 5);        // key: 'Rm', 'V' or 'omega'
     const lambda = PMA.curves('1C_diff', sp, prop, mVec, [0, 1, 2, 3, 4], { charging: false });
*/
const PMA = (() => {
  'use strict';

  const PI = Math.PI;
  const KB = 1.3806488e-23;   // Boltzmann constant [J/K]
  const E = 1.60218e-19;      // elementary charge used for setpoints and the force balance [C]
  const E_MOBILITY = 1.6022e-19;   // value inherited from the original code, used for Zp only

  /* ---------- special functions ---------- */

  /* Error function: Taylor series for small |x|, continued fraction for erfc beyond that (about 1e-13). */
  function erf(x) {
    const ax = Math.abs(x);
    if (ax < 2.5) {
      let term = ax, sum = ax;
      for (let n = 1; n < 80; n++) {
        term *= -ax * ax / n;
        const add = term / (2 * n + 1);
        sum += add;
        if (Math.abs(add) < 1e-17 * Math.abs(sum)) break;
      }
      return Math.sign(x) * 2 / Math.sqrt(PI) * sum;
    }
    if (ax > 6) return Math.sign(x);
    // modified Lentz evaluation of erfc(x) = exp(-x^2)/(x sqrt(pi)) * 1/(1+ 1/(2x^2)/(1+2/(2x^2)/(1+...)))
    const tiny = 1e-300;
    let f = ax, C = ax, D = 0;
    for (let k = 1; k < 200; k++) {
      const a = k / 2;
      D = ax + a * D; D = D === 0 ? tiny : 1 / D;
      C = ax + a / C; if (C === 0) C = tiny;
      const delta = C * D;
      f *= delta;
      if (Math.abs(delta - 1) < 1e-15) break;
    }
    return Math.sign(x) * (1 - Math.exp(-ax * ax) / (f * Math.sqrt(PI)));
  }

  /* ---------- classifier properties ---------- */

  function derive(prop) {
    prop.rc = (prop.r1 + prop.r2) / 2;
    prop.r_hat = prop.r1 / prop.r2;
    prop.del = (prop.r2 - prop.r1) / 2;
    prop.A = PI * (prop.r2 ** 2 - prop.r1 ** 2);
    prop.v_bar = prop.Q / prop.A;
    return prop;
  }

  /* Defaults follow Olfert and Collings (2005). Lengths in m, Q in m3/s. */
  function createProp() {
    const prop = {
      r1: 0.06, r2: 0.061, L: 0.2, p: 1, T: 293,
      Q: 3 / 1000 / 60, omega_hat: 32 / 33,
      Dm: 3, m0: 4.7124e-25,
      D: B => KB * prop.T * B,   // diffusion coefficient from mobility
    };
    return derive(prop);
  }

  /* Mass-mobility relation m = m0 * dm^Dm (dm in nm), parameterised by the effective density at 100 nm. */
  function massMobility(prop, rho100, Dm) {
    const m100 = rho100 * (PI * (100e-9) ** 3 / 6);
    prop.Dm = Dm;
    prop.m0 = m100 * (1 / 100) ** Dm;
    return prop;
  }

  /* ---------- mobility ---------- */

  function Cc(d, T, p) {   // slip correction; p in atm
    const S = 110.4, mfp0 = 6.73e-8, T0 = 296.15, p0 = 101325;
    const mfp = mfp0 * (T / T0) ** 2 * (p0 / (p * p0)) * ((T0 + S) / (T + S));
    const Kn = 2 * mfp / d;
    return 1 + Kn * (1.165 + 0.483 * Math.exp(-(2 * (0.997 / 2)) / Kn));
  }

  function dm2zp(d, z, T, p) {   // returns [B, Zp]
    const S = 110.4, T0 = 296.15, vis23 = 1.83245e-5;
    const mu = vis23 * (T / T0) ** 1.5 * ((T0 + S) / (T + S));
    const B = Cc(d, T, p) / (3 * PI * mu * d);
    return [B, B * E_MOBILITY * z];
  }

  function mp2zp(m, z, T, p, prop) {   // returns [B, Zp, d]
    const d = (m / prop.m0) ** (1 / prop.Dm) * 1e-9;
    const [B, Zp] = dm2zp(d, z, T, p);
    return [B, Zp, d];
  }

  /* ---------- setpoint ---------- */

  function nB(mStar, prop) {   // local exponent of B(m)
    const hi = mStar * 1.001, lo = mStar * 0.999;
    const Bh = mp2zp(hi, 1, prop.T, prop.p, prop)[0];
    const Bl = mp2zp(lo, 1, prop.T, prop.p, prop)[0];
    return Math.log10(Bh / Bl) / Math.log10(hi / lo);
  }

  /* Resolution Rm for a given angular speed: solves t0 = x^(nB+1) - x^nB with x = 1/Rm + 1.
     The right-hand side increases with x, so a bracketing bisection (in log Rm) is exact and cannot fail. */
  function resolution(mStar, omega, prop) {
    const n = nB(mStar, prop);
    const Bstar = mp2zp(mStar, 1, prop.T, prop.p, prop)[0];
    const t0 = prop.Q / (mStar * Bstar * 2 * PI * prop.L * omega ** 2 * prop.rc ** 2);
    const g = Rm => { const x = 1 / Rm + 1; return x ** (n + 1) - x ** n - t0; };   // decreasing in Rm
    let lo = Math.log(1e-6), hi = Math.log(1e9);
    if (!(g(Math.exp(lo)) > 0) || !(g(Math.exp(hi)) < 0)) return NaN;
    for (let i = 0; i < 200 && hi - lo > 1e-14; i++) {
      const mid = (lo + hi) / 2;
      if (g(Math.exp(mid)) > 0) lo = mid; else hi = mid;
    }
    return Math.exp((lo + hi) / 2);
  }

  /* Returns the full setpoint for the mass m* plus one of: Rm (resolution), V (voltage) or omega (angular speed). */
  function setpoint(prop, mStar, key, value) {
    const sp = { m_star: mStar, V: null, omega: null, omega1: null, Rm: null };
    sp[key] = value;

    const k = prop.r_hat ** 2, den = k - 1, w = prop.omega_hat;
    const omegaToOmega1 = om => om / ((k - w) / den + ((prop.r1 ** 2 * (w - 1)) / den) / prop.rc ** 2);
    const setAlphaBeta = () => {
      sp.alpha = sp.omega1 * (k - w) / den;
      sp.beta = sp.omega1 * prop.r1 ** 2 * (w - 1) / den;
      sp.omega2 = sp.alpha + sp.beta / prop.r2 ** 2;
    };
    const voltage = () => (mStar * Math.log(1 / prop.r_hat) / E) * (sp.alpha * prop.rc + sp.beta / prop.rc) ** 2;

    if (key === 'omega') {
      sp.omega1 = omegaToOmega1(sp.omega);
      setAlphaBeta();
      sp.V = voltage();
    } else if (key === 'V') {
      const vTheta = Math.sqrt(sp.V * E / (mStar * Math.log(1 / prop.r_hat)));
      const A = prop.rc * (k - w) / den + (1 / prop.rc) * (prop.r1 ** 2 * (w - 1) / den);
      sp.omega1 = vTheta / A;
      setAlphaBeta();
      sp.omega = sp.alpha + sp.beta / prop.rc ** 2;
    } else {   // 'Rm'
      const n = nB(mStar, prop);
      const Bstar = mp2zp(mStar, 1, prop.T, prop.p, prop)[0];
      sp.m_max = mStar * (1 / sp.Rm + 1);
      const ratio = sp.m_max / mStar;
      sp.omega = Math.sqrt(prop.Q / (mStar * Bstar * 2 * PI * prop.rc ** 2 * prop.L * (ratio ** (n + 1) - ratio ** n)));
      sp.omega1 = omegaToOmega1(sp.omega);
      setAlphaBeta();
      sp.V = voltage();
    }

    if (!sp.Rm) {
      sp.Rm = resolution(mStar, sp.omega, prop);
      sp.m_max = mStar * (1 / sp.Rm + 1);
    }
    return sp;
  }

  /* ---------- transfer functions ---------- */

  /* Particle and equilibrium-radius quantities shared by all cases. */
  function particle(sp, m, d, z, prop) {
    const q = z * E;
    const B = d ? dm2zp(d, z, prop.T, prop.p)[0] : mp2zp(m, z, prop.T, prop.p, prop)[0];
    const tau = B * m;
    const C0 = sp.V * q / Math.log(1 / prop.r_hat);

    // Equilibrium radius: the root closer to the centreline, except for APM conditions (r_m = 0), which use the +ive root.
    const root = Math.sqrt(C0 / m - 4 * sp.alpha * sp.beta);
    const rm = (Math.sqrt(C0 / m) - root) / (2 * sp.alpha);
    const rp = (Math.sqrt(C0 / m) + root) / (2 * sp.alpha);
    let rs = rm === 0 ? rp : rm;
    if (C0 / m < 4 * sp.alpha * sp.beta) rs = 0;   // no equilibrium radius (also removes NaN)
    rs = Math.max(rs, 1e-20);                       // avoids division by zero for z = 0

    return { tau, C0, D: prop.D(B), rs };
  }

  const clamp = (r, prop) => Math.min(prop.r2, Math.max(prop.r1, r));
  const fromTrajectory = (G0, prop) => (clamp(G0(prop.r2), prop) - clamp(G0(prop.r1), prop)) / (2 * prop.del);

  const lambda1S = (sp, m, d, z, prop) => {
    const { tau, rs } = particle(sp, m, d, z, prop);
    const lam = 2 * tau * (sp.alpha ** 2 - sp.beta ** 2 / rs ** 4) * prop.L / prop.v_bar;
    return fromTrajectory(r => rs + (r - rs) * Math.exp(-lam), prop);
  };

  const trajectory1C = (sp, m, d, z, prop) => {
    const { tau, C0 } = particle(sp, m, d, z, prop);
    const a = sp.alpha, b = sp.beta, rc = prop.rc;
    const C3 = tau * (a ** 2 * rc + 2 * a * b / rc + b ** 2 / rc ** 3 - C0 / (m * rc));
    const C4 = tau * (a ** 2 - 2 * a * b / rc ** 2 - 3 * b ** 2 / rc ** 4 + C0 / (m * rc ** 2));
    return r => rc + ((r - rc) + C3 / C4) * Math.exp(-C4 * prop.L / prop.v_bar) - C3 / C4;
  };

  const trajectoryW1 = (sp, m, d, z, prop) => {
    const { tau, C0, rs } = particle(sp, m, d, z, prop);
    const lam = 2 * tau * (sp.alpha ** 2 - sp.beta ** 2 / rs ** 4) * prop.L / prop.v_bar;
    return r => (1 / (sp.omega1 * Math.sqrt(m))) * Math.sqrt((m * sp.omega1 ** 2 * r ** 2 - C0) * Math.exp(-lam) + C0);
  };

  /* Adds Brownian diffusion to a deterministic trajectory G0 (Gaussian kernel integrated over the inlet). */
  function withDiffusion(G0, D, prop) {
    const sig = Math.sqrt(2 * prop.L * D / prop.v_bar);
    const kap = (G, r) => {
      const rho = (G - r) / (Math.SQRT2 * sig);
      return (G - r) * erf(rho) + sig * Math.sqrt(2 / PI) * Math.exp(-rho * rho);
    };
    const K22 = kap(G0(prop.r2), prop.r2), K21 = kap(G0(prop.r2), prop.r1);
    const K12 = kap(G0(prop.r1), prop.r2), K11 = kap(G0(prop.r1), prop.r1);
    return -1 / (4 * prop.del) * (K22 - K12 - K21 + K11);
  }

  const CASES = {
    '1S': lambda1S,
    '1C': (sp, m, d, z, prop) => fromTrajectory(trajectory1C(sp, m, d, z, prop), prop),
    '1C_diff': (sp, m, d, z, prop) => withDiffusion(trajectory1C(sp, m, d, z, prop), particle(sp, m, d, z, prop).D, prop),
    'W1': (sp, m, d, z, prop) => fromTrajectory(trajectoryW1(sp, m, d, z, prop), prop),   // exact only for omega2/omega1 = 1
    'W1_diff': (sp, m, d, z, prop) => withDiffusion(trajectoryW1(sp, m, d, z, prop), particle(sp, m, d, z, prop).D, prop),
  };

  /* ---------- charging ---------- */

  const GOPAL = [[-0.3880, -8.0157, -40.714], [0.4545, 3.2536, 17.487], [-0.1634, -0.5018, -2.6146], [0.0091, 0.0223, 0.1282]];

  /* Fraction of particles of diameter d [m] carrying z charges: Gopalakrishnan below z = 3, Wiedensohler otherwise. */
  function chargeFraction(d, z) {
    const e = 1.602177e-19, eps = 8.85418e-12, kB = 1.38065e-23, ZZ = 0.875, T = 298;
    if (z < 3) {
      let exponent = 0;
      for (let j = 0; j < 4; j++) exponent += GOPAL[j][z] * Math.log(d * 1e9) ** j;
      return Math.exp(exponent);
    }
    const f = e / Math.sqrt(4 * PI * PI * eps * kB * T * d) *
      Math.exp(-((z - 2 * PI * eps * kB * T * Math.log(ZZ) * d / e ** 2) ** 2) / (4 * PI * eps * kB * T * d / e ** 2));
    return f < 6e-5 ? 0 : f;
  }

  /* ---------- evaluation ---------- */

  /* Transfer function summed over the integer charge states in zList, at particle masses mVec [kg]. */
  function curves(kind, sp, prop, mVec, zList, { charging = false } = {}) {
    const fn = CASES[kind];
    const out = new Float64Array(mVec.length);
    for (let i = 0; i < mVec.length; i++) {
      const m = mVec[i], d = (m / prop.m0) ** (1 / prop.Dm) * 1e-9;
      let sum = 0;
      for (const z of zList) sum += fn(sp, m, d, z, prop) * (charging ? chargeFraction(d, z) : 1);
      out[i] = sum;
    }
    return out;
  }

  return { createProp, derive, massMobility, setpoint, curves, erf, E };
})();
