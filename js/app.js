'use strict';
/* =====================================================================
   Utilities & plant constants
   ===================================================================== */
const $ = id => document.getElementById(id);
const clamp = (v, a, b) => v < a ? a : v > b ? b : v;
const P = {
  beta: 0.0065, lam: 0.08, Lam: 5e-4, src: 3e-6,      // one-group point kinetics
  rodW: 4000, rho0: 11225, bw: 10,                    // pcm
  mtc: -30, dop: -2.5,                                // pcm/°C
  T0: 292, UA: 122, Cp: 1500, Csg: 3000, Kt: 465,     // thermal-hydraulic lumps (MW, °C, MPa)
  eff: 0.345, noLoad: 25, rodSpeed: 0.5               // turbine, rods %/s
};
const tsat = p => 180 * Math.pow(Math.max(p, 0.01), 0.24);   // °C from MPa (fit to steam tables)
const psat = T => Math.pow(Math.max(T, 1) / 180, 1 / 0.24);
const sCurve = x => x - Math.sin(2 * Math.PI * x) / (2 * Math.PI);
const rodWorth = pos => -P.rodW * (1 - sCurve(clamp(pos / 100, 0, 1)));
const DUMPSET = psat(P.T0 - 0.3);
const tref = s => P.T0 + 17.8 * clamp(s.loadFrac, 0, 1.1);
const RM = matchMedia('(prefers-reduced-motion: reduce)').matches;
const fmtPct = n => { const p = n * 100; return p >= 10 ? p.toFixed(1) : p >= 0.1 ? p.toFixed(2) : p.toExponential(1); };
const mmss = t => { t = Math.max(0, Math.floor(t)); return String(Math.floor(t / 60)).padStart(2, '0') + ':' + String(t % 60).padStart(2, '0'); };

let S = null, M = null, SETTLING = false, SPEED = 1, SEL = null;

/* =====================================================================
   Steam tables & Rankine cycle solver (thermodynamics lab)
   Saturated water/steam, standard textbook steam-table values:
   T °C, P kPa, vf m³/kg, hf, hg kJ/kg, sf, sg kJ/kg·K
   ===================================================================== */
const SAT = [
  [5, 0.8726, 0.001000, 21.02, 2510.1, 0.0763, 9.0249], [10, 1.2281, 0.001000, 42.02, 2519.2, 0.1511, 8.8999],
  [20, 2.3392, 0.001002, 83.92, 2537.4, 0.2965, 8.6661], [30, 4.2469, 0.001004, 125.74, 2555.6, 0.4368, 8.4520],
  [40, 7.3851, 0.001008, 167.53, 2573.5, 0.5724, 8.2556], [50, 12.352, 0.001012, 209.34, 2591.3, 0.7038, 8.0748],
  [60, 19.947, 0.001017, 251.18, 2608.8, 0.8313, 7.9082], [70, 31.202, 0.001023, 293.07, 2626.1, 0.9551, 7.7540],
  [80, 47.416, 0.001029, 335.02, 2643.0, 1.0756, 7.6109], [90, 70.183, 0.001036, 377.04, 2659.6, 1.1929, 7.4781],
  [100, 101.42, 0.001043, 419.17, 2675.6, 1.3072, 7.3541], [120, 198.67, 0.001060, 503.81, 2705.9, 1.5279, 7.1292],
  [140, 361.53, 0.001080, 589.16, 2733.5, 1.7392, 6.9284], [160, 618.23, 0.001102, 675.47, 2757.0, 1.9426, 6.7491],
  [180, 1002.8, 0.001127, 763.05, 2777.2, 2.1392, 6.5850], [200, 1554.9, 0.001157, 852.26, 2792.0, 2.3305, 6.4302],
  [220, 2319.6, 0.001190, 943.55, 2801.0, 2.5177, 6.2840], [240, 3346.9, 0.001229, 1037.5, 2803.0, 2.7020, 6.1423],
  [260, 4692.3, 0.001276, 1134.8, 2796.6, 2.8849, 5.9990], [280, 6416.6, 0.001332, 1236.7, 2779.9, 3.0685, 5.8571],
  [300, 8587.9, 0.001404, 1344.8, 2749.6, 3.2552, 5.7059], [320, 11284, 0.001499, 1461.7, 2700.6, 3.4494, 5.5372],
  [340, 14601, 0.001638, 1594.5, 2622.0, 3.6601, 5.3356], [360, 18666, 0.001895, 1764.2, 2481.6, 3.9167, 5.0536],
  [373.95, 22064, 0.003106, 2084.3, 2084.3, 4.4070, 4.4070]
];
const CP_SH = 2.35; // kJ/kg·K, superheated steam near 1 MPa (reheater outlet)
function satByT(T) {
  T = clamp(T, SAT[0][0], SAT[SAT.length - 1][0]);
  let i = 1; while (i < SAT.length - 1 && SAT[i][0] < T) i++;
  const a = SAT[i - 1], b = SAT[i], f = (T - a[0]) / (b[0] - a[0]), L = j => a[j] + (b[j] - a[j]) * f;
  return { T, P: Math.exp(Math.log(a[1]) + (Math.log(b[1]) - Math.log(a[1])) * f), vf: L(2), hf: L(3), hg: L(4), sf: L(5), sg: L(6) };
}
function satByP(P) {
  P = clamp(P, SAT[0][1], SAT[SAT.length - 1][1]);
  let i = 1; while (i < SAT.length - 1 && SAT[i][1] < P) i++;
  const a = SAT[i - 1], b = SAT[i], f = (Math.log(P) - Math.log(a[1])) / (Math.log(b[1]) - Math.log(a[1]));
  return satByT(a[0] + (b[0] - a[0]) * f);
}
function stateFromPH(P, h) {
  const c = satByP(P);
  if (h <= c.hg) { const x = (h - c.hf) / (c.hg - c.hf); return { T: c.T, s: c.sf + x * (c.sg - c.sf), x }; }
  const T = c.T + (h - c.hg) / CP_SH;
  return { T, s: c.sg + CP_SH * Math.log((T + 273.15) / (c.T + 273.15)), x: 1 };
}
function isenH(P, s) {
  const c = satByP(P);
  if (s <= c.sg) { const x = (s - c.sf) / (c.sg - c.sf); return c.hf + x * (c.hg - c.hf); }
  const T = (c.T + 273.15) * Math.exp((s - c.sg) / CP_SH) - 273.15;
  return c.hg + CP_SH * (T - c.T);
}
/* Rankine cycle with optional moisture-separator reheater and N open feedwater heaters.
   Pin, Pc in kPa. Returns per-kg quantities (kJ/kg of steam leaving the steam generator). */
function rankine(Pin, Pc, L) {
  Pin = Math.max(Pin, Pc * 4 + 200);
  const top = satByP(Pin), c = satByP(Pc);
  const h3 = top.hg, s3 = top.sg, Tin = top.T;
  const Pcr = L.Pcr * 1000, msr = L.msr && Pcr < Pin * 0.8 && Pcr > Pc * 3;
  const exp = (hIn, sIn, P) => hIn - L.etaT * (hIn - isenH(P, sIn));
  let h5 = 0, s5 = 0, hcr = 0, Trh = 0;
  if (msr) {
    hcr = exp(h3, s3, Pcr); const cr = satByP(Pcr); Trh = Math.max(L.Trh, cr.T + 1);
    h5 = cr.hg + CP_SH * (Trh - cr.T); s5 = cr.sg + CP_SH * Math.log((Trh + 273.15) / (cr.T + 273.15));
  }
  const hAt = P => (msr && P < Pcr) ? exp(h5, s5, P) : exp(h3, s3, P);
  // feedwater train: pump → open heater → pump → … → feed pump to SG
  const N = L.nFWH, Pfeed = Pin + 1000, ex = [];
  let Pp = Pc, hp = c.hf, vp = c.vf;
  for (let k = 1; k <= N; k++) {
    const st = satByT(c.T + k * (Tin - c.T) / (N + 1));
    const wp = vp * (st.P - Pp) / L.etaP;
    ex.push({ P: st.P, T: st.T, hin: hp + wp, wp, hout: st.hf, sout: st.sf, hext: hAt(st.P) });
    Pp = st.P; hp = st.hf; vp = st.vf;
  }
  const wpf = vp * (Pfeed - Pp) / L.etaP, hfeed = hp + wpf, Tfeed = N ? ex[N - 1].T : c.T;
  let mo = 1;
  for (let k = N - 1; k >= 0; k--) { const e = ex[k]; e.mout = mo; e.y = mo * (e.hout - e.hin) / (e.hext - e.hin); e.min = mo - e.y; mo = e.min; }
  const mc = mo;
  let Wp = wpf; ex.forEach(e => Wp += e.min * e.wp);
  // turbine: walk down in pressure, removing extraction steam and reheating at crossover
  const evs = ex.map(e => ({ P: e.P, y: e.y }));
  if (msr) evs.push({ P: Pcr, rh: true });
  evs.sort((a, b) => b.P - a.P);
  let m = 1, hprev = h3, Wt = 0, Qrh = 0, mcr = 1;
  for (const ev of evs) {
    const h = ev.rh ? hcr : hAt(ev.P);
    Wt += m * (hprev - h); hprev = h;
    if (ev.rh) { Qrh = m * (h5 - h); mcr = m; hprev = h5; } else m -= ev.y;
  }
  const h6 = hAt(Pc); Wt += m * (hprev - h6);
  const Qin = (h3 - hfeed) + Qrh, Qout = mc * (h6 - c.hf);
  const x6 = stateFromPH(Pc, h6).x, xcr = msr ? stateFromPH(Pcr, hcr).x : null;
  return { eta: (Wt - Wp) / Qin, carnot: 1 - (c.T + 273.15) / (Math.max(Tin, msr ? Trh : 0) + 273.15), Wt, Wp, Qin, Qout, Qrh, x6, xcr, mc, mcr,
    Tc: c.T, Tin, Tfeed, Pc, Pin, Pcr, msr, Trh, h3, s3, h5, s5, hcr, h6, hfeed, ex, exp, hAt, L: Object.assign({}, L) };
}
const LAB_DESIGN = { etaT: 0.85, etaP: 0.80, nFWH: 6, msr: true, Trh: 265, Pcr: 1.0, cwT: 20, cwN: 3, clean: 1.0, air: 0.3 };
function updateCycle(s) {
  const L = s.lab, k = `${s.Psg.toFixed(2)}|${s.Pc.toFixed(1)}|${L.etaT}|${L.etaP}|${L.nFWH}|${L.msr}|${L.Trh}|${L.Pcr}`;
  if (s.cycKey === k && s.cyc) return;
  s.cycKey = k; s.cyc = rankine(s.Psg * 1000, s.Pc, L);
}

/* =====================================================================
   Plant state
   ===================================================================== */
function freshState() {
  return {
    t: 0, n: 1, C: 0, d1: 0.03, d2: 0.035, rate: 0, sur: 0, rhoPcm: 0, qc: 1,
    rod: 92, rodCmd: 0, rodMove: 0, rodAuto: false, boron: 1000, boronTarget: 1000,
    pumpOn: [true, true, true, true], pumpSp: [1, 1, 1, 1], pumpLocked: [false, false, false, false], F: 1, Feff: 1,
    Tavg: P.T0 + 17.8, Thot: 0, Tcold: 0, Tfuel: 900, dTavg: 0, Qcore: 3000, Qsg: 3000, uncov: 0,
    P: 15.5, Lp: 60, htr: 0.25, spray: 0, pzrAuto: true, porvMode: 'auto', porvAutoOpen: false, porvCmd: false,
    porvFail: false, porvActual: false, porvFlow: 0, block: true, svFlow: 0, I: 1, swell: 0, Ttp: 45,
    siMode: 'auto', siActive: false, siFlow: 0,
    Psg: 6.8, Lsg: 50, Ldisp: 50, sFast: 1, sSlow: 1,
    tv: 0.95, tvCmd: 0.95, loadSet: 95, rpm: 3600, rpmRef: 3600, rpmTarget: 3606, breaker: true, turbTrip: false, syncPhase: 0,
    dumpAuto: true, dump: 0, Sturb: 0, Sdump: 0, Srel: 0, Sout: 0, MWe: 0, loadFrac: 1,
    fwPump: true, fwLocked: false, fwAuto: true, fv: 0.8, fvCmd: 0.8, feedMain: 1, afw: false, afwAuto: true, afwFail: false, afwFlow: 0, feed: 1,
    cw: true, Pc: 7,
    trip: false, tripCause: '', damage: 0, coreDamaged: false, dnbr: 2.4, scm: 20,
    bypassFlow: false, bypassOTdT: false, freeze: false,
    lab: Object.assign({}, LAB_DESIGN), cyc: null, cycKey: '', Qcond: 0, cwRise: 0, Tcond: 35,
    red: { lines: [true, true], edg: [true, true], hpi: [true, true], afw: [true, true, true], mfp: [true, true], ch: ['ok', 'ok', 'ok', 'ok'], lop: false, edgT: 0, offsite: true, edgRun: [false, false], busA: true, busB: true, acSafe: true, mfpRun: [true, true], afwRun: [false, false, false], hpiRun: [false, false] }
  };
}

function settle(s, secs) {
  SETTLING = true; s.freeze = true;
  for (let t = 0; t < secs; t += 0.05) step(s, 0.05);
  s.freeze = false; SETTLING = false; s.rodMove = 0; s.t = 0;
}

function plantAt(q, rods, lab) {
  const s = freshState();
  if (lab) Object.assign(s.lab, lab);
  s.rod = rods; s.n = q; s.C = P.beta * q / (P.Lam * P.lam); s.d1 = 0.03 * q; s.d2 = 0.035 * q;
  const Q = 3000 * q + 20;
  s.Tavg = P.T0 + 17.8 * q; s.Tfuel = s.Tavg + 650 * q;
  s.Psg = psat(s.Tavg - Q / P.UA);
  const online = q >= 0.1;
  if (online) {
    s.tv = s.tvCmd = (Q - 3) / (P.Kt * s.Psg); s.loadSet = s.tv * 100;
    s.breaker = true; s.rpm = 3600; s.rpmTarget = 3606; s.rpmRef = 3600; s.loadFrac = (Q - 3) / 3015; s.Pc = 7;
  } else {
    s.tv = s.tvCmd = 0; s.loadSet = 0; s.breaker = false; s.rpm = 0; s.rpmTarget = 0; s.rpmRef = 0; s.loadFrac = 0; s.Pc = 4.3;
  }
  s.fv = s.fvCmd = Math.min(1, (Q / 3000) / 1.2); s.sFast = s.sSlow = Q / 3000;
  settle(s, 400);
  s.boron = s.boronTarget = (P.rho0 + rodWorth(s.rod) + P.mtc * (s.Tavg - P.T0) + P.dop * (s.Tfuel - P.T0)) / P.bw;
  s.C = P.beta * s.n / (P.Lam * P.lam);
  return s;
}

function plantHZP() {
  const s = freshState();
  s.rod = 0; s.boron = s.boronTarget = 1000; s.n = 1e-8; s.d1 = s.d2 = 0;
  s.Tavg = P.T0; s.Tfuel = P.T0; s.Psg = DUMPSET;
  s.tv = s.tvCmd = 0; s.loadSet = 0; s.breaker = false; s.rpm = 0; s.rpmTarget = 0; s.rpmRef = 0; s.loadFrac = 0;
  s.fv = s.fvCmd = 0.02; s.sFast = s.sSlow = 0.01; s.Pc = 4.3;
  settle(s, 400);
  const rho = (P.rho0 + rodWorth(s.rod) - P.bw * s.boron + P.mtc * (s.Tavg - P.T0) + P.dop * (s.Tfuel - P.T0)) * 1e-5;
  s.n = P.src * P.Lam / (-rho); s.C = P.beta * s.n / (P.Lam * P.lam); s.rate = 0; s.sur = 0;
  return s;
}

/* =====================================================================
   Physics step (dt in simulated seconds, ≤ 0.01 when live)
   ===================================================================== */
function step(s, dt) {
  s.t += dt;
  const fr = s.freeze;
  // --- equipment faults set by missions
  if (s.sbo) {   // station blackout: no AC power for pumps, heaters or safety injection
    s.pumpOn = [false, false, false, false]; s.pumpLocked = [true, true, true, true];
    s.fwPump = false; s.fwLocked = true; s.cw = false; s.siActive = false; s.siMode = 'off';
  }
  if (s.cwMax != null && s.lab.cwN > s.cwMax) s.lab.cwN = s.cwMax;   // tripped circulating-water pumps
  // --- redundant power supplies: two offsite lines, two diesel generators, safety buses A and B
  const R = s.red;
  R.offsite = !s.sbo && R.lines.some(Boolean);
  if (!R.offsite && !s.sbo) {          // loss of offsite power: the non-safety buses go dead
    if (!R.lop) { R.lop = true; R.edgT = 0; if (!fr) { log('LOSS OF OFFSITE POWER: reactor coolant, feedwater and circulating-water pumps lost. Diesel generators starting.', 'alarm'); reactorTrip(s, 'Loss of offsite power (RCP bus undervoltage)'); } }
    s.pumpOn = [false, false, false, false]; s.pumpLocked = [true, true, true, true];
    s.fwPump = false; s.fwLocked = true; s.cw = false;
    R.edgT += dt;
  } else if (R.lop && R.offsite) {
    R.lop = false; s.pumpLocked = [false, false, false, false]; s.fwLocked = false; s.cw = true;
    log('Offsite power restored: restart the reactor coolant pumps and main feedwater', 'good');
  }
  R.edgRun = R.edg.map(ok => ok && !s.sbo && R.lop && R.edgT > 10);
  R.busA = !s.sbo && (R.offsite || R.edgRun[0]); R.busB = !s.sbo && (R.offsite || R.edgRun[1]);
  R.acSafe = R.busA || R.busB;

  // --- control rods & boron
  if (s.trip) s.rod = Math.max(0, s.rod - 50 * dt);
  else if (!fr) {
    let cmd = s.rodFault ? 0 : s.rodCmd;   // rod control failure: rods frozen in place
    if (s.rodAuto && cmd === 0 && !s.rodFault) {
      // proportional rod speed with a ±1 °C deadband, plus a power-mismatch lead term
      const e = s.Tavg - tref(s) + 4 * (s.n - s.loadFrac);
      cmd = Math.abs(e) < 1 ? 0 : -clamp(e / 4, -1, 1);
    }
    s.rodStop = cmd > 0 && s.n > 1.03;            // C-2 overpower rod stop blocks withdrawal
    if (s.rodStop) cmd = 0;
    s.rodMove = Math.sign(cmd);
    s.rod = clamp(s.rod + cmd * P.rodSpeed * dt, 0, 100);
  }
  if (!fr) { const db = s.boronTarget - s.boron; s.boron += clamp(db, -0.8 * dt, 0.8 * dt); }

  // --- reactivity & point kinetics
  s.rhoPcm = P.rho0 + rodWorth(s.rod) - P.bw * s.boron + P.mtc * (s.Tavg - P.T0) + P.dop * (s.Tfuel - P.T0);
  if (!fr) {
    const rho = s.rhoPcm * 1e-5, a = (rho - P.beta) / P.Lam, src = P.lam * s.C + P.src;
    let nn = a < 0 ? (s.n + dt * src) / (1 - dt * a) : s.n + dt * (a * s.n + src);
    nn = clamp(nn, 1e-12, 20);
    s.C = (s.C + dt * P.beta / P.Lam * nn) / (1 + P.lam * dt);
    const r = (Math.log(nn) - Math.log(s.n)) / dt;
    s.rate += (r - s.rate) * Math.min(1, dt / 1.5);
    s.sur = 26.06 * s.rate;
    s.n = nn;
    s.d1 += dt * (0.03 * s.n - s.d1) / 60;
    s.d2 += dt * (0.035 * s.n - s.d2) / 1500;
  }
  const qc = 0.935 * s.n + s.d1 + s.d2; s.qc = qc; s.Qcore = 3000 * qc;

  // --- reactor coolant pumps & primary heat balance
  let sum = 0;
  for (let i = 0; i < 4; i++) {
    const tgt = s.pumpOn[i] ? 1 : 0;
    s.pumpSp[i] += (tgt - s.pumpSp[i]) * Math.min(1, dt / (tgt > s.pumpSp[i] ? 4 : 9));
    sum += s.pumpSp[i];
  }
  s.F = sum / 4;
  s.Feff = Math.max(s.F, 0.02 + 0.12 * Math.sqrt(Math.max(qc, 0)));
  const dTcore = Math.min(90, 33 * qc / s.Feff);
  const flowFac = Math.pow(0.15 + 0.85 * Math.min(s.Feff, 1), 0.8);
  const levelFac = clamp(s.Lsg / 20, 0.05, 1);
  s.Qsg = P.UA * flowFac * levelFac * (s.Tavg - tsat(s.Psg));
  const dTavg = (s.Qcore + 5 * sum - s.Qsg - 2) / P.Cp;
  s.Tavg += dTavg * dt; s.dTavg = dTavg;
  s.Thot = s.Tavg + dTcore / 2; s.Tcold = s.Tavg - dTcore / 2;
  s.uncov = clamp((0.88 - s.I) / 0.12, 0, 1);
  const tfT = s.Tavg + 650 * qc / (0.4 + 0.6 * Math.min(1, s.Feff)) + s.uncov * 1400;
  s.Tfuel += (tfT - s.Tfuel) * Math.min(1, dt / 4);

  // --- turbine valve (EHC): speed control when off-line, load control when on-line
  updateCycle(s);
  const eta = clamp(s.cyc.eta, 0.05, 0.6);   // live Rankine cycle efficiency (depends on Psg, condenser pressure, lab settings)
  if (s.turbTrip) s.tvCmd = 0;
  else if (!s.breaker) {
    s.rpmRef += clamp(s.rpmTarget - s.rpmRef, -60 * dt, 60 * dt);
    const ramp = s.rpmRef < s.rpmTarget - 1 ? 60 : s.rpmRef > s.rpmTarget + 1 ? -60 : 0;
    const need = P.noLoad * (s.rpmRef / 3600) ** 2 + 3 * s.rpmRef / 3600 + 0.08 * (s.rpmRef - s.rpm) + ramp / 4.5;
    s.tvCmd = clamp(need / (eta * P.Kt * Math.max(s.Psg, 0.5)), 0, 0.25);
  } else s.tvCmd = s.loadSet / 100;
  if (s.turbTrip) s.tv = Math.max(0, s.tv - 2 * dt);
  else s.tv += clamp(s.tvCmd - s.tv, -0.05 * dt, (s.breaker ? 0.01 : 0.08) * dt);
  s.Sturb = P.Kt * s.tv * s.Psg;

  // --- steam dumps & SG relief
  let dd = 0;
  if (s.dumpAuto && s.Pc < 25) {
    dd = clamp((s.Psg - DUMPSET) * 2.5, 0, 1);
    if (s.trip || s.turbTrip) dd = Math.max(dd, Math.min(clamp((s.Tavg - (P.T0 + 0.5)) * 0.12, 0, 1), clamp(s.Psg - 5.5, 0, 1)));
  }
  s.dump += (dd - s.dump) * Math.min(1, dt / 1.5);
  s.Sdump = 1200 * s.dump * s.Psg / 7.5;
  s.Srel = (s.Psg > 8.2 ? clamp((s.Psg - 8.2) / 0.3, 0, 1) * 700 : 0) + (s.relFail && !s.relIso ? 250 * s.Psg / 6.8 : 0);   // + a stuck-open relief valve
  s.Sout = s.Sturb + s.Sdump + s.Srel + 3;
  s.Psg = Math.max(0.2, s.Psg + (s.Qsg - s.Sout) / P.Csg * dt);

  // --- turbine speed / generator
  const Pmech = eta * s.Sturb;
  if (s.breaker) {
    s.rpm = 3600; s.MWe = Math.max(0, 0.985 * Pmech - P.noLoad);
    if (s.turbTrip) { s.breaker = false; s.MWe = 0; log('Generator breaker opened on reverse power', 'warn'); }
  } else {
    s.MWe = 0;
    const loss = P.noLoad * (s.rpm / 3600) ** 2 + 3 * s.rpm / 3600;
    s.rpm = Math.max(0, s.rpm + (Pmech - loss) * 4.5 * dt);
    s.syncPhase = (s.syncPhase + (s.rpm - 3600) / 60 * 360 * dt) % 360;
  }
  s.loadFrac += ((s.breaker ? s.Sturb / 3015 : 0) - s.loadFrac) * Math.min(1, dt / 5);
  if (!fr && s.rpm > 3960 && !s.turbTrip) turbineTrip(s, 'Turbine overspeed (>110%)');

  // --- condenser
  // condenser: heat exchanger (effectiveness-NTU) between exhaust steam and circulating water
  const Lb = s.lab;
  s.Qcond = Math.max(0, s.Sturb - Pmech + s.Sdump);
  const Ccw = (s.cw ? Math.min(Lb.cwN, s.cwMax == null ? 3 : s.cwMax) * 15000 : 0) * 4.18e-3;          // MW/K (15 m³/s per pump)
  let PcT = 101;
  if (Ccw > 1) {
    const eps = 1 - Math.exp(-226 * Lb.clean / Ccw);              // UA = 226 MW/K when clean
    s.Tcond = Lb.cwT + s.Qcond / (eps * Ccw);
    s.cwRise = s.Qcond / Ccw;
    PcT = Math.min(101, satByT(s.Tcond).P + Lb.air);              // steam partial pressure + air partial pressure
  } else { s.cwRise = 0; s.Tcond = 100; }
  s.Pc += (PcT - s.Pc) * Math.min(1, dt / (Ccw > 1 ? 12 : 40));
  if (!fr && s.Pc > 25 && !s.turbTrip && (s.rpm > 100 || s.breaker)) turbineTrip(s, 'Condenser vacuum low');

  // --- feedwater & SG inventory
  const steamFrac = s.Sout / 3000;
  if (s.fwAuto) s.fvCmd = clamp((steamFrac + 0.02 * (50 - s.Ldisp)) / 1.2, 0, 1);
  s.fv += clamp(s.fvCmd - s.fv, -0.1 * dt, 0.1 * dt);
  R.mfpRun = R.mfp.map(ok => ok && s.fwPump && R.offsite);
  s.feedMain = s.fwPump ? s.fv * 1.2 * R.mfpRun.filter(Boolean).length / 2 : 0;   // two pumps, each 60 % of full-power feed
  if (!fr && !s.afw && s.afwAuto && !s.afwFail && (s.Ldisp < 25 || (R.lop && R.edgT > 12))) { s.afw = true; log(R.lop ? 'AFW pumps auto-started on loss of offsite power' : 'AFW pump auto-started on low SG level', 'good'); }
  R.afwRun = [R.afw[0] && s.afw && R.busA, R.afw[1] && s.afw && R.busB, R.afw[2] && s.afw && s.Psg > 0.8];   // motor A, motor B, turbine-driven
  s.afwFlow = R.afwRun.some(Boolean) ? 0.15 : 0;
  s.feed = s.feedMain + s.afwFlow;
  s.Lsg = clamp(s.Lsg + (s.feed - steamFrac) * 1.0 * dt, 0, 100);
  s.sFast += (steamFrac - s.sFast) * Math.min(1, dt / 2);
  s.sSlow += (steamFrac - s.sSlow) * Math.min(1, dt / 25);
  s.Ldisp = clamp(s.Lsg + 8 * (s.sFast - s.sSlow), 0, 100);
  if (!fr && s.Ldisp > 85 && s.fwPump) {
    s.fwPump = false; log('SG level high-high: main feedwater isolated', 'alarm');
    if (!s.turbTrip) turbineTrip(s, 'SG level high-high');
  }

  // --- pressurizer, PORV, safety injection
  if (s.pzrAuto) { s.htr = clamp(0.25 + 3 * (15.5 - s.P), 0, 1); s.spray = clamp(4 * (s.P - 15.6), 0, 1); }
  if (s.sbo || !R.acSafe) s.htr = 0;   // heaters need AC power
  const htrEff = s.Lp < 12 ? 0 : s.htr;
  const sprayEff = s.spray * (s.F > 0.2 ? 1 : 0); s.sprayEff = sprayEff;
  if (s.porvMode === 'auto') { if (s.P > 16.2) s.porvAutoOpen = true; else if (s.P < 16.0) s.porvAutoOpen = false; }
  else s.porvAutoOpen = false;
  s.porvCmd = s.porvMode === 'open' || s.porvAutoOpen;
  s.porvActual = s.porvCmd || s.porvFail;
  const porvFlow = (s.porvActual && s.block) ? 1 : 0; s.porvFlow = porvFlow;
  s.svFlow = s.P > 17.2 ? clamp((s.P - 17.2) / 0.3, 0, 1) : 0;
  if (!fr && s.siMode === 'auto' && !s.siActive && s.P < 12.8) { s.siActive = true; log('SAFETY INJECTION actuated on low pressurizer pressure (12.8 MPa)', 'alarm'); }
  R.hpiRun = [R.hpi[0] && s.siActive && R.busA, R.hpi[1] && s.siActive && R.busB];   // two trains, each 100 %
  s.siFlow = R.hpiRun.some(Boolean) ? clamp((17.5 - s.P) / 5, 0, 1) : 0;
  if (s.siFlow > 0) { s.boron += 1.5 * s.siFlow * dt; s.boronTarget = Math.max(s.boronTarget, s.boron); }
  s.I = clamp(s.I + (-0.0012 * porvFlow * (s.P / 15.5) - 0.004 * s.svFlow + 0.0018 * s.siFlow) * dt, 0.5, 1.15);
  s.scm = tsat(s.P) - s.Thot;
  const swT = (porvFlow && s.scm < 8) ? 35 : 0;
  s.swell += (swT - s.swell) * Math.min(1, dt / 20);
  s.Lp = clamp(25 + 2 * (s.Tavg - P.T0) + 300 * (s.I - 1) + s.swell, 0, 100);
  let dP = 0.012 * (htrEff - 0.25) - 0.05 * sprayEff + 0.12 * dTavg - 0.08 * porvFlow * (s.P / 15.5) - 0.3 * s.svFlow + 0.02 * s.siFlow;
  if (s.Lp >= 99.5) dP += 0.25 * s.siFlow + 0.5 * Math.max(0, dTavg);
  s.P = clamp(s.P + dP * dt, 0.5, 18.5);
  const floor = psat(s.Thot) * 0.985; if (s.P < floor) s.P = floor;
  s.scm = tsat(s.P) - s.Thot;
  s.Ttp += (((porvFlow || s.svFlow > 0) ? 95 + 60 * (s.P / 15.5) : 45) - s.Ttp) * Math.min(1, dt / 6);

  // --- thermal margin & fuel damage
  const pf = clamp(1 - 0.15 * (15.5 - s.P), 0.1, 1.15);
  const wq = clamp((qc - 0.15) / 0.3, 0, 1), fF = 1 - wq * (1 - Math.sqrt(Math.min(s.Feff, 1)));
  s.dnbr = Math.min(9.99, 2.4 * Math.min(s.Feff, 1.2) * pf * fF / Math.max(qc, 0.004));
  if (!fr) {
    let dmg = 0;
    if (s.dnbr < 1.3) dmg += (1.3 - s.dnbr) * 0.08;
    dmg += s.uncov * 0.012;
    if (dmg > 0) s.damage = Math.min(1, s.damage + dmg * dt);
    if (s.damage >= 1 && !s.coreDamaged) { s.coreDamaged = true; log('CORE DAMAGE: fuel cladding has failed', 'alarm'); }
    rps(s);
  }
}

/* --- reactor protection system --- */
function rpsCause(s) {
  if (s.n > 1.09) return 'Power range high flux (>109%)';
  if (s.sur > 5 && s.n < 0.5) return 'Short period: startup rate above 5 DPM';
  if (s.P > 16.6) return 'Pressurizer pressure high (>16.6 MPa)';
  if (s.P < 13.0 && s.n > 0.1) return 'Pressurizer pressure low (<13.0 MPa)';
  if (s.F < 0.9 && s.n > 0.1 && !s.bypassFlow) return 'RCS flow low (<90%)';
  if (s.Ldisp < 15) return 'SG level low-low (<15%)';
  if (s.dnbr < 1.5 && !s.bypassOTdT) return 'Overtemperature ΔT (DNBR below 1.5)';
  if (s.siActive) return 'Safety injection actuated';
  if (s.coreDamaged) return 'Core damage';
  return null;
}
function rps(s) {
  if (s.trip) return;
  const c = rpsCause(s), ch = s.red ? s.red.ch : ['ok', 'ok', 'ok', 'ok'];
  // four channels, 2-out-of-4 voting: a channel failed tripped counts as a vote, a bypassed one never votes
  const votes = ch.filter(x => x === 'trip').length + (c ? ch.filter(x => x === 'ok').length : 0);
  if (votes >= 2) reactorTrip(s, c || 'Two protection channels in trip (2-out-of-4 logic)');
}
function reactorTrip(s, why) {
  if (s.trip) return;
  s.trip = true; s.tripCause = why; s.rodAuto = false; s.rodCmd = 0;
  log('REACTOR TRIP: ' + why, 'alarm');
  if (!s.turbTrip) turbineTrip(s, 'Reactor trip');
}
function turbineTrip(s, why) {
  if (s.turbTrip) return;
  s.turbTrip = true; s.rpmTarget = 0;
  log('TURBINE TRIP: ' + why, 'alarm');
  if (s.n > 0.5 && !s.trip) reactorTrip(s, 'Turbine trip above 50% power (P-9)');
}

/* =====================================================================
   Component & instrument knowledge base (inspector)
   ===================================================================== */
const pctS = s => fmtPct(s.n) + ' %';
const COMP = {
  rpv: { name: 'Reactor pressure vessel', tag: 'RPV', sym: 'A tall vessel with domed heads. The vertical bars inside are fuel assemblies (the core). The lines entering from the top are control rods, moved by the drive mechanisms (CRDMs) on the vessel head. The blue glow is drawn to scale with neutron power.', role: 'Holds the 3000 MW core. Coolant enters through the cold leg, flows down outside the core barrel, up through the fuel and out the hot leg. The water also moderates (slows) neutrons so they can cause more fissions.', live: s => [['Neutron power', pctS(s)], ['Reactivity', Math.round(s.rhoPcm) + ' pcm'], ['Rod bank D', Math.round(s.rod * 2.28) + ' steps'], ['Boron', Math.round(s.boron) + ' ppm'], ['Avg fuel temp', Math.round(s.Tfuel) + ' °C'], ['Core heat', Math.round(s.Qcore) + ' MW']] },
  pzr: { name: 'Pressurizer', tag: 'PZR', sym: 'A tall capsule joined to the hot leg by the surge line. The zigzag at the bottom is the electric heater bank (it glows when energized). The line entering the top is spray.', role: 'The only place in the primary loop with a steam bubble. Heaters boil water to raise pressure; spray condenses steam to lower it. Holding 15.5 MPa keeps the 326 °C coolant well below boiling.', live: s => [['Pressure', s.P.toFixed(2) + ' MPa'], ['Level', s.Lp.toFixed(0) + ' %'], ['Heaters', Math.round(s.htr * 100) + ' %'], ['Spray', Math.round(s.sprayEff * 100) + ' %'], ['Control', s.pzrAuto ? 'AUTO' : 'MANUAL']] },
  sg: { name: 'Steam generator', tag: 'SG', sym: 'A U-tube heat exchanger. Primary water enters the channel head on one side, runs up and back through thousands of U-tubes, and leaves from the other side. Feedwater surrounds the tubes and boils; steam leaves from the dome.', role: 'The boundary between the radioactive primary loop and the clean secondary loop. It turns reactor heat into steam at about 7 MPa. Drawn as one unit here; the real plant has four.', live: s => [['Heat transferred', Math.round(s.Qsg) + ' MW'], ['Steam pressure', s.Psg.toFixed(2) + ' MPa'], ['Level (narrow range)', s.Ldisp.toFixed(0) + ' %'], ['Steam flow', Math.round(s.Sout / 30) + ' %'], ['Feed flow', Math.round(s.feed * 100) + ' %']] },
  rcp: { name: 'Reactor coolant pumps', tag: 'RCP-A/B/C/D', sym: 'Centrifugal pump: a circle with a triangle pointing the way the water leaves. The small lamp is red when running and green when stopped, which is the US control-board convention.', role: 'Four 6 MW pumps push about 18,000 kg/s through the core. Each has a heavy flywheel so flow coasts down slowly if power is lost, giving the reactor time to trip.', live: s => [['RCS flow', Math.round(s.F * 100) + ' %'], ['Pumps running', s.pumpOn.map((o, i) => o ? 'ABCD'[i] : '·').join(' ')], ['DNBR', s.dnbr.toFixed(2)], ['Pump heat', Math.round(5 * s.pumpSp.reduce((a, b) => a + b, 0)) + ' MW']] },
  porv: { name: 'Power-operated relief valve', tag: 'PORV', sym: 'Valve with a solenoid actuator (the box marked S). On the control board its lamp shows the solenoid command, not the actual disc position.', role: 'Opens at 16.2 MPa to vent pressurizer steam into the relief tank and recloses at 16.0 MPa. If it sticks open it becomes a small loss-of-coolant accident.', live: s => [['Solenoid command', s.porvCmd ? 'OPEN' : 'CLOSED'], ['Tailpipe temp (TT-463)', Math.round(s.Ttp) + ' °C'], ['Steam flowing', s.porvFlow ? 'YES' : 'no']] },
  block: { name: 'PORV block valve', tag: 'MOV-8000', sym: 'Gate valve with an electric motor operator (the circle marked M on the stem).', role: 'Isolates the PORV line. Closing it is the fix for a leaking or stuck-open PORV.', live: s => [['Position', s.block ? 'OPEN' : 'CLOSED']] },
  spray: { name: 'Pressurizer spray valve', tag: 'PCV-455B', sym: 'Control valve with a diaphragm actuator (the dome on the stem). The dashed purple line is the control signal from pressure transmitter PT-455.', role: 'Sends cooler cold-leg water to a nozzle in the pressurizer top, condensing steam and lowering pressure. The reactor coolant pumps provide the driving pressure, so spray needs them running.', live: s => [['Demand', Math.round(s.spray * 100) + ' %'], ['Effective', Math.round(s.sprayEff * 100) + ' %']] },
  prt: { name: 'Pressurizer relief tank', tag: 'PRT', sym: 'Horizontal tank.', role: 'A partly water-filled tank that condenses steam discharged by the PORV and safety valves. Rising tailpipe temperature upstream of it means a relief valve is passing steam.', live: s => [['Inlet temperature', Math.round(s.Ttp) + ' °C']] },
  hpi: { name: 'High-pressure injection pump', tag: 'HPI', sym: 'Centrifugal pump feeding through a check valve into the cold leg.', role: 'Part of the emergency core cooling system. Pumps borated water from the RWST into the cold leg when safety injection actuates (pressurizer pressure below 12.8 MPa). Its flow falls as RCS pressure rises toward its shutoff head.', live: s => [['Safety injection', s.siActive ? 'INJECTING' : s.siMode === 'off' ? 'BLOCKED' : 'ARMED'], ['Flow', Math.round(s.siFlow * 100) + ' %'], ['RCS inventory', (s.I * 100).toFixed(1) + ' %']] },
  chk: { name: 'Check valve', tag: 'CV-8948', sym: 'A filled triangle with a bar across its tip: flow can pass only in the direction the triangle points.', role: 'Stops reactor coolant from back-flowing into the injection line when safety injection is idle.', live: s => [['Forward flow', s.siFlow > 0 ? 'YES' : 'no']] },
  rwst: { name: 'Refueling water storage tank', tag: 'RWST', sym: 'Storage tank.', role: 'About 1.5 million litres of water borated to roughly 2000 ppm. It is the source for safety injection, so every litre it injects also adds negative reactivity.', live: s => [['Boron in RCS', Math.round(s.boron) + ' ppm']] },
  msiv: { name: 'Main steam isolation valve', tag: 'MSIV', sym: 'Gate valve with a piston actuator (the rectangle on the stem).', role: 'A fast-closing valve that isolates a steam generator if a steam line breaks. It stays open in this trainer.', live: s => [['Position', 'OPEN'], ['Steam flow', Math.round(s.Sout / 30) + ' %']] },
  relief: { name: 'SG safety / relief valve', tag: 'PSV-5xx', sym: 'Relief valve: valve body with a spring (the zigzag) holding it shut. It vents straight to the atmosphere.', role: 'Lifts when steam pressure passes 8.2 MPa because the turbine and dumps cannot take the steam. You will see a plume above it.', live: s => [['Relieving', s.Srel > 1 ? Math.round(s.Srel) + ' MW' : 'closed'], ['Steam pressure', s.Psg.toFixed(2) + ' MPa']] },
  dump: { name: 'Steam dump valves', tag: 'PCV-507', sym: 'Control valve with a diaphragm actuator. The dashed signal line comes from steam pressure transmitter PT-514.', role: 'Bypass steam around the turbine straight to the condenser, up to 40% of full flow. They hold steam pressure at no load and remove decay heat after a trip.', live: s => [['Opening', Math.round(s.dump * 100) + ' %'], ['Steam dumped', Math.round(s.Sdump) + ' MW'], ['Mode', s.dumpAuto ? 'AUTO' : 'OFF']] },
  tcv: { name: 'Turbine control valve', tag: 'TCV', sym: 'Control valve with a hydraulic piston actuator.', role: 'Sets how much steam the turbine takes. That sets electrical output and, in a PWR, how hard the reactor has to work: the reactor follows the turbine.', live: s => [['Valve position', (s.tv * 100).toFixed(1) + ' %'], ['Steam to turbine', Math.round(s.Sturb) + ' MW']] },
  turbine: { name: 'Main turbine', tag: 'HP/LP', sym: 'A trapezoid that widens in the flow direction, because steam expands as it passes the high- and low-pressure blade stages.', role: 'Turns steam energy into shaft rotation at 3600 rpm, which is 60 Hz for a two-pole generator.', live: s => [['Speed', Math.round(s.rpm) + ' rpm'], ['Status', s.turbTrip ? 'TRIPPED' : s.breaker ? 'ON LINE' : 'OFF LINE'], ['Isentropic efficiency', Math.round(s.lab.etaT * 100) + ' %'], ['Exhaust quality', s.cyc ? s.cyc.x6.toFixed(3) : '—'], ['Cycle efficiency', s.cyc ? (s.cyc.eta * 100).toFixed(1) + ' %' : '—']] },
  generator: { name: 'Generator & main transformer', tag: 'GEN', sym: 'Circle with G is the generator. The square is the generator breaker (filled when closed). The two overlapping circles are the step-up transformer.', role: 'Sends about 1000 MWe to the 345 kV grid. The breaker may only close when speed and phase match the grid.', live: s => [['Output', Math.round(s.MWe) + ' MWe'], ['Breaker', s.breaker ? 'CLOSED' : 'OPEN'], ['Net efficiency', s.Qcore > 100 ? (100 * s.MWe / s.Qcore).toFixed(1) + ' %' : '—']] },
  condenser: { name: 'Main condenser', tag: 'COND', sym: 'Shell-and-tube heat exchanger. The horizontal lines are cooling-water tubes; the small box underneath is the hotwell where condensate collects.', role: 'Condenses turbine exhaust under deep vacuum (about 5 kPa absolute). The vacuum is what makes the turbine efficient. Roughly two-thirds of the reactor heat leaves the plant here.', live: s => [['Pressure', s.Pc.toFixed(2) + ' kPa abs'], ['Saturation temp', (s.cyc ? s.cyc.Tc : 0).toFixed(1) + ' °C'], ['Cooling water rise', s.cwRise.toFixed(1) + ' °C'], ['Heat rejected', Math.round(s.Qcond) + ' MW']] },
  cp: { name: 'Condensate pump', tag: 'CP', sym: 'Centrifugal pump.', role: 'Lifts water from the hotwell and pushes it through the feedwater heaters toward the main feed pump.', live: s => [['Running', s.fwPump ? 'YES' : 'no']] },
  fwh: { name: 'Feedwater heater', tag: 'FWH', sym: 'Heat exchanger: a circle with a zigzag tube through it.', role: 'Preheats feedwater with steam bled from the turbine. Warmer feedwater means less fuel spent on heating water, so the cycle is more efficient.', live: s => [['Feed flow', Math.round(s.feedMain * 100) + ' %']] },
  mfp: { name: 'Main feedwater pump', tag: 'MFP', sym: 'Centrifugal pump.', role: 'Delivers about 1,650 kg/s of feedwater to the steam generators at around 8 MPa. Without it, steam generator water lasts well under a minute at full power.', live: s => [['Status', s.fwPump ? 'RUNNING' : s.fwLocked ? 'TRIPPED · LOCKED OUT' : 'STOPPED'], ['Flow', Math.round(s.feedMain * 100) + ' %']] },
  fcv: { name: 'Feedwater control valve', tag: 'FCV-510', sym: 'Control valve with diaphragm actuator. The dashed purple signal line from level transmitter LT-517 is its controller input.', role: 'In AUTO it matches feed flow to steam flow and trims on SG level, holding level near 50%.', live: s => [['Position', Math.round(s.fv * 100) + ' %'], ['Mode', s.fwAuto ? 'AUTO' : 'MANUAL'], ['SG level', s.Ldisp.toFixed(0) + ' %']] },
  afw: { name: 'Auxiliary feedwater pump', tag: 'AFW', sym: 'Centrifugal pump fed from the condensate storage tank.', role: 'Safety-grade backup feed. Starts automatically on low SG level. It carries decay heat, about 15% of full feed here, but cannot support power operation.', live: s => [['Status', s.afw ? 'RUNNING' : s.afwFail ? 'AUTO-START FAILED' : 'STANDBY'], ['Flow', Math.round(s.afwFlow * 100) + ' %']] },
  cst: { name: 'Condensate storage tank', tag: 'CST', sym: 'Storage tank.', role: 'Clean water supply for auxiliary feedwater.', live: s => [] },
  cwp: { name: 'Circulating water pumps', tag: 'CWP', sym: 'Centrifugal pump.', role: 'Move roughly 50 m³ of cooling water per second through the condenser tubes and up to the cooling tower.', live: s => [['Status', s.cw ? 'RUNNING' : 'STOPPED'], ['Condenser', s.Pc.toFixed(1) + ' kPa']] },
  tower: { name: 'Natural-draft cooling tower', tag: 'CT', sym: 'A hyperbolic shell. Warm water is sprayed inside and falls through rising air.', role: 'Rejects condenser heat to the air, mostly by evaporation. The plume is clean water vapor.', live: s => [['Heat to air', Math.round(Math.max(0, s.Sturb - s.MWe + s.Sdump)) + ' MW']] },
  edg: { name: 'Emergency diesel generators', tag: 'EDG-A / EDG-B', sym: 'Not on the P&ID. In the 3D model: two separate buildings with exhaust stacks; on the Redundancy board: G circles feeding safety buses A and B.', role: 'Standby power for the two safety buses. If both offsite lines are lost they start in about 10 seconds and run the safety injection pumps, motor-driven auxiliary feed pumps and backup pressurizer heaters on their own bus. Either diesel alone can cool the core.',
    live: s => [['EDG-A', s.red.edgRun[0] ? 'running' : !s.red.edg[0] || s.sbo ? 'failed' : s.red.lop ? 'starting' : 'standby'], ['EDG-B', s.red.edgRun[1] ? 'running' : !s.red.edg[1] || s.sbo ? 'failed' : s.red.lop ? 'starting' : 'standby'], ['Offsite power', s.red.offsite ? 'available' : 'LOST'], ['Safety bus A', s.red.busA ? 'energised' : 'dead'], ['Safety bus B', s.red.busB ? 'energised' : 'dead']] },
  rps: { name: 'Reactor protection system', tag: 'RPS · channels I–IV', sym: 'Not on the P&ID. In the 3D model: four cabinets with lamps (green in service, red tripped, amber bypassed); on the Redundancy board: the 2-out-of-4 logic diagram.', role: 'Every trip parameter is measured by four independent channels. When two agree that a limit is crossed, the reactor trip breakers open and every control rod drops by gravity. One faulty channel can neither cause a false trip nor block a real one.',
    live: s => [['Channels', s.red.ch.map((c, i) => ['I', 'II', 'III', 'IV'][i] + ': ' + (c === 'ok' ? 'in service' : c === 'trip' ? 'tripped' : 'bypassed')).join(' · ')], ['Trip signal', rpsCause(s) || 'none'], ['Reactor', s.trip ? 'tripped' : 'not tripped']] },
  'sys-primary': { name: 'Primary coolant loop', tag: 'RCS · system', sym: 'Thick red line: hot leg, from the reactor to the steam generator. Blue line: cold leg, back to the reactor through the coolant pumps. The short red line up to the pressurizer is the surge line.', role: 'A closed, pressurized water loop carrying 3000 MW from the core to the steam generator. About 18,000 kg/s circulate at 15.5 MPa.', live: s => [['T-hot', s.Thot.toFixed(1) + ' °C'], ['T-cold', s.Tcold.toFixed(1) + ' °C'], ['Tavg', s.Tavg.toFixed(1) + ' °C'], ['Flow', Math.round(s.F * 100) + ' %'], ['Pressure', s.P.toFixed(2) + ' MPa']] },
  'sys-steam': { name: 'Main steam system', tag: 'MS · system', sym: 'Grey lines carry steam from the steam generator to the turbine, the steam dumps and the relief valves. The wide grey duct is the turbine exhaust going down into the condenser.', role: 'Delivers about 1,400 kg/s of saturated steam at roughly 6.8 MPa to the turbine at full power.', live: s => [['Steam pressure', s.Psg.toFixed(2) + ' MPa'], ['Steam flow', Math.round(s.Sout / 30) + ' %'], ['To turbine', Math.round(s.Sturb) + ' MW'], ['Dumped', Math.round(s.Sdump) + ' MW']] },
  'sys-feed': { name: 'Condensate & feedwater system', tag: 'FW · system', sym: 'Teal lines: condensate from the hotwell through the condensate pump, feedwater heater and main feed pump to the steam generator. The thinner teal line is auxiliary feed from the storage tank.', role: 'Returns the condensed water to the steam generator, preheated by steam bled from the turbine.', live: s => [['Feed flow', Math.round(s.feed * 100) + ' %'], ['Feed temperature', s.cyc ? Math.round(s.cyc.Tfeed) + ' °C' : '—'], ['SG level', Math.round(s.Ldisp) + ' %']] },
  'sys-cw': { name: 'Circulating water system', tag: 'CW · system', sym: 'Green lines: cool water from the tower basin through the circulating water pumps into the condenser tubes, then warm water back up to the tower.', role: 'Carries the plant’s rejected heat, about 2000 MW, from the condenser to the cooling tower.', live: s => [['Water in', s.lab.cwT + ' °C'], ['Water out', (s.lab.cwT + s.cwRise).toFixed(1) + ' °C'], ['Pumps', s.cw ? s.lab.cwN + ' of 3' : 'stopped']] }
};
const PIPE_SYS = { hot: 'sys-primary', cold: 'sys-primary', surge: 'sys-primary', spray: 'spray', porvl: 'porv', si: 'hpi', ms1: 'sys-steam', ms2: 'sys-steam', rel: 'relief', dmp: 'dump', exh: 'sys-steam', fw: 'sys-feed', afwl: 'afw', cws: 'sys-cw', cwr: 'sys-cw', shaft: 'turbine', el1: 'generator', el2: 'generator', el3: 'generator' };
const INST = {
  'NI-001': { name: 'Excore neutron detector', meas: 'Neutron flux, i.e. reactor power. N is a user-assigned first letter, here neutron flux.', get: s => pctS(s) },
  'TT-410': { name: 'Hot leg temperature', meas: 'Coolant temperature leaving the core.', get: s => s.Thot.toFixed(1) + ' °C' },
  'TT-420': { name: 'Cold leg temperature', meas: 'Coolant temperature returning to the core.', get: s => s.Tcold.toFixed(1) + ' °C' },
  'PT-455': { name: 'Pressurizer pressure', meas: 'Primary system pressure. Feeds the heater and spray controllers and the high/low pressure trips.', get: s => s.P.toFixed(2) + ' MPa' },
  'LT-459': { name: 'Pressurizer level', meas: 'Water level in the pressurizer. Steam voids elsewhere in the loop can push it up even while coolant is being lost.', get: s => s.Lp.toFixed(0) + ' %' },
  'FT-414': { name: 'RCS flow', meas: 'Reactor coolant flow as a percentage of four-pump flow. Feeds the low-flow trip.', get: s => Math.round(s.F * 100) + ' %' },
  'TT-463': { name: 'PORV tailpipe temperature', meas: 'Temperature of the pipe downstream of the PORV. Near 45 °C when the valve is shut. Hot means steam is passing, whatever the valve lamp says.', get: s => Math.round(s.Ttp) + ' °C' },
  'PT-514': { name: 'Main steam pressure', meas: 'Steam generator pressure. Feeds the steam dump controller.', get: s => s.Psg.toFixed(2) + ' MPa' },
  'LT-517': { name: 'SG narrow-range level', meas: 'Steam generator water level. Feeds the feedwater controller and the low-low level trip. It shrinks and swells with steam flow.', get: s => s.Ldisp.toFixed(0) + ' %' },
  'FT-510': { name: 'Feedwater flow', meas: 'Total feed flow to the steam generator (main plus auxiliary).', get: s => Math.round(s.feed * 100) + ' %' },
  'ST-600': { name: 'Turbine speed', meas: 'Shaft speed; 3600 rpm is 60 Hz. Overspeed trips the turbine at 3960 rpm.', get: s => Math.round(s.rpm) + ' rpm' },
  'JT-700': { name: 'Generator output', meas: 'Gross electrical power to the grid. J is the ISA first letter for power.', get: s => Math.round(s.MWe) + ' MWe' },
  'PT-800': { name: 'Condenser pressure', meas: 'Absolute pressure in the condenser shell. Above 25 kPa the turbine trips on low vacuum.', get: s => s.Pc.toFixed(1) + ' kPa' }
};

/* =====================================================================
   P&ID drawing
   ===================================================================== */
const PZR_D = 'M250,95 A25,25 0 0 1 300,95 V193 A25,25 0 0 1 250,193 Z';
const SG_D = 'M410,480 V250 L395,222 V115 A55,25 0 0 1 505,115 V222 L490,250 V480 Z';
const TOWER_D = 'M1075,545 Q1112,462 1092,378 L1188,378 Q1168,462 1205,545 Z';
const PIPES = [
  ['hot', 'p-hot', 'M200,250 H350 V560 H425 V505', 'rcs'],
  ['cold', 'p-cold', 'M475,505 V600 H230 V320 H200', 'rcs'],
  ['surge', 'p-hot thin', 'M275,218 V250', 'surge'],
  ['spray', 'p-cold thin', 'M230,600 H60 V55 H262 V76', 'spray'],
  ['porvl', 'p-steam thin', 'M288,76 V40 H395', 'porv'],
  ['si', 'p-si thin', 'M170,705 H380 V600', 'si'],
  ['ms1', 'p-steam', 'M505,130 H730', 'steam'],
  ['ms2', 'p-steam', 'M730,130 H820', 'turb'],
  ['rel', 'p-steam thin', 'M640,130 V70', 'rel'],
  ['dmp', 'p-steam thin', 'M730,130 V300 H800', 'dump'],
  ['exh', 'p-steam wide', 'M890,168 V260', 'turb'],
  ['fw', 'p-feed', 'M890,405 V560 H545 V200 H505', 'feed'],
  ['afwl', 'p-feed thin', 'M915,640 H545 V560', 'afw'],
  ['cws', 'p-cw', 'M1140,545 V600 H1000 V340 H980', 'cw'],
  ['cwr', 'p-cw', 'M980,290 H1040 V460 H1083', 'cw'],
  ['shaft', 'p-shaft', 'M960,130 H1016', null],
  ['el1', 'p-elec', 'M1084,130 H1108', 'elec'],
  ['el2', 'p-elec', 'M1122,130 H1147', 'elec'],
  ['el3', 'p-elec', 'M1185,130 H1232', 'elec']
];
const compOpen = (id, name) => `<g class="comp" data-comp="${id}" tabindex="0" role="button" aria-label="${name}">`;

function pumpSym(x, y, id, dir, label, name, lblDy = 32) {
  const tri = dir === 'left' ? `M${x + 7},${y - 9} L${x - 11},${y} L${x + 7},${y + 9} Z` : `M${x - 7},${y - 9} L${x + 11},${y} L${x - 7},${y + 9} Z`;
  return compOpen(id, name) + `<circle class="hit" cx="${x}" cy="${y}" r="26"/>
    <circle class="sym" cx="${x}" cy="${y}" r="16"/><circle class="spin" id="spin-${id}" cx="${x}" cy="${y}" r="12"/>
    <path class="tri" d="${tri}"/><circle class="lamp-off" id="lamp-${id}" cx="${x + 15}" cy="${y - 15}" r="4.5"/>
    <text class="lbl" x="${x}" y="${y + lblDy}" text-anchor="middle">${label}</text></g>`;
}
function valveSym(x, y, id, o) {
  const v = o.vert;
  const body = v ? `M${x - 7},${y - 10} L${x + 7},${y + 10} L${x - 7},${y + 10} L${x + 7},${y - 10} Z`
                 : `M${x - 10},${y - 7} L${x + 10},${y + 7} L${x + 10},${y - 7} L${x - 10},${y + 7} Z`;
  let act = '';
  const sx = v ? x - 8 : x, sy = v ? y : y - 8, ex = v ? x - 17 : x, ey = v ? y : y - 17;
  if (o.act) act += `<line class="stem" x1="${sx}" y1="${sy}" x2="${ex}" y2="${ey}"/>`;
  if (o.act === 'dia') act += v ? `<path class="sym" d="M${ex},${ey - 9} A9,9 0 0 0 ${ex},${ey + 9} Z"/>` : `<path class="sym" d="M${ex - 9},${ey} A9,9 0 0 1 ${ex + 9},${ey} Z"/>`;
  if (o.act === 'mo') act += `<circle class="sym" cx="${ex}" cy="${ey - 7}" r="7.5"/><text class="act-t" x="${ex}" y="${ey - 3.8}" text-anchor="middle">M</text>`;
  if (o.act === 'sol') act += `<rect class="sym" x="${ex - 7}" y="${ey - 13}" width="14" height="13"/><text class="act-t" x="${ex}" y="${ey - 3.5}" text-anchor="middle">S</text>`;
  if (o.act === 'pist') act += `<rect class="sym" x="${ex - 9}" y="${ey - 8}" width="18" height="8"/>`;
  if (o.act === 'spring') act = `<path class="stem" fill="none" d="M${x - 8},${y} l-2,-5 l-3,10 l-3,-10 l-3,10 l-2,-5"/>`;
  const lbl = o.label ? `<text class="lbl-s" x="${o.lx}" y="${o.ly}" text-anchor="${o.la || 'middle'}">${o.label}</text>` : '';
  return compOpen(id, o.name) + `<rect class="hit" x="${x - 24}" y="${y - 30}" width="48" height="50"/>${act}
    <path class="sym vbody" id="vb-${id}" d="${body}" fill-opacity="0.1"/>${lbl}</g>`;
}
function bubble(x, y, tag, num, lead, val) {
  const id = tag + '-' + num;
  const ld = lead ? `<path class="lead" d="${lead}"/>` : '';
  return `<g class="comp inst" data-comp="${id}" tabindex="0" role="button" aria-label="Instrument ${id}">${ld}
    <circle class="hit" cx="${x}" cy="${y}" r="22"/><circle class="sym bub" cx="${x}" cy="${y}" r="17"/>
    <line class="bubline" x1="${x - 17}" y1="${y}" x2="${x + 17}" y2="${y}"/>
    <text class="btag" x="${x}" y="${y - 4}" text-anchor="middle">${tag}</text>
    <text class="bnum" x="${x}" y="${y + 12}" text-anchor="middle">${num}</text>
    <text class="val" id="val-${id}" x="${val[0]}" y="${val[1]}" text-anchor="${val[2] || 'start'}"></text></g>`;
}

function buildPID() {
  const o = [];
  o.push(`<defs>
    <pattern id="grid" width="20" height="20" patternUnits="userSpaceOnUse"><path d="M20 0H0V20" fill="none" stroke="#16212a" stroke-width="1"/></pattern>
    <radialGradient id="glowG" cx="50%" cy="50%" r="50%"><stop offset="0%" stop-color="#a8dcff" stop-opacity=".95"/><stop offset="55%" stop-color="#3f9cff" stop-opacity=".5"/><stop offset="100%" stop-color="#3f9cff" stop-opacity="0"/></radialGradient>
    <clipPath id="clipPzr"><path d="${PZR_D}"/></clipPath><clipPath id="clipSG"><path d="${SG_D}"/></clipPath>
  </defs>
  <rect class="pid-bg" width="1280" height="730"/><rect class="pid-gridfill" width="1280" height="730"/>
  <rect class="contain" x="20" y="14" width="600" height="658" rx="36"/>
  <text class="lbl" x="36" y="660">Containment</text>`);
  // pipes + flow overlays
  for (const [id, cls, d] of PIPES) o.push(`<path class="pipe ${cls}" id="pp-${id}" d="${d}"/>`);
  for (const [id, cls, d, fk] of PIPES) if (fk) {
    const extra = cls.includes('thin') ? ' thin' : cls.includes('wide') ? ' wide' : '';
    o.push(`<path class="flow${extra}${fk === 'elec' ? ' dark' : ''}" data-flow="${fk}" d="${d}"/>`);
  }
  // wide invisible strokes so pipes can be clicked as system sections
  for (const [id, , d] of PIPES) o.push(`<path class="pipehit" data-comp="${PIPE_SYS[id]}" d="${d}"><title>${(COMP[PIPE_SYS[id]] || {}).name || ''}</title></path>`);
  // signal lines (dashed, ISA electronic signal)
  o.push(`<path class="sig" d="M580,317 V520 H665 V538"/><path class="sig" d="M225,103 V24 H180 V29"/><path class="sig" d="M577,98 H700 V215 H708"/>`);
  // pipe labels
  o.push(`<text class="lbl-s" x="300" y="272" text-anchor="middle">Hot leg</text><text class="lbl-s" x="400" y="592" text-anchor="middle">Cold leg</text>
    <text class="lbl-s" x="580" y="152" text-anchor="middle">Main steam</text><text class="lbl-s" x="582" y="552" text-anchor="middle">Feedwater</text>`);

  // Reactor vessel
  let rpv = compOpen('rpv', 'Reactor pressure vessel') + `<rect class="hit" x="74" y="96" width="132" height="430"/>
    <path class="sym" d="M80,190 A60,50 0 0 1 200,190 V470 A60,50 0 0 1 80,470 Z"/>
    <path class="water" d="M82,190 A58,48 0 0 1 198,190 V470 A58,48 0 0 1 82,470 Z" opacity=".35"/>
    <path class="stem" d="M80,190 H200"/><rect class="barrel" x="97" y="322" width="86" height="146"/>`;
  for (let i = 0; i < 6; i++) rpv += `<rect class="fuel" id="fuel${i}" x="${103 + i * 13}" y="330" width="9" height="130" rx="1.5" fill="#6b7a86"/>`;
  rpv += `<ellipse id="glow" cx="140" cy="395" rx="62" ry="96" fill="url(#glowG)" opacity="0"/>`;
  for (let i = 0; i < 5; i++) { const x = 114 + i * 13; rpv += `<rect class="crdm" x="${x - 3}" y="100" width="6" height="44"/><line class="rod" id="rod${i}" x1="${x}" y1="150" x2="${x}" y2="460"/>`; }
  rpv += `<text class="lbl" x="140" y="542" text-anchor="middle">Reactor vessel</text></g>`;
  o.push(rpv);

  // Pressurizer
  o.push(compOpen('pzr', 'Pressurizer') + `<rect class="hit" x="244" y="64" width="62" height="160"/>
    <path class="sym" d="${PZR_D}"/><path class="steamspace" d="${PZR_D}" opacity=".9"/>
    <rect class="water" id="pzrWater" x="248" y="120" width="54" height="100" clip-path="url(#clipPzr)"/>
    <path class="htr" id="pzrHtr" d="M256,206 l4,-7 l4,7 l4,-7 l4,7 l4,-7 l4,7 l4,-7 l4,7 l4,-7 l4,7"/>
    <path class="spraynoz" id="sprayFan" d="M262,80 l-7,11 M262,80 l0,12 M262,80 l7,11" opacity="0"/>
    <path d="${PZR_D}" fill="none" class="sym" style="fill:none"/>
    <text class="lbl" x="275" y="112" text-anchor="middle">PZR</text></g>`);

  // Steam generator
  let sg = compOpen('sg', 'Steam generator') + `<rect class="hit" x="390" y="86" width="120" height="430"/>
    <path class="sym" d="${SG_D}"/><path class="steamspace" d="${SG_D}"/>
    <rect class="water" id="sgWater" x="393" y="190" width="114" height="300" clip-path="url(#clipSG)"/>`;
  for (let k = 0; k < 4; k++) { const xl = 420 + k * 6, xr = 480 - k * 6, r = (xr - xl) / 2, top = 262 + k * 12; sg += `<path class="tube" d="M${xl},480 V${top + r} A${r},${r} 0 0 1 ${xr},${top + r} V480"/>`; }
  sg += `<path class="sym" d="${SG_D}" style="fill:none"/><path class="sym" d="M410,480 A40,32 0 0 0 490,480 Z"/><path class="stem" d="M450,480 V512 M410,480 H490"/>
    <path class="stem" fill="none" d="M410,138 l10,7 l10,-7 l10,7 l10,-7 l10,7 l10,-7 l10,7 l10,-7"/>
    <text class="lbl" x="450" y="166" text-anchor="middle">Steam gen. ×4</text></g>`;
  o.push(sg);

  // Valves & components on primary side
  o.push(valveSym(180, 55, 'spray', { act: 'dia', label: 'Spray', lx: 180, ly: 77, name: 'Pressurizer spray valve' }));
  o.push(valveSym(310, 40, 'block', { act: 'mo', label: 'Block', lx: 310, ly: 63, name: 'PORV block valve' }));
  o.push(valveSym(345, 40, 'porv', { act: 'sol', label: 'PORV', lx: 345, ly: 63, name: 'Power-operated relief valve' }));
  o.push(compOpen('prt', 'Pressurizer relief tank') + `<rect class="hit" x="392" y="22" width="96" height="36"/><rect class="sym" x="395" y="27" width="90" height="26" rx="13"/><text class="lbl-s" x="440" y="44" text-anchor="middle">PRT</text></g>`);
  o.push(pumpSym(330, 600, 'rcp', 'left', 'RCP ×4', 'Reactor coolant pumps', 34));
  o.push(pumpSym(270, 705, 'hpi', 'right', '', 'High-pressure injection pump'));
  o.push(`<text class="lbl-s" x="270" y="684" text-anchor="middle">HPI ×2</text>`);
  o.push(compOpen('chk', 'Check valve') + `<rect class="hit" x="366" y="636" width="28" height="30"/><path class="stem" d="M372,643 H388"/><path class="vbody" d="M373,658 L387,658 L380,645 Z"/></g>`);
  o.push(compOpen('rwst', 'Refueling water storage tank') + `<rect class="hit" x="86" y="684" width="88" height="42"/><rect class="sym" x="90" y="688" width="80" height="34" rx="6"/><text class="lbl-s" x="130" y="710" text-anchor="middle">RWST</text></g>`);

  // Secondary side
  o.push(valveSym(640, 95, 'relief', { vert: true, act: 'spring', label: 'SG relief', lx: 652, ly: 84, la: 'start', name: 'Steam generator safety relief valve' }));
  o.push(`<path class="stem" fill="none" d="M633,70 L640,62 L647,70"/>`);
  o.push(valveSym(682, 130, 'msiv', { act: 'pist', label: 'MSIV', lx: 682, ly: 154, name: 'Main steam isolation valve' }));
  o.push(valveSym(782, 130, 'tcv', { act: 'pist', label: 'TCV', lx: 782, ly: 154, name: 'Turbine control valve' }));
  o.push(valveSym(730, 215, 'dump', { vert: true, act: 'dia', label: 'Steam dump', lx: 742, ly: 219, la: 'start', name: 'Steam dump valves' }));
  let tb = compOpen('turbine', 'Main turbine') + `<rect class="hit" x="816" y="72" width="148" height="116"/><path class="sym" d="M820,110 L960,75 L960,185 L820,150 Z"/>`;
  for (let i = 0; i < 6; i++) { const x = 838 + i * 22, h = 20 + (x - 820) / 140 * 35 - 7; tb += `<line class="blade" x1="${x}" y1="${130 - h}" x2="${x}" y2="${130 + h}"/>`; }
  tb += `<text class="lbl" x="928" y="206" text-anchor="middle">Turbine</text></g>`;
  o.push(tb);
  o.push(compOpen('generator', 'Generator and breaker') + `<rect class="hit" x="1012" y="92" width="226" height="100"/>
    <circle class="sym" cx="1050" cy="130" r="34"/><circle class="spin" id="spin-gen" cx="1050" cy="130" r="27"/>
    <text class="gtext" x="1050" y="138" text-anchor="middle">G</text>
    <rect class="sym" id="brk" x="1108" y="123" width="14" height="14"/>
    <circle class="sym" cx="1159" cy="130" r="11" style="fill:none"/><circle class="sym" cx="1174" cy="130" r="11" style="fill:none"/>
    <path class="wire" d="M1235,162 L1245,100 L1255,162 M1238,146 H1252 M1241,126 H1249 M1231,108 H1259"/>
    <text class="lbl" x="1050" y="186" text-anchor="middle">Generator</text><text class="lbl-s" x="1115" y="157" text-anchor="middle">Bkr</text>
    <text class="lbl-s" x="1166" y="157" text-anchor="middle">Xfmr</text><text class="lbl-s" x="1245" y="180" text-anchor="middle">345 kV</text></g>`);
  o.push(compOpen('condenser', 'Main condenser') + `<rect class="hit" x="796" y="256" width="188" height="154"/>
    <rect class="sym" x="800" y="260" width="180" height="120" rx="8"/>
    <path class="ctube" d="M815,298 H965 M815,313 H965 M815,328 H965 M815,343 H965"/>
    <rect class="sym" x="860" y="380" width="60" height="26"/><rect class="water" x="862" y="390" width="56" height="14"/>
    <text class="lbl" x="812" y="282">Condenser</text></g>`);
  o.push(pumpSym(850, 560, 'cp', 'left', 'CP', 'Condensate pump'));
  o.push(compOpen('fwh', 'Feedwater heater') + `<circle class="hit" cx="790" cy="560" r="24"/><circle class="sym" cx="790" cy="560" r="15"/><path class="stem" fill="none" d="M775,560 l5,-8 l5,16 l5,-16 l5,16 l5,-16 l5,8"/><text class="lbl" x="790" y="592" text-anchor="middle">FWH</text></g>`);
  o.push(pumpSym(725, 560, 'mfp', 'left', 'MFP ×2', 'Main feedwater pump'));
  o.push(valveSym(665, 560, 'fcv', { act: 'dia', label: 'FCV', lx: 665, ly: 584, name: 'Feedwater control valve' }));
  o.push(pumpSym(760, 640, 'afw', 'left', 'AFW ×3', 'Auxiliary feedwater pump'));
  o.push(compOpen('cst', 'Condensate storage tank') + `<rect class="hit" x="911" y="608" width="58" height="58"/><rect class="sym" x="915" y="612" width="50" height="50" rx="4"/><text class="lbl-s" x="940" y="642" text-anchor="middle">CST</text></g>`);
  o.push(pumpSym(1070, 600, 'cwp', 'left', 'CW pumps ×3', 'Circulating water pumps'));
  o.push(compOpen('tower', 'Cooling tower') + `<rect class="hit" x="1066" y="372" width="146" height="178"/><path class="sym" d="${TOWER_D}"/>
    <path class="stem" d="M1066,545 H1214"/><path class="ctube" d="M1095,470 H1185" stroke-dasharray="3 5"/>
    <text class="lbl" x="1140" y="508" text-anchor="middle">Cooling</text><text class="lbl" x="1140" y="524" text-anchor="middle">tower</text></g>`);
  o.push(`<g id="plumeT"></g><g id="plumeR"></g>`);

  // instrument bubbles
  o.push(bubble(112, 572, 'NI', '001', null, [134, 576]));
  o.push(bubble(322, 222, 'TT', '410', 'M322,239 V250', [343, 214]));
  o.push(bubble(262, 450, 'TT', '420', 'M245,450 H230', [283, 454]));
  o.push(bubble(225, 120, 'PT', '455', 'M242,120 H250', [225, 154, 'middle']));
  o.push(bubble(322, 150, 'LT', '459', 'M305,150 H300', [343, 154]));
  o.push(bubble(430, 632, 'FT', '414', 'M430,615 V600', [451, 636]));
  o.push(bubble(385, 78, 'TT', '463', 'M385,61 V40', [406, 82]));
  o.push(bubble(560, 98, 'PT', '514', 'M560,115 V130', [560, 74, 'middle']));
  o.push(bubble(580, 300, 'LT', '517', 'M563,300 H490', [580, 334, 'middle']));
  o.push(bubble(600, 597, 'FT', '510', 'M600,580 V560', [600, 629, 'middle']));
  o.push(bubble(840, 62, 'ST', '600', 'M840,79 V105', [861, 66]));
  o.push(bubble(1050, 52, 'JT', '700', 'M1050,69 V96', [1071, 56]));
  o.push(bubble(950, 232, 'PT', '800', 'M950,249 V260', [971, 236]));

  $('pid').innerHTML = o.join('');
  // plume puffs
  const pt = $('plumeT'), pr = $('plumeR'), NS = 'http://www.w3.org/2000/svg';
  for (let i = 0; i < 7; i++) { const c = document.createElementNS(NS, 'circle'); c.setAttribute('class', 'puff'); pt.appendChild(c); PUFF_T.push({ el: c, ph: i / 7 }); }
  for (let i = 0; i < 5; i++) { const c = document.createElementNS(NS, 'circle'); c.setAttribute('class', 'puff'); pr.appendChild(c); PUFF_R.push({ el: c, ph: i / 5 }); }
}
const PUFF_T = [], PUFF_R = [];

const LEGEND = [
  ['<circle class="sym" cx="24" cy="17" r="11"/><path class="tri" d="M29,10 L16,17 L29,24 Z"/><circle class="lamp-on" cx="34" cy="7" r="3.5"/>', 'Centrifugal pump', 'Triangle points to the discharge. Lamp: red = running.'],
  ['<path d="M4,17 H44" class="pipe p-steam thin"/><path class="sym vbody" fill-opacity=".1" d="M14,10 L34,24 L34,10 L14,24 Z"/>', 'Valve, open', 'Hollow body. Filled means closed.'],
  ['<path d="M4,17 H44" class="pipe p-steam thin"/><path class="sym vbody" d="M14,10 L34,24 L34,10 L14,24 Z"/>', 'Valve, closed', 'Fill shows how far it is shut.'],
  ['<path d="M4,22 H44" class="pipe p-feed thin"/><line class="stem" x1="24" y1="15" x2="24" y2="8"/><path class="sym" d="M16,8 A8,8 0 0 1 32,8 Z"/><path class="sym vbody" fill-opacity=".1" d="M15,16 L33,28 L33,16 L15,28 Z"/>', 'Control valve', 'Dome = air diaphragm actuator.'],
  ['<path d="M4,23 H44" class="pipe p-steam thin"/><line class="stem" x1="24" y1="16" x2="24" y2="12"/><circle class="sym" cx="24" cy="7" r="6"/><text x="24" y="10" text-anchor="middle" class="act-t">M</text><path class="sym vbody" fill-opacity=".1" d="M15,17 L33,29 L33,17 L15,29 Z"/>', 'Motor-operated valve', 'M = electric motor; S = solenoid.'],
  ['<path d="M24,32 V4" class="pipe p-steam thin"/><path class="stem" fill="none" d="M18,17 l-2,-5 l-3,10 l-3,-10 l-3,10"/><path class="sym vbody" fill-opacity=".1" d="M18,8 L30,26 L18,26 L30,8 Z"/>', 'Relief valve', 'Spring holds it shut until set pressure.'],
  ['<path d="M24,32 V2" class="pipe p-si thin"/><path class="stem" d="M16,10 H32"/><path class="vbody" d="M17,25 L31,25 L24,12 Z"/>', 'Check valve', 'Flow only the way the triangle points.'],
  ['<circle class="sym" cx="24" cy="17" r="12"/><path class="stem" fill="none" d="M12,17 l4,-7 l4,14 l4,-14 l4,14 l4,-14 l4,7"/>', 'Heat exchanger', 'Tube bundle crossing a shell.'],
  ['<circle class="sym bub" cx="24" cy="17" r="13"/><line class="bubline" x1="11" y1="17" x2="37" y2="17"/><text class="btag" x="24" y="14" text-anchor="middle" style="font-size:8px">PT</text><text class="bnum" x="24" y="27" text-anchor="middle" style="font-size:7.5px">455</text>', 'Instrument bubble', 'Line through = on the control board. PT = pressure transmitter.'],
  ['<path class="sig" d="M4,17 H44"/>', 'Signal line', 'Dashed: an electronic control signal, not a pipe.']
];
function buildLegend() {
  const sw = [['--hot', 'Hot leg (primary)'], ['--cold', 'Cold leg (primary)'], ['--steam', 'Steam'], ['--feed', 'Feedwater / condensate'], ['--cw', 'Circulating water'], ['--info', 'Safety injection'], ['--elec', 'Electrical']];
  $('legend').innerHTML = LEGEND.map(([svg, t, d]) => `<div class="lg"><svg viewBox="0 0 48 34" aria-hidden="true">${svg}</svg><div><b>${t}</b>${d}</div></div>`).join('') +
    `<div class="swatches">${sw.map(([v, t]) => `<span><i style="background:var(${v})"></i>${t}</span>`).join('')}<span>White dashes move with flow. Lamps follow US practice: red = running/open, green = stopped/closed.</span></div>`;
}

/* =====================================================================
   Missions
   ===================================================================== */
const LF = [[0, 1], [40, 1], [100, 0.7], [160, 0.7], [220, 0.9], [300, 0.9], [360, 1]];
function demandAt(t, base) {
  for (let i = 1; i < LF.length; i++) if (t <= LF[i][0]) { const [t0, a] = LF[i - 1], [t1, b] = LF[i]; return base * (a + (b - a) * (t - t0) / (t1 - t0)); }
  return base * LF[LF.length - 1][1];
}
const tripAfter = (m, t) => m.flags.tripT != null && m.flags.tripT >= t;

const MISSIONS = [
  { id: 'm1', title: 'Read the Plant', chips: ['P&ID symbols', 'Two-loop PWR'], speed: 1,
    blurb: 'Learn the symbols and follow the heat from fuel to grid.',
    brief: 'Unit 1 is at full power on automatic control. Before you touch anything, learn the board. Click each pulsing symbol on the P&ID and read the explanation that appears below the drawing. New here? Press Guided tour at the top first.',
    setup: () => plantAt(1, 80),
    targets: ['rpv', 'sg', 'pzr', 'rcp', 'turbine', 'condenser', 'fcv'],
    objectives: [
      { id: 'rpv', text: 'Inspect the reactor pressure vessel', check: (s, m) => m.inspected.has('rpv') },
      { id: 'sg', text: 'Inspect the steam generator (where the two loops meet)', check: (s, m) => m.inspected.has('sg') },
      { id: 'pzr', text: 'Inspect the pressurizer', check: (s, m) => m.inspected.has('pzr') },
      { id: 'rcp', text: 'Inspect a pump symbol: the reactor coolant pumps', check: (s, m) => m.inspected.has('rcp') },
      { id: 'tb', text: 'Inspect the turbine', check: (s, m) => m.inspected.has('turbine') },
      { id: 'cd', text: 'Inspect the condenser', check: (s, m) => m.inspected.has('condenser') },
      { id: 'cv', text: 'Inspect a control valve: the feedwater control valve FCV', check: (s, m) => m.inspected.has('fcv') },
      { id: 'in', text: 'Inspect any instrument bubble (a circle tagged like PT-455)', check: (s, m) => [...m.inspected].some(k => INST[k]) }
    ],
    hints: ['Pulsing outlines mark what is left to inspect. The legend button above the diagram explains every symbol.', 'Instrument bubbles are the small circles with two-letter tags. The amber number beside each is its live reading.'],
    lesson: `<p><b>Two loops, one heat path.</b> Fission heats water in the reactor vessel. That primary water is held at 15.5 MPa so it stays liquid at 326 °C. It gives its heat to the secondary loop in the steam generator, then the reactor coolant pumps send it back to the core.</p>
      <p><b>The secondary loop</b> boils at about 7 MPa. Steam spins the turbine and generator, then the condenser turns it back to water under vacuum, and the feedwater pump returns it to the steam generator. Primary and secondary water never mix, which keeps radioactivity out of the turbine hall.</p>
      <p><b>Efficiency.</b> About 3000 MW of heat makes about 1000 MW of electricity. The other two-thirds leaves through the condenser to the cooling tower. That ratio is set by thermodynamics, not by poor engineering.</p>
      <p><b>Reading a P&amp;ID.</b> A piping and instrumentation diagram uses standard ISA-5.1 symbols: circles with triangles are pumps, bow-ties are valves, and tagged circles are instruments. In a tag like PT-455 the first letter is what is measured (Pressure) and the second is what the device does (Transmitter). The number identifies the loop.</p>`,
    debrief: 'You can now trace the heat path and read the symbols the rest of the program uses.' },

  { id: 'm2', title: 'First Criticality', chips: ['Reactivity', 'Startup rate', 'Feedback'], speed: 5,
    blurb: 'Pull rods from a shutdown core to a stable, self-sustaining chain reaction.',
    brief: 'The core is shut down at hot zero power: 292 °C, 1000 ppm boron, all rods in. Withdraw control bank D to bring the reactor critical, then level power off in the 1–5% range. Hold Withdraw to move rods; release to stop.',
    setup: () => plantHZP(),
    objectives: [
      { id: 'w50', text: 'Withdraw control bank D above 114 steps (50%)', check: s => s.rod >= 50 },
      { id: 'crit', text: 'Reach criticality: reactivity ≥ 0 pcm with a positive startup rate', check: s => s.rhoPcm >= 0 && s.sur > 0.05 },
      { id: 'poah', text: 'Raise power into 1–5%, the point of adding heat', check: s => s.n >= 0.01 && s.n <= 0.05 },
      { id: 'lvl', text: 'Level off: 1–5% power, startup rate within ±0.1 DPM', hold: 20, check: s => s.n >= 0.01 && s.n <= 0.05 && Math.abs(s.sur) < 0.1 },
      { id: 'r-sur', kind: 'rule', text: 'Keep startup rate at or below 1 DPM', check: s => s.sur > 1.0 },
      { id: 'r-trip', kind: 'rule', text: 'No reactor trip', check: s => s.trip }
    ],
    hints: ['Use 5× or 20× while far from critical. Watch reactivity in the readouts climb toward 0 pcm.', 'Near critical, withdraw in short bursts and wait. Neutron population keeps rising for a while after the rods stop because of subcritical multiplication.', 'Once power reaches about 1%, fuel heating adds negative reactivity (Doppler). Insert a few steps if the startup rate stays positive.'],
    lesson: `<p><b>k-effective and reactivity.</b> Each fission makes neutrons; k is how many of them go on to cause the next fission. Reactivity ρ = (k − 1)/k is quoted in pcm (per cent mille, 10⁻⁵). Below 0 the chain dies away, at 0 it holds steady, above 0 it grows.</p>
      <p><b>Delayed neutrons make control possible.</b> About 0.65% of neutrons (β) appear seconds after fission instead of instantly. As long as reactivity stays well below β (650 pcm), power grows slowly enough to manage. At ρ ≥ β the reactor is <b>prompt critical</b> and power runs away in milliseconds.</p>
      <p><b>Startup rate</b> is measured in decades per minute (DPM): 1 DPM means power ×10 every minute. It relates to the reactor period τ by SUR = 26.06 / τ. Operators keep it under about 1 DPM; above 5 DPM the protection system trips the reactor on short period.</p>
      <p><b>Point of adding heat.</b> At about 1% power, fission heat starts warming fuel and water. The fuel temperature (Doppler) coefficient and moderator temperature coefficient are both negative, so power levels itself off. That is the built-in stability of a PWR.</p>`,
    debrief: 'You took the reactor from deeply subcritical to a stable chain reaction without outrunning the delayed neutrons.' },

  { id: 'm3', title: 'Power Ascension', chips: ['Reactor follows turbine', 'Synchronizing', 'Power defect'], speed: 5,
    blurb: 'Roll the turbine, sync to the grid and load the unit.',
    brief: 'The reactor is critical at 3% power with steam dumping to the condenser. Roll the turbine to 3600 rpm, synchronize the generator to the grid, then raise load while keeping Tavg on its program.',
    setup: () => plantAt(0.03, 55),
    objectives: [
      { id: 'roll', text: 'Roll the turbine to 3600 rpm', check: s => s.rpm > 3550 },
      { id: 'sync', text: 'Synchronize: close the generator breaker in the green window', check: s => s.breaker },
      { id: 'mw', text: 'Load the generator to 300 MWe', check: s => s.MWe >= 300 },
      { id: 'p60', text: 'Hold 55–70% reactor power with Tavg within ±3 °C of Tref', hold: 20, check: s => s.n >= 0.55 && s.n <= 0.7 && Math.abs(s.Tavg - tref(s)) < 3 },
      { id: 'r-trip', kind: 'rule', text: 'No reactor trip', check: s => s.trip },
      { id: 'r-oop', kind: 'rule', text: 'No out-of-phase breaker closure', check: (s, m) => m.flags.outOfPhase }
    ],
    hints: ['Synchronize at 1×. The needle turns slowly clockwise; press Close breaker as it passes through the green window at 12 o’clock.', 'Raise the turbine valve demand a few percent at a time. Watch Tavg drop below Tref, then withdraw rods to bring it back.', 'The rods alone may not cover the whole power defect. Diluting boron adds positive reactivity slowly.'],
    lesson: `<p><b>The reactor follows the turbine.</b> Opening the turbine valve draws more steam. Steam pressure falls, so the steam generator pulls more heat out and colder water returns to the core. With a negative moderator temperature coefficient, colder water adds reactivity and power rises to match the new load, with no rod motion at all.</p>
      <p><b>Tavg program.</b> Average coolant temperature is kept on a program that rises with turbine load, here 292 °C at no load to about 310 °C at full load (Tref). Rods or boron keep Tavg on that line.</p>
      <p><b>Power defect.</b> As power rises, the fuel gets hotter and the Doppler effect adds negative reactivity. From zero to full power that costs about 2200 pcm, which you pay back by withdrawing rods or diluting boron.</p>
      <p><b>Synchronizing.</b> The generator must match grid frequency, voltage and phase before its breaker closes. The synchroscope needle spins at the slip frequency. Running slightly fast (clockwise) and closing near 12 o’clock avoids a damaging out-of-phase closure.</p>`,
    debrief: 'The unit is on the grid, and you have seen the turbine lead and the reactor follow.' },

  { id: 'm4', title: 'Pressure Discipline', chips: ['Pressurizer', 'Insurge / outsurge'], speed: 5,
    blurb: 'Hold primary pressure by hand through a load swing.',
    brief: 'Full power, but the pressurizer master controller has failed to manual. In 30 seconds the grid will force a 30% turbine runback, and load returns later. Use heaters and spray to keep pressure between 15.2 and 15.8 MPa.',
    setup: () => { const s = plantAt(1, 80); s.pzrAuto = false; s.htr = 0.25; s.spray = 0; s.rodAuto = true; return s; },
    events: [
      { t: 30, msg: 'Grid dispatcher: emergency runback. Turbine load cut by 30%.', run: (s, m) => { m.flags.prevLoad = s.loadSet; s.loadSet = s.loadSet * 0.7; } },
      { t: 140, msg: 'Grid restored: turbine loading back to full.', run: (s, m) => { s.loadSet = m.flags.prevLoad; } }
    ],
    tick: (s, m, dt) => { m.total += dt; if (s.P >= 15.2 && s.P <= 15.8) m.inBand += dt; },
    objectives: [
      { id: 'band', text: 'Keep pressure in 15.2–15.8 MPa for at least 85% of the 240 s scenario', check: (s, m) => m.t >= 240 && m.inBand / m.total >= 0.85 },
      { id: 'r-porv', kind: 'rule', text: 'Never lift the PORV (16.2 MPa)', check: s => s.porvActual },
      { id: 'r-trip', kind: 'rule', text: 'No reactor trip', check: s => s.trip }
    ],
    fail: (s, m) => m.t >= 240 && m.inBand / m.total < 0.85 ? 'Pressure spent too long outside the 15.2–15.8 MPa band.' : null,
    hud: (s, m) => `In band ${m.total > 0 ? Math.round(100 * m.inBand / m.total) : 100}%  ·  ${Math.min(240, m.t).toFixed(0)} / 240 s  ·  PZR ${s.P.toFixed(2)} MPa`,
    hints: ['When load drops, Tavg rises and the coolant swells into the pressurizer (insurge). Pressure climbs: open spray before it gets there.', 'When load comes back, Tavg falls and coolant drains out (outsurge). Pressure sags: put the heaters to 100% early, they are slow.'],
    lesson: `<p><b>A steam bubble as a spring.</b> The pressurizer holds water and steam at saturation. Heating boils a little water and raises pressure; spraying cold water condenses steam and lowers it. Heaters act slowly; spray acts fast.</p>
      <p><b>Insurge and outsurge.</b> Primary water expands about 0.3% per °C at these conditions. A hotter loop pushes water up the surge line, squeezes the bubble and raises pressure. A cooler loop pulls water out and pressure drops.</p>
      <p><b>Why 15.5 MPa.</b> High pressure keeps the coolant subcooled and protects the margin to DNB in the core. Too high and the PORV lifts at 16.2 MPa, then safety valves at 17.2 MPa. Too low and the reactor trips at 13.0 MPa.</p>`,
    debrief: 'You rode the pressurizer through an insurge and an outsurge without automatic control.' },

  { id: 'm5', title: 'Load Follow', chips: ['Rods vs boron', 'Tavg program', 'Grid demand'], speed: 5,
    blurb: 'Track a dispatcher demand curve for six minutes.',
    brief: 'The grid dispatcher wants Unit 1 to follow a demand curve (dashed line on the Generator trend): down to 70%, back up to 90%, then full load. Move the turbine valve to track it, and keep Tavg on program with rods or boron.',
    setup: () => plantAt(1, 80),
    init: (s, m) => { m.flags.base = Math.round(s.MWe); },
    demand: m => demandAt(m.t, m.flags.base),
    tick: (s, m, dt) => { m.total += dt; if (Math.abs(s.MWe - demandAt(m.t, m.flags.base)) < 40) m.inBand += dt; if (Math.abs(s.Tavg - tref(s)) > 4) m.tavgOut += dt; },
    objectives: [
      { id: 'follow', text: 'Track demand within ±40 MWe for 80% of the 6-minute schedule', check: (s, m) => m.t >= 360 && m.inBand / m.total >= 0.8 },
      { id: 'r-tavg', kind: 'rule', text: 'Keep Tavg within ±4 °C of Tref (15 s allowance)', check: (s, m) => m.tavgOut > 15 },
      { id: 'r-trip', kind: 'rule', text: 'No reactor trip', check: s => s.trip }
    ],
    fail: (s, m) => m.t >= 360 && m.inBand / m.total < 0.8 ? 'Output strayed from dispatcher demand for too long.' : null,
    hud: (s, m) => { const d = demandAt(m.t, m.flags.base); return `Demand ${Math.round(d)} MWe  ·  Actual ${Math.round(s.MWe)} MWe  ·  On target ${m.total > 0 ? Math.round(100 * m.inBand / m.total) : 100}%  ·  ${Math.min(360, m.t).toFixed(0)} / 360 s`; },
    hints: ['The turbine valve is rate-limited to 1%/s, so start each ramp slightly early.', 'Auto rods will hold Tavg for you, but the rods near the top of the core are weak. Borate when reducing load and dilute when raising it.'],
    lesson: `<p><b>Two reactivity knobs.</b> Control rods act within seconds but concentrate their effect in part of the core, distorting the power shape. Soluble boron spreads evenly but changes slowly, because the whole coolant inventory has to be borated or diluted.</p>
      <p><b>Automatic rod control</b> compares Tavg with Tref and steps rods in or out to remove the error. It keeps the plant on program during moderate load changes.</p>
      <p><b>What this trainer leaves out.</b> Real load follow fights xenon-135, a fission product that absorbs neutrons and builds up for hours after a power reduction. It also has to manage axial flux difference. Both make load following slower in real plants than here.</p>`,
    debrief: 'You followed the grid like a dispatchable unit and kept the core on its temperature program.' },

  { id: 'm6', title: 'Loss of Feedwater', chips: ['Decay heat', 'Heat sink', 'Shrink & swell'], speed: 1,
    blurb: 'The main feed pump fails at full power. Keep a heat sink.',
    brief: 'Full power. A feed pump bearing has been running hot. If it trips, steam generator water will run out within a minute, and the auxiliary feed pump’s auto-start circuit is out of service. Be ready.',
    setup: () => { const s = plantAt(1, 80); s.afwFail = true; return s; },
    events: [{ t: 20, msg: 'Main feedwater pump TRIPPED on low lube-oil pressure. Locked out.', run: s => { s.fwPump = false; s.fwLocked = true; } }],
    objectives: [
      { id: 'ack', text: 'Acknowledge the alarms (ACK on the annunciator panel)', check: (s, m) => m.t > 20 && m.ack },
      { id: 'trip', text: 'Shut down the reactor', check: (s, m) => tripAfter(m, 20) },
      { id: 'afw', text: 'Start auxiliary feedwater by hand', check: s => s.afw },
      { id: 'lvl', text: 'Recover SG level above 30%', check: (s, m) => tripAfter(m, 20) && s.afw && s.Ldisp > 30 },
      { id: 'stab', text: 'Hold Tavg between 288 and 296 °C after the trip', hold: 30, check: s => s.trip && s.Tavg >= 288 && s.Tavg <= 296 },
      { id: 'r-early', kind: 'rule', text: 'Trip the reactor before SG level falls below 20%', check: s => !s.trip && s.Ldisp < 20 },
      { id: 'r-porv', kind: 'rule', text: 'Keep the PORV shut', check: s => s.porvActual }
    ],
    hints: ['Without feed the level falls about 1% per second at full power. Trip early: the low-low level trip waits until 15%.', 'After the trip, decay heat is still about 6% of full power. Steam dumps carry it to the condenser as long as there is water in the steam generator.'],
    lesson: `<p><b>Decay heat never stops instantly.</b> Fission products keep decaying after shutdown: about 6–7% of full power right after a trip, 1% after an hour, and it falls off slowly for days. Here that is roughly 200 MW that must keep going somewhere.</p>
      <p><b>The heat sink is the steam generator.</b> At full power a steam generator boils off its inventory in well under a minute without feed. Auxiliary feedwater is the safety-grade backup, sized for decay heat rather than for power.</p>
      <p><b>Shrink and swell.</b> Indicated level depends on steam bubbles in the water. When steam flow drops suddenly (a trip), bubbles collapse and level reads low. When steam flow rises, level swells. Operators learn not to chase the first wiggle.</p>`,
    debrief: 'You kept water on the tubes and moved decay heat to the condenser.' },

  { id: 'm7', title: 'Reactor Coolant Pump Trip', chips: ['DNB', 'Flow coastdown', 'Natural circulation'], speed: 1,
    blurb: 'Two pumps lose power at full load and the automatic flow trip is bypassed.',
    brief: 'Full power. Instrument techs are testing the low-flow and overtemperature-ΔT trip channels, so both are bypassed. The bus feeding RCP-C and RCP-D has been flickering. If flow drops, you are the protection system.',
    setup: () => { const s = plantAt(1, 80); s.bypassFlow = true; s.bypassOTdT = true; return s; },
    events: [{ t: 20, msg: 'Bus 2 undervoltage: RCP-C and RCP-D tripped. Low-flow trip is BYPASSED.', run: s => { s.pumpOn[2] = false; s.pumpOn[3] = false; s.pumpLocked = [false, false, true, true]; } }],
    objectives: [
      { id: 'trip', text: 'Trip the reactor', check: (s, m) => tripAfter(m, 20) },
      { id: 'stab', text: 'Stabilize: Tavg 288–296 °C and pressure 14.8–16.0 MPa', hold: 30, check: s => s.trip && s.Tavg >= 288 && s.Tavg <= 296 && s.P >= 14.8 && s.P <= 16 },
      { id: 'r-fast', kind: 'rule', text: 'Trip before DNBR falls below 1.5', check: s => !s.trip && s.dnbr < 1.5 },
      { id: 'r-dnb', kind: 'rule', text: 'Never let DNBR fall below the 1.3 fuel limit', check: s => s.dnbr < 1.3 },
      { id: 'r-ab', kind: 'rule', text: 'Keep RCP-A and RCP-B running', check: (s, m) => !s.pumpOn[0] || !s.pumpOn[1] }
    ],
    hints: ['Stay at 1×. The moment the RCS FLOW LOW tile lights, press Reactor trip.', 'Pressure dips after the trip as the loop cools. Pressurizer control in AUTO will bring it back.'],
    lesson: `<p><b>Departure from nucleate boiling.</b> Fuel rods shed heat through tiny bubbles that form and collapse on the cladding. If heat flux exceeds what the flowing water can carry, the bubbles merge into a vapor film. Heat transfer collapses and cladding temperature jumps.</p>
      <p><b>DNBR</b> is the critical heat flux divided by the actual heat flux. Designs keep it above about 1.3 under all anticipated events. It falls when flow drops, power rises, or pressure falls.</p>
      <p><b>Coastdown and natural circulation.</b> RCP flywheels stretch the flow decay over tens of seconds, buying time for the trip. After shutdown, hot water rising from the core and cold water sinking from the steam generators keep decay heat moving even with no pumps.</p>`,
    debrief: 'You acted as the protection system and kept the fuel on the safe side of DNB.' },

  { id: 'm8', title: 'Stuck-Open PORV', chips: ['TMI-2 lessons', 'Subcooling margin', 'ECCS'], speed: 1,
    blurb: 'A relief valve sticks open and the board lies to you.',
    brief: 'Full power, quiet shift. Watch for a feedwater upset. If something feels wrong, trust physics over lamps: compare several indications before you act.',
    setup: () => plantAt(1, 80),
    events: [
      { t: 20, msg: 'Main feedwater pump tripped. Turbine tripped on loss of feed.', run: s => { s.fwPump = false; s.fwLocked = true; turbineTrip(s, 'Loss of main feedwater'); } },
      { t: 26, msg: 'Pressure spike lifted the PORV. Its lamp now reads CLOSED.', run: s => { s.porvFail = true; } }
    ],
    objectives: [
      { id: 'diag', text: 'Find the evidence the PORV is still open: inspect tailpipe thermometer TT-463', check: (s, m) => (m.inspectedAt['TT-463'] || 0) > 26 },
      { id: 'block', text: 'Close the PORV block valve', check: (s, m) => m.t > 26 && !s.block },
      { id: 'rec', text: 'Recover: SI stopped, subcooling > 20 °C, pressure > 13 MPa, PZR level 20–90%', hold: 20, check: (s, m) => m.t > 26 && !s.block && !s.siActive && s.scm > 20 && s.P > 13 && s.Lp >= 20 && s.Lp <= 90 },
      { id: 'r-si', kind: 'rule', text: 'Do not stop safety injection while subcooling margin is below 20 °C', check: (s, m) => m.flags.siStopLow },
      { id: 'r-dmg', kind: 'rule', text: 'No fuel damage', check: s => s.damage > 0.02 }
    ],
    hints: ['The PORV lamp shows the solenoid command, not the valve disc. Which instrument would show steam flowing past it?', 'Rising pressurizer level while pressure falls does not mean the loop is full. Steam voids in the loop are pushing water up the surge line. Check subcooling margin.', 'Keep injection running until subcooling margin and pressure have recovered. Then stop SI so the pressurizer does not go solid.'],
    lesson: `<p><b>Three Mile Island Unit 2, 28 March 1979.</b> A feedwater upset tripped the turbine and reactor. The PORV opened as designed but stuck open. Its control-room lamp showed the solenoid had been told to close, so operators believed it had.</p>
      <p><b>The misleading level.</b> As coolant boiled away through the PORV, steam voids formed in the loop and pushed water up into the pressurizer. Its level rose. Believing the system was going solid, operators throttled high-pressure injection. The core uncovered and about half of it melted.</p>
      <p><b>Lessons now in every procedure.</b> Cross-check indications: tailpipe temperature and relief-tank pressure showed flow. Watch <b>subcooling margin</b> (saturation temperature at system pressure minus hot-leg temperature) rather than pressurizer level alone. Do not stop safety injection until subcooling is restored.</p>`,
    debrief: 'You found the open valve by its tailpipe temperature, isolated it, and kept the core covered.' },

  { id: 'm9', title: 'Efficiency Hunt', chips: ['Rankine cycle', 'Carnot limit', 'Condenser vacuum'], speed: 5,
    blurb: 'Use the thermodynamics lab to see what really sets a power plant’s efficiency.',
    brief: 'The reactor holds a steady 3000 MW. Every change you make now is pure thermodynamics: same heat in, different electricity out. Use the Thermodynamics lab below the readouts and watch the T–s diagram reshape itself.',
    setup: () => plantAt(1, 80),
    objectives: [
      { id: 'hot', text: 'Hot summer day: raise cooling water to 30 °C+ and push condenser pressure above 9 kPa', check: s => s.lab.cwT >= 30 && s.Pc > 9 },
      { id: 'wet', text: 'Switch off the moisture separator reheater and watch LP exhaust quality fall below 0.80', check: s => !s.lab.msr && s.cyc.x6 < 0.8 },
      { id: 'regen', text: 'Remove every feedwater heater: efficiency drops below 33%', check: s => s.lab.nFWH === 0 && s.cyc.eta < 0.33 },
      { id: 'best', text: 'Optimize: reach 40% cycle efficiency with exhaust quality ≥ 0.85', hold: 15, check: s => s.cyc.eta >= 0.40 && s.cyc.x6 >= 0.85 && s.breaker },
      { id: 'r-tt', kind: 'rule', text: 'Keep the turbine on line', check: s => s.turbTrip },
      { id: 'r-trip', kind: 'rule', text: 'No reactor trip', check: s => s.trip }
    ],
    hud: s => s.cyc ? `η ${(s.cyc.eta * 100).toFixed(1)}%  ·  Carnot ${(s.cyc.carnot * 100).toFixed(1)}%  ·  condenser ${s.Pc.toFixed(2)} kPa  ·  exhaust x ${s.cyc.x6.toFixed(3)}  ·  ${Math.round(s.MWe)} MWe` : '',
    hints: ['Scroll to the Thermodynamics lab below the readouts. Each slider changes one piece of the cycle.', 'Lower condenser temperature raises efficiency but makes the exhaust wetter. A hotter reheat dries it again.', 'For 40%: cold cooling water, all three CW pumps, clean tubes, little air, a high turbine efficiency, many heaters and a hot reheat. Watch exhaust quality.'],
    lesson: `<p><b>Same heat, different electricity.</b> The reactor delivers the same 3000 MW whatever you do here. Only the conversion of heat to work changes, and that is decided by thermodynamics.</p>
      <p><b>Carnot sets the ceiling</b> at 1 − T<sub>C</sub>/T<sub>H</sub>. The cold side is the condenser, so colder cooling water raises the ceiling and the real efficiency with it. This is why plants make less power in summer.</p>
      <p><b>Regeneration</b> raises the average temperature at which heat is added. <b>Reheat</b> keeps the turbine exhaust dry enough not to erode blades. <b>Isentropic efficiency</b> measures how close the turbine comes to an ideal, loss-free expansion.</p>`,
    debrief: 'You moved the same 3000 MW of heat through very different cycles and saw what each piece of equipment is worth.' },

  { id: 'm10', title: 'Losing the Cold Side', chips: ['Condenser vacuum', 'Load reduction', 'Fault'], speed: 1,
    blurb: 'Circulating-water pumps trip on a hot afternoon. Save the turbine.',
    brief: 'Full power on a 32 °C afternoon. A faulty breaker has been tripping the circulating-water pumps that cool the condenser. If they go, condenser pressure climbs toward the 25 kPa turbine trip. Watch the Condenser readout, and the Circulating water pumps slider in the Thermodynamics lab.',
    setup: () => plantAt(1, 80, { cwT: 32 }),
    events: [
      { t: 20, msg: 'Circulating-water pumps B and C tripped. Only pump A is running; B and C are locked out for 60 s.', run: s => { s.cwMax = 1; s.lab.cwN = 1; } },
      { t: 80, msg: 'Pumps B and C have been reset. Return them to service with the Circulating water pumps slider in the Thermodynamics lab.', run: s => { s.cwMax = 3; } }
    ],
    objectives: [
      { id: 'cut', text: 'Cut turbine valve demand to 75% or less to slow the vacuum loss', check: (s, m) => m.t > 20 && s.loadSet <= 75 },
      { id: 'pumps', text: 'Put all three circulating-water pumps back in service', check: (s, m) => m.t > 80 && s.lab.cwN >= 3 },
      { id: 'vac', text: 'Recover: condenser below 12 kPa and output above 900 MWe', hold: 20, check: (s, m) => m.t > 80 && s.Pc < 12 && s.MWe > 900 },
      { id: 'r-20', kind: 'rule', text: 'Keep condenser pressure below 24.5 kPa', check: s => s.Pc > 24.5 },
      { id: 'r-tt', kind: 'rule', text: 'Keep the turbine on line (it trips at 25 kPa)', check: s => s.turbTrip }
    ],
    hud: s => `Condenser ${s.Pc.toFixed(1)} kPa  ·  CW pumps ${Math.min(s.lab.cwN, s.cwMax == null ? 3 : s.cwMax)} of 3  ·  cooling water ${s.lab.cwT} °C  ·  ${Math.round(s.MWe)} MWe`,
    hints: ['With one pump the condenser cannot carry away full-power heat: the cooling water warms up, so the steam condenses hotter and at higher pressure.',
      'Less steam means less heat to reject. Drag Turbine valve demand down to about 65–70% straight away; the reactor follows the turbine down.',
      'At T+01:20 scroll to the Thermodynamics lab and set Circulating water pumps back to 3 of 3, then raise the turbine load again.'],
    lesson: `<p><b>The condenser is the cold end of the engine.</b> Steam condenses at the saturation temperature of the condenser pressure, and that temperature is set by how much heat the cooling water can carry: Q = ṁ c<sub>p</sub> ΔT. Lose two of three pumps and the water heats up three times as much.</p>
      <p><b>Load reduction is the operator’s lever.</b> Less steam means less heat to reject, so the condenser recovers. Turbines trip on low vacuum to protect their last-stage blades, which overheat and vibrate in dense exhaust steam.</p>
      <p><b>Hot weather costs power.</b> Real plants derate on hot days for exactly this reason, and some are limited by how warm they may make the river they discharge into.</p>`,
    debrief: 'You traded output for vacuum, kept the turbine on line, and brought the cold side back.' },

  { id: 'm11', title: 'Dropped Rods', chips: ['Rod control failure', 'Boron', 'Fault'], speed: 1,
    blurb: 'Rods slip into the core and rod control freezes. Rebalance the plant by hand.',
    brief: 'Full power, automatic rods. The rod control power supply has been flickering. If rods slip into the core and rod control freezes, the turbine will keep demanding steam that the reactor can no longer make. Your tools: turbine load and boron.',
    setup: () => { const s = plantAt(1, 80); s.rodAuto = true; return s; },
    init: (s, m) => { m.flags.b0 = s.boron; },
    events: [{ t: 20, msg: 'ROD CONTROL URGENT FAILURE: part of bank D dropped into the core. Rod control is frozen.', run: s => { s.rod = Math.max(0, s.rod - 15); s.rodFault = true; s.rodAuto = false; } }],
    objectives: [
      { id: 'load', text: 'Match turbine load to the weaker reactor: Tavg within 3 °C of Tref', hold: 20, check: (s, m) => m.t > 20 && Math.abs(s.Tavg - tref(s)) < 3 },
      { id: 'boron', text: 'Dilute boron to win back the lost reactivity (40 ppm or more)', check: (s, m) => m.t > 20 && s.boron <= m.flags.b0 - 40 },
      { id: 'back', text: 'Return to at least 90% power with Tavg on program', hold: 20, check: (s, m) => m.t > 20 && s.n >= 0.9 && Math.abs(s.Tavg - tref(s)) < 3 },
      { id: 'r-trip', kind: 'rule', text: 'No reactor trip', check: s => s.trip },
      { id: 'r-low', kind: 'rule', text: 'Keep Tavg within 12 °C of Tref', check: (s, m) => m.t > 21 && Math.abs(s.Tavg - tref(s)) > 12 }
    ],
    hud: (s, m) => `Tavg ${s.Tavg.toFixed(1)} / Tref ${tref(s).toFixed(1)} °C  ·  power ${Math.round(s.n * 100)}%  ·  boron ${Math.round(s.boron)} ppm (${Math.round(s.boron - (m.flags.b0 || s.boron))})  ·  turbine valve ${s.loadSet.toFixed(0)}%`,
    hints: ['The dropped rods removed about 700 pcm. The turbine still takes full steam, so the coolant cools down and Tavg falls far below Tref.',
      'First, cut turbine valve demand until Tavg climbs back to Tref. Then press Dilute −10 ppm several times: boron changes slowly, about 0.8 ppm per second.',
      'As the dilution adds reactivity, raise the turbine load step by step and keep Tavg on Tref. About 70 ppm of dilution makes up for the dropped rods.'],
    lesson: `<p><b>Rods and boron do the same job at different speeds.</b> Rods change reactivity in seconds; dissolved boron takes minutes because the whole coolant inventory has to change concentration.</p>
      <p><b>A dropped rod is a power mismatch.</b> The reactor suddenly makes less heat than the turbine is taking, so the primary coolant cools. The negative moderator coefficient then claws back some reactivity, and Tavg settles far below program.</p>
      <p><b>The fix is to bring the turbine back to the reactor.</b> Cut load until Tavg is back on program, then use boron to recover power. Real plants also have to restrict power after a dropped rod because the core’s power distribution is tilted.</p>`,
    debrief: 'With rods frozen you matched the turbine to the reactor and used boron to win the power back.' },

  { id: 'm12', title: 'Stuck-Open Relief', chips: ['Overcooling', 'Excess steam demand', 'Fault'], speed: 1,
    blurb: 'A steam relief valve sticks open and the reactor overcools.',
    brief: 'Full power. A steam generator atmospheric relief valve has been chattering. If it sticks open it will vent steam the turbine never sees, cooling the reactor coolant and pushing power up toward the high-flux trip. The isolation button is on the Turbine-generator panel.',
    setup: () => plantAt(1, 80),
    events: [{ t: 20, msg: 'SG atmospheric relief valve failed OPEN. Steam is venting to the atmosphere.', run: s => { s.relFail = true; } }],
    objectives: [
      { id: 'iso', text: 'Isolate the stuck relief valve (Turbine-generator panel)', check: (s, m) => m.t > 20 && s.relIso },
      { id: 'stab', text: 'Stabilize: power at or below 100% and Tavg within 3 °C of Tref', hold: 30, check: (s, m) => m.t > 20 && s.relIso && s.n <= 1.0 && Math.abs(s.Tavg - tref(s)) < 3 },
      { id: 'r-flux', kind: 'rule', text: 'Keep reactor power at or below 103%', check: s => s.n > 1.03 },
      { id: 'r-trip', kind: 'rule', text: 'No reactor trip', check: s => s.trip }
    ],
    hud: s => `Power ${(s.n * 100).toFixed(1)}%  ·  relief valve ${s.Srel > 1 ? Math.round(s.Srel) + ' MW venting' : 'closed'}  ·  Tavg ${s.Tavg.toFixed(1)} / Tref ${tref(s).toFixed(1)} °C`,
    hints: ['Extra steam leaving the steam generator cools the reactor coolant. Colder water means more reactivity, so power climbs.',
      'Quick fix: cut turbine valve demand by 8–10% so total steam demand stays at 100%. Then press Isolate on the SG atmospheric relief valve.',
      'Once it is isolated, bring the turbine load back up slowly while keeping power at or below 100%.'],
    lesson: `<p><b>Overcooling is a reactivity accident.</b> Any extra steam demand, such as a stuck valve, a steam line break or a turbine runback that overshoots, cools the reactor coolant. With a negative moderator coefficient, colder water adds reactivity and power rises.</p>
      <p><b>The worst case is a main steam line break.</b> At the end of core life, when boron is low and the moderator coefficient strongly negative, a large break can cool the core enough to restart it after a trip. That is why plants have fast-closing main steam isolation valves and inject concentrated boron.</p>`,
    debrief: 'You stopped an overcooling transient: balanced steam demand, isolated the leak, and held power under the limit.' },

  { id: 'm13', title: 'Station Blackout', chips: ['Loss of power', 'Natural circulation', 'Fault'], speed: 1,
    blurb: 'All AC power is lost. Cool the core with physics alone.',
    brief: 'Full power during a storm. If the grid fails and the diesel generators don’t start, you lose every AC pump: reactor coolant pumps, feedwater, circulating water and safety injection. What remains is a steam-driven auxiliary feed pump and natural circulation.',
    setup: () => { const s = plantAt(1, 80); s.afwFail = true; return s; },
    events: [
      { t: 20, msg: 'LOSS OF OFFSITE POWER. Both diesel generators failed to start: station blackout. Only the steam-turbine-driven auxiliary feed pump can run.', run: s => { s.sbo = true; s.Lsg = 28; reactorTrip(s, 'Loss of offsite power'); } },
      { t: 600, msg: 'Offsite power restored. AC-powered equipment is available again.', run: s => { s.sbo = false; s.pumpLocked = [false, false, false, false]; s.fwLocked = false; s.siMode = 'auto'; } }
    ],
    objectives: [
      { id: 'afw', text: 'Start the turbine-driven auxiliary feed pump (it needs no AC power)', check: (s, m) => m.t > 20 && s.afw },
      { id: 'nc', text: 'Natural circulation established: Tavg below 305 °C and steady', hold: 60, check: (s, m) => m.t > 40 && s.Tavg < 305 && Math.abs(s.dTavg) < 0.03 },
      { id: 'hold', text: 'Keep the core cooled until power returns at T+10:00', check: (s, m) => m.t >= 600 },
      { id: 'r-dry', kind: 'rule', text: 'Never let the steam generator boil dry (level below 10%)', check: s => s.Ldisp < 10 },
      { id: 'r-dmg', kind: 'rule', text: 'No fuel damage', check: s => s.damage > 0.02 }
    ],
    hud: s => `RCS flow ${Math.round(s.Feff * 100)}% (natural circulation)  ·  T-hot ${s.Thot.toFixed(0)} / T-cold ${s.Tcold.toFixed(0)} °C  ·  SG level ${Math.round(s.Ldisp)}%  ·  steam pressure ${s.Psg.toFixed(2)} MPa`,
    hints: ['The reactor tripped, but decay heat (about 6% of full power) keeps coming. With no pumps, hot water rising from the core and cold water sinking from the steam generator still circulate.',
      'Natural circulation only works if the steam generator has water. Its auto-start failed, so press Aux FW pump on the Feedwater panel.',
      'The condenser is gone, so steam leaves through the relief valves at about 8.2 MPa. That is normal here. Keep the steam generator level up and wait for the grid; use 5× or 20× to get there faster.'],
    lesson: `<p><b>Decay heat needs a path out.</b> In a blackout the only heat sink is the steam generators, venting steam through their relief valves, and they need feedwater. That is why PWRs have a steam-turbine-driven auxiliary feed pump that runs on the reactor’s own steam.</p>
      <p><b>Natural circulation.</b> Hot water rising from the core and cooler water sinking from the higher steam generators keep coolant moving with no pumps at all, a few percent of normal flow, enough for decay heat.</p>
      <p><b>Fukushima.</b> In 2011 the tsunami caused exactly this kind of station blackout, and the batteries that ran the steam-driven cooling systems eventually ran out. Since then plants keep portable pumps and generators (FLEX) on site, and newer designs such as the AP1000 cool themselves passively for 72 hours.</p>`,
    debrief: 'With no AC power at all, you kept water in the steam generator and let natural circulation carry decay heat out.' },

  { id: 'm14', title: 'Single Failure', chips: ['Redundancy', 'Loss of power', 'Fault'], speed: 1,
    blurb: 'The grid drops and a diesel generator fails to start. Prove the backup train works.',
    brief: 'Plants are designed so that any single failure still leaves enough equipment to cool the core. Today you test it: both offsite lines will be lost, and diesel generator A will fail to start. Open the Redundancy board below the readouts to see which trains survive, then cool the plant with what is left.',
    setup: () => plantAt(1, 80),
    events: [
      { t: 20, msg: 'LOSS OF OFFSITE POWER on both lines. Diesel generator A FAILED TO START. Diesel B is starting.', run: s => { s.red.lines = [false, false]; s.red.edg[0] = false; } },
      { t: 360, msg: 'The grid operator has re-energised offsite line 1. Restart reactor coolant pumps.', run: s => { s.red.lines[0] = true; } }
    ],
    objectives: [
      { id: 'edg', text: 'Diesel generator B running and powering safety bus B', check: (s, m) => m.t > 20 && s.red.edgRun[1] },
      { id: 'afw', text: 'Auxiliary feedwater flowing, from motor pump B or the steam-driven pump', check: (s, m) => m.t > 20 && s.afwFlow > 0 },
      { id: 'nc', text: 'Natural circulation: Tavg below 305 °C and steady', hold: 45, check: (s, m) => m.t > 40 && s.Tavg < 305 && Math.abs(s.dTavg) < 0.03 },
      { id: 'rcp', text: 'When the grid returns, restart at least two reactor coolant pumps', check: (s, m) => m.t > 360 && s.pumpOn.filter(Boolean).length >= 2 },
      { id: 'r-dry', kind: 'rule', text: 'Never let the steam generators boil dry (level below 10%)', check: s => s.Ldisp < 10 },
      { id: 'r-dmg', kind: 'rule', text: 'No fuel damage', check: s => s.damage > 0.02 }
    ],
    hud: s => `Offsite ${s.red.offsite ? 'available' : 'LOST'}  ·  EDG-A ${s.red.edgRun[0] ? 'running' : s.red.edg[0] ? 'standby' : 'FAILED'}  ·  EDG-B ${s.red.edgRun[1] ? 'running' : s.red.lop ? 'starting' : 'standby'}  ·  AFW ${s.red.afwRun.filter(Boolean).length} of 3  ·  SG level ${Math.round(s.Ldisp)}%  ·  Tavg ${s.Tavg.toFixed(1)} °C`,
    hints: ['Look at the Redundancy board: safety bus A is dead because its diesel failed, but bus B has power from diesel B. Everything on bus B still works.',
      'Auxiliary feedwater starts by itself on loss of offsite power. Motor pump A has no power, but motor pump B (on diesel B) and the steam-driven pump both run. If it did not start, press Aux FW pump on the Feedwater panel.',
      'With every reactor coolant pump stopped, natural circulation carries the decay heat. Keep the steam generators fed and wait. Use 5× to reach T+6:00, then restart two RCPs with the buttons on the control panel or on the Redundancy board.'],
    lesson: `<p><b>The single-failure criterion.</b> Safety systems are built as two or more complete, independent trains, each able to do the whole job alone, separated by walls, cables and power supplies. Any one component can fail, even during an accident, and the plant can still be shut down and cooled.</p>
      <p><b>Diversity as well as redundancy.</b> Two identical pumps can fail for the same reason, such as losing AC power. That is why one auxiliary feed pump is driven by a steam turbine instead of a motor: a different design that does not share the weakness.</p>
      <p><b>Voting logic.</b> Protection channels use 2-out-of-4 voting, so one bad sensor neither trips the plant falsely nor stops a real trip. Try failing channels on the Redundancy board to see it.</p>`,
    debrief: 'With one diesel generator failed, the other safety train carried the plant: auxiliary feedwater and natural circulation removed decay heat until the grid came back.' },

  { id: 'free', title: 'Free Play', chips: ['Sandbox'], speed: 1, sandbox: true,
    blurb: 'Full power, every system in automatic, nothing scored.',
    brief: 'Full power with every system in automatic. Try anything: trip a coolant pump, stop circulating water, pull rods, dilute boron. Use Missions to return to training.',
    setup: () => plantAt(1, 80), objectives: [], hints: ['Try stopping the circulating water pumps and watch condenser vacuum, the turbine and the reactor react in sequence.'],
    lesson: `<p>Free play uses the same physics as the missions. Everything is simplified for training: one lumped steam generator for four, one-group kinetics, no xenon, and accelerated time constants. Use it to build intuition, not to predict a real plant.</p>`,
    debrief: '' }
];

/* =====================================================================
   Progress storage
   ===================================================================== */
const PKEY = 'pwr-trainer-progress-v1';
function loadProgress() { try { return JSON.parse(localStorage.getItem(PKEY) || '{}') || {}; } catch (e) { return {}; } }
function saveProgress(id, stars) { try { const p = loadProgress(); p[id] = Math.max(p[id] || 0, stars); localStorage.setItem(PKEY, JSON.stringify(p)); } catch (e) { } }

/* =====================================================================
   Mission runtime
   ===================================================================== */
let LOG = [], HIST = [], histAcc = 0;
function startMission(def) {
  S = def.setup();
  M = { def, t: 0, done: {}, viol: {}, holds: {}, inspected: new Set(), inspectedAt: {}, ack: false, flags: {}, evIdx: 0, finished: false, hint: -1, inBand: 0, total: 0, tavgOut: 0 };
  if (def.init) def.init(S, M);
  syncLab(true);
  LOG = []; HIST = []; histAcc = 0; $('log').innerHTML = '';
  ANN_STATE.forEach(a => { a.on = false; a.acked = false; });
  setSpeed(def.speed || 1);
  const idx = MISSIONS.indexOf(def);
  $('mNum').textContent = def.sandbox ? 'SANDBOX' : `MISSION ${String(idx + 1).padStart(2, '0')} / ${String(MISSIONS.length - 1).padStart(2, '0')}`;
  $('mTitle').textContent = def.title;
  $('mChips').innerHTML = def.chips.map(c => `<span class="chip">${c}</span>`).join('');
  $('mBrief').textContent = def.brief;
  $('lessonBody').innerHTML = def.lesson;
  $('lesson').open = false;
  $('hintBox').hidden = true;
  $('btnHint').disabled = !def.hints || !def.hints.length;
  log(`${def.sandbox ? 'Free play' : 'Mission'} started: ${def.title}`, 'event');
  inspect(SEL || 'rpv', true);
  renderObjectives();
  sampleTrend(true);
  updateUI();
}
function missionTick(dt) {
  const m = M, d = m.def, s = S;
  m.t += dt;
  if (s.trip && m.flags.tripT == null) m.flags.tripT = m.t;
  while (d.events && m.evIdx < d.events.length && m.t >= d.events[m.evIdx].t) {
    const ev = d.events[m.evIdx++]; ev.run(s, m); log(ev.msg, 'event'); toast(ev.msg, 'alarm');
  }
  if (d.tick) d.tick(s, m, dt);
  if (m.finished || d.sandbox) { if (s.coreDamaged && !m.flags.dmgShown) { m.flags.dmgShown = true; toast('Core damage. Start a mission or Free Play to reset the plant.', 'alarm'); } return; }
  let changed = false;
  for (const o of d.objectives) {
    if (o.kind === 'rule') { if (!m.viol[o.id] && o.check(s, m)) { m.viol[o.id] = true; changed = true; log('Rule broken: ' + o.text, 'warn'); } continue; }
    if (m.done[o.id]) continue;
    if (o.check(s, m)) {
      if (o.hold) { m.holds[o.id] = (m.holds[o.id] || 0) + dt; if (m.holds[o.id] >= o.hold) { m.done[o.id] = true; changed = true; log('Objective complete: ' + o.text, 'good'); } }
      else { m.done[o.id] = true; changed = true; log('Objective complete: ' + o.text, 'good'); }
    } else if (o.hold) m.holds[o.id] = 0;
  }
  if (changed) renderObjectives();
  const goals = d.objectives.filter(o => o.kind !== 'rule');
  if (goals.length && goals.every(o => m.done[o.id])) return finishMission(true);
  if (s.coreDamaged) return finishMission(false, 'The fuel cladding failed. Radioactive fission products escaped into the coolant.');
  const f = d.fail && d.fail(s, m);
  if (f) finishMission(false, f);
}
function finishMission(ok, reason) {
  const m = M, d = m.def;
  m.finished = true;
  const rules = d.objectives.filter(o => o.kind === 'rule');
  const broken = rules.filter(o => m.viol[o.id]);
  const stars = ok ? Math.max(1, 3 - broken.length) : 0;
  if (ok) saveProgress(d.id, stars);
  renderObjectives();
  const idx = MISSIONS.indexOf(d);
  $('dbEyebrow').textContent = `Mission ${idx + 1} debrief · ${mmss(m.t)} sim time`;
  $('dbTitle').innerHTML = ok ? `<span class="result-ok">Mission complete</span>` : `<span class="result-bad">Mission failed</span>`;
  $('dbStars').innerHTML = ok ? '★'.repeat(stars) + `<span style="color:var(--ink-faint)">${'★'.repeat(3 - stars)}</span>` : '';
  let body = ok ? `<p>${d.debrief}</p>` : `<p>${reason}</p>`;
  if (rules.length) body += `<div class="eyebrow" style="margin-top:12px">Rules</div><ul class="debrief-list">${rules.map(o => `<li class="${m.viol[o.id] ? 'result-bad' : 'result-ok'}">${m.viol[o.id] ? '✗' : '✓'} ${o.text}</li>`).join('')}</ul>`;
  if (S.tripCause && S.trip) body += `<p class="note">Reactor trip cause: ${S.tripCause}</p>`;
  $('dbBody').innerHTML = body;
  const next = MISSIONS[idx + 1];
  $('dbNext').hidden = !next || next.sandbox && !ok;
  $('dbNext').textContent = next ? (next.sandbox ? 'Free play' : 'Next: ' + next.title) : '';
  $('debrief').hidden = false;
  $('dbRetry').focus();
}
function renderObjectives() {
  const d = M.def;
  if (!d.objectives.length) { $('objList').innerHTML = `<li class="obj"><span class="ic"></span><span class="txt">No objectives. Explore freely.</span></li>`; return; }
  $('objList').innerHTML = d.objectives.map(o => {
    const rule = o.kind === 'rule', done = M.done[o.id], viol = M.viol[o.id];
    const cls = `obj${rule ? ' rule' : ''}${done || (rule && M.finished && !viol) ? ' done' : ''}${viol ? ' viol' : ''}`;
    const ic = viol ? '✕' : (done || (rule && M.finished)) ? '✓' : '';
    const bar = o.hold && !done ? `<div class="bar"><i id="hb-${o.id}"></i></div>` : '';
    return `<li class="${cls}"><span class="ic"><b>${ic}</b></span><span class="txt">${rule ? '<span class="tagr">RULE</span>' : ''}${o.text}${o.hold ? ` <span class="note">(${o.hold} s)</span>` : ''}${bar}</span></li>`;
  }).join('');
}

/* =====================================================================
   Logging & toast
   ===================================================================== */
let toastTimer = 0;
function log(msg, kind = 'info') {
  if (SETTLING) return;
  const t = M ? M.t : 0;
  const li = document.createElement('li');
  li.innerHTML = `<time>T+${mmss(t)}</time><span class="${kind}"></span>`;
  li.lastChild.textContent = msg;
  const ul = $('log'); ul.prepend(li);
  while (ul.children.length > 120) ul.lastChild.remove();
  if (kind === 'alarm') toast(msg, 'alarm');
}
function toast(msg, kind) {
  const el = $('toast'); el.textContent = msg; el.className = 'toast' + (kind === 'alarm' ? ' alarm' : ''); el.style.opacity = 1;
  clearTimeout(toastTimer); toastTimer = setTimeout(() => el.style.opacity = 0, 5500);
}

/* =====================================================================
   Readouts, annunciators, trends
   ===================================================================== */
const READ = [
  ['Reactor power', '%', s => fmtPct(s.n), s => s.n > 1.05 ? 'alarm' : s.n > 1.01 ? 'warn' : ''],
  ['Startup rate', 'DPM', s => s.sur.toFixed(2), s => s.sur > 2 ? 'alarm' : s.sur > 1 ? 'warn' : ''],
  ['Reactivity', 'pcm', s => Math.round(s.rhoPcm), s => s.rhoPcm > 300 ? 'alarm' : s.rhoPcm > 100 ? 'warn' : ''],
  ['Rod bank D', 'steps', s => Math.round(s.rod * 2.28), () => ''],
  ['Boron', 'ppm', s => Math.round(s.boron), () => ''],
  ['Fuel temp (avg)', '°C', s => Math.round(s.Tfuel), s => s.Tfuel > 1600 ? 'alarm' : s.Tfuel > 1100 ? 'warn' : ''],
  ['T-hot', '°C', s => s.Thot.toFixed(1), s => s.Thot > 335 ? 'alarm' : s.Thot > 330 ? 'warn' : ''],
  ['T-cold', '°C', s => s.Tcold.toFixed(1), () => ''],
  ['Tavg / Tref', '°C', s => s.Tavg.toFixed(1) + '/' + tref(s).toFixed(0), s => Math.abs(s.Tavg - tref(s)) > 4 ? 'warn' : ''],
  ['RCS flow', '%', s => Math.round(s.F * 100), s => s.F < 0.9 ? 'alarm' : ''],
  ['PZR pressure', 'MPa', s => s.P.toFixed(2), s => (s.P > 16.2 || s.P < 13.5) ? 'alarm' : (s.P > 15.8 || s.P < 15.2) ? 'warn' : ''],
  ['PZR level', '%', s => Math.round(s.Lp), s => (s.Lp > 90 || s.Lp < 12) ? 'alarm' : (s.Lp > 80 || s.Lp < 17) ? 'warn' : ''],
  ['Subcooling', '°C', s => s.scm.toFixed(1), s => s.scm < 5 ? 'alarm' : s.scm < 15 ? 'warn' : ''],
  ['DNBR', '', s => s.dnbr.toFixed(2), s => s.dnbr < 1.3 ? 'alarm' : s.dnbr < 1.6 ? 'warn' : ''],
  ['SG level (NR)', '%', s => Math.round(s.Ldisp), s => (s.Ldisp < 20 || s.Ldisp > 80) ? 'alarm' : (s.Ldisp < 30 || s.Ldisp > 70) ? 'warn' : ''],
  ['Steam pressure', 'MPa', s => s.Psg.toFixed(2), s => s.Psg > 8.2 ? 'alarm' : s.Psg > 7.9 ? 'warn' : ''],
  ['Steam / feed', '%', s => Math.round(s.Sout / 30) + '/' + Math.round(s.feed * 100), s => Math.abs(s.Sout / 3000 - s.feed) > 0.25 ? 'warn' : ''],
  ['Turbine speed', 'rpm', s => Math.round(s.rpm), s => s.rpm > 3780 ? 'alarm' : ''],
  ['Generator', 'MWe', s => Math.round(s.MWe), () => ''],
  ['Cycle efficiency', '%', s => (s.cyc ? s.cyc.eta * 100 : 0).toFixed(1), s => s.cyc && s.cyc.eta < 0.31 ? 'warn' : ''],
  ['Condenser', 'kPa', s => s.Pc.toFixed(1), s => s.Pc > 25 ? 'alarm' : s.Pc > 15 ? 'warn' : '']
];
function buildReadouts() {
  $('readouts').innerHTML = READ.map((r, i) => `<div class="ro" id="ro${i}"><div class="k">${r[0]}</div><div class="v"><span id="rv${i}">—</span><span class="u">${r[1]}</span></div></div>`).join('');
}

const ANN = [
  ['REACTOR TRIP', s => s.trip, 1], ['TURBINE TRIP', s => s.turbTrip, 1], ['PR HIGH FLUX', s => s.n > 1.03, 1],
  ['STARTUP RATE HIGH', s => s.sur > 2, 0], ['PZR PRESS HIGH', s => s.P > 15.9, 0], ['PZR PRESS LOW', s => s.P < 15.0, 0],
  ['PORV TAILPIPE TEMP HIGH', s => s.Ttp > 80, 0], ['PZR LEVEL HI / LO', s => s.Lp > 80 || s.Lp < 17, 0], ['SG LEVEL LOW', s => s.Ldisp < 30, 0],
  ['SG LEVEL HIGH', s => s.Ldisp > 75, 0], ['RCS FLOW LOW', s => s.F < 0.92, 1], ['MAIN FW PUMP OFF', s => !s.fwPump && (s.n > 0.05 || s.fwLocked), 0],
  ['COND VACUUM LOW', s => s.Pc > 15, 0], ['DNBR LOW', s => s.dnbr < 1.6, 1], ['SUBCOOLING LOW', s => s.scm < 15, 1],
  ['SAFETY INJECTION', s => s.siActive, 1], ['TURBINE OVERSPEED', s => s.rpm > 3780, 1], ['FUEL DAMAGE', s => s.damage > 0.02, 1],
  ['SG RELIEF VALVE OPEN', s => s.Srel > 1, 0], ['ROD CONTROL FAILURE', s => !!s.rodFault, 1], ['LOSS OF OFFSITE POWER', s => !!s.sbo || s.red.lop, 1],
  ['DIESEL GEN RUNNING', s => s.red.edgRun.some(Boolean), 0], ['PROT CHANNEL TRIP / BYPASS', s => s.red.ch.some(c => c !== 'ok'), 1], ['SAFETY TRAIN INOPERABLE', s => [...s.red.hpi, ...s.red.afw, ...s.red.edg].some(x => !x), 0]
];
const ANN_STATE = ANN.map(() => ({ on: false, acked: false }));
function buildAnn() { $('annGrid').innerHTML = ANN.map((a, i) => `<div class="ann" id="an${i}">${a[0]}</div>`).join(''); }
function updateAnn() {
  ANN.forEach((a, i) => {
    const st = ANN_STATE[i], on = !!a[1](S);
    if (on && !st.on) st.acked = false;
    st.on = on;
    const el = $('an' + i);
    el.className = 'ann' + (on ? ' on' + (a[2] ? ' red' : '') + (st.acked ? '' : ' flash') : '');
  });
}

const TRENDS = [
  { l: 'Reactor power', get: s => Math.log10(Math.max(s.n * 100, 1e-7)), min: -7, max: 2.3, ticks: [-6, -4, -2, 0, 2], cur: s => fmtPct(s.n) + ' %' },
  { l: 'Generator', get: s => s.MWe, ref: () => M.def.demand ? M.def.demand(M) : null, min: 0, max: 1100, ticks: [0, 500, 1000], cur: s => Math.round(s.MWe) + ' MWe' },
  { l: 'Tavg · Tref', get: s => s.Tavg, ref: s => tref(s), min: 282, max: 318, ticks: [290, 300, 310], cur: s => s.Tavg.toFixed(1) + ' °C' },
  { l: 'PZR pressure', get: s => s.P, min: 7, max: 17.5, ticks: [10, 13, 15.5], band: [15.2, 15.8], cur: s => s.P.toFixed(2) + ' MPa' },
  { l: 'SG level', get: s => s.Ldisp, min: 0, max: 100, ticks: [15, 50], cur: s => Math.round(s.Ldisp) + ' %' },
  { l: 'Startup rate', get: s => s.sur, min: -1.5, max: 5.5, ticks: [0, 1, 5], cur: s => s.sur.toFixed(2) + ' DPM' }
];
let CS = null;
function buildTrends() {
  $('trends').innerHTML = TRENDS.map((t, i) => `<div><div class="tr-head"><span class="k">${t.l}</span><span class="c" id="tc${i}"></span></div><canvas id="cv${i}" aria-label="${t.l} trend"></canvas></div>`).join('');
  const cs = getComputedStyle(document.documentElement);
  CS = { accent: cs.getPropertyValue('--accent').trim(), dim: cs.getPropertyValue('--ink-dim').trim(), faint: cs.getPropertyValue('--ink-faint').trim(), line: cs.getPropertyValue('--line').trim(), good: cs.getPropertyValue('--good').trim() };
}
function sampleTrend(reset) {
  if (reset) HIST = [];
  HIST.push(TRENDS.map(t => [t.get(S), t.ref ? t.ref(S) : null]));
  if (HIST.length > 600) HIST.shift();
}
function drawTrends() {
  TRENDS.forEach((t, i) => {
    const cv = $('cv' + i); if (!cv) return;
    const dpr = window.devicePixelRatio || 1, w = cv.clientWidth, h = cv.clientHeight;
    if (!w) return;
    if (cv.width !== Math.round(w * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); }
    const g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, h);
    const pad = 4, L = 30;
    const y = v => h - pad - (clamp(v, t.min, t.max) - t.min) / (t.max - t.min) * (h - 2 * pad);
    const x = k => L + (k / 599) * (w - L - 4);
    g.font = '10px "IBM Plex Mono", monospace'; g.textBaseline = 'middle';
    if (t.band) { g.fillStyle = 'rgba(87,201,139,.10)'; g.fillRect(L, y(t.band[1]), w - L - 4, y(t.band[0]) - y(t.band[1])); }
    for (const tk of t.ticks) {
      g.strokeStyle = CS.line; g.lineWidth = 1; g.beginPath(); g.moveTo(L, y(tk) + .5); g.lineTo(w - 4, y(tk) + .5); g.stroke();
      g.fillStyle = CS.faint; g.fillText(i === 0 ? ({ 2: '100%', 0: '1%', '-2': '.01%' }[tk] || '1e' + tk) : String(tk), 2, y(tk));
    }
    const n = HIST.length; if (n < 2) return;
    const off = 600 - n;
    if (t.ref) {
      g.strokeStyle = CS.dim; g.setLineDash([4, 4]); g.lineWidth = 1.2; g.beginPath(); let st = false;
      for (let k = 0; k < n; k++) { const r = HIST[k][i][1]; if (r == null) { st = false; continue; } if (!st) { g.moveTo(x(k + off), y(r)); st = true; } else g.lineTo(x(k + off), y(r)); }
      g.stroke(); g.setLineDash([]);
    }
    g.strokeStyle = CS.accent; g.lineWidth = 1.8; g.lineJoin = 'round'; g.beginPath();
    for (let k = 0; k < n; k++) { const v = HIST[k][i][0]; if (k === 0) g.moveTo(x(k + off), y(v)); else g.lineTo(x(k + off), y(v)); }
    g.stroke();
    const lv = HIST[n - 1][i][0]; g.fillStyle = CS.accent; g.beginPath(); g.arc(x(n - 1 + off), y(lv), 3, 0, 7); g.fill();
  });
}

/* =====================================================================
   Inspector
   ===================================================================== */
function inspect(id, quiet) {
  SEL = id;
  document.querySelectorAll('#pid .comp.sel').forEach(g => g.classList.remove('sel'));
  document.querySelectorAll(`#pid .comp[data-comp="${id}"]`).forEach(g => g.classList.add('sel'));
  document.querySelectorAll('#pid .pipe.psel').forEach(p => p.classList.remove('psel'));
  for (const pid in PIPE_SYS) if (PIPE_SYS[pid] === id && id.startsWith('sys-')) { const p = $('pp-' + pid); if (p) p.classList.add('psel'); }
  if (M && !quiet) { M.inspected.add(id); M.inspectedAt[id] = M.t; }
  const c = COMP[id], ins = INST[id];
  let html;
  if (ins) {
    const L = id.split('-')[0];
    html = `<div><div class="insp-tag">${id} · instrument</div><div class="insp-name">${ins.name}</div>
      <div class="insp-k">Symbol</div><p>ISA-5.1 instrument bubble. The horizontal line through it means it is mounted on the main control board. First letter <b>${L[0]}</b> is the measured variable, second letter <b>${L[1]}</b> is the function: ${L[1] === 'T' ? 'transmitter' : 'indicator'}.</p>
      <div class="insp-k">Measures</div><p>${ins.meas}</p></div>
      <dl class="live" id="inspLive"></dl>`;
  } else if (c) {
    html = `<div><div class="insp-tag">${c.tag}${id.startsWith('sys-') ? '' : ' · component'}</div><div class="insp-name">${c.name}</div>
      <div class="insp-k">How it is drawn</div><p>${c.sym}</p><div class="insp-k">What it does</div><p>${c.role}</p></div>
      <dl class="live" id="inspLive"></dl>`;
  } else html = `<p class="note">Click any symbol on the diagram to inspect it.</p>`;
  $('inspector').innerHTML = html + calcHtml(id);
  $('inspector').querySelectorAll('.ceq-go').forEach(b => b.onclick = () => gotoEq(+b.dataset.eq));
  typesetEl($('inspector'));
  updateInspectorLive();
}
function updateInspectorLive() {
  const el = $('inspLive'); if (!el || !SEL) return;
  const c = COMP[SEL], ins = INST[SEL];
  const rows = ins ? [['Reading', ins.get(S)]] : c ? c.live(S) : [];
  el.innerHTML = rows.length ? rows.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join('') : '<dt>No live data</dt><dd></dd>';
  const cc = CALC[SEL]; if (!cc) return;
  for (const [t] of cc.eqs) {
    const i = EQ_BY_T[t], box = $('ieql-' + i); if (!box) continue;
    let r = []; try { r = EQS[i].live(S) || []; } catch (err) { }
    box.innerHTML = r.map(([k, v]) => `<span class="eq-chip"><b>${k}</b> ${v}</span>`).join('');
  }
}
function calcHtml(id) {
  const cc = CALC[id]; if (!cc) return '';
  const chips = a => a.map(x => `<span class="io-chip">${x}</span>`).join('');
  return `<section class="calc">
    <div class="calc-head"><div class="insp-k">How it’s calculated</div><span class="note">${cc.eqs.length} equation${cc.eqs.length > 1 ? 's' : ''} · live values update as the plant runs</span></div>
    <div class="calc-io"><div class="io"><span class="io-k">Inputs</span>${chips(cc.in)}</div><div class="io-arrow" aria-hidden="true">→</div><div class="io"><span class="io-k">Outputs</span>${chips(cc.out)}</div></div>
    <p class="calc-flow">${cc.flow}</p>
    <ol class="calc-eqs">${cc.eqs.map(([t, note], k) => {
      const i = EQ_BY_T[t], e = EQS[i]; if (!e) return '';
      return `<li class="ceq"><div class="ceq-top"><span class="ceq-step">${k + 1}</span><span class="eq-num">E${e.n}</span><b>${e.t}</b><button class="btn ghost ceq-go" data-eq="${i}">Full explanation</button></div>
        <div class="eq-math">\\[${e.tex}\\]</div><p>${note || e.how}</p><div class="eq-live" id="ieql-${i}"></div></li>`;
    }).join('')}</ol></section>`;
}
function typesetEl(el) {
  const MJ = window.MathJax;
  if (MJ && MJ.typesetPromise) { if (MJ.typesetClear) MJ.typesetClear([el]); MJ.typesetPromise([el]).catch(() => { }); }
  else setTimeout(() => { if (el.isConnected) typesetEl(el); }, 400);
}
function gotoEq(i) {
  location.hash = 'equations';
  setTimeout(() => {
    route(); const card = $('eq-' + i); if (!card) return;
    $('eqFilter').value = ''; $('eqFilter').dispatchEvent(new Event('input'));
    card.scrollIntoView({ block: 'start' }); card.classList.add('flash'); setTimeout(() => card.classList.remove('flash'), 1800);
  }, 60);
}

/* =====================================================================
   Controls
   ===================================================================== */
function setSpeed(v) { SPEED = v; document.querySelectorAll('#speedSeg button').forEach(b => b.setAttribute('aria-pressed', String(+b.dataset.speed === v))); }
function holdBtn(el, dir) {
  const on = e => { if (e) e.preventDefault(); if (S.trip) return; S.rodCmd = dir; el.classList.add('held'); };
  const off = () => { if (S.rodCmd === dir) S.rodCmd = 0; el.classList.remove('held'); };
  el.addEventListener('pointerdown', e => { el.setPointerCapture && el.setPointerCapture(e.pointerId); on(e); });
  ['pointerup', 'pointercancel', 'lostpointercapture', 'blur'].forEach(ev => el.addEventListener(ev, off));
  el.addEventListener('keydown', e => { if (e.key === ' ' || e.key === 'Enter') { e.preventDefault(); on(); } });
  el.addEventListener('keyup', e => { if (e.key === ' ' || e.key === 'Enter') off(); });
}
function wireControls() {
  document.querySelectorAll('#speedSeg button').forEach(b => b.addEventListener('click', () => setSpeed(+b.dataset.speed)));
  holdBtn($('rodIn'), -1); holdBtn($('rodOut'), 1);
  $('rodAuto').onclick = () => { if (!S.trip) { S.rodAuto = !S.rodAuto; log('Rod control ' + (S.rodAuto ? 'AUTO' : 'MANUAL')); } };
  $('borate').onclick = () => { S.boronTarget = Math.min(2500, S.boronTarget + 10); };
  $('dilute').onclick = () => { S.boronTarget = Math.max(0, S.boronTarget - 10); };
  $('pumpRow').innerHTML = [0, 1, 2, 3].map(i => `<button class="btn" data-pump="${i}"><span class="lamp" id="rcpL${i}"></span>${'ABCD'[i]}</button>`).join('');
  $('pumpRow').querySelectorAll('button').forEach(b => b.onclick = () => { const i = +b.dataset.pump; if (S.pumpLocked[i]) return; S.pumpOn[i] = !S.pumpOn[i]; log(`RCP-${'ABCD'[i]} ${S.pumpOn[i] ? 'started' : 'stopped'}`, S.pumpOn[i] ? 'info' : 'warn'); });
  $('scram').onclick = () => reactorTrip(S, 'Manual trip by operator');
  $('rpsReset').onclick = () => {
    const c = rpsCause(S);
    if (S.rod > 0.5) return toast('Wait for all rods to reach the bottom before resetting.');
    if (c) return toast('Cannot reset: ' + c + ' is still present.', 'alarm');
    S.trip = false; S.tripCause = ''; log('Reactor trip reset. Rods are still fully inserted.', 'good');
  };
  $('pzrAuto').onclick = () => { S.pzrAuto = !S.pzrAuto; log('Pressurizer pressure control ' + (S.pzrAuto ? 'AUTO' : 'MANUAL')); };
  $('htr').oninput = e => { if (!S.pzrAuto) S.htr = e.target.value / 100; };
  $('spray').oninput = e => { if (!S.pzrAuto) S.spray = e.target.value / 100; };
  $('porvAuto').onclick = () => { S.porvMode = 'auto'; };
  $('porvOpen').onclick = () => { S.porvMode = S.porvMode === 'open' ? 'auto' : 'open'; log('PORV ' + (S.porvMode === 'open' ? 'opened manually' : 'returned to AUTO')); };
  $('blockBtn').onclick = () => { S.block = !S.block; log('PORV block valve ' + (S.block ? 'OPENED' : 'CLOSED'), S.block ? 'warn' : 'good'); };
  $('siOn').onclick = () => { if (!S.siActive) { S.siActive = true; if (S.siMode === 'off') S.siMode = 'auto'; log('Safety injection actuated manually', 'alarm'); } };
  $('siOff').onclick = () => { if (S.siActive || S.siMode !== 'off') { if (S.siActive && M && S.scm < 20) M.flags.siStopLow = true; S.siActive = false; S.siMode = 'off'; log(`Safety injection stopped and blocked (subcooling ${S.scm.toFixed(1)} °C)`, 'warn'); } };
  $('siArm').onclick = () => { S.siMode = 'auto'; log('Safety injection re-armed'); };
  $('latch').onclick = () => {
    if (S.trip) return toast('The turbine cannot be latched while the reactor is tripped.');
    if (S.Pc >= 25) return toast('Restore condenser vacuum before latching the turbine.');
    S.turbTrip = false; S.rpmTarget = 0; S.rpmRef = S.rpm; log('Turbine latched');
  };
  $('roll').onclick = () => { if (!S.turbTrip && !S.breaker) { S.rpmTarget = 3606; S.rpmRef = S.rpm; log('Turbine rolling to 3600 rpm'); } };
  $('turbTripBtn').onclick = () => turbineTrip(S, 'Manual trip by operator');
  $('breakerBtn').onclick = () => {
    const s = S; if (s.breaker || s.turbTrip) return;
    const ph = ((s.syncPhase % 360) + 540) % 360 - 180;
    if (Math.abs(s.rpm - 3600) < 20 && Math.abs(ph) < 20) { s.breaker = true; s.loadSet = Math.max(s.tv * 100 + 2, 5); log('Generator breaker closed: unit on line', 'good'); }
    else { if (M) M.flags.outOfPhase = true; log(`Out-of-phase closure (${Math.round(ph)}° off): breaker tripped open`, 'alarm'); turbineTrip(s, 'Out-of-phase synchronization'); }
  };
  $('load').oninput = e => { if (S.breaker) S.loadSet = +e.target.value; };
  $('dumpAuto').onclick = () => { S.dumpAuto = !S.dumpAuto; log('Steam dumps ' + (S.dumpAuto ? 'AUTO' : 'OFF')); };
  $('relIso').onclick = () => { S.relIso = !S.relIso; log(S.relIso ? 'SG atmospheric relief valve isolated (block valve closed)' : 'SG atmospheric relief valve block valve reopened', S.relIso ? 'good' : 'warn'); };
  $('mfpBtn').onclick = () => { if (S.fwLocked) return toast('Main feed pump is locked out.'); S.fwPump = !S.fwPump; log('Main FW pump ' + (S.fwPump ? 'started' : 'stopped'), S.fwPump ? 'info' : 'warn'); };
  $('afwBtn').onclick = () => { S.afw = !S.afw; log('AFW pump ' + (S.afw ? 'started' : 'stopped'), S.afw ? 'good' : 'warn'); };
  $('fwAuto').onclick = () => { S.fwAuto = !S.fwAuto; log('Feedwater control ' + (S.fwAuto ? 'AUTO' : 'MANUAL')); };
  $('fcv').oninput = e => { if (!S.fwAuto) S.fvCmd = e.target.value / 100; };
  $('cwBtn').onclick = () => { S.cw = !S.cw; log('Circulating water pumps ' + (S.cw ? 'started' : 'stopped'), S.cw ? 'info' : 'warn'); };
  $('btnAck').onclick = () => { let any = false; ANN_STATE.forEach(a => { if (a.on) { a.acked = true; any = true; } }); if (any && M) M.ack = true; updateAnn(); };
  $('btnHint').onclick = () => { const h = M.def.hints; if (!h || !h.length) return; M.hint = (M.hint + 1) % h.length; $('hintBox').hidden = false; $('hintBox').textContent = `Hint ${M.hint + 1}/${h.length}: ${h[M.hint]}`; };
  $('btnRestart').onclick = () => startMission(M.def);
  $('btnLegend').onclick = () => { const L = $('legend'); L.hidden = !L.hidden; $('btnLegend').setAttribute('aria-pressed', String(!L.hidden)); };
  $('btnMissions').onclick = openBoard;
  $('boardClose').onclick = () => { $('board').hidden = true; };
  $('dbRetry').onclick = () => { $('debrief').hidden = true; startMission(M.def); };
  $('dbNext').onclick = () => { $('debrief').hidden = true; startMission(MISSIONS[MISSIONS.indexOf(M.def) + 1]); };
  $('dbFree').onclick = () => { $('debrief').hidden = true; M.def = Object.assign({}, MISSIONS[MISSIONS.length - 1], { title: 'Free play' }); M.finished = false; $('mTitle').textContent = 'Free Play'; $('mNum').textContent = 'SANDBOX'; renderObjectives(); };
  document.addEventListener('keydown', e => { if (e.key === 'Escape') { $('board').hidden = true; } });
  const pid = $('pid');
  pid.addEventListener('click', e => { const g = e.target.closest('[data-comp]'); if (g && COMP[g.dataset.comp] || g && INST[g.dataset.comp]) inspect(g.dataset.comp); });
  pid.addEventListener('keydown', e => { if (e.key === 'Enter' || e.key === ' ') { const g = e.target.closest('.comp'); if (g) { e.preventDefault(); inspect(g.dataset.comp); } } });
}
function openBoard() {
  const prog = loadProgress();
  $('mgrid').innerHTML = MISSIONS.map((d, i) => {
    const st = prog[d.id] || 0;
    return `<article class="mcard"><div class="n"><span>${d.sandbox ? 'SANDBOX' : 'MISSION ' + String(i + 1).padStart(2, '0')}</span>${d.sandbox ? '' : `<span class="stars">${'★'.repeat(st)}<span class="off">${'★'.repeat(3 - st)}</span></span>`}</div>
      <h3>${d.title}</h3><p>${d.blurb}</p><div class="m-chips">${d.chips.map(c => `<span class="chip">${c}</span>`).join('')}</div>
      <button class="btn${i === nextUp(prog) ? ' primary' : ''}" data-m="${i}">${st ? 'Replay' : 'Start'}</button></article>`;
  }).join('');
  $('mgrid').querySelectorAll('button').forEach(b => b.onclick = () => { $('board').hidden = true; startMission(MISSIONS[+b.dataset.m]); });
  $('board').hidden = false; $('boardClose').focus();
}
const nextUp = prog => { const i = MISSIONS.findIndex(d => !d.sandbox && !prog[d.id]); return i < 0 ? MISSIONS.length - 1 : i; };

/* =====================================================================
   Per-frame visuals & periodic UI
   ===================================================================== */
let FLOWS = [], spinOff = {};
function flowVal(k) {
  const s = S;
  switch (k) {
    case 'rcs': return s.Feff;
    case 'surge': return clamp(Math.abs(s.dTavg) * 25, 0, 0.8);
    case 'spray': return s.sprayEff;
    case 'porv': return s.porvFlow + s.svFlow;
    case 'si': return s.siFlow;
    case 'steam': return s.Sout / 3000;
    case 'turb': return s.Sturb / 3000;
    case 'rel': return s.Srel / 700;
    case 'dump': return s.Sdump / 1200;
    case 'feed': return s.feedMain;
    case 'afw': return s.afwFlow * 4;
    case 'cw': return s.cw ? 0.9 : 0;
    case 'elec': return s.MWe / 1000;
  }
  return 0;
}
const lerpC = (a, b, t) => `rgb(${a.map((v, i) => Math.round(v + (b[i] - v) * t)).join(',')})`;
function animate(dtr) {
  const s = S;
  for (const f of FLOWS) {
    const v = flowVal(f.k);
    f.el.style.opacity = v > 0.005 ? Math.min(1, 0.35 + v) : 0;
    if (!RM) { f.off -= dtr * 70 * Math.min(1.4, v); f.el.style.strokeDashoffset = f.off.toFixed(1); }
  }
  // spinning rotors
  const spins = { rcp: s.pumpSp.reduce((a, b) => a + b, 0) / 4, hpi: s.siActive ? 1 : 0, cp: s.fwPump ? 1 : 0, mfp: s.fwPump ? 1 : 0, afw: s.afw ? 1 : 0, cwp: s.cw ? 1 : 0, gen: s.rpm / 3600 };
  for (const k in spins) {
    const el = $('spin-' + k); if (!el) continue;
    spinOff[k] = (spinOff[k] || 0) - (RM ? 0 : dtr * 60 * spins[k]);
    el.style.strokeDashoffset = spinOff[k].toFixed(1);
    const lamp = $('lamp-' + k); if (lamp) lamp.setAttribute('class', spins[k] > 0.5 ? 'lamp-on' : 'lamp-off');
  }
  // rods, core glow, fuel colour
  const tip = 320 + (1 - s.rod / 100) * 140;
  for (let i = 0; i < 5; i++) $('rod' + i).setAttribute('y2', tip.toFixed(1));
  $('glow').setAttribute('opacity', clamp((Math.log10(Math.max(s.n, 1e-9)) + 6) / 6, 0, 1).toFixed(3));
  const ft = clamp((s.Tfuel - 300) / 1100, 0, 1), fc = lerpC([107, 122, 134], [255, 140, 70], ft);
  for (let i = 0; i < 6; i++) $('fuel' + i).setAttribute('fill', fc);
  // pressurizer
  const py = 216 - s.Lp * 1.4; $('pzrWater').setAttribute('y', py.toFixed(1)); $('pzrWater').setAttribute('height', (222 - py).toFixed(1));
  const hOn = s.Lp < 12 ? 0 : s.htr;
  $('pzrHtr').style.stroke = hOn > 0.02 ? lerpC([94, 109, 121], [255, 110, 50], hOn) : '';
  $('sprayFan').setAttribute('opacity', s.sprayEff > 0.02 ? 0.4 + s.sprayEff * 0.6 : 0);
  // steam generator
  const sy = 245 - s.Ldisp * 1.1; $('sgWater').setAttribute('y', sy.toFixed(1)); $('sgWater').setAttribute('height', (482 - sy).toFixed(1));
  // valves (fill = closed fraction)
  const vf = { spray: s.sprayEff, block: s.block ? 1 : 0, porv: s.porvActual ? 1 : 0, relief: s.Srel > 1 ? 1 : 0, msiv: 1, tcv: s.tv, dump: s.dump, fcv: s.fwPump ? s.fv : 0 };
  for (const k in vf) { const el = $('vb-' + k); if (el) el.setAttribute('fill-opacity', (0.08 + 0.85 * (1 - clamp(vf[k], 0, 1))).toFixed(2)); }
  $('brk').style.fill = s.breaker ? 'var(--ink)' : '';
  // plumes
  const heat = clamp((s.Sturb - s.MWe + s.Sdump) / 2000, 0, 1) * (s.cw ? 1 : 0);
  for (const p of PUFF_T) {
    if (!RM) p.ph = (p.ph + dtr * 0.18) % 1;
    p.el.setAttribute('cx', (1140 + Math.sin(p.ph * 5 + p.ph) * 8 + p.ph * 30).toFixed(1)); p.el.setAttribute('cy', (372 - p.ph * 95).toFixed(1));
    p.el.setAttribute('r', (10 + p.ph * 22).toFixed(1)); p.el.setAttribute('opacity', ((1 - p.ph) * 0.22 * heat).toFixed(3));
  }
  const rel = clamp(s.Srel / 400, 0, 1);
  for (const p of PUFF_R) {
    if (!RM) p.ph = (p.ph + dtr * 0.7) % 1;
    p.el.setAttribute('cx', (640 + p.ph * 10).toFixed(1)); p.el.setAttribute('cy', (60 - p.ph * 45).toFixed(1));
    p.el.setAttribute('r', (4 + p.ph * 12).toFixed(1)); p.el.setAttribute('opacity', ((1 - p.ph) * 0.6 * rel).toFixed(3));
  }
  // synchroscope
  const showSync = !s.breaker && s.rpm > 3000;
  $('ssNeedle').setAttribute('transform', `rotate(${showSync ? s.syncPhase.toFixed(1) : 0} 40 40)`);
  $('ssNeedle').style.opacity = showSync || s.breaker ? 1 : 0.25;
}

function setToggle(id, on) { $(id).setAttribute('aria-pressed', String(!!on)); }
function setLamp(id, on) { $(id).className = 'lamp' + (on ? ' on' : ''); }
function updateUI() {
  const s = S;
  // header
  const pill = $('plantStatus');
  let txt, cls;
  if (s.coreDamaged) { txt = 'Core damage'; cls = 'alarm'; }
  else if (s.trip) { txt = 'Reactor tripped'; cls = 'alarm'; }
  else if (s.n < 1e-4 && s.rhoPcm < -20) { txt = 'Subcritical'; cls = 'dim'; }
  else if (s.n < 0.02) { txt = 'Critical · low power'; cls = 'warn'; }
  else { txt = 'At power ' + Math.round(s.n * 100) + '%'; cls = 'good'; }
  pill.textContent = txt; pill.className = 'pill ' + cls;
  $('simClock').textContent = mmss(M.t);
  // readouts
  READ.forEach((r, i) => { $('rv' + i).textContent = r[2](s); $('ro' + i).className = 'ro ' + r[3](s); });
  for (const id in INST) { const el = $('val-' + id); if (el) el.textContent = INST[id].get(s); }
  updateAnn();
  updateRed();
  updateInspectorLive();
  // mission
  if (M.def.hud) $('mHud').textContent = M.def.hud(s, M); else $('mHud').textContent = '';
  for (const o of M.def.objectives) if (o.hold && !M.done[o.id]) { const el = $('hb-' + o.id); if (el) el.style.width = (100 * clamp((M.holds[o.id] || 0) / o.hold, 0, 1)) + '%'; }
  const tg = new Set(M.def.targets ? M.def.targets.filter(t => !M.inspected.has(t)) : []);
  document.querySelectorAll('#pid .comp').forEach(g => g.classList.toggle('target', tg.has(g.dataset.comp)));
  // controls
  $('rodTxt').textContent = `${Math.round(s.rod * 2.28)} / 228 steps${s.rodMove ? (s.rodMove > 0 ? ' ▲' : ' ▼') : ''}${s.rodStop ? ' · ROD STOP' : ''}`;
  $('rodFill').style.width = s.rod + '%';
  setToggle('rodAuto', s.rodAuto);
  ['rodIn', 'rodOut', 'rodAuto'].forEach(id => $(id).disabled = s.trip || !!s.rodFault);
  if (s.rodFault) $('rodTxt').textContent += ' · FROZEN';
  $('boronTxt').textContent = `${Math.round(s.boron)} → ${Math.round(s.boronTarget)} ppm`;
  for (let i = 0; i < 4; i++) { setLamp('rcpL' + i, s.pumpOn[i]); $('pumpRow').children[i].disabled = s.pumpLocked[i]; }
  $('scram').disabled = s.trip; $('rpsReset').disabled = !s.trip;
  setToggle('pzrAuto', s.pzrAuto); $('pzrAuto').textContent = s.pzrAuto ? 'Auto' : 'Manual';
  $('htr').disabled = s.pzrAuto; $('spray').disabled = s.pzrAuto;
  if (s.pzrAuto || document.activeElement !== $('htr')) $('htr').value = Math.round(s.htr * 100);
  if (s.pzrAuto || document.activeElement !== $('spray')) $('spray').value = Math.round(s.spray * 100);
  $('htrOut').textContent = Math.round((s.Lp < 12 ? 0 : s.htr) * 100) + ' %' + (s.Lp < 12 ? ' (cut off)' : '');
  $('sprayOut').textContent = Math.round(s.spray * 100) + ' %';
  setToggle('porvAuto', s.porvMode === 'auto'); setToggle('porvOpen', s.porvMode === 'open'); setLamp('porvLamp', s.porvCmd);
  $('porvTxt').textContent = s.porvCmd ? 'OPEN' : 'CLOSED';
  setLamp('blockLamp', s.block); $('blockTxt').textContent = s.block ? 'Open · close it' : 'Closed · open it';
  $('siTxt').textContent = s.siActive ? `INJECTING ${Math.round(s.siFlow * 100)}%` : s.siMode === 'off' ? 'BLOCKED' : 'ARMED (12.8 MPa)';
  $('siOn').disabled = s.siActive; $('siOff').disabled = !s.siActive && s.siMode === 'off'; $('siArm').disabled = s.siMode !== 'off' || s.siActive;
  $('turbTxt').textContent = s.turbTrip ? `TRIPPED · ${Math.round(s.rpm)} rpm` : s.breaker ? `ON LINE · ${Math.round(s.MWe)} MWe` : s.rpmTarget > 0 ? `ROLLING · ${Math.round(s.rpm)} rpm` : `LATCHED · ${Math.round(s.rpm)} rpm`;
  $('latch').disabled = !s.turbTrip; $('roll').disabled = s.turbTrip || s.breaker || s.rpmTarget > 0; $('turbTripBtn').disabled = s.turbTrip;
  $('breakerBtn').disabled = s.breaker || s.turbTrip || s.rpm < 3400; setLamp('brkLamp', s.breaker);
  $('breakerBtn').lastChild.textContent = s.breaker ? 'Breaker closed' : 'Close breaker';
  const ph = ((s.syncPhase % 360) + 540) % 360 - 180;
  $('syncTxt').textContent = s.breaker ? 'In sync with the 60 Hz grid.' : s.rpm > 3000 ? `Slip ${((s.rpm - 3600) / 60).toFixed(2)} Hz · phase ${Math.round(ph)}°. Close inside ±20°.` : 'Roll the turbine to 3600 rpm to synchronize.';
  $('load').disabled = !s.breaker;
  if (document.activeElement !== $('load')) $('load').value = s.loadSet.toFixed(1);
  $('loadOut').textContent = `${s.loadSet.toFixed(1)} % (valve ${(s.tv * 100).toFixed(1)} %)`;
  setToggle('dumpAuto', s.dumpAuto); $('dumpAuto').textContent = s.dumpAuto ? 'Auto' : 'Off';
  setLamp('relLamp', s.Srel > 1); $('relTxt').textContent = s.relIso ? 'Isolated · reopen' : 'Isolate';
  setLamp('mfpLamp', s.fwPump); $('mfpBtn').disabled = s.fwLocked;
  setLamp('afwLamp', s.afw); setLamp('cwLamp', s.cw);
  setToggle('fwAuto', s.fwAuto); $('fwAuto').textContent = s.fwAuto ? 'Auto' : 'Manual'; $('fcv').disabled = s.fwAuto;
  if (s.fwAuto || document.activeElement !== $('fcv')) $('fcv').value = Math.round(s.fvCmd * 100);
  $('fcvOut').textContent = Math.round(s.fv * 100) + ' %';
  syncLab(); updateLabOut();
}

/* =====================================================================
   Thermodynamics lab UI
   ===================================================================== */
const LAB_CTL = [
  { h: 'Turbine' },
  { k: 'etaT', l: 'Isentropic efficiency', min: 60, max: 95, step: 1, toV: v => v / 100, fromV: v => v * 100, fmt: v => Math.round(v * 100) + ' %' },
  { k: 'msr', l: 'Moisture separator reheater', toggle: true },
  { k: 'Trh', l: 'Reheat temperature', min: 190, max: 300, step: 5, toV: v => v, fromV: v => v, fmt: v => v + ' °C', dis: L => !L.msr },
  { k: 'Pcr', l: 'Crossover (reheat) pressure', min: 0.3, max: 2.5, step: 0.1, toV: v => v, fromV: v => v, fmt: v => v.toFixed(1) + ' MPa', dis: L => !L.msr },
  { h: 'Feedwater' },
  { k: 'nFWH', l: 'Feedwater heaters', min: 0, max: 7, step: 1, toV: v => v, fromV: v => v, fmt: v => v + (v === 1 ? ' heater' : ' heaters') },
  { k: 'etaP', l: 'Feed pump efficiency', min: 40, max: 95, step: 1, toV: v => v / 100, fromV: v => v * 100, fmt: v => Math.round(v * 100) + ' %' },
  { h: 'Condenser' },
  { k: 'cwT', l: 'Cooling water inlet', min: 5, max: 35, step: 1, toV: v => v, fromV: v => v, fmt: v => v + ' °C' },
  { k: 'cwN', l: 'Circulating water pumps', min: 1, max: 3, step: 1, toV: v => v, fromV: v => v, fmt: v => v + ' of 3' },
  { k: 'clean', l: 'Tube cleanliness', min: 40, max: 100, step: 5, toV: v => v / 100, fromV: v => v * 100, fmt: v => Math.round(v * 100) + ' %' },
  { k: 'air', l: 'Air in-leakage', min: 0, max: 8, step: 0.1, toV: v => v, fromV: v => v, fmt: v => v.toFixed(1) + ' kPa' }
];
const LAB_TRY = [
  ['Hot summer day', { cwT: 32 }], ['Fouled tubes', { clean: 0.5 }], ['Air leak', { air: 5 }],
  ['No feed heaters', { nFWH: 0 }], ['No reheater', { msr: false }], ['Worn turbine', { etaT: 0.7 }], ['Winter + tuned', { cwT: 6, etaT: 0.93, nFWH: 7, Trh: 285 }]
];
function buildLab() {
  $('labCtl').innerHTML = LAB_CTL.map(c => c.h ? `<h4>${c.h}</h4>` : c.toggle
    ? `<div class="row"><span class="note" style="flex:1;color:var(--ink-dim)">${c.l}</span><button class="btn toggle" id="lab-${c.k}" aria-pressed="true">On</button></div>`
    : `<label class="slider" for="lab-${c.k}">${c.l} <output id="labo-${c.k}"></output><input type="range" id="lab-${c.k}" min="${c.min}" max="${c.max}" step="${c.step}"></label>`).join('');
  for (const c of LAB_CTL) {
    if (!c.k) continue;
    const el = $('lab-' + c.k);
    if (c.toggle) el.onclick = () => { S.lab[c.k] = !S.lab[c.k]; S.cycKey = ''; syncLab(true); };
    else el.oninput = () => { S.lab[c.k] = c.toV(+el.value); S.cycKey = ''; syncLab(true); };
  }
  $('labTry').innerHTML = LAB_TRY.map(([t], i) => `<button class="btn ghost" data-try="${i}">${t}</button>`).join('');
  $('labTry').querySelectorAll('button').forEach(b => b.onclick = () => {
    const [t, p] = LAB_TRY[+b.dataset.try]; Object.assign(S.lab, p); S.cycKey = ''; syncLab(true); log('Thermo lab experiment: ' + t);
  });
  $('labReset').onclick = () => { S.lab = Object.assign({}, LAB_DESIGN); S.cycKey = ''; syncLab(true); log('Thermo lab reset to design values'); };
}
function syncLab(force) {
  const L = S.lab;
  for (const c of LAB_CTL) {
    if (!c.k) continue;
    const el = $('lab-' + c.k);
    if (c.toggle) { el.setAttribute('aria-pressed', String(!!L[c.k])); el.textContent = L[c.k] ? 'On' : 'Off'; continue; }
    if (force || document.activeElement !== el) el.value = c.fromV(L[c.k]);
    $('labo-' + c.k).textContent = c.fmt(L[c.k]);
    el.disabled = !!(c.dis && c.dis(L));
  }
  if (force) { updateCycle(S); updateLabOut(); drawTS(); }
}
function updateLabOut() {
  const s = S, c = s.cyc; if (!c) return;
  const kgs = s.Sturb > 1 ? s.Sturb * 1000 / c.Qin : 0;
  const row = (k, v, cls = '', sub = '') => `<div class="${cls}"><dt>${k}${sub ? `<span class="sub">${sub}</span>` : ''}</dt><dd>${v}</dd></div>`;
  $('labOut').innerHTML =
    row('Cycle efficiency η', (c.eta * 100).toFixed(1) + ' %', 'big', '(W<sub>t</sub> − W<sub>p</sub>) / Q<sub>in</sub>') +
    row('Carnot limit', (c.carnot * 100).toFixed(1) + ' %', '', `1 − T<sub>C</sub>/T<sub>H</sub>, ${Math.round(c.Tc)} °C ↔ ${Math.round(c.msr ? Math.max(c.Tin, c.Trh) : c.Tin)} °C`) +
    row('Turbine work W<sub>t</sub>', c.Wt.toFixed(0) + ' kJ/kg') +
    row('Pump work W<sub>p</sub>', c.Wp.toFixed(1) + ' kJ/kg', '', `back-work ratio ${(100 * c.Wp / c.Wt).toFixed(1)} %`) +
    row('Heat in Q<sub>in</sub>', c.Qin.toFixed(0) + ' kJ/kg', '', c.msr ? `incl. reheat ${c.Qrh.toFixed(0)} kJ/kg` : '') +
    row('Heat out Q<sub>out</sub>', c.Qout.toFixed(0) + ' kJ/kg') +
    row('LP exhaust quality x', c.x6.toFixed(3), c.x6 < 0.85 ? 'bad' : c.x6 < 0.88 ? 'warn' : '', `${Math.round((1 - c.x6) * 100)}% water droplets`) +
    row('Feedwater temperature', c.Tfeed.toFixed(0) + ' °C') +
    row('Condenser pressure', s.Pc.toFixed(2) + ' kPa', s.Pc > 15 ? 'bad' : s.Pc > 9 ? 'warn' : '', `saturation ${c.Tc.toFixed(1)} °C`) +
    row('Cooling water rise', s.cwRise.toFixed(1) + ' °C', '', `${s.lab.cwT} → ${(s.lab.cwT + s.cwRise).toFixed(1)} °C`) +
    row('Steam flow', Math.round(kgs) + ' kg/s') +
    row('Electrical output', Math.round(s.MWe) + ' MWe', '', `heat rejected ${Math.round(s.Qcond)} MW`);
  $('tsNote').textContent = `SG ${(c.Pin / 1000).toFixed(2)} MPa · condenser ${c.Pc.toFixed(1)} kPa`;
}
function drawTS() {
  const cv = $('tsCanvas'), c = S.cyc; if (!cv || !c) return;
  const dpr = window.devicePixelRatio || 1, w = cv.clientWidth, h = cv.clientHeight; if (!w) return;
  if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); }
  const g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, h);
  const cs = getComputedStyle(document.documentElement), col = n => cs.getPropertyValue(n).trim();
  const L = 44, R = 12, T = 12, B = 30, sMax = 9.2, TMax = 390;
  const X = sv => L + sv / sMax * (w - L - R), Y = tv => h - B - tv / TMax * (h - T - B);
  g.font = '10.5px "IBM Plex Mono", monospace'; g.textBaseline = 'middle';
  for (let t = 0; t <= 350; t += 50) { g.strokeStyle = col('--line'); g.lineWidth = 1; g.beginPath(); g.moveTo(L, Y(t) + .5); g.lineTo(w - R, Y(t) + .5); g.stroke(); g.fillStyle = col('--ink-faint'); g.textAlign = 'right'; g.fillText(t, L - 6, Y(t)); }
  g.textAlign = 'center';
  for (let sv = 0; sv <= 9; sv++) { g.fillStyle = col('--ink-faint'); g.fillText(sv, X(sv), h - B + 12); }
  g.fillText('entropy s, kJ/kg·K', (L + w - R) / 2, h - 6);
  g.save(); g.translate(11, (T + h - B) / 2); g.rotate(-Math.PI / 2); g.fillText('T, °C', 0, 0); g.restore();
  // saturation dome
  g.strokeStyle = col('--ink-faint'); g.lineWidth = 1.5; g.beginPath();
  SAT.forEach((r, i) => i ? g.lineTo(X(r[5]), Y(r[0])) : g.moveTo(X(r[5]), Y(r[0])));
  for (let i = SAT.length - 1; i >= 0; i--) g.lineTo(X(SAT[i][6]), Y(SAT[i][0]));
  g.stroke();
  g.fillStyle = col('--ink-faint'); g.textAlign = 'left';
  g.fillText('liquid', X(0.25), Y(200)); g.fillText('wet steam (inside dome)', X(3.6), Y(120)); g.fillText('vapor', X(7.6), Y(200));
  // cycle path pieces
  const liq = (t0, t1) => { const p = []; for (let i = 0; i <= 12; i++) { const st = satByT(t0 + (t1 - t0) * i / 12); p.push([st.sf, st.T]); } return p; };
  const expPath = (hIn, sIn, P0, P1) => { const p = []; for (let i = 0; i <= 16; i++) { const P = P0 * Math.pow(P1 / P0, i / 16), st = stateFromPH(P, c.exp(hIn, sIn, P)); p.push([st.s, st.T]); } return p; };
  const top = satByP(c.Pin), cond = satByP(c.Pc);
  const segs = [];
  segs.push([col('--feed'), liq(c.Tc, c.Tfeed)]);
  segs.push([col('--hot'), liq(c.Tfeed, c.Tin).concat([[top.sg, c.Tin]])]);
  if (c.msr) {
    const cr = satByP(c.Pcr), crSt = stateFromPH(c.Pcr, c.hcr);
    segs.push([col('--steam'), expPath(c.h3, c.s3, c.Pin, c.Pcr)]);
    const rh = [[crSt.s, cr.T], [cr.sg, cr.T]];
    for (let i = 1; i <= 10; i++) { const Tt = cr.T + (c.Trh - cr.T) * i / 10; rh.push([cr.sg + CP_SH * Math.log((Tt + 273.15) / (cr.T + 273.15)), Tt]); }
    segs.push([col('--hot'), rh]);
    segs.push([col('--steam'), expPath(c.h5, c.s5, c.Pcr, c.Pc)]);
  } else segs.push([col('--steam'), expPath(c.h3, c.s3, c.Pin, c.Pc)]);
  const s6 = stateFromPH(c.Pc, c.h6).s;
  segs.push([col('--cw'), [[s6, cond.T], [cond.sf, cond.T]]]);
  // net-work area
  g.fillStyle = 'rgba(242,180,64,0.10)'; g.beginPath();
  segs.forEach(([, p], i) => p.forEach(([sv, tv], j) => (i === 0 && j === 0) ? g.moveTo(X(sv), Y(tv)) : g.lineTo(X(sv), Y(tv))));
  g.closePath(); g.fill();
  g.lineWidth = 2.6; g.lineJoin = 'round';
  for (const [cl, p] of segs) { g.strokeStyle = cl; g.beginPath(); p.forEach(([sv, tv], j) => j ? g.lineTo(X(sv), Y(tv)) : g.moveTo(X(sv), Y(tv))); g.stroke(); }
  // extraction points
  g.fillStyle = col('--feed');
  for (const e of c.ex) { const st = stateFromPH(e.P, e.hext); g.beginPath(); g.arc(X(st.s), Y(st.T), 3, 0, 7); g.fill(); }
  // ideal (isentropic) expansion for comparison
  g.setLineDash([4, 4]); g.strokeStyle = col('--ink-dim'); g.lineWidth = 1.2; g.beginPath();
  g.moveTo(X(c.s3), Y(c.Tin)); g.lineTo(X(c.s3), Y(c.msr ? satByP(c.Pcr).T : c.Tc));
  if (c.msr) { g.moveTo(X(c.s5), Y(c.Trh)); g.lineTo(X(c.s5), Y(c.Tc)); }
  g.stroke(); g.setLineDash([]);
  // state labels
  const lab = (t, sv, tv, dx = 8, dy = -8) => { g.fillStyle = col('--ink'); g.beginPath(); g.arc(X(sv), Y(tv), 3.5, 0, 7); g.fill(); g.font = '600 12px "IBM Plex Mono", monospace'; g.fillText(t, X(sv) + dx, Y(tv) + dy); };
  g.textAlign = 'left';
  lab('1', cond.sf, c.Tc, -4, -12); lab('2', satByT(c.Tfeed).sf, c.Tfeed, -18, 0); lab('3', top.sg, c.Tin, 6, -10);
  if (c.msr) { const crSt = stateFromPH(c.Pcr, c.hcr); lab('4', crSt.s, satByP(c.Pcr).T, -16, -8); lab('5', c.s5, c.Trh, 6, -8); }
  lab(c.msr ? '6' : '4', s6, c.Tc, 6, -10);
  g.font = '10.5px "IBM Plex Mono", monospace'; g.fillStyle = col('--ink-dim'); g.textAlign = 'right';
  g.fillText('dashed = ideal isentropic expansion · shaded area = net work', w - R - 4, T + 8);
}

/* =====================================================================
   Equations reference (second tab)
   Every equation the simulator integrates, with what it means, how it is
   used, its symbols, and live values from the running plant.
   ===================================================================== */
const R = String.raw;
const f1 = (v, d = 1) => (+v).toFixed(d);
const EQ_SECTIONS = [
  ['kin', 'Reactor kinetics & reactivity', 'How the chain reaction grows, shrinks and responds to rods, boron and temperature.'],
  ['heat', 'Core heat & fuel', 'Turning neutron population into heat, including decay heat after shutdown.'],
  ['rcs', 'Reactor coolant system', 'Moving heat from the core to the steam generator, and the thermal margins that protect the fuel.'],
  ['pzr', 'Pressurizer & inventory', 'Primary pressure, pressurizer level, relief valves and safety injection.'],
  ['sg', 'Steam generator & feedwater', 'Steam production, steam pressure, dumps, relief valves and level control.'],
  ['tg', 'Turbine-generator', 'Shaft power, speed control and synchronizing to the grid.'],
  ['cond', 'Condenser', 'Rejecting heat to cooling water, which sets condenser pressure.'],
  ['cyc', 'Rankine cycle (thermodynamics lab)', 'Steam-table thermodynamics that sets how much of the heat becomes electricity.'],
  ['rps', 'Protection setpoints', 'Automatic trips and actuations and the conditions that fire them.'],
  ['num', 'Numerical methods', 'How the equations are stepped forward in time.']
];
const EQS = [
  /* ---------------- kinetics ---------------- */
  { sec: 'kin', t: 'Reactivity', tex: R`\rho = \frac{k_\text{eff}-1}{k_\text{eff}}, \qquad 1\ \text{pcm} = 10^{-5}`,
    what: R`\(k_\text{eff}\) is the ratio of neutrons in one generation to the generation before. Reactivity \(\rho\) measures how far the core is from exactly critical (\(k_\text{eff}=1\), \(\rho=0\)). It is quoted in pcm, "per cent mille".`,
    how: R`Every reactivity effect in the simulator (rods, boron, temperatures) is added up in pcm. The total drives the point-kinetics equations. The Reactivity readout shows it.`,
    vars: [[R`k_\text{eff}`, 'effective multiplication factor', 'dimensionless'], [R`\rho`, 'reactivity', 'pcm']],
    live: s => [['ρ', Math.round(s.rhoPcm) + ' pcm'], ['k_eff', (1 / (1 - s.rhoPcm * 1e-5)).toFixed(5)]] },
  { sec: 'kin', t: 'Reactivity balance', tex: R`\rho = \rho_0 + \rho_\text{rod}(x) - \alpha_B C_B + \alpha_M\,(T_\text{avg}-T_0) + \alpha_D\,(T_f - T_0)`,
    what: R`The core's total reactivity is the built-in excess reactivity of the fuel, minus what the control rods and dissolved boron absorb, plus two temperature feedbacks. Both feedback coefficients are negative: a hotter moderator and hotter fuel both reduce reactivity, so a PWR stabilizes itself.`,
    how: R`Computed every 0.01 s. The temperature terms create the power defect: raising power heats the fuel and water, which removes reactivity, so you must withdraw rods or dilute boron to hold power up.`,
    vars: [[R`\rho_0`, 'excess reactivity of the fuel', '11 225 pcm'], [R`C_B`, 'boron concentration', 'ppm'], [R`\alpha_B`, 'boron worth', '10 pcm/ppm'],
      [R`\alpha_M`, 'moderator temperature coefficient', '−30 pcm/°C'], [R`\alpha_D`, 'Doppler (fuel temperature) coefficient', '−2.5 pcm/°C'], [R`T_0`, 'hot-zero-power temperature', '292 °C']],
    live: s => [['rods', Math.round(rodWorth(s.rod)) + ' pcm'], ['boron', Math.round(-P.bw * s.boron) + ' pcm'], ['moderator', Math.round(P.mtc * (s.Tavg - P.T0)) + ' pcm'], ['Doppler', Math.round(P.dop * (s.Tfuel - P.T0)) + ' pcm']] },
  { sec: 'kin', t: 'Control rod worth (S-curve)', tex: R`\rho_\text{rod}(x) = -W\left[1-\left(x-\frac{\sin 2\pi x}{2\pi}\right)\right], \qquad \frac{d\rho}{dx} = W\,(1-\cos 2\pi x)`,
    what: R`Rods are worth little near the top and bottom of the core and most in the middle, where neutron flux is highest. Integrating a \(1-\cos\) differential worth gives the classic S-shaped integral worth curve.`,
    how: R`\(x\) is the fraction withdrawn (steps ÷ 228). Rods move at 0.5 %/s, about 68 steps per minute. That is why the same Withdraw press adds much more reactivity at mid-core than near the top.`,
    vars: [[R`x`, 'fraction of rod travel withdrawn', '0–1'], [R`W`, 'total bank worth', '4000 pcm']],
    live: s => [['position', Math.round(s.rod * 2.28) + ' steps'], ['integral worth', Math.round(rodWorth(s.rod)) + ' pcm'], ['differential', (P.rodW * (1 - Math.cos(2 * Math.PI * s.rod / 100)) / 228).toFixed(1) + ' pcm/step']] },
  { sec: 'kin', t: 'Point kinetics (one delayed group)', tex: R`\frac{dn}{dt} = \frac{\rho-\beta}{\Lambda}\,n + \lambda C + S, \qquad \frac{dC}{dt} = \frac{\beta}{\Lambda}\,n - \lambda C`,
    what: R`Treats the whole core as one point. A fraction \(\beta\) of fission neutrons is born late, from decaying fission products (precursors, \(C\)). Those delayed neutrons slow the response from milliseconds to seconds, which is what makes a reactor controllable.`,
    how: R`\(n\) is relative power (1 = 3000 MW). Below prompt critical (\(\rho<\beta\)) the first equation is solved implicitly so it stays stable. A small source \(S\) keeps a shutdown core from reading exactly zero.`,
    vars: [[R`n`, 'relative neutron power', '1 = 100%'], [R`C`, 'delayed-neutron precursor concentration', 'relative'], [R`\beta`, 'delayed neutron fraction', '0.0065 (650 pcm)'],
      [R`\lambda`, 'precursor decay constant', '0.08 s⁻¹'], [R`\Lambda`, 'prompt neutron generation time', '5 × 10⁻⁴ s'], [R`S`, 'neutron source', '3 × 10⁻⁶ s⁻¹']],
    live: s => [['n', fmtPct(s.n) + ' %'], ['ρ / β', (s.rhoPcm * 1e-5 / P.beta).toFixed(3) + ' $']] },
  { sec: 'kin', t: 'Stable reactor period', tex: R`\tau \approx \frac{\beta-\rho}{\lambda\,\rho}\quad(0<\rho<\beta)`,
    what: R`Once the prompt jump has passed, power changes exponentially, \(n \propto e^{t/\tau}\). This is the one-group estimate of that period. As \(\rho\) approaches \(\beta\) the period collapses toward zero, which is prompt criticality.`,
    how: R`Not integrated directly; it falls out of the kinetics equations. Shown here because it explains why 100 pcm gives a gentle rise and 500 pcm trips the reactor on short period.`,
    vars: [[R`\tau`, 'reactor period', 's']],
    live: s => [['estimate', s.rhoPcm > 1 && s.rhoPcm < 650 ? ((P.beta - s.rhoPcm * 1e-5) / (P.lam * s.rhoPcm * 1e-5)).toFixed(0) + ' s' : '— (ρ ≤ 0)']] },
  { sec: 'kin', t: 'Subcritical multiplication', tex: R`n_\infty = -\frac{S\,\Lambda}{\rho}\quad(\rho<0)`,
    what: R`A shutdown core still multiplies source neutrons. Each step toward criticality raises the equilibrium power. Halving \(|\rho|\) doubles the count rate.`,
    how: R`Sets the starting power in Mission 2. It is also why power keeps creeping up for a while after each rod pull, even before the core is critical.`,
    vars: [[R`n_\infty`, 'equilibrium shutdown power', 'relative']],
    live: s => [['equilibrium', s.rhoPcm < 0 ? (P.src * P.Lam / (-s.rhoPcm * 1e-5) * 100).toExponential(2) + ' %' : '— (critical)']] },
  { sec: 'kin', t: 'Startup rate', tex: R`\text{SUR} = \frac{60}{\ln 10}\,\frac{d\ln n}{dt} = \frac{26.06}{\tau}\ \ \text{DPM}`,
    what: R`Decades per minute: how many factors of ten power rises in one minute. 1 DPM means ×10 every minute.`,
    how: R`\(d\ln n/dt\) is taken each step and smoothed with a 1.5 s filter, like a real startup-rate meter. Above 5 DPM at low power the protection system trips the reactor on short period.`,
    vars: [[R`\text{SUR}`, 'startup rate', 'DPM']],
    live: s => [['SUR', s.sur.toFixed(2) + ' DPM'], ['period', Math.abs(s.rate) > 1e-4 ? (1 / s.rate).toFixed(0) + ' s' : '∞']] },

  /* ---------------- heat ---------------- */
  { sec: 'heat', t: 'Core heat with decay heat', tex: R`Q_\text{core} = 3000\ \text{MW}\,(0.935\,n + d_1 + d_2), \quad \frac{dd_1}{dt} = \frac{0.03\,n - d_1}{60\ \text{s}}, \quad \frac{dd_2}{dt} = \frac{0.035\,n - d_2}{1500\ \text{s}}`,
    what: R`About 6.5% of a reactor's heat comes from radioactive decay of fission products, not from fission itself. That part cannot be switched off by the rods. Two exponential groups (short- and long-lived) approximate the decay-heat curve.`,
    how: R`After a trip, \(n\) collapses but \(d_1+d_2\) decays slowly. This is the heat that the loss-of-feedwater and PORV missions force you to remove. Time constants are shortened from reality so missions fit in minutes.`,
    vars: [[R`d_1, d_2`, 'decay-heat fractions', 'of rated power'], [R`q`, 'core heat fraction', 'Q_core / 3000 MW']],
    live: s => [['Q_core', Math.round(s.Qcore) + ' MW'], ['decay heat', Math.round(3000 * (s.d1 + s.d2)) + ' MW']] },
  { sec: 'heat', t: 'Average fuel temperature', tex: R`\tau_f\,\frac{dT_f}{dt} = T_\text{avg} + \frac{650\ ^\circ\text{C}\cdot q}{0.4+0.6\,F_\text{eff}} + 1400\ ^\circ\text{C}\cdot u - T_f`,
    what: R`Fuel runs hotter than the coolant in proportion to power (conduction through the pellet and gap). Poor flow raises it further, and an uncovered core (\(u>0\)) heats rapidly.`,
    how: R`A first-order lag with \(\tau_f = 4\) s. \(T_f\) feeds the Doppler term of the reactivity balance, and the fuel bars on the P&ID glow with it.`,
    vars: [[R`T_f`, 'average fuel temperature', '°C'], [R`u`, 'core uncovery fraction', '0–1']],
    live: s => [['T_f', Math.round(s.Tfuel) + ' °C']] },

  /* ---------------- RCS ---------------- */
  { sec: 'rcs', t: 'Coolant pumps and natural circulation', tex: R`\frac{d\omega_i}{dt} = \frac{\omega_{i,\text{set}}-\omega_i}{\tau}, \quad F = \tfrac14\sum_{i=1}^{4}\omega_i, \quad F_\text{eff} = \max\!\left(F,\ 0.02 + 0.12\sqrt{q}\right)`,
    what: R`Each pump's speed approaches its target with a time constant: 4 s starting, 9 s coasting down on its flywheel. With no pumps, hot water rising from the core and cold water sinking from the steam generator still drive natural-circulation flow, which grows with the square root of core heat.`,
    how: R`\(F_\text{eff}\) is used in every heat-transfer and DNBR calculation, so flow never quite reaches zero after a pump trip.`,
    vars: [[R`\omega_i`, 'speed of pump i', '0–1'], [R`F`, 'forced flow fraction', '0–1'], [R`\tau`, 'spin-up / coastdown time', '4 s / 9 s']],
    live: s => [['F', Math.round(s.F * 100) + ' %'], ['F_eff', Math.round(s.Feff * 100) + ' %']] },
  { sec: 'rcs', t: 'Core temperature rise', tex: R`\Delta T_\text{core} = 33\ ^\circ\text{C}\cdot\frac{q}{F_\text{eff}}, \quad T_\text{hot} = T_\text{avg} + \tfrac12\Delta T, \quad T_\text{cold} = T_\text{avg} - \tfrac12\Delta T`,
    what: R`This is \(Q = \dot m\,c_p\,\Delta T\) rearranged and normalized: 3000 MW across full four-pump flow raises the water 33 °C. Halve the flow and the rise doubles.`,
    how: R`Sets the hot-leg and cold-leg readouts (TT-410, TT-420) and feeds subcooling margin.`,
    vars: [[R`\Delta T_\text{core}`, 'core temperature rise', '°C']],
    live: s => [['T_hot', s.Thot.toFixed(1) + ' °C'], ['T_cold', s.Tcold.toFixed(1) + ' °C'], ['ΔT', (s.Thot - s.Tcold).toFixed(1) + ' °C']] },
  { sec: 'rcs', t: 'Primary energy balance', tex: R`C_p\,\frac{dT_\text{avg}}{dt} = Q_\text{core} + Q_\text{pumps} - Q_\text{SG} - Q_\text{loss}`,
    what: R`The first law of thermodynamics for the whole primary loop. Heat in minus heat out changes stored energy, and so the average temperature.`,
    how: R`If the turbine takes more steam, \(Q_\text{SG}\) rises, \(T_\text{avg}\) falls, the moderator term adds reactivity, and power rises to match. That is how the reactor follows the turbine.`,
    vars: [[R`C_p`, 'heat capacity of water + metal', '1500 MJ/°C'], [R`Q_\text{pumps}`, 'pump heat', '5 MW per pump'], [R`Q_\text{loss}`, 'ambient loss', '2 MW']],
    live: s => [['dT_avg/dt', s.dTavg.toFixed(3) + ' °C/s'], ['Q_SG', Math.round(s.Qsg) + ' MW']] },
  { sec: 'rcs', t: 'Steam generator heat transfer', tex: R`Q_\text{SG} = UA\; f_F\, f_L\,\bigl(T_\text{avg} - T_\text{sat}(P_\text{SG})\bigr), \quad f_F = (0.15+0.85F_\text{eff})^{0.8}, \quad f_L = \min\!\left(1, \tfrac{L_\text{SG}}{20\%}\right)`,
    what: R`Heat flows from the primary water to the boiling secondary in proportion to the temperature difference across the tubes. The 0.8 power on flow comes from the Dittus–Boelter correlation (Nu ∝ Re⁰·⁸). Tubes uncovered by a low level stop transferring heat.`,
    how: R`Couples the two loops. Lower steam pressure means a lower boiling temperature, a bigger ΔT and more heat drawn out of the primary.`,
    vars: [[R`UA`, 'overall conductance', '122 MW/°C'], [R`P_\text{SG}`, 'steam pressure', 'MPa'], [R`L_\text{SG}`, 'SG level', '%']],
    live: s => [['T_sat(P_SG)', tsat(s.Psg).toFixed(1) + ' °C'], ['ΔT', (s.Tavg - tsat(s.Psg)).toFixed(1) + ' °C'], ['Q_SG', Math.round(s.Qsg) + ' MW']] },
  { sec: 'rcs', t: 'Saturation curve (plant model)', tex: R`T_\text{sat} \approx 180\ ^\circ\text{C}\cdot P^{0.24}\quad(P\ \text{in MPa}), \qquad P_\text{sat} = \left(\frac{T}{180}\right)^{1/0.24}`,
    what: R`A power-law fit to the steam tables, accurate to about 1–2 °C between 1 and 17 MPa.`,
    how: R`Used for the fast plant dynamics (steam generator, pressurizer, subcooling). The thermodynamics lab uses the full steam table instead.`,
    vars: [[R`P`, 'pressure', 'MPa']],
    live: s => [['T_sat(P_pzr)', tsat(s.P).toFixed(1) + ' °C'], ['T_sat(P_SG)', tsat(s.Psg).toFixed(1) + ' °C']] },
  { sec: 'rcs', t: 'Tavg program', tex: R`T_\text{ref} = 292\ ^\circ\text{C} + 17.8\ ^\circ\text{C}\cdot \ell`,
    what: R`The target average coolant temperature rises linearly with turbine load. This keeps steam pressure reasonable at full power while limiting volume changes in the pressurizer.`,
    how: R`\(\ell\) is turbine steam flow ÷ 3015 MW, filtered over 5 s. Shown as Tref and used by automatic rod control and several mission objectives.`,
    vars: [[R`\ell`, 'turbine load fraction', '0–1']],
    live: s => [['T_ref', tref(s).toFixed(1) + ' °C'], ['T_avg', s.Tavg.toFixed(1) + ' °C']] },
  { sec: 'rcs', t: 'Automatic rod control', tex: R`e = (T_\text{avg}-T_\text{ref}) + 4\,(n-\ell), \qquad \dot x = \begin{cases} -0.5\ \%/\text{s}\cdot\operatorname{clamp}(e/4) & |e| > 1 \\ 0 & |e|\le 1\end{cases}`,
    what: R`A proportional controller with a deadband. The temperature error is the main signal; the power-mismatch term makes rods move before temperature has drifted far.`,
    how: R`Active when Auto rods is on. Withdrawal is blocked above 103% power, which models the real C-2 overpower rod stop.`,
    vars: [[R`e`, 'control error', '°C equivalent'], [R`\dot x`, 'rod speed', '%/s']],
    live: s => [['e', (s.Tavg - tref(s) + 4 * (s.n - s.loadFrac)).toFixed(2)], ['mode', s.rodAuto ? 'AUTO' : 'MANUAL']] },
  { sec: 'rcs', t: 'Departure from nucleate boiling ratio', tex: R`\text{DNBR} = \frac{2.4\,F_\text{eff}\,f_P\,f_F}{q}, \quad f_P = 1-0.15\,(15.5-P), \quad f_F = 1 - w\,(1-\sqrt{F_\text{eff}}), \quad w = \operatorname{clamp}\!\left(\tfrac{q-0.15}{0.3}\right)`,
    what: R`The ratio of the heat flux that would cause boiling crisis on the cladding to the actual heat flux. More flow and higher pressure raise it; more power lowers it. At full power it is 2.4 here.`,
    how: R`Below 1.5 the overtemperature-ΔT trip fires. Below 1.3 fuel damage starts to accumulate. Mission 7 is built on this equation.`,
    vars: [[R`P`, 'pressurizer pressure', 'MPa'], [R`q`, 'core heat fraction', 'dimensionless']],
    live: s => [['DNBR', s.dnbr.toFixed(2)]] },
  { sec: 'rcs', t: 'Subcooling margin', tex: R`\text{SCM} = T_\text{sat}(P_\text{pzr}) - T_\text{hot}`,
    what: R`How many degrees the hottest coolant is below boiling at the current pressure. Zero means steam is forming in the loop.`,
    how: R`The key indicator in the stuck-open PORV mission. Pressurizer level can mislead; subcooling margin does not.`,
    vars: [[R`\text{SCM}`, 'subcooling margin', '°C']],
    live: s => [['SCM', s.scm.toFixed(1) + ' °C']] },
  { sec: 'rcs', t: 'Fuel damage', tex: R`\frac{dD}{dt} = 0.08\,\max(0,\ 1.3-\text{DNBR}) + 0.012\,u, \qquad u = \operatorname{clamp}\!\left(\frac{0.88-I}{0.12}\right)`,
    what: R`A damage index that grows while the fuel is beyond its limits: boiling crisis, or water level below the top of the core.`,
    how: R`At \(D = 1\) the cladding is declared failed and the mission ends. The FUEL DAMAGE alarm lights above 2%.`,
    vars: [[R`D`, 'damage index', '0–1'], [R`I`, 'RCS inventory', 'fraction of normal']],
    live: s => [['D', (s.damage * 100).toFixed(1) + ' %'], ['inventory', (s.I * 100).toFixed(1) + ' %']] },

  /* ---------------- pressurizer ---------------- */
  { sec: 'pzr', t: 'Pressurizer pressure', tex: R`\frac{dP}{dt} = 0.012\,(H-0.25) - 0.05\,S_p + 0.12\,\frac{dT_\text{avg}}{dt} - 0.08\,R\,\frac{P}{15.5} - 0.3\,V + 0.02\,J`,
    what: R`Each term is one way pressure changes. Heaters boil water (up). Spray condenses steam (down). Coolant expanding into the pressurizer compresses the bubble (insurge, up), or shrinking out of it lets it expand (outsurge, down). An open PORV or safety valve vents steam (down). Safety injection pumps water in (up).`,
    how: R`Integrated in MPa/s. A heater setting of 0.25 balances ambient losses. When the pressurizer goes solid (100% level), injection and insurge raise pressure much faster.`,
    vars: [[R`H`, 'heater power', '0–1'], [R`S_p`, 'spray valve (needs an RCP running)', '0–1'], [R`R`, 'PORV open and block valve open', '0 or 1'], [R`V`, 'safety-valve flow (above 17.2 MPa)', '0–1'], [R`J`, 'safety injection flow', '0–1']],
    live: s => [['P', s.P.toFixed(2) + ' MPa'], ['H', Math.round(s.htr * 100) + ' %'], ['spray', Math.round(s.sprayEff * 100) + ' %']] },
  { sec: 'pzr', t: 'Automatic pressure control', tex: R`H = \operatorname{clamp}\bigl(0.25 + 3\,(15.5-P)\bigr), \qquad S_p = \operatorname{clamp}\bigl(4\,(P-15.6)\bigr)`,
    what: R`Two proportional controllers. Heaters ramp up as pressure falls below 15.5 MPa, and spray opens above 15.6 MPa. The small gap between them stops heaters and spray fighting each other.`,
    how: R`Active when pressure control is in Auto. In Manual (Mission 4) you set \(H\) and \(S_p\) yourself.`,
    vars: [[R`\operatorname{clamp}`, 'limit to the range 0–1', '']],
    live: s => [['mode', s.pzrAuto ? 'AUTO' : 'MANUAL']] },
  { sec: 'pzr', t: 'Pressurizer level', tex: R`L = 25\% + 2\ \tfrac{\%}{^\circ\text{C}}\,(T_\text{avg}-T_0) + 300\%\,(I-1) + L_\text{swell}, \qquad \tau\,\frac{dL_\text{swell}}{dt} = 35\%\cdot[\text{PORV flow and SCM}<8\ ^\circ\text{C}] - L_\text{swell}`,
    what: R`Level rises when the loop heats up (thermal expansion) or gains inventory. The swell term models the misleading TMI effect: steam voids forming in the loop push water up into the pressurizer even while coolant is being lost.`,
    how: R`\(\tau = 20\) s. Heaters are cut off below 12% level so they are never uncovered.`,
    vars: [[R`I`, 'RCS inventory', 'fraction'], [R`L_\text{swell}`, 'void-driven swell', '%']],
    live: s => [['L', s.Lp.toFixed(1) + ' %'], ['swell', s.swell.toFixed(1) + ' %']] },
  { sec: 'pzr', t: 'Inventory and safety injection', tex: R`\frac{dI}{dt} = -0.0012\,R\,\frac{P}{15.5} - 0.004\,V + 0.0018\,J, \qquad J = \operatorname{clamp}\!\left(\frac{17.5-P}{5}\right)`,
    what: R`Mass conservation for the primary loop. Relief valves remove coolant; high-pressure injection adds it. A centrifugal pump delivers less as the pressure it pumps against approaches its shutoff head of 17.5 MPa.`,
    how: R`Injection actuates automatically below 12.8 MPa unless blocked, and adds boron at 1.5 ppm/s at full flow.`,
    vars: [[R`J`, 'injection flow fraction', '0–1']],
    live: s => [['I', (s.I * 100).toFixed(1) + ' %'], ['J', Math.round(s.siFlow * 100) + ' %']] },
  { sec: 'pzr', t: 'Flashing floor', tex: R`P \ge 0.985\,P_\text{sat}(T_\text{hot})`,
    what: R`If pressure falls to the saturation pressure of the hottest water, that water flashes to steam, and the steam holds the pressure up.`,
    how: R`A lower bound applied every step. When pressure sits on this floor, subcooling margin is about −1 °C and the loop is boiling.`,
    vars: [],
    live: s => [['floor', (psat(s.Thot) * 0.985).toFixed(2) + ' MPa']] },
  { sec: 'pzr', t: 'PORV tailpipe temperature', tex: R`\tau\,\frac{dT_{tp}}{dt} = T_{tp,\infty} - T_{tp}, \qquad T_{tp,\infty} = \begin{cases} 95\ ^\circ\text{C} + 60\ ^\circ\text{C}\cdot\dfrac{P}{15.5} & \text{steam flowing} \\ 45\ ^\circ\text{C} & \text{valve shut}\end{cases}`,
    what: R`The pipe downstream of the PORV sits near room temperature when the valve is shut. When steam passes, the pipe heats toward a temperature set by the discharge pressure.`,
    how: R`A first-order lag with \(\tau = 6\) s. This is TT-463, the instrument that reveals a stuck-open PORV even when the valve's lamp says CLOSED.`,
    vars: [[R`T_{tp}`, 'tailpipe temperature', '°C']],
    live: s => [['T_tp', Math.round(s.Ttp) + ' °C']] },

  /* ---------------- SG ---------------- */
  { sec: 'sg', t: 'Steam flows through valves', tex: R`S_t = K_t\,v\,P_\text{SG}, \qquad S_d = 1200\ \text{MW}\cdot d\cdot\frac{P_\text{SG}}{7.5}, \qquad S_r = 700\ \text{MW}\cdot\operatorname{clamp}\!\left(\frac{P_\text{SG}-8.2}{0.3}\right)`,
    what: R`At these pressure ratios steam flow through a valve is choked: it depends on valve opening and upstream pressure, not on downstream pressure. Flows are expressed as the heat they carry, in MW.`,
    how: R`Turbine flow \(S_t\) from the turbine valve \(v\); steam dumps \(S_d\) to the condenser; SG relief valves \(S_r\) to the atmosphere.`,
    vars: [[R`K_t`, 'turbine valve flow coefficient', '465 MW/MPa'], [R`v`, 'turbine valve opening', '0–1'], [R`d`, 'steam dump opening', '0–1']],
    live: s => [['S_t', Math.round(s.Sturb) + ' MW'], ['S_d', Math.round(s.Sdump) + ' MW'], ['S_r', Math.round(s.Srel) + ' MW']] },
  { sec: 'sg', t: 'Steam pressure', tex: R`C_\text{SG}\,\frac{dP_\text{SG}}{dt} = Q_\text{SG} - (S_t + S_d + S_r + 3\ \text{MW})`,
    what: R`An energy balance on the steam space. More heat in than steam out raises pressure, which raises the boiling temperature and throttles heat transfer back down.`,
    how: R`This self-regulating loop links turbine demand to the reactor.`,
    vars: [[R`C_\text{SG}`, 'secondary-side heat capacity', '3000 MJ/MPa']],
    live: s => [['P_SG', s.Psg.toFixed(2) + ' MPa']] },
  { sec: 'sg', t: 'Steam dump control', tex: R`d = \operatorname{clamp}\bigl(2.5\,(P_\text{SG}-P_\text{set})\bigr); \quad \text{after a trip: } d = \max\!\Bigl(d,\ \min\bigl[\operatorname{clamp}(0.12\,(T_\text{avg}-292.5)),\ \operatorname{clamp}(P_\text{SG}-5.5)\bigr]\Bigr)`,
    what: R`In pressure mode the dumps hold no-load steam pressure (\(P_\text{set}\approx 7.5\) MPa). After a trip, Tavg mode cools the plant to its no-load temperature, but backs off below 5.5 MPa so a dry steam generator is not depressurized.`,
    how: R`The dump opening follows the demand with a 1.5 s lag. The dumps are unavailable when condenser pressure is above 25 kPa.`,
    vars: [[R`P_\text{set}`, 'no-load pressure setpoint', '≈ 7.5 MPa']],
    live: s => [['d', Math.round(s.dump * 100) + ' %']] },
  { sec: 'sg', t: 'SG level, shrink and swell', tex: R`\frac{dL}{dt} = (W_f - W_s)\cdot 1\ \%/\text{s}, \qquad L_\text{ind} = L + 8\,\bigl(\overline{W_s}^{\,2\,\text{s}} - \overline{W_s}^{\,25\,\text{s}}\bigr)`,
    what: R`True level is the integral of feed minus steam flow. Indicated level also depends on how many steam bubbles are in the water. A sudden steam-flow increase swells it; a sudden decrease (a trip) shrinks it.`,
    how: R`The shrink/swell term is the difference between fast (2 s) and slow (25 s) filtered steam flow. Trips and the feed controller use indicated level, as in a real plant.`,
    vars: [[R`W_f, W_s`, 'feed and steam flow', 'fraction of full'], [R`L_\text{ind}`, 'indicated (narrow-range) level', '%']],
    live: s => [['L_true', s.Lsg.toFixed(1) + ' %'], ['L_ind', s.Ldisp.toFixed(1) + ' %']] },
  { sec: 'sg', t: 'Feedwater level control', tex: R`v_\text{cmd} = \frac{W_s + 0.02\,(50\% - L_\text{ind})}{1.2}, \qquad W_f = 1.2\,v + 0.15\,[\text{AFW running}]`,
    what: R`Feed-forward on steam flow plus proportional trim on level, a simplified three-element controller. The main feed pump can deliver 120% of full flow; auxiliary feed adds a fixed 15%.`,
    how: R`The valve slews at 10%/s. In Manual you set \(v_\text{cmd}\) with the slider.`,
    vars: [[R`v`, 'feed control valve position', '0–1']],
    live: s => [['v', Math.round(s.fv * 100) + ' %'], ['W_f', Math.round(s.feed * 100) + ' %']] },

  /* ---------------- turbine ---------------- */
  { sec: 'tg', t: 'Shaft and electrical power', tex: R`P_\text{mech} = \eta\,S_t, \qquad P_e = 0.985\,P_\text{mech} - 25\ \text{MW}`,
    what: R`The turbine converts the cycle-efficiency fraction \(\eta\) of the steam's heat into shaft work. The generator is 98.5% efficient, and 25 MW goes to friction, windage and losses.`,
    how: R`\(\eta\) comes live from the Rankine cycle calculation, so every thermodynamics-lab setting changes MWe directly.`,
    vars: [[R`\eta`, 'Rankine cycle efficiency', '≈ 0.356'], [R`P_e`, 'electrical output', 'MWe']],
    live: s => [['η', s.cyc ? (s.cyc.eta * 100).toFixed(1) + ' %' : '—'], ['P_e', Math.round(s.MWe) + ' MWe']] },
  { sec: 'tg', t: 'Turbine speed (off the grid)', tex: R`\frac{dN}{dt} = 4.5\ \tfrac{\text{rpm}}{\text{s·MW}}\left[P_\text{mech} - 25\left(\frac{N}{3600}\right)^2 - 3\,\frac{N}{3600}\right]`,
    what: R`Newton's second law for a rotor: torque surplus accelerates it. Windage loss grows with speed squared. Once the breaker closes, the grid locks speed at 3600 rpm.`,
    how: R`Overspeed above 3960 rpm (110%) trips the turbine.`,
    vars: [[R`N`, 'shaft speed', 'rpm']],
    live: s => [['N', Math.round(s.rpm) + ' rpm']] },
  { sec: 'tg', t: 'Speed governor (EHC)', tex: R`P_\text{need} = 25\left(\frac{N_\text{ref}}{3600}\right)^2 + 3\,\frac{N_\text{ref}}{3600} + 0.08\,(N_\text{ref}-N) + \frac{\dot N_\text{ref}}{4.5}, \qquad v = \frac{P_\text{need}}{\eta\,K_t\,P_\text{SG}}`,
    what: R`Feed-forward of the power needed to hold the reference speed, plus a proportional correction. The reference ramps at 60 rpm/s toward 3606 rpm, slightly fast so the synchroscope turns slowly.`,
    how: R`Used only while the breaker is open. Afterwards the valve follows your load demand at 1%/s.`,
    vars: [[R`N_\text{ref}`, 'speed reference', 'rpm']],
    live: s => [['N_ref', Math.round(s.rpmRef) + ' rpm'], ['v', (s.tv * 100).toFixed(1) + ' %']] },
  { sec: 'tg', t: 'Synchroscope', tex: R`f = \frac{N}{60}, \qquad \frac{d\varphi}{dt} = 360^\circ\cdot\frac{N-3600}{60}\ \text{per second}`,
    what: R`A two-pole generator turning at \(N\) rpm makes \(N/60\) hertz. The needle angle \(\varphi\) is the phase difference to the 60 Hz grid. It rotates at the slip frequency.`,
    how: R`Closing the breaker is allowed only when \(|\varphi|<20^\circ\) and \(|N-3600|<20\) rpm; otherwise it is an out-of-phase closure.`,
    vars: [[R`\varphi`, 'phase angle to the grid', '°']],
    live: s => [['slip', ((s.rpm - 3600) / 60).toFixed(3) + ' Hz']] },

  /* ---------------- condenser ---------------- */
  { sec: 'cond', t: 'Heat rejected', tex: R`Q_\text{cond} = S_t - P_\text{mech} + S_d`,
    what: R`Everything the turbine does not turn into work, plus all steam dumped around it, must be removed by the condenser.`,
    how: R`About 2000 MW at full power. It sets the cooling-water temperature rise and the cooling-tower plume size.`,
    vars: [],
    live: s => [['Q_cond', Math.round(s.Qcond) + ' MW']] },
  { sec: 'cond', t: 'Cooling water capacity and rise', tex: R`\dot C = n_\text{CW}\cdot 15\,000\ \tfrac{\text{kg}}{\text{s}}\cdot 4.18\ \tfrac{\text{kJ}}{\text{kg·K}}, \qquad \Delta T_\text{cw} = \frac{Q_\text{cond}}{\dot C}`,
    what: R`The heat capacity rate of the circulating water, and how much it warms crossing the condenser.`,
    how: R`Each circulating-water pump moves 15 m³/s. Fewer pumps means warmer water leaving and a hotter condenser.`,
    vars: [[R`n_\text{CW}`, 'CW pumps in service', '1–3'], [R`\dot C`, 'capacity rate', 'MW/K']],
    live: s => [['ΔT_cw', s.cwRise.toFixed(1) + ' °C']] },
  { sec: 'cond', t: 'Effectiveness–NTU', tex: R`\text{NTU} = \frac{UA\cdot c}{\dot C}, \qquad \varepsilon = 1 - e^{-\text{NTU}}`,
    what: R`For a heat exchanger where one side condenses at constant temperature, effectiveness depends only on the number of transfer units. Dirtier tubes (lower cleanliness \(c\)) cut UA and so effectiveness.`,
    how: R`\(UA = 226\) MW/K when clean, giving \(\varepsilon \approx 0.70\) with three pumps.`,
    vars: [[R`c`, 'tube cleanliness factor', '0.4–1'], [R`\varepsilon`, 'effectiveness', '0–1']],
    live: s => { const C = s.lab.cwN * 15000 * 4.18e-3, ntu = 226 * s.lab.clean / C; return [['NTU', ntu.toFixed(2)], ['ε', (1 - Math.exp(-ntu)).toFixed(3)]]; } },
  { sec: 'cond', t: 'Condensing temperature and pressure', tex: R`T_\text{cond} = T_\text{cw,in} + \frac{Q_\text{cond}}{\varepsilon\,\dot C}, \qquad P_c = P_\text{sat}(T_\text{cond}) + P_\text{air}`,
    what: R`Steam condenses at the temperature the cooling water allows. By Dalton's law, any air in the shell adds its own partial pressure on top of the steam's saturation pressure.`,
    how: R`\(P_c\) follows this target with a 12 s lag. It feeds back into the Rankine cycle as the exhaust pressure. Above 25 kPa the turbine trips on low vacuum.`,
    vars: [[R`T_\text{cw,in}`, 'cooling water inlet temperature', '°C'], [R`P_\text{air}`, 'air partial pressure', 'kPa']],
    live: s => [['T_cond', s.Tcond.toFixed(1) + ' °C'], ['P_c', s.Pc.toFixed(2) + ' kPa']] },

  /* ---------------- Rankine ---------------- */
  { sec: 'cyc', t: 'Steam-table interpolation', tex: R`\phi(T) = \phi_i + (\phi_{i+1}-\phi_i)\,\frac{T-T_i}{T_{i+1}-T_i}, \qquad \ln P(T)\ \text{interpolated linearly}`,
    what: R`Saturated-water properties (\(v_f, h_f, h_g, s_f, s_g\)) are read from a 25-row steam table from 5 °C to the critical point (373.95 °C). Pressure varies roughly exponentially with temperature, so it is interpolated in \(\ln P\).`,
    how: R`Every thermodynamic state in the lab comes from this table.`,
    vars: [[R`\phi`, 'any tabulated property', '']],
    live: s => [['T_sat at P_c', s.cyc ? s.cyc.Tc.toFixed(1) + ' °C' : '—']] },
  { sec: 'cyc', t: 'Wet steam (two-phase mixture)', tex: R`h = h_f + x\,(h_g-h_f), \qquad s = s_f + x\,(s_g-s_f)`,
    what: R`Inside the saturation dome, a kilogram of wet steam is a mix of liquid and vapor. Quality \(x\) is the vapor mass fraction, and properties are mass-weighted averages.`,
    how: R`Used for every state inside the dome: turbine expansion, extraction steam and exhaust quality.`,
    vars: [[R`x`, 'steam quality', '0–1'], [R`h`, 'specific enthalpy', 'kJ/kg'], [R`s`, 'specific entropy', 'kJ/kg·K']],
    live: s => [['exhaust x', s.cyc ? s.cyc.x6.toFixed(3) : '—']] },
  { sec: 'cyc', t: 'Superheated steam (reheater outlet)', tex: R`h = h_g + c_p\,(T - T_\text{sat}), \qquad s = s_g + c_p\ln\frac{T}{T_\text{sat}}\quad(T\ \text{in K})`,
    what: R`Above the dome, steam behaves roughly like an ideal gas with constant specific heat. This is accurate to about 1% near 1 MPa and 250–300 °C, which is where the reheater operates.`,
    how: R`\(c_p = 2.35\) kJ/kg·K. Used for the reheated steam and any superheated states during expansion.`,
    vars: [[R`c_p`, 'specific heat of steam', '2.35 kJ/kg·K']],
    live: s => [['reheat to', s.lab.msr ? s.lab.Trh + ' °C' : 'off']] },
  { sec: 'cyc', t: 'Turbine isentropic efficiency', tex: R`\eta_t = \frac{h_\text{in}-h_\text{out}}{h_\text{in}-h_s}\ \ \Rightarrow\ \ h_\text{out} = h_\text{in} - \eta_t\,\bigl(h_\text{in} - h_s(P_\text{out}, s_\text{in})\bigr)`,
    what: R`An ideal turbine expands steam at constant entropy, giving enthalpy \(h_s\). Friction and other losses mean the real drop is only \(\eta_t\) of that, so the steam leaves hotter, drier and with more entropy.`,
    how: R`Applied from the turbine inlet to every extraction pressure and to the exhaust. On the T–s diagram the real expansion line leans right of the dashed vertical ideal one.`,
    vars: [[R`\eta_t`, 'isentropic efficiency', 'lab slider'], [R`h_s`, 'ideal (isentropic) outlet enthalpy', 'kJ/kg']],
    live: s => [['η_t', Math.round(s.lab.etaT * 100) + ' %']] },
  { sec: 'cyc', t: 'Pump work', tex: R`w_p = \frac{v_f\,(P_\text{out}-P_\text{in})}{\eta_p}`,
    what: R`For an incompressible liquid, the reversible work is \(\int v\,dP = v\,\Delta P\). Because liquid water's specific volume is about a thousandth of steam's, pumping costs about 1% of what the turbine produces.`,
    how: R`Applied to every pump stage: condensate pump, the pumps between feedwater heaters, and the main feed pump up to steam pressure + 1 MPa.`,
    vars: [[R`v_f`, 'liquid specific volume', 'm³/kg'], [R`\eta_p`, 'pump efficiency', 'lab slider']],
    live: s => [['W_p', s.cyc ? s.cyc.Wp.toFixed(1) + ' kJ/kg' : '—']] },
  { sec: 'cyc', t: 'Feedwater heaters (regeneration)', tex: R`T_k = T_c + \frac{k\,(T_\text{SG}-T_c)}{N+1}, \qquad y_k = m_k\,\frac{h_{f,k}-h_{\text{in},k}}{h_{\text{ext},k}-h_{\text{in},k}}`,
    what: R`\(N\) heaters split the feedwater temperature rise into equal steps. Each heater is open (mixing): just enough extraction steam \(y_k\) is bled from the turbine to bring the feedwater to saturated liquid at that heater's pressure.`,
    how: R`Mass fractions are solved from the top heater down. The steam that remains reaches the condenser. Extraction points are the dots on the T–s expansion line.`,
    vars: [[R`N`, 'number of heaters', 'lab slider'], [R`y_k`, 'extraction steam fraction', 'kg per kg'], [R`m_k`, 'flow leaving heater k', 'kg per kg']],
    live: s => [['T_feed', s.cyc ? s.cyc.Tfeed.toFixed(0) + ' °C' : '—'], ['to condenser', s.cyc ? (s.cyc.mc * 100).toFixed(0) + ' %' : '—']] },
  { sec: 'cyc', t: 'Moisture separator reheater', tex: R`q_\text{rh} = m_\text{cr}\,(h_5 - h_4)`,
    what: R`At the crossover pressure, steam leaving the high-pressure turbine (state 4) is reheated to \(T_\text{rh}\) (state 5) before the low-pressure turbine. This dries the exhaust and protects the blades.`,
    how: R`The reheat heat counts in \(Q_\text{in}\). Because \(T_\text{rh}\) is below main-steam temperature, it lowers the average temperature of heat addition slightly, so efficiency can drop.`,
    vars: [[R`m_\text{cr}`, 'steam flow at crossover', 'kg per kg'], [R`h_4, h_5`, 'before / after reheat', 'kJ/kg']],
    live: s => [['q_rh', s.cyc && s.cyc.msr ? s.cyc.Qrh.toFixed(0) + ' kJ/kg' : 'off']] },
  { sec: 'cyc', t: 'Cycle work, heat and efficiency', tex: R`W_t = \sum_j m_j\,(h_j - h_{j+1}), \quad Q_\text{in} = (h_3 - h_\text{feed}) + q_\text{rh}, \quad Q_\text{out} = m_c\,(h_6-h_1), \quad \eta = \frac{W_t - W_p}{Q_\text{in}}`,
    what: R`Turbine work is summed section by section, because the mass flow drops at each extraction. The first law requires \(Q_\text{in}-Q_\text{out} = W_t - W_p\), and the solver satisfies this exactly, which is a useful check.`,
    how: R`\(\eta\) is recalculated whenever steam pressure, condenser pressure or a lab setting changes, then used for \(P_\text{mech}\).`,
    vars: [[R`h_3`, 'saturated steam leaving the SG', 'kJ/kg'], [R`h_1`, 'condensate (saturated liquid)', 'kJ/kg'], [R`m_c`, 'flow reaching the condenser', 'kg per kg']],
    live: s => s.cyc ? [['W_t', s.cyc.Wt.toFixed(0) + ' kJ/kg'], ['Q_in', s.cyc.Qin.toFixed(0) + ' kJ/kg'], ['Q_out', s.cyc.Qout.toFixed(0) + ' kJ/kg'], ['η', (s.cyc.eta * 100).toFixed(2) + ' %'], ['balance error', Math.abs(s.cyc.Qin - s.cyc.Qout - s.cyc.Wt + s.cyc.Wp).toExponential(1) + ' kJ/kg']] : [] },
  { sec: 'cyc', t: 'Carnot limit', tex: R`\eta_\text{Carnot} = 1 - \frac{T_C}{T_H}\quad(\text{kelvin})`,
    what: R`The second law sets the maximum possible efficiency of any heat engine working between a hot source and a cold sink. Real cycles fall short because heat is added and rejected over a range of temperatures, and because of irreversibilities.`,
    how: R`\(T_H\) is the hottest steam temperature (main steam or reheat) and \(T_C\) is the condensing temperature. Shown beside \(\eta\) in the lab.`,
    vars: [[R`T_H, T_C`, 'hot and cold reservoir temperatures', 'K']],
    live: s => [['η_Carnot', s.cyc ? (s.cyc.carnot * 100).toFixed(1) + ' %' : '—']] },
  { sec: 'cyc', t: 'Back-work ratio and steam flow', tex: R`\text{bwr} = \frac{W_p}{W_t}, \qquad \dot m = \frac{S_t}{Q_\text{in}}`,
    what: R`The back-work ratio is the share of turbine work spent on pumping. Steam mass flow converts the turbine's heat flow (MW) into kilograms per second.`,
    how: R`Shown in the lab's results panel.`,
    vars: [[R`\dot m`, 'steam mass flow', 'kg/s']],
    live: s => s.cyc ? [['bwr', (100 * s.cyc.Wp / s.cyc.Wt).toFixed(2) + ' %'], ['ṁ', Math.round(s.Sturb * 1000 / s.cyc.Qin) + ' kg/s']] : [] },

  /* ---------------- numerics ---------------- */
  { sec: 'num', t: 'Time stepping', tex: R`\Delta t_\text{sim} = \Delta t_\text{frame}\cdot k_\text{speed}, \qquad n_\text{sub} = \left\lceil \frac{\Delta t_\text{sim}}{0.01\ \text{s}} \right\rceil`,
    what: R`Each animation frame advances simulated time by the real frame time multiplied by the speed setting (1×, 5×, 20×). It is split into substeps of at most 10 ms so the fast neutron equations stay accurate.`,
    how: R`At 20× that is up to 200 substeps per frame. Mission timers, trends (sampled every 0.5 s) and alarms all use simulated time.`,
    vars: [[R`k_\text{speed}`, 'speed multiplier', '0, 1, 5, 20']],
    live: () => [['speed', SPEED + '×']] },
  { sec: 'num', t: 'Implicit Euler for neutron kinetics', tex: R`n_{k+1} = \frac{n_k + \Delta t\,(\lambda C_k + S)}{1 - \Delta t\,\dfrac{\rho-\beta}{\Lambda}}\quad(\rho<\beta)`,
    what: R`The prompt-neutron term is stiff: it changes on a timescale of \(\Lambda/\beta \approx 0.08\) s. Solving it implicitly keeps it stable at any step size. Above prompt critical, ordinary explicit Euler is used.`,
    how: R`The precursor equation is also stepped implicitly: \(C_{k+1} = (C_k + \Delta t\,\beta n_{k+1}/\Lambda)/(1+\lambda\Delta t)\).`,
    vars: [],
    live: () => [] },
  { sec: 'num', t: 'First-order lag', tex: R`x_{k+1} = x_k + (x_\text{target} - x_k)\cdot\min\!\left(1, \frac{\Delta t}{\tau}\right)`,
    what: R`The discrete form of \(\tau\,\dot x = x_\text{target} - x\). Many slow processes use it: fuel temperature, pump speed, condenser pressure, dump valves, signal filters.`,
    how: R`The \(\min(1,\cdot)\) stops large steps from overshooting the target.`,
    vars: [[R`\tau`, 'time constant', 's']],
    live: () => [] },
  { sec: 'num', t: 'Plant initialization', tex: R`C_B = \frac{\rho_0 + \rho_\text{rod}(x) + \alpha_M(T_\text{avg}-T_0) + \alpha_D(T_f-T_0)}{\alpha_B}\ \Rightarrow\ \rho = 0`,
    what: R`Each mission starts from a true steady state. The thermal-hydraulics are run for 400 simulated seconds with neutron power frozen, then the boron concentration is solved so total reactivity is exactly zero.`,
    how: R`This is why every mission starts calm, with no drift until you or an event disturb it.`,
    vars: [],
    live: s => [['C_B', Math.round(s.boron) + ' ppm']] }
];
const RPS_ROWS = [
  ['Power range high flux', 'n > 109%', 'Reactor trip'], ['Short period', 'SUR > 5 DPM and n < 50%', 'Reactor trip'],
  ['Pressurizer pressure high', 'P > 16.6 MPa', 'Reactor trip'], ['Pressurizer pressure low', 'P < 13.0 MPa and n > 10%', 'Reactor trip'],
  ['RCS flow low', 'F < 90% and n > 10% (bypassable)', 'Reactor trip'], ['SG level low-low', 'L_ind < 15%', 'Reactor trip'],
  ['Overtemperature ΔT', 'DNBR < 1.5 (bypassable)', 'Reactor trip'], ['Safety injection', 'P < 12.8 MPa (unless blocked)', 'SI + reactor trip'],
  ['Turbine trip above P-9', 'turbine trip with n > 50%', 'Reactor trip'], ['Reactor trip', 'any reactor trip', 'Turbine trip'],
  ['Turbine overspeed', 'N > 3960 rpm', 'Turbine trip'], ['Condenser vacuum low', 'P_c > 25 kPa', 'Turbine trip, dumps blocked'],
  ['SG level high-high', 'L_ind > 85%', 'Feedwater isolation + turbine trip'], ['PORV', 'opens > 16.2 MPa, closes < 16.0 MPa', 'Relief to PRT'],
  ['Pressurizer safety valves', 'P > 17.2 MPa', 'Relief to PRT'], ['SG relief valves', 'P_SG > 8.2 MPa', 'Steam to atmosphere'],
  ['AFW auto-start', 'L_ind < 25%', 'Auxiliary feed pump starts'], ['C-2 rod stop', 'n > 103%', 'Blocks rod withdrawal']
];
// equation numbers follow the section order of the Equations tab
(() => { let n = 0; for (const [id] of EQ_SECTIONS) EQS.forEach((e, i) => { if (e.sec === id) { e.n = ++n; e.i = i; } }); })();
const EQ_BY_T = Object.fromEntries(EQS.map((e, i) => [e.t, i]));

/* What each clickable part takes in, what it puts out, and the equations (in order of use) that connect them.
   The note under each equation explains its job for this particular part. */
const CALC = {
  rpv: { in: ['Rod position', 'Boron (ppm)', 'Tavg', 'Fuel temperature'], out: ['Reactivity', 'Neutron power n', 'Core heat (MW)', 'Fuel temperature'],
    flow: 'Rods, boron and the two temperatures are summed into one reactivity. Point kinetics turns that reactivity into neutron power, which becomes heat. The heat warms the fuel and coolant, and their temperatures feed back into the first equation. That feedback loop is why the core settles at a power instead of running away.',
    eqs: [['Control rod worth (S-curve)', R`Converts the rod position from the Withdraw/Insert buttons into negative reactivity \(\rho_\text{rod}\).`],
      ['Reactivity balance', 'Adds rods, boron, moderator and Doppler terms into total reactivity, recomputed every 10 ms.'],
      ['Point kinetics (one delayed group)', R`Integrates reactivity into neutron power \(n\): the number shown on NI-001 and as Reactor power.`],
      ['Core heat with decay heat', R`Turns \(n\) into megawatts, plus decay heat. This is the heat that leaves through the hot leg.`],
      ['Average fuel temperature', 'Heat raises the fuel temperature, which feeds the Doppler term of the reactivity balance and closes the loop.'],
      ['Startup rate', 'Measures how fast power is changing, which is the main signal you watch while pulling rods.']] },
  pzr: { in: ['Heater power', 'Spray', 'Tavg change (surge)', 'PORV / safety valve flow', 'Safety injection'], out: ['Pressure', 'Level', 'Subcooling margin'],
    flow: 'Every effect on primary pressure is one term in a single rate equation. Level follows coolant temperature and inventory. Subcooling margin compares the resulting pressure with the hot-leg temperature.',
    eqs: [['Automatic pressure control', 'In Auto, sets heater power and spray demand from the pressure error.'],
      ['Pressurizer pressure', 'Adds heaters, spray, insurge/outsurge, relief valves and injection into a pressure rate, integrated every step.'],
      ['Flashing floor', 'Stops pressure from falling below the boiling pressure of the hottest water.'],
      ['Pressurizer level', 'Computes level from Tavg, inventory and the steam-void swell.'],
      ['Subcooling margin', 'The output that tells you how far the loop is from boiling.']] },
  sg: { in: ['Tavg', 'RCS flow', 'Steam demand (turbine, dumps)', 'Feed flow'], out: ['Heat transferred (MW)', 'Steam pressure', 'SG level'],
    flow: 'Heat crosses the tubes in proportion to Tavg minus the boiling temperature on the secondary side. Steam pressure rises or falls until steam out matches heat in. Level is fed by feedwater and drained by steam.',
    eqs: [['Saturation curve (plant model)', 'Gives the boiling temperature on the secondary side from steam pressure.'],
      ['Steam generator heat transfer', R`Heat flow from primary to secondary: the output \(Q_\text{SG}\) and the input to the steam-pressure balance.`],
      ['Steam pressure', 'Balances heat in against steam drawn by the turbine, dumps and relief valves.'],
      ['SG level, shrink and swell', 'Integrates feed minus steam into true level, then adds the bubble effect for the indicated level.'],
      ['Primary energy balance', R`On the primary side, \(Q_\text{SG}\) is the heat removed. This is how turbine demand reaches the reactor.`]] },
  rcp: { in: ['Pump on/off commands'], out: ['RCS flow', 'Core ΔT', 'DNBR', 'Pump heat'],
    flow: 'Pump speeds set flow. Flow sets how much the coolant heats crossing the core, and how much thermal margin the fuel has.',
    eqs: [['Coolant pumps and natural circulation', 'Spins each pump up or coasts it down, and adds natural circulation when all are off.'],
      ['Core temperature rise', 'Less flow means a larger hot-to-cold temperature difference for the same power.'],
      ['Departure from nucleate boiling ratio', 'Flow is in the numerator: losing pumps at power drives DNBR toward the 1.3 limit (Mission 7).'],
      ['Primary energy balance', R`Each running pump adds 5 MW of heat to the loop (\(Q_\text{pumps}\)).`]] },
  porv: { in: ['Pressurizer pressure', 'PORV mode / failure', 'Block valve position'], out: ['Relief flow', 'Pressure drop', 'Inventory loss', 'Tailpipe temperature'],
    flow: R`The valve is open when its controller commands it or when it has failed open. Steam flows only if the block valve is also open (\(R=1\)). That flow lowers pressure, removes inventory and heats the tailpipe.`,
    eqs: [['Pressurizer pressure', R`The term \(-0.08\,R\,P/15.5\) is the pressure lost through the open valve.`],
      ['Inventory and safety injection', R`The term \(-0.0012\,R\,P/15.5\) is coolant leaving the loop through the valve.`],
      ['PORV tailpipe temperature', 'The temperature on TT-463 that reveals flow even when the lamp says CLOSED.'],
      ['Pressurizer level', 'With the valve open and little subcooling, the swell term makes level rise misleadingly.']] },
  block: { in: ['Your Open/Close command'], out: ['R (PORV line open?)'],
    flow: R`The block valve does not appear in any equation by itself. It gates the PORV flow factor \(R\): closing it sets \(R=0\), which removes the relief terms below.`,
    eqs: [['Pressurizer pressure', R`With the block valve shut, the PORV term is zero whatever the PORV does.`],
      ['Inventory and safety injection', 'Closing it stops the loss of coolant through the PORV line.']] },
  spray: { in: ['Pressure (auto) or your slider', 'RCP running'], out: ['Spray flow', 'Pressure reduction'],
    flow: R`The controller (or you) sets spray demand. It only works with a reactor coolant pump running, because the pumps drive the spray flow. Effective spray \(S_p\) lowers pressure.`,
    eqs: [['Automatic pressure control', R`\(S_p = \operatorname{clamp}(4(P-15.6))\) in Auto.`],
      ['Pressurizer pressure', R`The term \(-0.05\,S_p\) is spray condensing steam.`]] },
  prt: { in: ['PORV and safety valve discharge'], out: ['Collected steam / water'],
    flow: 'The relief tank is where the relief terms in the pressurizer equations go. Its inlet temperature is the tailpipe temperature.',
    eqs: [['PORV tailpipe temperature', 'Heats up when anything discharges into the tank.'],
      ['Inventory and safety injection', 'Coolant lost from the loop ends up here.']] },
  hpi: { in: ['Pressurizer pressure', 'SI armed / blocked'], out: ['Injection flow J', 'Inventory', 'Boron'],
    flow: R`Safety injection actuates below 12.8 MPa. The pump's flow falls as loop pressure approaches its shutoff head. The injected water raises inventory and pressure, and its boron adds negative reactivity.`,
    eqs: [['Inventory and safety injection', R`\(J = \operatorname{clamp}((17.5-P)/5)\): pump flow versus back-pressure, then added to inventory.`],
      ['Pressurizer pressure', R`The term \(+0.02\,J\) is injected water compressing the steam bubble.`],
      ['Reactivity balance', R`Borated water raises \(C_B\) by 1.5 ppm/s at full flow, through the \(-\alpha_B C_B\) term.`]] },
  chk: { in: ['Injection pressure vs loop pressure'], out: ['One-way flow'],
    flow: R`A check valve passes flow only one way. In the model, injection flow \(J\) is never negative, which is exactly what this valve guarantees.`,
    eqs: [['Inventory and safety injection', R`\(J \ge 0\) always: no back-flow into the injection line.`]] },
  rwst: { in: ['Injection demand'], out: ['Borated water'],
    flow: 'Supplies the safety injection pump. Its 2000 ppm boron is why injection also shuts the reactor down further.',
    eqs: [['Inventory and safety injection', 'Draws water from this tank.'], ['Reactivity balance', 'Adds boron to the coolant.']] },
  msiv: { in: ['Steam from SG'], out: ['Steam to turbine, dumps'],
    flow: 'The MSIV stays open in this trainer. All steam-line flows pass through it, so it carries the sum of the valve flows below.',
    eqs: [['Steam flows through valves', R`Total steam through the MSIV is \(S_t + S_d\).`], ['Steam pressure', 'Its flow is what draws steam pressure down.']] },
  relief: { in: ['Steam pressure'], out: ['Steam to atmosphere'],
    flow: 'Spring-loaded: opens progressively above 8.2 MPa, fully open by 8.5 MPa. It caps steam pressure when the turbine and dumps cannot take the steam.',
    eqs: [['Steam flows through valves', R`\(S_r = 700\,\text{MW}\cdot\operatorname{clamp}((P_\text{SG}-8.2)/0.3)\).`], ['Steam pressure', R`\(S_r\) is subtracted in the steam pressure balance.`]] },
  dump: { in: ['Steam pressure', 'Tavg (after a trip)', 'Condenser vacuum'], out: ['Steam dumped (MW)', 'Condenser heat load'],
    flow: 'The controller picks the dump opening from steam pressure, or from Tavg after a trip. The opening sets the steam flow, which goes straight to the condenser.',
    eqs: [['Steam dump control', R`Computes the opening \(d\), and blocks the dumps if condenser vacuum is lost.`],
      ['Steam flows through valves', R`\(S_d = 1200\,\text{MW}\cdot d\cdot P_\text{SG}/7.5\).`],
      ['Heat rejected', R`All dumped steam becomes condenser heat load (\(+S_d\)).`]] },
  tcv: { in: ['Load demand (slider) or speed governor', 'Steam pressure'], out: ['Turbine steam flow', 'Turbine load ℓ'],
    flow: 'Off the grid, the governor sets the valve to hold speed. On the grid, your load demand sets it. Valve opening times steam pressure gives the turbine steam flow, which also sets Tref.',
    eqs: [['Speed governor (EHC)', 'While the breaker is open, calculates the valve opening needed to reach and hold 3600 rpm.'],
      ['Steam flows through valves', R`\(S_t = K_t\,v\,P_\text{SG}\): the steam this valve admits.`],
      ['Tavg program', R`The resulting load \(\ell\) moves Tref, which automatic rods follow.`]] },
  turbine: { in: ['Steam flow S_t', 'Steam pressure', 'Condenser pressure', 'Lab settings'], out: ['Shaft power', 'Exhaust enthalpy & quality', 'Speed'],
    flow: 'The Rankine cycle works out, per kilogram, how much enthalpy the steam gives up across the turbine. That sets the efficiency η. Multiplying by the steam flow gives shaft power.',
    eqs: [['Turbine isentropic efficiency', R`Finds the real outlet enthalpy at every extraction and at the exhaust, using \(\eta_t\) from the lab.`],
      ['Wet steam (two-phase mixture)', 'Converts those enthalpies into steam quality: how wet the steam is.'],
      ['Moisture separator reheater', 'If enabled, reheats the steam between the high- and low-pressure sections.'],
      ['Cycle work, heat and efficiency', R`Sums the work of each turbine section into \(W_t\) and the efficiency \(\eta\).`],
      ['Shaft and electrical power', R`\(P_\text{mech} = \eta\,S_t\): this component's output.`],
      ['Turbine speed (off the grid)', 'Unbalanced power accelerates or slows the rotor while it is off the grid.']] },
  generator: { in: ['Shaft power', 'Breaker state', 'Turbine speed'], out: ['Electrical output (MWe)', 'Grid phase'],
    flow: 'Once synchronized, the generator turns 98.5% of the shaft power, less fixed losses, into electricity. Before that, the synchroscope tracks its phase against the grid.',
    eqs: [['Shaft and electrical power', R`\(P_e = 0.985\,P_\text{mech} - 25\) MW: the MWe readout.`], ['Synchroscope', 'Phase angle you watch to close the breaker.'], ['Turbine speed (off the grid)', 'Speed sets the generator frequency, N/60 Hz.']] },
  condenser: { in: ['Turbine exhaust heat', 'Dumped steam', 'Cooling water temperature & flow', 'Cleanliness, air'], out: ['Condenser pressure', 'Condensing temperature', 'Cooling water rise'],
    flow: 'The heat rejected is fixed by the turbine. The cooling water decides at what temperature it can be removed. That temperature sets condenser pressure, which feeds back into the cycle efficiency.',
    eqs: [['Heat rejected', R`Everything not turned into work: \(Q_\text{cond} = S_t - P_\text{mech} + S_d\).`],
      ['Cooling water capacity and rise', 'How much the cooling water warms up absorbing that heat.'],
      ['Effectiveness–NTU', 'How well the tubes transfer heat, given flow and cleanliness.'],
      ['Condensing temperature and pressure', 'The output: condensing temperature, then pressure from the steam table plus air.'],
      ['Carnot limit', 'The condensing temperature is the cold reservoir that caps efficiency.']] },
  cp: { in: ['Hotwell water'], out: ['Pressurized condensate'],
    flow: 'The first pump of the feed train. Lifts saturated condensate from condenser pressure to the first heater.',
    eqs: [['Pump work', R`\(w_p = v_f\,\Delta P/\eta_p\) for the first pressure step.`], ['Feedwater heaters (regeneration)', 'Delivers the water that the heaters warm.']] },
  fwh: { in: ['Feedwater', 'Steam bled from the turbine'], out: ['Hotter feedwater'],
    flow: R`Drawn as one symbol, it stands for the \(N\) heaters set in the lab. Each mixes in just enough turbine steam to warm the feedwater one step.`,
    eqs: [['Feedwater heaters (regeneration)', R`Calculates each heater's temperature and how much steam \(y_k\) it takes from the turbine.`],
      ['Cycle work, heat and efficiency', R`Hotter feedwater means less \(Q_\text{in}\) at low temperature, which raises \(\eta\).`]] },
  mfp: { in: ['Valve demand', 'Pump on/off'], out: ['Feed flow', 'Feed pressure'],
    flow: 'Raises feedwater to steam pressure plus 1 MPa. The flow it delivers is set by the feed control valve.',
    eqs: [['Pump work', 'The final, largest pressure step in the feed train.'],
      ['Feedwater level control', R`\(W_f = 1.2\,v\) when running.`], ['SG level, shrink and swell', 'Its flow is what fills the steam generator.']] },
  fcv: { in: ['Steam flow', 'Indicated SG level', 'Auto / manual'], out: ['Valve position', 'Feed flow'],
    flow: 'In Auto the controller matches feed to steam flow and trims on level error, as shown by the dashed signal line from LT-517.',
    eqs: [['Feedwater level control', 'Computes the valve demand; the valve slews toward it at 10%/s.'], ['SG level, shrink and swell', 'The level the controller is trying to hold at 50%.']] },
  afw: { in: ['Start command or low SG level'], out: ['15% feed flow'],
    flow: 'A fixed-capacity backup pump. It auto-starts when indicated level falls below 25%, unless that circuit has failed (Mission 6).',
    eqs: [['Feedwater level control', R`Adds \(0.15\) to feed flow when running.`], ['SG level, shrink and swell', 'Enough to recover level once the reactor is tripped.']] },
  cst: { in: [], out: ['Water to AFW'], flow: 'The water source for auxiliary feed. Treated as unlimited in the trainer.', eqs: [['Feedwater level control', 'Supplies the AFW term.']] },
  cwp: { in: ['Pumps in service'], out: ['Cooling water flow'],
    flow: 'The number of pumps sets cooling water flow. That sets the heat capacity rate, which decides how warm the condenser runs.',
    eqs: [['Cooling water capacity and rise', R`\(\dot C = n_\text{CW}\cdot 15\,000\cdot 4.18\).`], ['Effectiveness–NTU', 'More flow lowers NTU but carries heat away with a smaller temperature rise.'], ['Condensing temperature and pressure', 'The net result: condenser pressure.']] },
  tower: { in: ['Warm cooling water'], out: ['Heat to air (plume)', 'Cool water'],
    flow: 'Takes the condenser heat out of the plant. The trainer sets the cold-water temperature with the lab slider instead of modelling the tower’s air side.',
    eqs: [['Heat rejected', 'The heat the tower must get rid of.'], ['Cooling water capacity and rise', 'The temperature the water arrives at.']] },
  'sys-primary': { in: ['Core heat', 'Pump speeds', 'SG heat removal'], out: ['T-hot, T-cold, Tavg', 'Flow', 'Thermal margins'],
    flow: 'The loop is one energy balance: core heat in, steam generator heat out. Flow decides the temperature split between the hot and cold legs. Pressure and T-hot decide how far it is from boiling.',
    eqs: [['Primary energy balance', 'Integrates heat in minus heat out into Tavg.'], ['Coolant pumps and natural circulation', 'Flow around the loop.'],
      ['Core temperature rise', 'Splits Tavg into hot and cold leg temperatures.'], ['Steam generator heat transfer', 'The heat leaving the loop.'],
      ['Subcooling margin', 'How far the hot leg is below boiling.']] },
  'sys-steam': { in: ['SG heat', 'Valve openings'], out: ['Steam pressure', 'Steam flows', 'Exhaust state'],
    flow: 'Steam pressure is set by the balance between heat in and the valves drawing steam. Through the turbine, steam expands and gets wetter.',
    eqs: [['Steam flows through valves', 'Splits the steam between turbine, dumps and relief valves.'], ['Steam pressure', 'Balance that sets pressure.'],
      ['Turbine isentropic efficiency', 'How the steam state changes through the turbine.'], ['Wet steam (two-phase mixture)', 'Quality of the exhaust in the duct to the condenser.']] },
  'sys-feed': { in: ['Condensate', 'Turbine extraction steam', 'Valve demand'], out: ['Feed flow', 'Feed temperature', 'SG level'],
    flow: 'Pumps raise the pressure, heaters raise the temperature, and the control valve sets the flow that keeps steam generator level steady.',
    eqs: [['Pump work', 'Energy put in by each pump stage.'], ['Feedwater heaters (regeneration)', 'Temperature gained in each heater.'],
      ['Feedwater level control', 'Flow delivered.'], ['SG level, shrink and swell', 'Where that flow goes.']] },
  'sys-cw': { in: ['Pumps in service', 'Inlet temperature', 'Condenser heat'], out: ['Cooling water rise', 'Condenser pressure'],
    flow: 'More water, or colder water, lets the condenser run cooler, which lowers condenser pressure and raises cycle efficiency.',
    eqs: [['Cooling water capacity and rise', 'Flow and temperature rise.'], ['Effectiveness–NTU', 'Heat exchanger performance.'], ['Condensing temperature and pressure', 'Resulting condenser pressure.']] },
  'NI-001': { in: ['Reactivity'], out: ['Neutron power reading'], flow: 'The detector reads neutron flux, which is the solution of the kinetics equations.',
    eqs: [['Point kinetics (one delayed group)', R`Its reading is \(n\).`], ['Startup rate', 'Rate of change of this reading.'], ['Subcritical multiplication', 'What it reads when the core is shut down.']] },
  'TT-410': { in: ['Tavg', 'Core heat', 'Flow'], out: ['Hot-leg temperature'], flow: 'Hot-leg temperature is the average plus half the core temperature rise.',
    eqs: [['Primary energy balance', 'Gives Tavg.'], ['Core temperature rise', R`\(T_\text{hot} = T_\text{avg} + \Delta T/2\).`]] },
  'TT-420': { in: ['Tavg', 'Core heat', 'Flow'], out: ['Cold-leg temperature'], flow: 'Cold-leg temperature is the average minus half the core temperature rise.',
    eqs: [['Primary energy balance', 'Gives Tavg.'], ['Core temperature rise', R`\(T_\text{cold} = T_\text{avg} - \Delta T/2\).`]] },
  'PT-455': { in: ['All pressurizer effects'], out: ['Pressure reading', 'Controller input'], flow: 'Reads the integrated pressurizer pressure and feeds the heater/spray controller (dashed line to the spray valve).',
    eqs: [['Pressurizer pressure', 'What it measures.'], ['Automatic pressure control', 'What its signal drives.']] },
  'LT-459': { in: ['Tavg', 'Inventory', 'Voids'], out: ['Pressurizer level'], flow: 'Reads pressurizer level, including the misleading swell during voiding.',
    eqs: [['Pressurizer level', 'What it measures.'], ['Inventory and safety injection', 'Inventory changes that move it.']] },
  'FT-414': { in: ['Pump speeds'], out: ['RCS flow reading'], flow: 'Reads forced flow from the four pumps; feeds the low-flow trip.',
    eqs: [['Coolant pumps and natural circulation', R`Reading is \(F\).`]] },
  'TT-463': { in: ['PORV / safety valve flow', 'Pressure'], out: ['Tailpipe temperature'], flow: 'A lagged temperature that rises whenever steam passes the relief valves.',
    eqs: [['PORV tailpipe temperature', 'What it measures.'], ['Pressurizer pressure', R`The same flag \(R\) drives the pressure loss.`]] },
  'PT-514': { in: ['SG heat', 'Steam draws'], out: ['Steam pressure', 'Dump controller input'], flow: 'Reads steam pressure and feeds the steam dump controller (dashed line).',
    eqs: [['Steam pressure', 'What it measures.'], ['Steam dump control', 'What its signal drives.']] },
  'LT-517': { in: ['Feed and steam flow'], out: ['Indicated SG level', 'Feed controller input'], flow: 'Reads indicated level, including shrink and swell, and feeds the feedwater controller (dashed line to the FCV).',
    eqs: [['SG level, shrink and swell', 'What it measures.'], ['Feedwater level control', 'What its signal drives.']] },
  'FT-510': { in: ['Feed valve', 'Pump states'], out: ['Feed flow reading'], flow: 'Reads total feed flow (main plus auxiliary).', eqs: [['Feedwater level control', R`Reading is \(W_f\).`]] },
  'ST-600': { in: ['Shaft power balance'], out: ['Speed reading'], flow: 'Reads turbine speed; 3960 rpm trips the turbine.', eqs: [['Turbine speed (off the grid)', 'What it measures.'], ['Synchroscope', 'Speed sets the slip frequency.']] },
  'JT-700': { in: ['Shaft power'], out: ['MWe reading'], flow: 'Reads generator output, which is steam heat times cycle efficiency, less losses.',
    eqs: [['Shaft and electrical power', 'What it measures.'], ['Cycle work, heat and efficiency', R`Where \(\eta\) comes from.`]] },
  'PT-800': { in: ['Condenser heat', 'Cooling water'], out: ['Condenser pressure'], flow: 'Reads condenser absolute pressure; above 25 kPa the turbine trips.',
    eqs: [['Condensing temperature and pressure', 'What it measures.'], ['Effectiveness–NTU', 'Why it changes with flow and fouling.']] }
};
let EQ_BUILT = false, MATH_DONE = false;
function buildEquations() {
  if (EQ_BUILT) return; EQ_BUILT = true;
  let n = 0;
  const html = [`<section class="card eq-intro"><div class="eyebrow">Reference</div><h2 class="eq-h">Equations behind the simulator</h2>
    <p>This page lists every equation the trainer solves, in the order heat flows through the plant: neutrons, core, coolant, steam, turbine, condenser, and the thermodynamic cycle tying them together. Each card explains what the equation means physically, how the simulator uses it, its symbols and constants, and its value right now in the running plant (the simulation keeps running on this tab).</p>
    <p class="note">Every model is simplified for teaching: one lumped steam generator instead of four, one delayed-neutron group, no xenon, and some time constants shortened so missions fit in minutes. The steam-table thermodynamics in the Rankine section is the most exact part.</p></section>`];
  for (const [id, title, desc] of EQ_SECTIONS) {
    html.push(`<section class="eq-sec" id="eqs-${id}"><h2 class="eq-h">${title}</h2><p class="note eq-sdesc">${desc}</p>`);
    if (id === 'rps') {
      html.push(`<div class="card eq-card"><div class="eq-tablewrap"><table class="eq-table"><thead><tr><th>Function</th><th>Condition</th><th>Action</th></tr></thead><tbody>${RPS_ROWS.map(r => `<tr><td>${r[0]}</td><td>${r[1]}</td><td>${r[2]}</td></tr>`).join('')}</tbody></table></div>
        <p class="note" style="margin:10px 0 0">Comparisons are checked every 10 ms substep. A trip can only be reset once its condition has cleared and the rods are fully inserted.</p></div>`);
    }
    EQS.forEach((e, i) => {
      if (e.sec !== id) return;
      n++;
      e.n = n; e.i = i;
      html.push(`<article class="card eq-card" id="eq-${i}">
        <div class="eq-top"><span class="eq-num">E${n}</span><h3>${e.t}</h3></div>
        <div class="eq-math">\\[${e.tex}\\]</div>
        <div class="eq-cols"><div><div class="insp-k">What it is</div><p>${e.what}</p></div><div><div class="insp-k">How the simulator uses it</div><p>${e.how}</p></div></div>
        ${e.vars.length ? `<div class="insp-k">Symbols</div><dl class="eq-vars">${e.vars.map(v => `<dt>\\(${v[0]}\\)</dt><dd>${v[1]}${v[2] ? ` <span class="eq-unit">${v[2]}</span>` : ''}</dd>`).join('')}</dl>` : ''}
        <div class="eq-live" id="eql-${i}"></div>
      </article>`);
    });
    html.push(`</section>`);
  }
  $('eqMain').innerHTML = html.join('');
  $('eqToc').innerHTML = EQ_SECTIONS.map(([id, t]) => `<button class="eq-toc-btn" data-sec="${id}">${t}<span>${id === 'rps' ? RPS_ROWS.length + ' rows' : EQS.filter(e => e.sec === id).length}</span></button>`).join('');
  $('eqToc').querySelectorAll('button').forEach(b => b.onclick = () => $('eqs-' + b.dataset.sec).scrollIntoView({ block: 'start' }));
  $('eqCount').textContent = `${EQS.length} equations · ${EQ_SECTIONS.length} sections`;
  $('eqFilter').oninput = () => {
    const q = $('eqFilter').value.trim().toLowerCase();
    EQS.forEach((e, i) => { const el = $('eq-' + i); el.hidden = !!q && !(e.t + ' ' + e.what + ' ' + e.how + ' ' + e.tex + ' ' + e.vars.map(v => v.join(' ')).join(' ')).toLowerCase().includes(q); });
    EQ_SECTIONS.forEach(([id]) => { const sec = $('eqs-' + id); sec.hidden = !!q && (id === 'rps' || !sec.querySelector('.eq-card:not([hidden])')); });
  };
  updateEqLive();
}
function typesetEquations() {
  if (MATH_DONE) return;
  const MJ = window.MathJax;
  if (MJ && MJ.typesetPromise) { MATH_DONE = true; MJ.typesetPromise([$('eqMain')]).catch(() => { $('eqView').classList.add('nomath'); }); }
  else setTimeout(typesetEquations, 300);
}
function updateEqLive() {
  if (!EQ_BUILT || $('eqView').hidden) return;
  EQS.forEach((e, i) => {
    const el = $('eql-' + i); if (!el) return;
    let rows = []; try { rows = e.live(S) || []; } catch (err) { rows = []; }
    el.innerHTML = rows.length ? `<span class="eq-livek">Live</span>` + rows.map(([k, v]) => `<span class="eq-chip"><b>${k}</b> ${v}</span>`).join('') : '';
  });
}
const VIEWS = { '#how-it-works': 'howView', '#equations': 'eqView', '#chernobyl': 'chView', '#designer': 'dzView' };
function route() {
  const v = VIEWS[location.hash] || null;
  $('eqView').hidden = v !== 'eqView'; $('howView').hidden = v !== 'howView'; $('chView').hidden = v !== 'chView';
  $('tabCh').setAttribute('aria-selected', String(v === 'chView'));
  $('dzView').hidden = v !== 'dzView'; $('tabDz').setAttribute('aria-selected', String(v === 'dzView'));
  document.querySelector('main.layout').hidden = !!v;
  $('tabSim').setAttribute('aria-selected', String(!v)); $('tabHow').setAttribute('aria-selected', String(v === 'howView')); $('tabEq').setAttribute('aria-selected', String(v === 'eqView'));
  if (v === 'eqView') { buildEquations(); typesetEquations(); updateEqLive(); }
  if (v === 'howView') updateHow();
  if (v === 'chView') chRender();
}

/* =====================================================================
   "How it works" tab: live numbers and T–s comparison
   ===================================================================== */
function updateHow() {
  if ($('howView').hidden) return;
  const s = S, Q = Math.max(1, s.Qcore), E = Math.max(0, s.MWe), C = Math.max(0, s.Qcond), L = Math.max(0, Q - E - C);
  $('howQ').textContent = Math.round(s.Qcore).toLocaleString();
  $('howE').textContent = Math.round(E).toLocaleString();
  $('howC').textContent = Math.round(C).toLocaleString();
  $('howEta').textContent = s.Qcore > 50 ? (100 * E / s.Qcore).toFixed(1) + ' %' : '—';
  const tot = E + C + L;
  $('splitE').style.width = (100 * E / tot) + '%'; $('splitC').style.width = (100 * C / tot) + '%'; $('splitL').style.width = (100 * L / tot) + '%';
  if (s.cyc) { $('howCarnot').textContent = `${(s.cyc.carnot * 100).toFixed(1)}% (live)`; $('howEta2').textContent = `${(s.cyc.eta * 100).toFixed(1)}% cycle (live)`; }
  drawCompare();
  updateLoops();
  updateChain();
}
/* ---------- from steam to electricity: energy chain + interactive generator ---------- */
function updateChain() {
  const el = $('elChain'); if (!el || $('howView').hidden) return;
  const s = S, eta = s.cyc ? s.cyc.eta : 0;
  const heat = s.Qcore, steam = s.Sturb, shaft = eta * s.Sturb, elec = s.MWe;
  const pc = v => heat > 1 ? Math.round(100 * v / heat) + '%' : '—';
  const box = (k, v, sub) => `<div class="ch-box"><span class="k">${k}</span><b>${Math.round(v).toLocaleString()} MW</b><span class="u">${sub}</span></div>`;
  const arrow = (txt, loss) => `<div class="ch-arrow"><span>→</span><em>${txt}</em>${loss != null ? `<i>−${Math.round(Math.max(0, loss)).toLocaleString()} MW</i>` : ''}</div>`;
  el.innerHTML = box('Reactor heat', heat, 'fission + decay heat')
    + arrow('steam generator → turbine valve', heat - steam)
    + box('Steam to turbine', steam, pc(steam) + ' of reactor heat')
    + arrow(`turbine: Rankine cycle ${(eta * 100).toFixed(1)}%`, steam - shaft)
    + box('Shaft power', shaft, pc(shaft) + ' of reactor heat')
    + arrow('generator, friction, windage', shaft - elec)
    + box('Electricity', elec, pc(elec) + ' of reactor heat');
  $('elChainNote').textContent = s.breaker ? `turbine ${Math.round(s.rpm)} rpm · on the grid` : `turbine ${Math.round(s.rpm)} rpm · breaker open, no electricity`;
}
let GEN = { th: 0, poles: 2 };
function genBuild() {
  const coils = $('genCoils'); if (!coils) return;
  const cols = { A: 'var(--hot)', B: 'var(--elec)', C: 'var(--cold)' };
  let o = '';
  [['A', 0], ['B', 120], ['C', 240]].forEach(([ph, a]) => [[a, ph], [a + 180, ph + '′']].forEach(([ang, lbl]) => {
    const r = (ang - 90) * Math.PI / 180, x = 150 + 121 * Math.cos(r), y = 150 + 121 * Math.sin(r);
    o += `<g transform="rotate(${ang} ${x} ${y})"><rect x="${x - 14}" y="${y - 8}" width="28" height="16" rx="4" fill="${cols[ph]}" opacity=".85"/></g><text x="${150 + 121 * Math.cos(r)}" y="${150 + 121 * Math.sin(r) + 4}" text-anchor="middle" class="gen-coil-t">${lbl}</text>`;
  }));
  coils.innerHTML = o;
  const setRotor = () => {
    GEN.poles = +$('genPoles').value;
    $('genRotor').innerHTML = GEN.poles === 2
      ? `<rect x="132" y="56" width="36" height="188" rx="16" class="gen-rotor"/><rect x="132" y="56" width="36" height="60" rx="16" class="gen-n"/><rect x="132" y="184" width="36" height="60" rx="16" class="gen-s"/><text x="150" y="92" text-anchor="middle" class="gen-pole">N</text><text x="150" y="222" text-anchor="middle" class="gen-pole">S</text>`
      : `<rect x="132" y="56" width="36" height="188" rx="16" class="gen-rotor"/><rect x="56" y="132" width="188" height="36" rx="16" class="gen-rotor"/><rect x="132" y="56" width="36" height="50" rx="16" class="gen-n"/><rect x="132" y="194" width="36" height="50" rx="16" class="gen-n"/><rect x="56" y="132" width="50" height="36" rx="16" class="gen-s"/><rect x="194" y="132" width="50" height="36" rx="16" class="gen-s"/><text x="150" y="86" text-anchor="middle" class="gen-pole">N</text><text x="150" y="228" text-anchor="middle" class="gen-pole">N</text><text x="80" y="156" text-anchor="middle" class="gen-pole">S</text><text x="220" y="156" text-anchor="middle" class="gen-pole">S</text>`;
    genOut();
  };
  $('genPoles').onchange = setRotor;
  $('genRpm').oninput = genOut; $('genField').oninput = genOut;
  $('genLive').onclick = () => { $('genPoles').value = '2'; setRotor(); $('genRpm').value = Math.round(S.rpm); $('genField').value = 100; genOut(); };
  setRotor();
}
function genOut() {
  const rpm = +$('genRpm').value, field = +$('genField').value, f = GEN.poles * rpm / 120, V = 22 * (f / 60) * (field / 100);
  $('genRpmO').textContent = rpm.toLocaleString() + ' rpm'; $('genFieldO').textContent = field + '%';
  $('genF').textContent = f.toFixed(1) + ' Hz'; $('genV').textContent = V.toFixed(1) + ' kV';
  const ok = Math.abs(f - 60) < 0.2 && Math.abs(V - 22) < 1.1;
  $('genSync').textContent = ok ? '✓ Ready' : '✕ Not matched'; $('genSync').className = ok ? 'okc' : 'bad';
  $('genSyncU').textContent = ok ? 'frequency and voltage match the grid' : (Math.abs(f - 60) >= 0.2 ? `frequency ${f < 60 ? 'too low' : 'too high'} (need 60 Hz)` : `voltage ${V < 22 ? 'too low' : 'too high'}: adjust the field current`);
}
function genTick(dt) {
  const rot = $('genRotor'); if (!rot || $('howView').hidden) return;
  const rpm = +$('genRpm').value, field = +$('genField').value, f = GEN.poles * rpm / 120, amp = (f / 60) * (field / 100);
  const slow = 1 / 120;
  if (!RM) GEN.th = (GEN.th + 360 * (rpm / 60) * slow * dt) % 360;
  rot.setAttribute('transform', `rotate(${GEN.th.toFixed(2)} 150 150)`);
  $('genSlow').textContent = `rotor shown in slow motion (×1/120)`;
  // electrical angle and three-phase waveforms over the last two electrical cycles
  const phi = GEN.th * Math.PI / 180 * (GEN.poles / 2), W = 420, H = 180, mid = 90;
  const scaleA = 62 * Math.min(amp, 1.4);
  const cols = ['var(--hot)', 'var(--elec)', 'var(--cold)'];
  let o = `<line x1="0" y1="${mid}" x2="${W}" y2="${mid}" stroke="#2c3944"/><line x1="${W - 30}" y1="10" x2="${W - 30}" y2="${H - 10}" stroke="#425260" stroke-dasharray="3 3"/>`;
  o += `<text x="6" y="16" class="wave-t">voltage</text><text x="${W - 34}" y="${H - 4}" class="wave-t" text-anchor="end">now</text><text x="6" y="${H - 4}" class="wave-t">2 cycles ago</text>`;
  [0, 1, 2].forEach(k => {
    let pts = '';
    for (let i = 0; i <= 90; i++) { const x = (W - 30) * i / 90, a = phi - 4 * Math.PI * (1 - i / 90) - k * 2 * Math.PI / 3; pts += `${x.toFixed(1)},${(mid - scaleA * Math.sin(a)).toFixed(1)} `; }
    const yNow = mid - scaleA * Math.sin(phi - k * 2 * Math.PI / 3);
    o += `<polyline points="${pts}" fill="none" stroke="${cols[k]}" stroke-width="2.2"/><circle cx="${W - 30}" cy="${yNow.toFixed(1)}" r="4.5" fill="${cols[k]}"/>`;
  });
  $('genWave').innerHTML = o;
}
/* ---------- the three cooling loops: selector, highlight, live values, pressure staircase ---------- */
let LOOP_SEL = 1;
function selectLoop(n) {
  LOOP_SEL = n;
  document.querySelectorAll('.loop-tab').forEach(b => b.setAttribute('aria-selected', String(+b.dataset.loop === n)));
  document.querySelectorAll('.loop-panel').forEach(p => p.hidden = +p.dataset.panel !== n);
  document.querySelectorAll('#loopsDg .lpg').forEach(g => g.classList.toggle('dim', +g.dataset.lp !== n));
  updateLoops();
}
function updateLoops() {
  if (!$('lpLive1') || $('howView').hidden) return;
  const s = S, chip = (k, v) => `<span class="eq-chip"><b>${k}</b> ${v}</span>`;
  const head = '<span class="eq-livek">Live from the simulator</span>';
  $('lpLive1').innerHTML = head + chip('pressure', s.P.toFixed(2) + ' MPa') + chip('T-hot', s.Thot.toFixed(1) + ' °C') + chip('T-cold', s.Tcold.toFixed(1) + ' °C') + chip('flow', Math.round(s.F * 100) + '%') + chip('subcooling', s.scm.toFixed(1) + ' °C') + chip('boron', Math.round(s.boron) + ' ppm');
  $('lpLive2').innerHTML = head + chip('steam', s.Psg.toFixed(2) + ' MPa / ' + tsat(s.Psg).toFixed(0) + ' °C') + chip('SG level', Math.round(s.Ldisp) + '%') + chip('steam flow', Math.round(s.Sout / 30) + '%') + chip('feed flow', Math.round(s.feed * 100) + '%') + chip('condenser', s.Pc.toFixed(1) + ' kPa') + chip('output', Math.round(s.MWe) + ' MWe');
  const cwN = s.cw ? Math.min(s.lab.cwN, s.cwMax == null ? 3 : s.cwMax) : 0;
  $('lpLive3').innerHTML = head + chip('water in', s.lab.cwT + ' °C') + chip('water out', (s.lab.cwT + s.cwRise).toFixed(1) + ' °C') + chip('pumps', cwN + ' of 3') + chip('heat carried', Math.round(s.Qcond) + ' MW') + chip('condensing at', (s.Tcond || 0).toFixed(1) + ' °C');
  $('lpDg1').textContent = `${s.P.toFixed(1)} MPa · ${Math.round(s.Tcold)}→${Math.round(s.Thot)} °C`;
  $('lpDg2').textContent = `steam ${s.Psg.toFixed(1)} MPa · ${Math.round(tsat(s.Psg))} °C`;
  $('lpDg3').textContent = `${s.lab.cwT} → ${(s.lab.cwT + s.cwRise).toFixed(0)} °C`;
  // pressure staircase, kPa absolute on a log scale (1 kPa … 20 MPa)
  const rows = [
    ['1 · Primary coolant', s.P * 1000, 'lp1', 'Reactor coolant'],
    ['2 · Steam generator (steam side)', s.Psg * 1000, 'lp2', 'leaks here go into the steam loop, where radiation monitors catch them'],
    ['3 · Cooling water in condenser tubes', 250, 'lp3', 'about 0.25 MPa, pumped'],
    ['2 · Condenser steam space', s.Pc, 'lp2', 'deep vacuum: leaks pull cooling water in, never steam out']
  ];
  const X = kpa => clamp((Math.log10(Math.max(kpa, 1)) - 0) / (Math.log10(20000)), 0, 1) * 100;
  const fmtP = kpa => kpa >= 1000 ? (kpa / 1000).toFixed(kpa >= 10000 ? 1 : 2) + ' MPa' : kpa.toFixed(kpa < 20 ? 1 : 0) + ' kPa';
  $('lpStairs').innerHTML = rows.map(([l, kpa, c, note], i) => `<div class="stair"><span class="stair-l">${l}</span><span class="stair-bar"><i class="${c}" style="width:${X(kpa).toFixed(1)}%"></i></span><b>${fmtP(kpa)}</b>${i === 1 || i === 3 ? `<span class="stair-arrow">↑ ${note}</span>` : ''}</div>`).join('');
}
// approximate T–s path of a subcritical coal unit (16.5 MPa / 540 °C, reheat at 4 MPa, 7 kPa condenser)
const COAL_TS = [[0.56, 39], [1.2, 110], [1.9, 175], [2.6, 240], [3.2, 300], [3.79, 350], [5.2, 350], [5.6, 375], [5.85, 400], [6.08, 450], [6.29, 500], [6.44, 540],
  [6.52, 340], [6.77, 400], [6.94, 450], [7.09, 500], [7.20, 540], [7.25, 360], [7.33, 175], [7.40, 81], [7.45, 39]];
function pwrTsPath(c) {
  const pts = [], liq = (t0, t1) => { for (let i = 0; i <= 10; i++) { const st = satByT(t0 + (t1 - t0) * i / 10); pts.push([st.sf, st.T]); } };
  const expP = (hIn, sIn, P0, P1) => { for (let i = 0; i <= 14; i++) { const P = P0 * Math.pow(P1 / P0, i / 14), st = stateFromPH(P, c.exp(hIn, sIn, P)); pts.push([st.s, st.T]); } };
  const top = satByP(c.Pin);
  liq(c.Tc, c.Tin); pts.push([top.sg, c.Tin]);
  if (c.msr) {
    const cr = satByP(c.Pcr); expP(c.h3, c.s3, c.Pin, c.Pcr); pts.push([cr.sg, cr.T]);
    for (let i = 1; i <= 8; i++) { const Tt = cr.T + (c.Trh - cr.T) * i / 8; pts.push([cr.sg + CP_SH * Math.log((Tt + 273.15) / (cr.T + 273.15)), Tt]); }
    expP(c.h5, c.s5, c.Pcr, c.Pc);
  } else expP(c.h3, c.s3, c.Pin, c.Pc);
  return pts;
}
function drawCompare() {
  const cv = $('cmpCanvas'), c = S.cyc; if (!cv || !c) return;
  const dpr = window.devicePixelRatio || 1, w = cv.clientWidth, h = cv.clientHeight; if (!w) return;
  if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); }
  const g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, h);
  const cs = getComputedStyle(document.documentElement), col = n => cs.getPropertyValue(n).trim();
  const L = 44, R = 14, T = 14, B = 30, sMax = 9.2, TMax = 600;
  const X = v => L + v / sMax * (w - L - R), Y = v => h - B - v / TMax * (h - T - B);
  g.font = '10.5px "IBM Plex Mono", monospace'; g.textBaseline = 'middle';
  for (let t = 0; t <= 600; t += 100) { g.strokeStyle = col('--line'); g.beginPath(); g.moveTo(L, Y(t) + .5); g.lineTo(w - R, Y(t) + .5); g.stroke(); g.fillStyle = col('--ink-faint'); g.textAlign = 'right'; g.fillText(t, L - 6, Y(t)); }
  g.textAlign = 'center'; for (let v = 0; v <= 9; v++) g.fillText(v, X(v), h - B + 12);
  g.fillText('entropy s, kJ/kg·K', (L + w - R) / 2, h - 6);
  g.save(); g.translate(11, (T + h - B) / 2); g.rotate(-Math.PI / 2); g.fillText('T, °C', 0, 0); g.restore();
  g.strokeStyle = col('--ink-faint'); g.lineWidth = 1.4; g.beginPath();
  SAT.forEach((r, i) => i ? g.lineTo(X(r[5]), Y(r[0])) : g.moveTo(X(r[5]), Y(r[0])));
  for (let i = SAT.length - 1; i >= 0; i--) g.lineTo(X(SAT[i][6]), Y(SAT[i][0])); g.stroke();
  const poly = (pts, stroke, fill) => { g.beginPath(); pts.forEach(([a, b], i) => i ? g.lineTo(X(a), Y(b)) : g.moveTo(X(a), Y(b))); g.closePath(); g.fillStyle = fill; g.fill(); g.strokeStyle = stroke; g.lineWidth = 2.4; g.lineJoin = 'round'; g.stroke(); };
  poly(COAL_TS, '#c77dff', 'rgba(199,125,255,0.10)');
  poly(pwrTsPath(c), col('--accent'), 'rgba(242,180,64,0.16)');
  // hottest steam temperature markers
  const mark = (t, txt, cl) => { g.setLineDash([3, 4]); g.strokeStyle = cl; g.lineWidth = 1; g.beginPath(); g.moveTo(L, Y(t)); g.lineTo(w - R, Y(t)); g.stroke(); g.setLineDash([]); g.fillStyle = cl; g.textAlign = 'right'; g.fillText(txt, w - R - 4, Y(t) - 8); };
  mark(540, `coal: 540 °C steam · Carnot ≈ ${(100 * (1 - (c.Tc + 273.15) / 813.15)).toFixed(1)}%`, '#c77dff');
  const tH = c.msr ? Math.max(c.Tin, c.Trh) : c.Tin;
  mark(tH, `PWR: ${Math.round(tH)} °C steam · Carnot ≈ ${(c.carnot * 100).toFixed(1)}%`, col('--accent'));
}
function seeInSim(id) {
  $('tabSim').click();
  inspect(id);
  setTimeout(() => $('pidCard').scrollIntoView({ block: 'start' }), 30);
}

/* =====================================================================
   Guided tour: spotlight one part of the board at a time
   focus: ids of P&ID components / pipes (glow + spotlight) or page element ids
   ===================================================================== */
const TOUR = [
  { t: 'Welcome to the control room', focus: [],
    b: `<p>This trainer lets you run a <b>pressurized water reactor</b> (PWR), the most common kind of nuclear power plant in the world.</p>
        <p>The screen looks busy, but it has only a few parts. This tour points at each one and explains how the plant works, step by step. It takes about three minutes.</p>
        <p>The simulation is paused while the tour is open. Use <b>Next</b> or the arrow keys.</p>` },
  { t: 'The plant drawing', focus: ['pidCard'],
    b: `<p>This is a <b>P&amp;ID</b> (piping and instrumentation diagram): the map engineers use for a plant. Every pipe, pump, valve and sensor is on it.</p>
        <p>It is live. White dashes move along pipes as water and steam flow, levels rise and fall, and pumps spin. The next steps follow the heat from the fuel all the way to the power grid.</p>` },
  { t: '1 · The reactor', focus: ['rpv'],
    b: `<p>Inside the vessel, uranium fuel splits atoms (<b>fission</b>) and gets very hot. Right now it makes 3000 MW of heat.</p>
        <p>The lines coming down from the top are <b>control rods</b>. They soak up neutrons: push them in and the chain reaction slows down; pull them out and it speeds up. The blue glow gets brighter with reactor power.</p>` },
  { t: '2 · The primary loop', focus: ['hot', 'cold', 'rcp', 'surge'],
    b: `<p>Water carries the heat away. It leaves through the <b>hot leg</b> (red, about 326 °C), passes through the steam generator, and comes back through the <b>cold leg</b> (blue, about 293 °C), pushed by the <b>reactor coolant pumps</b>.</p>
        <p>This water touches the fuel, so it is radioactive. It never leaves the <b>containment</b> building, the dashed outline.</p>` },
  { t: '3 · The pressurizer', focus: ['pzr', 'spray', 'surge'],
    b: `<p>Water at 326 °C would boil at normal pressure. The pressurizer keeps the loop at <b>15.5 MPa</b>, about 150 times atmospheric pressure, so it stays liquid.</p>
        <p>It is the only place in the loop with a steam bubble. <b>Heaters</b> at the bottom raise the pressure; cold <b>spray</b> at the top lowers it.</p>` },
  { t: '4 · The steam generator', focus: ['sg'],
    b: `<p>This is where the heat crosses over. Hot primary water runs through thousands of U-shaped tubes. Separate water around the tubes boils into steam.</p>
        <p>The two loops never mix, so the steam going to the turbine is clean.</p>` },
  { t: '5 · Turbine and generator', focus: ['ms1', 'ms2', 'tcv', 'turbine', 'generator', 'el1', 'el2', 'el3'],
    b: `<p>Steam (grey) travels to the <b>turbine</b> and spins it at 3600 rpm. The <b>generator</b> turns that into about 1000 MW of electricity for the grid (the yellow line).</p>
        <p>The <b>turbine control valve</b> (TCV) decides how much steam the turbine takes. That is how you set the plant's output.</p>` },
  { t: '6 · Condenser and cooling tower', focus: ['exh', 'condenser', 'cws', 'cwr', 'cwp', 'tower'],
    b: `<p>After the turbine, the steam is cooled back into water in the <b>condenser</b>. Cooling water (green) carries that heat to the <b>cooling tower</b>, and the plume is plain water vapor.</p>
        <p>About two-thirds of the reactor's heat leaves here. That is normal: physics limits how much heat any steam plant can turn into electricity.</p>` },
  { t: '7 · Feedwater, back to the start', focus: ['fw', 'cp', 'fwh', 'mfp', 'fcv'],
    b: `<p>Pumps send the water back to the steam generator (teal), and the cycle repeats.</p>
        <p>This flow must not stop. At full power the steam generator would boil dry in under a minute, and the reactor would lose its way to get rid of heat.</p>` },
  { t: '8 · Safety systems', focus: ['hpi', 'rwst', 'chk', 'si', 'porv', 'block', 'relief', 'afw', 'afwl'],
    b: `<p>Backups for when something goes wrong:</p>
        <p><b>Safety injection</b> (HPI) pumps extra borated water into the loop. The <b>PORV</b> vents pressure if it gets too high. <b>Relief valves</b> release steam to the air. The <b>auxiliary feed pump</b> (AFW) supplies the steam generator if the main pump fails.</p>
        <p>The later missions teach each one.</p>` },
  { t: 'Reading the symbols', focus: ['legend'], enter: () => { $('legend').hidden = false; $('btnLegend').setAttribute('aria-pressed', 'true'); },
    b: `<p>Every shape follows a standard. A <b>pump</b> is a circle with a triangle. A <b>valve</b> is a bow-tie, filled in when it is closed.</p>
        <p>Small <b>lamps</b> follow US control-room practice: red means running or open, green means stopped or closed. Open this legend any time with the <b>Symbol legend</b> button.</p>` },
  { t: 'Instruments', focus: ['PT-455', 'LT-459', 'TT-410'],
    b: `<p>Circles with tags are <b>instruments</b>. The first letter says what they measure: <b>P</b> pressure, <b>T</b> temperature, <b>L</b> level, <b>F</b> flow. The number is just an ID.</p>
        <p>The amber number next to each one is its live reading. PT-455 is the pressurizer pressure sensor.</p>` },
  { t: 'Click anything to learn more', focus: ['inspector'], enter: () => inspect('sg', true),
    b: `<p>Click any symbol on the drawing and this panel explains it: how it is drawn, what it does, and its live numbers.</p>
        <p>Below that, <b>How it’s calculated</b> lists the part’s inputs and outputs and the equations that connect them, in order, with live values. Pipes are clickable too: click any line to inspect that whole system.</p>` },
  { t: 'Your mission', focus: ['missionCard'],
    b: `<p>Each mission gives you a short brief and a list of tasks.</p>
        <p><b>Circles</b> are goals: they turn green when you finish them. <b>Diamonds</b> are rules: breaking one costs a star. If you get stuck, press <b>Hint</b>. <b>Lesson notes</b> explain the science behind the mission.</p>` },
  { t: 'Key numbers', focus: ['readouts'],
    b: `<p>The plant's most important readings in one place. A <b>yellow or red edge</b> means a value has left its normal range.</p>
        <p>Watch these four first: <b>reactor power</b>, <b>Tavg</b> (average coolant temperature, which should match Tref), <b>PZR pressure</b> and <b>SG level</b>.</p>` },
  { t: 'Thermodynamics lab', focus: ['thermoCard'],
    b: `<p>The plant's steam cycle as a textbook <b>Rankine cycle</b>, calculated live from steam tables.</p>
        <p>Change the turbine, feedwater heaters and condenser (cooling water temperature, flow, fouling, air leaks) and watch the <b>T–s diagram</b>, efficiency and electrical output respond. Mission 9 is built around it.</p>` },
  { t: 'Alarms', focus: ['annCard'],
    b: `<p>Alarm tiles, like the ones on a real control-room wall. A tile <b>flashes</b> when a new alarm arrives. Press <b>ACK</b> to acknowledge it, and it stays lit until the problem clears.</p>
        <p>Red tiles are the serious ones, such as a reactor trip.</p>` },
  { t: 'Reactor controls', focus: ['grpReactor'],
    b: `<p><b>Hold</b> Withdraw or Insert to move the control rods. They move slowly, like real ones.</p>
        <p><b>Boron</b> dissolved in the water also absorbs neutrons: borate to slow the reactor down, dilute to speed it up. Boron acts slowly but evenly.</p>
        <p>The red <b>Reactor trip</b> button drops every rod at once and shuts the reactor down.</p>` },
  { t: 'Pressurizer and safety controls', focus: ['grpPzr'],
    b: `<p>Pressure control normally runs on <b>Auto</b>. Switch it to Manual to drive the heaters and spray yourself.</p>
        <p>Below that are the PORV, its block valve and safety injection. You will need them in the emergency missions.</p>` },
  { t: 'Turbine controls', focus: ['grpTurb'],
    b: `<p>To go on line: <b>Roll</b> the turbine to 3600 rpm, then <b>close the breaker</b> when the synchroscope needle passes through the green window. That connects the generator to the grid.</p>
        <p>After that, the <b>valve demand</b> slider sets how much power the plant makes.</p>` },
  { t: 'Feedwater and cooling', focus: ['grpFeed'],
    b: `<p>Start and stop the pumps that keep water moving: the main feed pump, the auxiliary (backup) feed pump, and the circulating water pumps that cool the condenser.</p>
        <p>Feedwater control is normally on <b>Auto</b>, holding steam generator level near 50%.</p>` },
  { t: 'Trends and log', focus: ['trendCard'],
    b: `<p><b>Trends</b> show the last five minutes, so you can see which way things are heading. The yellow line is the value; dashed lines are targets.</p>
        <p>The <b>operator log</b> beside them records every event, alarm and action.</p>` },
  { t: 'Simulation speed', focus: ['speedSeg'],
    b: `<p>Pause, or run at <b>1×</b>, <b>5×</b> or <b>20×</b> real time.</p>
        <p>Use fast speeds while waiting for slow changes. Use 1× when timing matters, like synchronizing the generator or reacting to an emergency.</p>` },
  { t: 'Learn more: four extra tabs', focus: ['tabHow', 'tabEq', 'tabCh', 'tabDz'],
    b: `<p><b>How it works</b> explains the plant in plain language: how it compares with coal, gas and renewables, how its steam cycle differs from a textbook Rankine cycle, and its safety features.</p>
        <p>The <b>Equations</b> tab lists every equation the simulator solves, from neutron kinetics to steam tables.</p>
        <p><b>Chernobyl 1986</b> replays that night step by step on a simplified model of its reactor, so you can see why it exploded and which changes would have prevented it.</p>
        <p><b>Reactor designer</b> lets you build your own reactor and take on design challenges, with hints when you need them.</p>
        <p>Each one has a plain-language explanation, its symbols and constants, and its live value from the running plant.</p>` },
  { t: 'You are ready', focus: ['btnMissions'],
    b: `<p>Start with <b>Mission 1</b>, already loaded: click around the drawing to meet each part. Every mission after that adds one new skill, including a Three Mile Island-style emergency and a thermodynamics challenge.</p>
        <p>Open <b>Missions</b> to choose one, and reopen this tour any time with <b>Guided tour</b>.</p>` }
];
const TKEY = 'pwr-trainer-tour-seen';
let TOUR_I = -1;
function tourEls(st) {
  return st.focus.map(id => $('pp-' + id) || document.querySelector(`#pid .comp[data-comp="${id}"]`) || $(id)).filter(Boolean);
}
function openTour(i) { if (location.hash) $('tabSim').click(); if (PIDVIEW === '3d') setPidView('2d'); TOUR_I = i || 0; $('tour').hidden = false; renderTour(); $('tourNext').focus(); }
function closeTour() {
  TOUR_I = -1; $('tour').hidden = true;
  document.querySelectorAll('.tglow').forEach(e => e.classList.remove('tglow'));
  try { localStorage.setItem(TKEY, '1'); } catch (e) { }
}
function renderTour() {
  const st = TOUR[TOUR_I];
  document.querySelectorAll('.tglow').forEach(e => e.classList.remove('tglow'));
  if (st.enter) st.enter();
  const els = tourEls(st);
  els.forEach(el => { if (el.closest('#pid')) el.classList.add('tglow'); });
  $('tourStep').textContent = `${TOUR_I + 1} / ${TOUR.length}`;
  $('tourTitle').textContent = st.t;
  $('tourBody').innerHTML = st.b;
  $('tourProg').style.width = (100 * (TOUR_I + 1) / TOUR.length) + '%';
  $('tourBack').disabled = TOUR_I === 0;
  $('tourNext').textContent = TOUR_I === TOUR.length - 1 ? 'Start training' : 'Next';
  if (els.length) {
    els[0].scrollIntoView({ block: 'center', inline: 'center' });
    // if the card can't sit beside the spotlight, scroll the target to the top so the card fits below it
    const u = unionRect(els), ch = $('tourCard').offsetHeight, vh = innerHeight;
    if (u.B - u.T + ch + 44 <= vh && vh - u.B < ch + 20 && u.T < ch + 20) {
      const top = els.reduce((a, e) => e.getBoundingClientRect().top < a.getBoundingClientRect().top ? e : a);
      top.scrollIntoView({ block: 'start', inline: 'center' }); window.scrollBy(0, -12);
    }
  }
  placeTour();
}
function unionRect(els) {
  let L = 1e9, T = 1e9, R = -1e9, B = -1e9;
  for (const el of els) { const r = el.getBoundingClientRect(); L = Math.min(L, r.left); T = Math.min(T, r.top); R = Math.max(R, r.right); B = Math.max(B, r.bottom); }
  return { L, T, R, B };
}
function placeTour() {
  if (TOUR_I < 0) return;
  const els = tourEls(TOUR[TOUR_I]), hi = $('tourHi'), card = $('tourCard');
  const vw = document.documentElement.clientWidth, vh = innerHeight, cw = card.offsetWidth, ch = card.offsetHeight;
  if (!els.length) {
    hi.style.cssText = `left:${vw / 2}px;top:${vh / 2}px;width:0;height:0;border-width:0`;
    card.style.left = Math.max(16, (vw - cw) / 2) + 'px'; card.style.top = Math.max(16, (vh - ch) / 2) + 'px';
    return;
  }
  let L = 1e9, T = 1e9, R = -1e9, B = -1e9;
  for (const el of els) { const r = el.getBoundingClientRect(); L = Math.min(L, r.left); T = Math.min(T, r.top); R = Math.max(R, r.right); B = Math.max(B, r.bottom); }
  // keep the spotlight inside the visible part of the P&ID scroller
  if (els[0].closest('#pid')) { const pr = document.querySelector('.pid-scroll').getBoundingClientRect(); L = Math.max(L, pr.left); R = Math.min(R, pr.right); T = Math.max(T, pr.top); B = Math.min(B, pr.bottom); }
  L = Math.max(4, L - 6); T = Math.max(4, T - 6); R = Math.min(vw - 4, R + 6); B = Math.min(vh - 4, B + 6);
  hi.style.cssText = `left:${L}px;top:${T}px;width:${Math.max(0, R - L)}px;height:${Math.max(0, B - T)}px`;
  let left, top;
  if (vh - B >= ch + 20) { top = B + 12; left = clamp(L, 16, vw - cw - 16); }
  else if (T >= ch + 20) { top = T - ch - 12; left = clamp(L, 16, vw - cw - 16); }
  else if (vw - R >= cw + 20) { left = R + 12; top = clamp(T, 16, vh - ch - 16); }
  else if (L >= cw + 20) { left = L - cw - 12; top = clamp(T, 16, vh - ch - 16); }
  else { left = clamp(R - cw - 12, 16, vw - cw - 16); top = Math.max(16, vh - ch - 16); }
  card.style.left = left + 'px'; card.style.top = top + 'px';
}
function wireTour() {
  $('btnTour').onclick = () => openTour(0);
  $('tourNext').onclick = () => { if (TOUR_I >= TOUR.length - 1) closeTour(); else { TOUR_I++; renderTour(); } };
  $('tourBack').onclick = () => { if (TOUR_I > 0) { TOUR_I--; renderTour(); } };
  $('tourSkip').onclick = closeTour;
  document.addEventListener('keydown', e => {
    if (TOUR_I < 0) return;
    if (e.key === 'ArrowRight') { e.preventDefault(); $('tourNext').click(); }
    else if (e.key === 'ArrowLeft') { e.preventDefault(); $('tourBack').click(); }
    else if (e.key === 'Escape') closeTour();
  });
  addEventListener('resize', placeTour);
  addEventListener('scroll', placeTour, true);
}

/* =====================================================================
   Chernobyl 1986 demo: simplified RBMK-1000 model
   Point kinetics (graphite: Λ ≈ 1 ms), positive void coefficient, Doppler,
   xenon-135, automatic regulator, and AZ-5 rods with graphite displacers.
   Slow hours are solved quasi-statically (rods set to keep the core critical);
   the last minute is integrated in 2 ms steps.
   ===================================================================== */
const RB = { beta: 0.005, lam: 0.08, Lam: 1e-3, wr: 50, Xw: 3300, lamI: 2.87e-5, lamX: 2.09e-5, sig: 7e-5, aD: -0.9, Tc: 284, P0: 3200, orm0: 34, flowEnd: 0.8, arRate: 0.04, tip: 600, tauF: 1.5, tauV: 0.5, partial: 0.15 };
const CH_VC = { rbmk: 25, fixed: 3.5, pwr: -40 };           // pcm per % core-average void
const TT = (d, h, m, s = 0) => (d - 25) * 86400 + h * 3600 + m * 60 + s;  // seconds from 25 Apr 00:00
const CH_T = { start: TT(25, 0, 50), valves: TT(26, 1, 23, 4), az5: TT(26, 1, 23, 40), nightEnd: TT(26, 1, 24), minStart: TT(26, 1, 23, 0), minEnd: TT(26, 1, 23, 52) };
function chProfile(t) {
  const L = (a, b, t0, t1) => a + (b - a) * clamp((t - t0) / (t1 - t0), 0, 1);
  let n;
  if (t < TT(25, 1, 6)) n = 1;
  else if (t < TT(25, 13, 5)) n = L(1, 0.5, TT(25, 1, 6), TT(25, 13, 5));
  else if (t < TT(25, 23, 10)) n = 0.5;
  else if (t < TT(26, 0, 5)) n = L(0.5, 0.22, TT(25, 23, 10), TT(26, 0, 5));
  else if (t < TT(26, 0, 27)) n = 0.22;
  else if (t < TT(26, 0, 28)) n = L(0.22, 0.0094, TT(26, 0, 27), TT(26, 0, 28));
  else if (t < TT(26, 0, 34)) n = 0.0094;
  else if (t < TT(26, 1, 0)) n = L(0.0094, 0.0625, TT(26, 0, 34), TT(26, 1, 0));
  else n = 0.0625;
  const F = t < TT(26, 1, 3) ? 1 : t < TT(26, 1, 7) ? 1.17 : 1.33;
  return { n, F, hs: 8 + 32 * n };
}
// core-average steam void fraction from heat to coolant q (fraction of 3200 MW), flow F and inlet subcooling hs (kJ/kg)
function chVoidEq(q, F, hs) {
  const h = Math.max(0, q) * RB.P0 * 1000 / (10400 * F), x = clamp((h - hs) / 1500, 0, 1);
  const vo = x / (x + 2.5 * (1 - x) * 0.05);   // channel-outlet void (homogeneous model with slip 2.5)
  return vo * (0.5 + 0.5 * vo);                 // core average: about half the outlet value, approaching it as whole channels boil
}
const CH_STEPS = [
  { time: '25 Apr · 01:06', title: 'A test, then a delay', kind: 'quasi', to: TT(26, 0, 5), rate: 7200,
    narr: 'The plan was to test whether the turbine, still spinning after its steam is cut off, could power the cooling pumps for the 40-odd seconds the diesel generators need to start. At 01:06 operators began lowering power from 3200 MW. At half power the Kyiv grid controller asked them to stay on line, so the test waited about ten hours. The emergency core cooling system was switched off for the test. Watch the reactivity margin: xenon building up after the power cut forces rods out of the core.' },
  { time: '26 Apr · 00:28', title: 'Power collapses to 30 MW', kind: 'quasi', to: TT(26, 0, 34), rate: 240,
    narr: 'Just after midnight a new shift took over. At 00:28, while control was switched between automatic regulators, power fell to about 30 MW: around 1% of normal, and far below the 700–1000 MW the test plan called for. At such low power xenon-135 is no longer burned off, and it poisons the core quickly. The safe choice was to shut down and postpone the test.' },
  { time: '00:34–01:00', title: 'Rods pulled out to recover', kind: 'quasi', to: TT(26, 1, 0), rate: 240,
    narr: 'Instead, the operators pulled rods out to bring power back up. By 01:00 it was steady at about 200 MW. With xenon still building and very little steam in the core, holding even that power took almost every rod out. Watch the margin fall toward the 15-rod minimum.' },
  { time: '01:03–01:07', title: 'All eight pumps running', kind: 'quasi', to: CH_T.valves, rate: 240,
    narr: 'Two more main circulation pumps were started, so all eight were running. The high flow kept the water just below boiling, with almost no steam in the core. With a positive void coefficient, less steam means less reactivity, so still more rods came out. By 01:22 the margin was about 8 rods.' },
  { time: '01:23:04', title: 'The test begins', kind: 'dyn', rate: 1,
    narr: 'At 01:23:04 the turbine stop valves were closed and the test began. Four of the pumps were powered by the slowing turbine, so coolant flow began to fall. Less flow means more boiling; with this reactor more boiling means more power, and more power means more boiling. Press AZ-5 when you choose. The shift leader pressed it at 01:23:40.' },
  { time: '01:23:40', title: 'AZ-5: emergency shutdown', kind: 'dyn', rate: 0.4,
    narr: 'AZ-5 drives every rod into the core at about 0.4 m/s. For the first few seconds their graphite tips push water out of the bottom of the channels, adding reactivity exactly where power was peaking. Watch the reactivity: above one dollar the reactor is prompt critical, and power multiplies within fractions of a second. (Shown in slow motion.)' }
];
let CHS = null, CH_BUBBLES = [];
function chOpts() { return { voidMode: $('chVoid').value, rods: $('chRods').value, orm: $('chOrm').value }; }
function chReset() {
  const o = chOpts(), vc = CH_VC[o.voidMode], vFull = chVoidEq(1, 1, 40);
  const rho0 = RB.wr * RB.orm0 + RB.Xw - vc * vFull * 100 - RB.aD * 600;   // critical at full power with the design margin (calibrated so ~8 rods remain at 01:22)
  CHS = { o, vc, rho0, t: CH_T.start, step: -1, phase: 'idle', n: 1, C: 0, i: 1, x: 1, Tf: RB.Tc + 600, v: vFull, F: 1, hs: 40, R: RB.orm0, rho: 0,
    z: 0, scram: false, R0: 0, tipScale: 0, valves: false, peak: 1, outcome: null, tEnd: 0, night: [], min: [], lastNight: -1e9, lastMin: -1e9, minR: RB.orm0, minRt: CH_T.start };
  chQuasi(CHS); chSample(true);
  $('chOutcome').hidden = true;
  chRender(); chRenderSteps();
}
function chQuasi(s) {
  const p = chProfile(s.t);
  s.n = p.n; s.F = p.F; s.hs = p.hs; s.Tf = RB.Tc + 600 * s.n; s.v = chVoidEq(s.n, s.F, s.hs);
  s.R = (s.rho0 + s.vc * s.v * 100 + RB.aD * 600 * s.n - RB.Xw * s.x) / RB.wr;
  s.rho = 0;
  if (s.R < s.minR) { s.minR = s.R; s.minRt = s.t; }
}
function chXenon(s, dt) {
  s.i += RB.lamI * (s.n - s.i) * dt;
  s.x += ((RB.lamX + RB.sig) * (0.953 * s.i + 0.047 * s.n) - (RB.lamX + RB.sig * s.n) * s.x) * dt;
}
function chStartDyn(s) {
  s.C = RB.beta * s.n / (RB.Lam * RB.lam); s.Tf = RB.Tc + 600 * s.n; s.v = chVoidEq(s.n, s.F, s.hs); s.peak = s.n;
}
function chDyn(s, dt) {
  s.t += dt;
  if (s.valves) { s.F += (RB.flowEnd - s.F) * dt / 20; s.hs += (0 - s.hs) * dt / 10; }   // flow coasts down; inlet water reaches boiling
  if (!s.scram) { const e = (s.n - 0.0625) / 0.0625; s.R = clamp(s.R + clamp(0.6 * e, -RB.arRate, RB.arRate) * dt, 0, 211); }
  s.Tf += (600 * s.n - (s.Tf - RB.Tc)) * dt / RB.tauF;   // fuel heats 600 °C above coolant at full power, time constant tauF
  s.v += (chVoidEq((s.Tf - RB.Tc) / 600, s.F, s.hs) - s.v) * Math.min(1, dt / RB.tauV);
  let rs = 0;
  if (s.scram) {
    s.z = Math.min(7, s.z + dt * 7 / (s.o.rods === 'original' ? 18 : 12));
    const tip = s.o.rods === 'original' ? RB.tip * s.tipScale * (s.z < 2.5 ? Math.sin(Math.PI * s.z / 2.5) : 0) : 0;
    rs = -8000 * Math.pow(sCurve(s.z / 7), 1.5) - RB.wr * s.R0 * RB.partial * Math.min(1, s.z / 1.2) + tip;   // rods enter from the top, where flux was low that night
  }
  s.rho = s.rho0 - RB.wr * s.R + s.vc * s.v * 100 + RB.aD * (s.Tf - RB.Tc) - RB.Xw * s.x + rs;
  const rho = s.rho * 1e-5, a = (rho - RB.beta) / RB.Lam, src = RB.lam * s.C;
  let nn = a < 0 ? (s.n + dt * src) / (1 - dt * a) : s.n + dt * (a * s.n + src);
  nn = clamp(nn, 1e-7, 1e4);
  s.C = (s.C + dt * RB.beta / RB.Lam * nn) / (1 + RB.lam * dt);
  s.n = nn; s.peak = Math.max(s.peak, nn);
  if (s.Tf > 2800 || s.n > 8) chEnd(s, 'destroyed');   // beyond ~8× normal power the fuel shatters and this model no longer applies
  else if (s.scram && s.z >= 7 && s.n < 0.01) chEnd(s, s.peak > 2.5 ? 'damaged' : 'safe');
}
function chAZ5(byUser) {
  const s = CHS; if (!s || s.scram || s.outcome || s.step !== 4) return;
  s.scram = true; s.R0 = Math.max(0, s.R); s.tipScale = clamp((30 - s.R0) / 22, 0, 1);
  s.step = 5; s.phase = 'run';
  $('chNarr').textContent = (byUser ? `You pressed AZ-5 at ${chClock(s.t)}. ` : '') + CH_STEPS[5].narr;
  chRenderSteps();
}
function chEnd(s, kind) {
  if (s.outcome) return;
  s.outcome = kind; s.tEnd = s.t; s.phase = 'done'; chSample(true);
  const o = s.o, peakMW = Math.round(s.peak * RB.P0);
  const changed = [];
  if (o.voidMode === 'fixed') changed.push('the void coefficient was cut to the post-1986 value, so boiling barely adds reactivity');
  if (o.voidMode === 'pwr') changed.push('the void coefficient was negative, as in a PWR, so boiling reduced power instead of raising it');
  if (o.rods === 'new') changed.push('the redesigned rods had no positive tip effect and inserted faster');
  if (o.orm === 'obey') changed.push('the reactivity margin was respected, so more rods were already in the core');
  let h;
  if (kind === 'destroyed') h = `<div class="eyebrow" style="color:var(--alarm)">Outcome · ${chClock(s.t)}</div><h2 class="eq-h" style="color:var(--alarm)">Core destroyed</h2>
    <p>The fuel passed its melting point and shattered. In the real reactor, steam from the fuel fragments burst the channels and lifted the reactor's heavy upper lid. A second explosion seconds later threw out burning graphite and fuel, and the core lay open to the sky.</p>
    <p>This model stops at about <b>${peakMW.toLocaleString()} MW</b>, ${Math.round(s.peak)} times normal power, where the fuel shatters and simple equations no longer apply. Published estimates put the real peak at around 100 times normal, reached within about four seconds of AZ-5.</p>
    <p class="note">${changed.length ? 'Your changes: ' + changed.join('; ') + '. That was not enough on its own. ' : ''}Try one of the What if switches and press Restart.</p>`;
  else if (kind === 'safe') h = `<div class="eyebrow" style="color:var(--good)">Outcome · ${chClock(s.t)}</div><h2 class="eq-h" style="color:var(--good)">Reactor shut down safely</h2>
    <p>Power peaked at <b>${peakMW.toLocaleString()} MW</b> and the rods shut the reactor down.</p>
    <p>${changed.length ? 'What made the difference: ' + changed.join('; ') + '.' : 'The reactor survived even with the original design.'}</p>`;
  else if (kind === 'damaged') h = `<div class="eyebrow" style="color:var(--warn)">Outcome · ${chClock(s.t)}</div><h2 class="eq-h" style="color:var(--warn)">Shut down, but the fuel was damaged</h2>
    <p>The rods eventually won, but power surged to about <b>${peakMW.toLocaleString()} MW</b>, ${s.peak.toFixed(1)} times normal, for a moment. Fuel and channels would very likely have failed.</p>
    <p>${changed.length ? 'Your changes: ' + changed.join('; ') + '. ' : ''}Pressing AZ-5 earlier did not remove the danger: with almost every rod withdrawn, the graphite tips still added reactivity at the bottom of the core. The fix had to be in the design and in keeping the margin.</p>`;
  else h = `<div class="eyebrow" style="color:var(--good)">Outcome · ${chClock(s.t)}</div><h2 class="eq-h" style="color:var(--good)">Test called off</h2>
    <p>At ${chClock(s.t)} the reactivity margin reached the 15-rod minimum, as xenon built up after the power reduction. The operating rules then required the reactor to be shut down. The test would have been postponed and the night would have passed without incident.</p>
    <p class="note">In reality the margin had already dropped to about 13 rods by 07:10 on 25 April, and operation continued. The rule existed precisely so that enough rods were always partly inserted for a shutdown to work quickly.</p>`;
  $('chOutcome').innerHTML = h + `<button class="btn" id="chAgain">Restart demo</button>`;
  $('chOutcome').hidden = false; $('chAgain').onclick = () => { chReset(); $('chOutcome').scrollIntoView({ block: 'nearest' }); };
  chRenderSteps();
}
function chNext() {
  const s = CHS;
  if (s.outcome) { chReset(); return; }
  if (s.phase === 'run') return;
  if (s.step === 4) { chAZ5(true); return; }
  s.step++; s.phase = 'run';
  const st = CH_STEPS[s.step];
  if (st.kind === 'dyn' && s.step === 4) { chStartDyn(s); s.valves = true; }
  $('chNarr').textContent = st.narr;
  chRenderSteps();
}
function chClock(t) {
  const d = t >= 86400 ? 26 : 25, r = ((t % 86400) + 86400) % 86400;
  const hh = Math.floor(r / 3600), mm = Math.floor(r % 3600 / 60), ss = Math.floor(r % 60);
  return `${d} Apr · ${String(hh).padStart(2, '0')}:${String(mm).padStart(2, '0')}:${String(ss).padStart(2, '0')}`;
}
function chSample(force) {
  const s = CHS;
  if (force || s.t - s.lastNight >= (s.t < TT(26, 1, 20) ? 120 : 1)) { s.night.push([s.t, s.n * RB.P0, s.R]); s.lastNight = s.t; }
  if (s.t >= CH_T.minStart && (force || s.t - s.lastMin >= 0.05)) { s.min.push([s.t, s.n * RB.P0, s.rho / (RB.beta * 1e5), s.v]); s.lastMin = s.t; }
}
function chTick(dtr) {
  const s = CHS; if (!s) return;
  if (s.phase === 'run') {
    const st = CH_STEPS[s.step];
    if (st.kind === 'quasi') {
      let left = Math.min(st.rate * dtr, st.to - s.t);
      while (left > 0) {
        const h = Math.min(30, left); chXenon(s, h); s.t += h; left -= h; chQuasi(s); chSample();
        if (s.o.orm === 'obey' && s.R < 15) { s.R = 15; chEnd(s, 'ormstop'); break; }
      }
      if (!s.outcome && s.t >= st.to - 1e-6) {
        s.phase = 'paused';
        if (s.step === 3) chStartDyn(s);
        chRenderSteps();
      }
    } else {
      let left = st.rate * dtr;
      while (left > 0 && !s.outcome) {
        const h = Math.min(0.002, left); chDyn(s, h); chXenon(s, h); left -= h; chSample();
        if (s.step === 4 && s.t >= CH_T.az5) { chAZ5(false); break; }
      }
    }
  }
  chRender();
}
function chRenderSteps() {
  const s = CHS;
  $('chSteps').innerHTML = CH_STEPS.map((st, i) => `<li class="${i < s.step || (i === s.step && s.phase !== 'run' && s.step < 4) ? 'done' : i === s.step ? 'active' : ''}"><span class="ch-t">${st.time}</span><b>${st.title}</b></li>`).join('');
  const nb = $('chNext');
  if (s.outcome) { nb.textContent = 'Replay the night'; nb.disabled = false; }
  else if (s.phase === 'run' && s.step !== 4) { nb.textContent = 'Running…'; nb.disabled = true; }
  else if (s.step === 4) { nb.textContent = 'Running: press AZ-5 when ready'; nb.disabled = true; }
  else if (s.step === -1) { nb.textContent = 'Start: ' + CH_STEPS[0].title; nb.disabled = false; }
  else { nb.textContent = 'Next: ' + CH_STEPS[s.step + 1].title; nb.disabled = false; }
  $('chAZ5').disabled = !(s.step === 4 && !s.scram && !s.outcome);
  if (s.step === -1) $('chNarr').textContent = 'Press Start to begin. Each step jumps to the next decision of that night; time runs fast through the slow hours and in real time (then slow motion) for the last minute.';
}
function chRender() {
  const s = CHS; if (!s) return;
  const P = s.n * RB.P0;
  $('chClock').textContent = chClock(s.t) + ' 1986';
  $('chStatus').textContent = s.outcome === 'destroyed' ? 'Core destroyed' : s.outcome === 'damaged' ? 'Shut down · fuel damaged' : s.outcome === 'safe' ? 'Shut down safely' : s.outcome === 'ormstop' ? 'Test called off' : s.scram ? 'AZ-5 · rods inserting' : s.step === 4 ? 'Test in progress · flow falling' : s.step >= 0 ? CH_STEPS[s.step].title : 'Ready';
  $('chStatus').className = 'ch-status' + (s.outcome === 'destroyed' || (s.scram && s.rho > 400) ? ' bad' : s.outcome ? ' ok' : '');
  $('chP').textContent = P >= 10000 ? Math.round(P).toLocaleString() : P >= 100 ? Math.round(P) : P.toFixed(1);
  const dol = s.rho / (RB.beta * 1e5);
  $('chRho').textContent = (dol >= 0 ? '+' : '') + dol.toFixed(2);
  $('chRho').style.color = dol >= 1 ? 'var(--alarm)' : dol > 0.3 ? 'var(--warn)' : '';
  $('chVoidV').textContent = (s.v * 100).toFixed(1) + ' %';
  $('chOrmV').textContent = Math.max(0, s.scram ? s.R0 : s.R).toFixed(1);
  $('chOrmV').style.color = (s.scram ? s.R0 : s.R) < 15 ? 'var(--alarm)' : '';
  $('chFlow').textContent = Math.round(s.F * 100) + ' %';
  $('chTf').textContent = Math.round(s.Tf).toLocaleString();
  $('chTf').style.color = s.Tf > 2000 ? 'var(--alarm)' : '';
  // channel picture
  $('chRod').setAttribute('transform', `translate(0 ${70 + 40 * s.z})`);
  $('chWaterLbl').textContent = s.z >= 1.25 ? 'pushed out' : 'water';
  const ft = clamp((s.Tf - 300) / 2500, 0, 1);
  $('chFuel').setAttribute('fill', lerpC([107, 122, 134], [255, 210, 150], ft));
  const show = Math.round(clamp(s.v * 2.2, 0, 1) * CH_BUBBLES.length);
  CH_BUBBLES.forEach((b, k) => b.el.setAttribute('opacity', k < show ? 0.85 : 0));
  chDrawNight(); chDrawMin();
}
function chDrawNight() {
  const cv = $('chNight'), s = CHS; if (!cv || !cv.clientWidth) return;
  const dpr = window.devicePixelRatio || 1, w = cv.clientWidth, h = cv.clientHeight;
  if (cv.width !== Math.round(w * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); }
  const g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, h);
  const cs = getComputedStyle(document.documentElement), col = n => cs.getPropertyValue(n).trim();
  const L = 46, R = 34, T = 10, B = 22, t0 = CH_T.start, t1 = CH_T.nightEnd;
  const X = t => L + (t - t0) / (t1 - t0) * (w - L - R), Yp = P => h - B - (Math.log10(clamp(P, 10, 1e4)) - 1) / 3 * (h - T - B), Yr = r => h - B - clamp(r, 0, 40) / 40 * (h - T - B);
  g.font = '10.5px "IBM Plex Mono", monospace'; g.textBaseline = 'middle';
  for (const P of [10, 100, 1000, 10000]) { g.strokeStyle = col('--line'); g.beginPath(); g.moveTo(L, Yp(P) + .5); g.lineTo(w - R, Yp(P) + .5); g.stroke(); g.fillStyle = col('--ink-faint'); g.textAlign = 'right'; g.fillText(P >= 1000 ? P / 1000 + 'k' : P, L - 6, Yp(P)); }
  g.textAlign = 'left'; g.fillStyle = '#c77dff'; for (const r of [0, 15, 30]) g.fillText(r, w - R + 6, Yr(r));
  g.textAlign = 'center'; g.fillStyle = col('--ink-faint');
  [[TT(25, 6, 0), '25 Apr 06:00'], [TT(25, 12, 0), '12:00'], [TT(25, 18, 0), '18:00'], [TT(26, 0, 0), '26 Apr 00:00']].forEach(([t, l]) => { g.fillText(l, X(t), h - 8); g.strokeStyle = col('--line'); g.beginPath(); g.moveTo(X(t) + .5, T); g.lineTo(X(t) + .5, h - B); g.stroke(); });
  g.setLineDash([4, 4]); g.strokeStyle = col('--alarm'); g.beginPath(); g.moveTo(L, Yr(15)); g.lineTo(w - R, Yr(15)); g.stroke(); g.setLineDash([]);
  const line = (k, Y, c) => { g.strokeStyle = c; g.lineWidth = 2; g.beginPath(); s.night.forEach((p, i) => i ? g.lineTo(X(p[0]), Y(p[k])) : g.moveTo(X(p[0]), Y(p[k]))); g.stroke(); g.lineWidth = 1; };
  line(2, Yr, '#c77dff'); line(1, Yp, col('--accent'));
}
function chDrawMin() {
  const cv = $('chMin'), s = CHS; if (!cv || !cv.clientWidth) return;
  const dpr = window.devicePixelRatio || 1, w = cv.clientWidth, h = cv.clientHeight;
  if (cv.width !== Math.round(w * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); }
  const g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, h);
  const cs = getComputedStyle(document.documentElement), col = n => cs.getPropertyValue(n).trim();
  const L = 46, R = 34, T = 10, B = 22, t0 = CH_T.minStart, t1 = CH_T.minEnd;
  const X = t => L + (t - t0) / (t1 - t0) * (w - L - R), Yp = P => h - B - (Math.log10(clamp(P, 10, 1e6)) - 1) / 5 * (h - T - B), Yd = d => h - B - (clamp(d, -2, 2) + 2) / 4 * (h - T - B), Yv = v => h - B - clamp(v, 0, 0.5) / 0.5 * (h - T - B);
  g.font = '10.5px "IBM Plex Mono", monospace'; g.textBaseline = 'middle';
  for (const P of [10, 100, 1e3, 1e4, 1e5, 1e6]) { g.strokeStyle = col('--line'); g.beginPath(); g.moveTo(L, Yp(P) + .5); g.lineTo(w - R, Yp(P) + .5); g.stroke(); g.fillStyle = col('--ink-faint'); g.textAlign = 'right'; g.fillText(P >= 1e6 ? '1M' : P >= 1000 ? P / 1000 + 'k' : P, L - 6, Yp(P)); }
  g.textAlign = 'left'; g.fillStyle = col('--alarm'); for (const d of [-2, 0, 1, 2]) g.fillText((d < 0 ? '−$' : '$') + Math.abs(d), w - R + 4, Yd(d));
  g.setLineDash([4, 4]); g.strokeStyle = col('--alarm'); g.beginPath(); g.moveTo(L, Yd(1)); g.lineTo(w - R, Yd(1)); g.stroke(); g.setLineDash([]);
  g.fillStyle = col('--alarm'); g.textAlign = 'left'; g.fillText('prompt critical', L + 4, Yd(1) - 8);
  g.textAlign = 'center'; g.fillStyle = col('--ink-faint');
  for (let k = 0; k <= 50; k += 10) g.fillText('01:23:' + String(k).padStart(2, '0'), X(t0 + k), h - 8);
  [[CH_T.valves, 'valves shut'], [CH_T.az5, 'AZ-5 (history)']].forEach(([t, l]) => { g.strokeStyle = col('--ink-faint'); g.setLineDash([2, 3]); g.beginPath(); g.moveTo(X(t) + .5, T); g.lineTo(X(t) + .5, h - B); g.stroke(); g.setLineDash([]); g.fillStyle = col('--ink-dim'); g.textAlign = 'left'; g.fillText(l, X(t) + 4, T + 8); });
  const line = (k, Y, c, wd) => { g.strokeStyle = c; g.lineWidth = wd; g.beginPath(); s.min.forEach((p, i) => i ? g.lineTo(X(p[0]), Y(p[k])) : g.moveTo(X(p[0]), Y(p[k]))); g.stroke(); g.lineWidth = 1; };
  line(3, Yv, col('--cold'), 1.6); line(2, Yd, col('--alarm'), 1.6); line(1, Yp, col('--accent'), 2.2);
}
function chBuild() {
  const NS = 'http://www.w3.org/2000/svg', gb = $('chBubbles');
  let seed = 7; const rnd = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
  const pts = []; for (let k = 0; k < 46; k++) pts.push([209 + rnd() * 22, 74 + rnd() * 272]);
  pts.sort((a, b) => a[1] - b[1]);   // bubbles appear from the top of the channel down, as boiling spreads
  for (const [x, y] of pts) { const c = document.createElementNS(NS, 'circle'); c.setAttribute('cx', x.toFixed(1)); c.setAttribute('cy', y.toFixed(1)); c.setAttribute('r', (1.6 + rnd() * 1.8).toFixed(1)); c.setAttribute('class', 'ch-bub'); c.setAttribute('opacity', 0); gb.appendChild(c); CH_BUBBLES.push({ el: c }); }
  $('chNext').onclick = chNext; $('chAZ5').onclick = () => chAZ5(true);
  $('chRestart').onclick = chReset;
  ['chVoid', 'chRods', 'chOrm'].forEach(id => $(id).onchange = () => { if (!CHS || CHS.step === -1 || CHS.outcome) chReset(); else $('chStatus').textContent = 'Press Restart demo to apply the change'; });
  chReset();
}

/* =====================================================================
   Reactor designer: choose fuel, moderator, coolant, cycle and safety
   systems; get criticality, feedback, efficiency and safety checks.
   Deliberately simple engineering estimates, calibrated to real designs.
   ===================================================================== */
const DZ_FUEL = {
  uo2zr: { n: 'UO₂ pellets, zirconium-alloy cladding', tmax: 345, dT: 300, dop: -2.5, clad: 'zirconium-alloy cladding corrodes quickly above about 345 °C coolant' },
  uo2ss: { n: 'UO₂ / MOX pellets, stainless-steel cladding', tmax: 650, dT: 300, dop: -2.0, clad: 'stainless-steel cladding is limited to about 650 °C coolant' },
  metal: { n: 'Metal alloy fuel, steel cladding', tmax: 560, dT: 120, dop: -1.0, clad: 'metal fuel melts low (about 1100 °C) and reacts with its steel cladding above about 560 °C coolant' },
  triso: { n: 'TRISO particles in graphite', tmax: 950, dT: 200, dop: -4.0, clad: 'TRISO coatings hold fission products to about 1600 °C fuel, so coolant up to about 950 °C' }
};
const DZ_MOD = { h2o: 'Light water (H₂O)', d2o: 'Heavy water (D₂O)', graphite: 'Graphite', none: 'None: fast reactor' };
const DZ_COOL = { pwr: 'Pressurized light water', bwr: 'Boiling light water', d2o: 'Pressurized heavy water', he: 'Helium gas', co2: 'Carbon dioxide gas', na: 'Liquid sodium', salt: 'Molten fluoride salt' };
const DZ_WATER = c => c === 'pwr' || c === 'bwr' || c === 'd2o';
const DZ_GAS = c => c === 'he' || c === 'co2';
const DZ_PRESETS = {
  pwr: { label: 'PWR (like this simulator)', d: { fuel: 'uo2zr', e: 4.0, mod: 'h2o', pth: 3000, cool: 'pwr', p: 15.5, tout: 325, conv: 'steam', rods: 10000, boron: true, scram: 'fast', abs: false, decay: 'active', cont: 'full' } },
  ap1000: { label: 'Passive PWR (AP1000-like)', d: { fuel: 'uo2zr', e: 4.5, mod: 'h2o', pth: 3400, cool: 'pwr', p: 15.5, tout: 321, conv: 'steam', rods: 11000, boron: true, scram: 'fast', abs: false, decay: 'passive', cont: 'full' } },
  bwr: { label: 'BWR', d: { fuel: 'uo2zr', e: 3.5, mod: 'h2o', pth: 3300, cool: 'bwr', p: 7.0, tout: 286, conv: 'steam', rods: 15000, boron: true, scram: 'fast', abs: false, decay: 'active', cont: 'full' } },
  candu: { label: 'CANDU (heavy water, natural uranium)', d: { fuel: 'uo2zr', e: 0.71, mod: 'd2o', pth: 2000, cool: 'd2o', p: 10, tout: 305, conv: 'steam', rods: 8000, boron: true, scram: 'fast', abs: false, decay: 'active', cont: 'full' } },
  rbmk: { label: 'RBMK as in 1986 (Chernobyl type)', d: { fuel: 'uo2zr', e: 2.0, mod: 'graphite', pth: 3200, cool: 'bwr', p: 7.0, tout: 284, conv: 'steam', rods: 21000, boron: false, scram: 'slow', abs: false, decay: 'active', cont: 'none' } },
  agr: { label: 'AGR (UK, graphite + CO₂)', d: { fuel: 'uo2ss', e: 3.0, mod: 'graphite', pth: 1600, cool: 'co2', p: 4.0, tout: 640, conv: 'steam', rods: 30000, boron: false, scram: 'fast', abs: false, decay: 'active', cont: 'confinement' } },
  htgr: { label: 'HTGR (helium, TRISO pebbles)', d: { fuel: 'triso', e: 8.5, mod: 'graphite', pth: 250, cool: 'he', p: 7.0, tout: 750, conv: 'steam', rods: 30000, boron: false, scram: 'fast', abs: false, decay: 'passive', cont: 'confinement' } },
  sfr: { label: 'Sodium fast reactor', d: { fuel: 'metal', e: 19.5, mod: 'none', pth: 600, cool: 'na', p: 0.2, tout: 510, conv: 'steam', rods: 6000, boron: false, scram: 'fast', abs: false, decay: 'passive', cont: 'full' } },
  fhr: { label: 'Salt-cooled pebble reactor (FHR)', d: { fuel: 'triso', e: 19.5, mod: 'graphite', pth: 320, cool: 'salt', p: 0.2, tout: 650, conv: 'steam', rods: 30000, boron: false, scram: 'fast', abs: false, decay: 'passive', cont: 'confinement' } }
};
const DZ_CTL = [
  { h: 'Core' },
  { k: 'fuel', l: 'Fuel', type: 'select', opts: Object.entries(DZ_FUEL).map(([k, v]) => [k, v.n]) },
  { k: 'e', l: 'Enrichment (share of U-235)', type: 'range', min: 0.71, max: 25, step: 0.01, fmt: v => v.toFixed(2) + ' %' },
  { k: 'mod', l: 'Moderator', type: 'select', opts: Object.entries(DZ_MOD) },
  { k: 'pth', l: 'Thermal power', type: 'range', min: 100, max: 4000, step: 50, fmt: v => v.toLocaleString() + ' MWt' },
  { h: 'Cooling and power conversion' },
  { k: 'cool', l: 'Coolant', type: 'select', opts: Object.entries(DZ_COOL) },
  { k: 'p', l: 'Coolant pressure', type: 'range', min: 0.1, max: 25, step: 0.1, fmt: v => v.toFixed(1) + ' MPa' },
  { k: 'tout', l: 'Core outlet temperature', type: 'range', min: 250, max: 950, step: 5, fmt: v => Math.round(v) + ' °C', dis: d => d.cool === 'bwr' },
  { k: 'conv', l: 'Power conversion', type: 'select', opts: [['steam', 'Steam turbine (Rankine cycle)'], ['brayton', 'Gas turbine (Brayton cycle)']] },
  { h: 'Control and safety' },
  { k: 'rods', l: 'Control rod worth', type: 'range', min: 2000, max: 40000, step: 500, fmt: v => v.toLocaleString() + ' pcm' },
  { k: 'boron', l: 'Soluble boron in the coolant', type: 'toggle', dis: d => !DZ_WATER(d.cool) },
  { k: 'scram', l: 'Emergency shutdown (scram)', type: 'select', opts: [['fast', 'Gravity-drop rods, about 2 s'], ['slow', 'Motor-driven rods, about 18 s'], ['none', 'No automatic scram']] },
  { k: 'abs', l: 'Extra fixed absorbers in the core', type: 'toggle' },
  { k: 'decay', l: 'Decay-heat removal', type: 'select', opts: [['active', 'Active: pumps and diesel generators'], ['passive', 'Active plus passive (gravity, natural circulation)']] },
  { k: 'cont', l: 'Containment', type: 'select', opts: [['none', 'None'], ['confinement', 'Confinement building (vented)'], ['full', 'Full pressure-retaining containment']] }
];
let DZ = Object.assign({}, DZ_PRESETS.pwr.d);
const dzTsat = pMPa => satByP(clamp(pMPa, 0.001, 22.06) * 1000).T;
const dzCarnot = (th, tc) => 1 - (tc + 273.15) / (th + 273.15);
function dzKinf(mod, e) {
  switch (mod) {
    case 'h2o': return 1.43 - 0.62 * Math.exp(-(e - 0.71) / 1.6);
    case 'd2o': return 1.6 - 0.48 * Math.exp(-(e - 0.71) / 1.0);
    case 'graphite': return 1.5 - 0.40 * Math.exp(-(e - 0.71) / 1.2);
    default: return 0.55 + 0.0325 * e;   // fast spectrum
  }
}
function dzCoolMult(mod, cool) {
  const T = {
    h2o: { pwr: 1, bwr: 1, d2o: 1, he: 0.97, co2: 0.97, na: 0.95, salt: 0.97 },
    d2o: { pwr: 0.95, bwr: 0.95, d2o: 1, he: 1, co2: 0.99, na: 0.95, salt: 0.97 },
    graphite: { pwr: 0.95, bwr: 0.95, d2o: 0.99, he: 1, co2: 0.99, na: 0.97, salt: 0.98 },
    none: { pwr: 0.9, bwr: 0.9, d2o: 0.9, he: 1, co2: 0.99, na: 0.99, salt: 0.97 }
  };
  return T[mod][cool];
}
// reactivity added if the coolant is lost or boils away, in dollars (β ≈ 650 pcm)
function dzVoid(d) {
  const { mod, cool, e } = d;
  if (DZ_GAS(cool)) return 0;
  if (mod === 'h2o') return (cool === 'pwr' || cool === 'bwr') ? -3 : 0.5;
  if (mod === 'graphite') {
    if (cool === 'pwr' || cool === 'bwr') return clamp(5.5 - 3.5 * (e - 2.0), 0.5, 6) - (d.abs ? 2 : 0);
    return cool === 'na' ? 0.5 : cool === 'salt' ? -0.4 : 0.8;
  }
  if (mod === 'd2o') {
    if (cool === 'd2o') return 1.5 - (d.abs ? 0.5 : 0);
    if (cool === 'pwr' || cool === 'bwr') return clamp(0.8 - 0.4 * (e - 0.71), -1, 1);
    return cool === 'salt' ? -0.2 : 1;
  }
  if (cool === 'na') return 1 + 4 * Math.min(1, d.pth / 3000);   // fast: voiding sodium hardens the spectrum
  return cool === 'salt' ? -0.5 : 0;
}
function dzCompute(d) {
  const F = DZ_FUEL[d.fuel];
  const R = { checks: [] };
  const add = (id, label, st, msg) => R.checks.push({ id, label, st, msg });
  const water = DZ_WATER(d.cool), gas = DZ_GAS(d.cool);
  R.tout = d.cool === 'bwr' ? dzTsat(d.p) : d.tout;
  R.tsat = dzTsat(d.p); R.sub = R.tsat - R.tout;
  // neutronics
  const leak = (0.04 + 0.08 * 500 / (d.pth + 500)) * (d.mod === 'none' ? 1.6 : 1);
  R.kinf = dzKinf(d.mod, d.e) * dzCoolMult(d.mod, d.cool) * (d.abs ? 0.97 : 1);
  R.keff = R.kinf * (1 - leak);
  R.rhoEx = (R.keff - 1) / R.keff * 1e5;
  R.months = d.mod === 'none' ? clamp((R.rhoEx - 500) / 200, 0, 60) : clamp((R.rhoEx - 1500) / 700, 0, 60);   // fast cores breed plutonium as they burn, so they need less excess
  R.spectrum = d.mod === 'none' ? 'Fast' : 'Thermal';
  R.voidD = dzVoid(d);
  R.dopD = Math.abs(F.dop) * F.dT / 650;
  R.expD = d.mod === 'none' ? (d.fuel === 'metal' ? 1.5 : 0.7) : 0;
  R.net = R.voidD - R.dopD - R.expD;
  const control = d.rods + (d.boron && water ? 15000 : 0);
  R.control = control; R.margin = control - Math.max(0, R.rhoEx);
  // efficiency
  if (d.conv === 'brayton') { R.tsteam = null; R.carnot = Math.max(0, dzCarnot(R.tout, 30)); R.eta = 0.62 * R.carnot; }
  else {
    const Ts = d.cool === 'bwr' ? R.tout - 2 : (d.cool === 'pwr' || d.cool === 'd2o') ? R.tout - 40 : d.cool === 'na' ? Math.min(R.tout - 45, 600) : Math.min(R.tout - 30, 600);
    R.tsteam = Ts; R.carnot = Math.max(0, dzCarnot(Ts, 35));
    R.eta = Math.max(0, R.carnot * (0.76 - 0.00025 * Math.max(0, Ts - 284)));
  }
  R.mwe = R.keff >= 1 ? R.eta * d.pth : 0;

  // checks
  if (R.keff < 1) add('crit', 'Chain reaction', 'fail', `k-effective is ${R.keff.toFixed(3)}: each generation of neutrons is smaller than the last, so the chain reaction dies out. ${d.mod === 'h2o' && d.e < 1.5 ? 'Light water absorbs too many neutrons for such low enrichment.' : d.mod === 'none' ? 'Fast neutrons cause fission less readily, so fast reactors need far more U-235.' : 'Raise the enrichment, pick a moderator that absorbs fewer neutrons, or make the core bigger.'}`);
  else if (R.keff < 1.02) add('crit', 'Chain reaction', 'warn', `k-effective ${R.keff.toFixed(3)}: barely critical. Almost no reactivity is left to burn, so the reactor would stop within days.`);
  else add('crit', 'Chain reaction', 'pass', `k-effective ${R.keff.toFixed(3)} with fresh fuel. Control rods${d.boron && water ? ' and boron' : ''} hold the excess down.`);
  if (R.keff >= 1) {
    if (R.months < 6) add('cycle', 'Fuel cycle', 'warn', d.mod === 'none' ? `About ${R.months.toFixed(0)} months between refuellings even counting the plutonium a fast core breeds. Raise the enrichment a little or make the core larger.` : `About ${R.months.toFixed(0)} months between refuellings. That is only practical with on-line refuelling, as CANDU reactors do.`);
    else if (R.rhoEx > 30000) add('cycle', 'Fuel cycle', 'warn', `${Math.round(R.rhoEx).toLocaleString()} pcm of excess reactivity is a lot to hold down safely. Lower the enrichment or add fixed absorbers.`);
    else add('cycle', 'Fuel cycle', 'pass', `About ${Math.round(R.months)} months of operation between refuellings.`);
  }
  if (R.margin < 0) add('shutdown', 'Shutdown margin', 'fail', `Control worth ${control.toLocaleString()} pcm cannot overcome ${Math.round(R.rhoEx).toLocaleString()} pcm of excess reactivity: the reactor could not be shut down. Add rod worth${water && !d.boron ? ' or soluble boron' : ''}.`);
  else if (R.margin < 1000) add('shutdown', 'Shutdown margin', 'warn', `Only ${Math.round(R.margin).toLocaleString()} pcm of margin. Regulators typically want at least 1000 pcm even with the strongest rod stuck out.`);
  else add('shutdown', 'Shutdown margin', 'pass', `${Math.round(R.margin).toLocaleString()} pcm of shutdown margin.`);
  if (d.scram === 'none') add('scram', 'Emergency shutdown', 'fail', 'Without an automatic scram nothing stops a fast power rise. Every licensed reactor has one.');
  else if (d.scram === 'slow') add('scram', 'Emergency shutdown', R.voidD > 0.5 ? 'fail' : 'warn', R.voidD > 0.5 ? 'Slow motor-driven rods plus a positive void coefficient is the Chernobyl combination: power can run away faster than the rods go in.' : 'An 18 s rod stroke is slow. Gravity-drop rods reach the core in about 2 s.');
  else add('scram', 'Emergency shutdown', 'pass', 'Rods held by electromagnets drop into the core by gravity in about 2 s.');
  const netTxt = `${R.net >= 0 ? '+' : '−'}$${Math.abs(R.net).toFixed(2)}: coolant ${R.voidD >= 0 ? '+' : '−'}$${Math.abs(R.voidD).toFixed(2)}, fuel Doppler −$${R.dopD.toFixed(2)}${R.expD ? `, core expansion −$${R.expD.toFixed(2)}` : ''}`;
  if (R.net <= -0.3) add('feedback', 'Power feedback', 'pass', `Net feedback on a sudden power rise is ${netTxt}. Power rises limit themselves.`);
  else if (R.net <= 0.5) add('feedback', 'Power feedback', 'warn', `Net feedback is close to zero (${netTxt}). The design relies on fast shutdown systems instead of physics.`);
  else add('feedback', 'Power feedback', 'fail', `Net feedback is positive (${netTxt}). A power rise makes more power: the instability behind Chernobyl.`);
  if (R.voidD <= 0) add('void', 'Losing the coolant', 'pass', gas ? 'A gas coolant has almost no effect on neutrons, so losing it adds no reactivity.' : `Losing the coolant removes $${Math.abs(R.voidD).toFixed(1)} of reactivity: the chain reaction shuts itself down.`);
  else if (R.voidD < 1) add('void', 'Losing the coolant', 'warn', `Losing the coolant adds +$${R.voidD.toFixed(2)}. Below one dollar, so not prompt critical, but power would rise.`);
  else add('void', 'Losing the coolant', R.net > 0.5 ? 'fail' : 'warn', `Losing the coolant adds +$${R.voidD.toFixed(2)}, over one dollar: enough for a prompt-critical excursion${d.cool === 'na' ? '. Large sodium fast cores have this problem; smaller cores leak more neutrons when voided' : ''}.`);
  // coolant conditions
  if (d.cool === 'pwr' || d.cool === 'd2o') {
    if (d.p > 22.06) add('coolant', 'Coolant conditions', 'fail', 'Above 22.06 MPa water is supercritical. It cannot boil, but no reactor has run this way yet.');
    else if (R.sub < 0) add('coolant', 'Coolant conditions', 'fail', `At ${d.p.toFixed(1)} MPa water boils at ${Math.round(R.tsat)} °C, below your ${Math.round(R.tout)} °C outlet. The "pressurized" coolant would boil in the core. Raise the pressure or lower the temperature.`);
    else if (R.sub < 10) add('coolant', 'Coolant conditions', 'warn', `Only ${R.sub.toFixed(0)} °C below boiling (${Math.round(R.tsat)} °C at ${d.p.toFixed(1)} MPa). PWRs keep about 20 °C of subcooling.`);
    else add('coolant', 'Coolant conditions', 'pass', `${R.sub.toFixed(0)} °C below boiling at ${d.p.toFixed(1)} MPa.`);
  } else if (d.cool === 'bwr') {
    add('coolant', 'Coolant conditions', d.p >= 4 && d.p <= 9 ? 'pass' : 'warn', `Water boils in the core at ${Math.round(R.tout)} °C (${d.p.toFixed(1)} MPa)${d.p >= 4 && d.p <= 9 ? '.' : '. BWRs normally run near 7 MPa.'}`);
  } else if (gas) {
    if (d.p < 1) add('coolant', 'Coolant conditions', 'fail', 'Gas below 1 MPa is too thin to carry the heat away. Gas reactors run at 4–7 MPa.');
    else if (d.p < 3) add('coolant', 'Coolant conditions', 'warn', 'Low gas pressure means huge blowers and poor heat transfer. Aim for 4–7 MPa.');
    else add('coolant', 'Coolant conditions', 'pass', `${DZ_COOL[d.cool]} at ${d.p.toFixed(1)} MPa carries heat well and never boils.`);
  } else if (d.cool === 'na') {
    if (R.tout > 700) add('coolant', 'Coolant conditions', 'fail', 'Too close to sodium’s boiling point (883 °C at atmospheric pressure).');
    else if (R.tout > 600 || d.p > 1) add('coolant', 'Coolant conditions', 'warn', R.tout > 600 ? 'Sodium above 600 °C leaves a small margin to boiling and stresses the steel.' : 'Sodium needs no pressurization; extra pressure only stresses the vessel.');
    else add('coolant', 'Coolant conditions', 'pass', 'Sodium near atmospheric pressure, well below its boiling point.');
  } else {
    if (R.tout < 560) add('coolant', 'Coolant conditions', 'fail', 'The salt would freeze (about 460 °C) at the cooler core inlet. Run the outlet at 600 °C or more.');
    else if (R.tout > 850) add('coolant', 'Coolant conditions', 'fail', 'No proven alloy survives molten salt this hot.');
    else if (R.tout > 720) add('coolant', 'Coolant conditions', 'warn', 'Above about 720 °C the nickel alloys in contact with the salt lose strength.');
    else add('coolant', 'Coolant conditions', 'pass', 'Salt at low pressure, far from both freezing and boiling (about 1400 °C).');
  }
  // temperatures
  if (R.tout <= F.tmax) add('temp', 'Fuel and cladding temperature', 'pass', `A ${Math.round(R.tout)} °C outlet is within this fuel’s limit (${F.tmax} °C).`);
  else if (R.tout <= F.tmax + 25) add('temp', 'Fuel and cladding temperature', 'warn', `Slightly above the ${F.tmax} °C limit: ${F.clad}.`);
  else add('temp', 'Fuel and cladding temperature', 'fail', `Too hot for this fuel: ${F.clad}.`);
  // vessel
  if (d.p <= 17) add('vessel', 'Pressure vessel', 'pass', d.p < 1 ? 'A low-pressure vessel cannot burst violently, a big safety advantage.' : `${d.p.toFixed(1)} MPa is normal steel-vessel practice.`);
  else if (d.p <= 25) add('vessel', 'Pressure vessel', 'warn', 'Very high pressure needs extremely thick forgings that few factories can make.');
  else add('vessel', 'Pressure vessel', 'fail', 'Beyond what reactor pressure vessels are built for.');
  // decay heat
  const passiveFuel = d.fuel === 'triso' && d.mod === 'graphite' && d.pth <= 600;
  if (d.decay === 'passive' || passiveFuel) add('decay', 'Decay-heat removal', 'pass', passiveFuel && d.decay !== 'passive' ? 'Small TRISO core: decay heat can leave by conduction and radiation alone, with no power and no operators.' : 'Passive systems work without AC power or operators: gravity-fed water, natural circulation, air cooling.');
  else add('decay', 'Decay-heat removal', 'warn', 'Relies on pumps and diesel generators. Fukushima showed what happens when all power is lost.');
  // containment
  const tolerant = gas || d.cool === 'salt';
  if (d.cont === 'full') add('contain', 'Containment', 'pass', 'A steel-lined concrete building that holds pressure: the final barrier.');
  else if (d.cont === 'confinement') add('contain', 'Containment', tolerant ? 'pass' : 'warn', tolerant ? 'Gas or low-pressure salt cannot flash to steam, so a vented confinement building is accepted for this type.' : 'Water or sodium coolant can release a lot of energy if a pipe breaks; a confinement building may not hold it.');
  else add('contain', 'Containment', passiveFuel ? 'warn' : 'fail', passiveFuel ? 'TRISO particles act as tiny containments, but regulators still expect a building.' : 'Nothing stops radioactive material escaping if the core is damaged. Chernobyl had no full containment.');
  // enrichment
  if (d.e <= 5) add('enrich', 'Enrichment', 'pass', `${d.e.toFixed(2)}% U-235: standard low-enriched fuel.`);
  else if (d.e < 20) add('enrich', 'Enrichment', 'warn', `${d.e.toFixed(1)}% is high-assay low-enriched uranium (HALEU). It is not weapons-usable, but scarcer and more tightly controlled.`);
  else add('enrich', 'Enrichment', 'fail', '20% or more is highly enriched uranium: weapons-usable material that commercial reactors may not use.');
  // materials and layout
  const issues = [], warns = [];
  if (d.mod === 'none' && water) issues.push('water slows neutrons down, so a water-cooled core cannot be a fast reactor');
  if (d.fuel === 'triso' && d.mod !== 'graphite') issues.push('TRISO particles come embedded in graphite, so the moderator must be graphite');
  if ((d.cool === 'na' || d.cool === 'salt') && (d.mod === 'h2o' || d.mod === 'd2o')) issues.push(d.cool === 'na' ? 'sodium reacts violently with water' : 'molten salt and a water moderator cannot share a core');
  if (d.conv === 'brayton' && !gas) issues.push('a gas turbine needs a gas coolant (helium or CO₂) to drive it directly');
  if (d.mod === 'h2o' && !water) issues.push('light-water moderation with a separate non-water coolant is not a practical layout');
  if (d.fuel === 'metal' && water) warns.push('uranium metal reacts with hot water if the cladding fails');
  if (d.mod === 'graphite' && water && d.cont !== 'full') warns.push('hot graphite plus steam or air can burn (Windscale 1957, Chernobyl 1986)');
  if (d.cool === 'na') warns.push('sodium burns in air and reacts with water, so it needs an intermediate sodium loop before the steam generator');
  if (d.conv === 'brayton' && gas && R.tout < 700) warns.push('below about 700 °C a gas turbine is less efficient than a steam turbine');
  if (issues.length) add('combo', 'Materials and layout', 'fail', issues.join('; ').replace(/^./, c => c.toUpperCase()) + '.');
  else if (warns.length) add('combo', 'Materials and layout', 'warn', warns.join('; ').replace(/^./, c => c.toUpperCase()) + '.');
  else add('combo', 'Materials and layout', 'pass', 'Fuel, moderator, coolant and turbine are compatible.');
  R.fails = R.checks.filter(c => c.st === 'fail').length; R.warns = R.checks.filter(c => c.st === 'warn').length;
  R.score = Math.round(100 * R.checks.reduce((a, c) => a + (c.st === 'pass' ? 2 : c.st === 'warn' ? 1 : 0), 0) / (2 * R.checks.length));
  R.match = dzMatch(d);
  return R;
}
function dzMatch(d) {
  const { mod, cool } = d;
  if (mod === 'h2o' && cool === 'pwr') return ['Pressurized water reactor (PWR)', 'About two-thirds of the world’s reactors, including the Westinghouse AP1000, Framatome EPR, Russian VVER and Chinese Hualong One.'];
  if (mod === 'h2o' && cool === 'bwr') return ['Boiling water reactor (BWR)', 'Steam is made in the core and sent straight to the turbine. GE and Hitachi designs; Fukushima Daiichi’s units were BWRs.'];
  if (mod === 'd2o' && cool === 'd2o') return ['Pressurized heavy water reactor (CANDU)', 'Runs on natural uranium and refuels while operating. Built in Canada, India, Romania, Argentina and China.'];
  if (mod === 'd2o') return ['Heavy-water-moderated, light-water-cooled', 'Like the Advanced CANDU (ACR) concept or the UK’s SGHWR prototype.'];
  if (mod === 'graphite' && (cool === 'bwr' || cool === 'pwr')) return ['RBMK (Chernobyl type)', 'Graphite-moderated and cooled by boiling water. A few modified units still run in Russia.'];
  if (mod === 'graphite' && cool === 'co2') return ['Magnox / Advanced gas-cooled reactor (AGR)', 'The UK’s fleet: CO₂ gas through graphite, giving hot steam and about 41% efficiency.'];
  if (mod === 'graphite' && cool === 'he') return ['High-temperature gas reactor (HTGR)', 'China’s HTR-PM has run since 2021; Germany’s AVR and THTR were earlier pebble-bed reactors.'];
  if (mod === 'graphite' && cool === 'salt') return ['Fluoride-salt-cooled reactor (FHR)', 'Kairos Power’s Hermes test reactor; Oak Ridge’s Molten Salt Reactor Experiment ran from 1965 to 1969.'];
  if (mod === 'none' && cool === 'na') return ['Sodium-cooled fast reactor (SFR)', 'Russia’s BN-600 and BN-800, the US EBR-II, and TerraPower’s Natrium design.'];
  if (mod === 'none' && DZ_GAS(cool)) return ['Gas-cooled fast reactor (concept)', 'A Generation IV concept; no power plant has been built.'];
  if (mod === 'none' && cool === 'salt') return ['Fast-spectrum molten salt reactor (concept)', 'Under development in several countries; no power plant has been built.'];
  return ['A new concept', 'No real reactor uses this exact combination.'];
}
/* ---------- challenges ---------- */
const DZ_CH = [
  { id: 'nat', title: 'Natural uranium', blurb: 'Make a working reactor from uranium straight out of the mine.',
    goals: [['Use natural uranium (0.71% U-235)', (d, r) => d.e <= 0.72], ['Sustain a chain reaction (k-effective ≥ 1.02)', (d, r) => r.keff >= 1.02], ['No failed safety checks', (d, r) => r.fails === 0]],
    hints: ['Only 0.7% of natural uranium is U-235. Every neutron counts, so the moderator must absorb as few as possible. Ordinary water absorbs too many.',
      'Heavy water (D₂O) absorbs hundreds of times fewer neutrons than light water. Graphite also works, but only in a very large core.',
      'Try the CANDU recipe: heavy water moderator and heavy water coolant at about 10 MPa and 305 °C, gravity-drop rods, soluble boron and full containment.'] },
  { id: 'pwr', title: 'Build a PWR', blurb: 'Design a reactor like the one in the simulator.',
    goals: [['Light water as both moderator and pressurized coolant', (d, r) => d.mod === 'h2o' && d.cool === 'pwr'], ['Coolant at least 10 °C below boiling', (d, r) => r.sub >= 10], ['k-effective between 1.03 and 1.35', (d, r) => r.keff >= 1.03 && r.keff <= 1.35], ['Cycle efficiency of at least 32%', (d, r) => r.eta >= 0.32], ['Full containment and no failed checks', (d, r) => d.cont === 'full' && r.fails === 0]],
    hints: ['PWRs burn 3–5% enriched UO₂ pellets in zirconium-alloy tubes, with ordinary water as both moderator and coolant.',
      'The water must not boil. A 320 °C outlet needs at least about 13 MPa; real plants use 15.5 MPa. Keep the outlet below the cladding’s 345 °C limit.',
      'To hold down 20,000+ pcm of fresh-fuel excess you need control rods plus soluble boron. Use gravity-drop rods and full containment.'] },
  { id: 'eta', title: 'Break 40% efficiency', blurb: 'Beat the PWR’s Carnot limit with a hotter coolant.',
    goals: [['Cycle efficiency of at least 40%', (d, r) => r.eta >= 0.40], ['Sustain a chain reaction (k-effective ≥ 1.02)', (d, r) => r.keff >= 1.02], ['No failed safety checks', (d, r) => r.fails === 0]],
    hints: ['Efficiency is capped by 1 − T_cold / T_hot. Water-cooled cores top out near 330 °C, so the coolant itself has to change.',
      'Gas (CO₂ or helium) and molten salt can run at 600–900 °C, but your fuel and cladding must survive it.',
      'Two proven routes: CO₂ through graphite at about 640 °C with steel-clad fuel (the UK’s AGR), or helium at 7 MPa with TRISO fuel at 750–850 °C. With helium, try the gas turbine too.'] },
  { id: 'fast', title: 'Fast reactor', blurb: 'No moderator at all: run on fast neutrons.',
    goals: [['No moderator', (d, r) => d.mod === 'none'], ['Liquid sodium coolant', (d, r) => d.cool === 'na'], ['Sustain a chain reaction (k-effective ≥ 1.02)', (d, r) => r.keff >= 1.02], ['Net power feedback no worse than +$0.50', (d, r) => r.net <= 0.5], ['No failed safety checks', (d, r) => r.fails === 0]],
    hints: ['Fast neutrons cause fission far less readily than slow ones, so a fast core needs close to 20% U-235. It must stay below 20%, or it becomes weapons-usable.',
      'Water and gas won’t do: water slows the neutrons, and gas struggles to cool a dense fast core. Liquid sodium near atmospheric pressure is the classic choice.',
      'Voiding sodium adds reactivity in big cores. Keep the core small (about 600 MWt or less) so a voided core leaks neutrons, and use metal fuel for its strong expansion feedback. Add passive cooling and full containment.'] },
  { id: 'rbmk', title: 'Fix the RBMK', blurb: 'Start from Chernobyl’s design and make it safe.', start: 'rbmk',
    goals: [['Keep the concept: graphite moderator, boiling water coolant', (d, r) => d.mod === 'graphite' && d.cool === 'bwr'], ['Net power feedback zero or negative', (d, r) => r.net <= 0], ['Fast gravity-drop scram', (d, r) => d.scram === 'fast'], ['Some form of containment', (d, r) => d.cont !== 'none'], ['No failed safety checks', (d, r) => r.fails === 0]],
    hints: ['The root problem is the positive void coefficient. In a graphite-moderated, water-cooled core, boiling removes a neutron absorber (the water), so power rises.',
      'After 1986, every RBMK raised its enrichment from 2.0% to about 2.8% and added fixed neutron absorbers. Try both together and watch the void coefficient fall.',
      'Then fix the shutdown: gravity-drop rods instead of slow motor-driven ones, enough rod worth for a margin, and at least a confinement building.'] },
  { id: 'walk', title: 'Walk-away safe', blurb: 'A reactor that survives losing all cooling, with no operators.',
    goals: [['TRISO fuel in a small core (600 MWt or less)', (d, r) => d.fuel === 'triso' && d.pth <= 600], ['Strongly negative feedback (net ≤ −$0.50)', (d, r) => r.net <= -0.5], ['Passive decay-heat removal', (d, r) => d.decay === 'passive'], ['Cycle efficiency of at least 38%', (d, r) => r.eta >= 0.38], ['No failed safety checks', (d, r) => r.fails === 0]],
    hints: ['Walk-away safety means a fuel that cannot melt even if all cooling stops, and a core small and spread out enough to shed decay heat on its own.',
      'TRISO particles survive about 1600 °C and come in graphite blocks that soak up heat. Helium gas has no void effect at all.',
      'Graphite moderator, helium at 7 MPa and 750 °C or more, about 250 MWt, around 8–15% enrichment, about 30,000 pcm of rod worth, passive cooling and a confinement building. China’s HTR-PM works this way.'] },
  /* ---- fault finding: a broken plant loads on the canvas; diagnose it with the status badges and repair it ---- */
  { id: 'f-loop', title: 'Broken loops', fault: 'loop', blurb: 'This PWR won’t run: two of its loops are incomplete. Find the gaps and close them.',
    goals: [['Every component hooked up (no empty ports)', () => dzTopoOk('ports')], ['Electric output of at least 900 MWe', (d, r) => r.mwe >= 900]],
    hints: ['Look for components with an amber ! badge and pulsing empty ports. Two pipes are missing.',
      'The reactor coolant pump’s discharge is not connected, so coolant pumped out of the steam generator never gets back to the core.',
      'Drag from the reactor coolant pump’s discharge (right) to the reactor’s coolant inlet (left, low), and from the feedwater pump’s discharge to the steam generator’s feedwater inlet (right side, lower port).'] },
  { id: 'f-cross', title: 'Crossed pipes', fault: 'crossed', blurb: 'Someone connected the wrong things together. Find the incompatible pipes and re-route them.',
    goals: [['No incompatible connections', () => dzTopoOk('compat')], ['Every component hooked up', () => dzTopoOk('ports')], ['Electric output of at least 900 MWe', (d, r) => r.mwe >= 900]],
    hints: ['Red pipes with a ✕ are incompatible. Hover over one, or click it, to read why.',
      'The cooling-water pump is pumping river water into the steam generator, and the turbine exhaust is piped into the feed pump’s outlet. Select each red pipe and press Delete.',
      'Then reconnect: turbine exhaust (bottom) to the condenser’s top inlet, and the cooling-water pump’s discharge to the condenser’s “cooling water in” port (right, lower).'] },
  { id: 'f-miss', title: 'Missing parts', fault: 'missing', blurb: 'Two essential components were never installed. Work out which ones and add them.',
    goals: [['A pressurizer on the hot leg', () => dzTopoOk('pzr')], ['A cooling tower in the condenser’s cooling loop', () => dzTopoOk('cw')], ['No failed safety checks', (d, r) => r.fails === 0]],
    hints: ['Press What next? or read the Connections list: it names the missing steps.',
      'Pressurized water needs a Pressurizer to hold 15.5 MPa. Drag one in and connect its bottom port to the reactor’s coolant outlet.',
      'The cooling-water loop has no Cooling tower. Add one, then pipe the condenser’s “cooling water out” to the tower’s warm-water inlet, and the tower’s cool-water outlet to the cooling-water pump’s suction.'] },
  { id: 'f-contam', title: 'Contamination risk', fault: 'contam', blurb: 'Radioactive reactor coolant could reach the turbine. Separate the loops again.',
    goals: [['No incompatible connections', () => dzTopoOk('compat')], ['Safety injection on the reactor coolant loop', (d, r) => dzTopoOk('compat') && !!r.checks.find(c => c.id === 'eccs' && c.st === 'pass')], ['Auxiliary feed on the steam generator', (d, r) => dzTopoOk('compat') && !!r.checks.find(c => c.id === 'afw' && c.st === 'pass')], ['Electric output of at least 900 MWe', (d, r) => r.mwe >= 900]],
    hints: ['Three pipes cross between the radioactive reactor coolant and the clean steam loop. Each red ✕ says which.',
      'The steam generator’s primary outlet should feed only the reactor coolant pump, not the turbine. Safety injection belongs on the reactor inlet; auxiliary feed belongs on the steam generator’s feedwater inlet.',
      'Delete the three red pipes. Then connect the safety injection pump to the reactor’s coolant inlet, and the auxiliary feed pump to the steam generator’s feedwater inlet.'] },
  { id: 'f-final', title: 'Final inspection', fault: 'final', blurb: 'A boiling-water reactor with three different faults. Pass the inspection.',
    goals: [['No incompatible connections', () => dzTopoOk('compat')], ['The turbine drives the generator', () => dzTopoOk('gen')], ['No failed safety checks', (d, r) => r.fails === 0], ['Electric output of at least 900 MWe', (d, r) => r.mwe >= 900]],
    hints: ['This BWR sends steam straight from the reactor to the turbine. There is one crossed pipe, one missing pipe and one missing shaft.',
      'Cooling water is piped into the reactor inlet (red). The condenser’s bottom outlet goes nowhere. The turbine’s yellow shaft port is empty.',
      'Delete the red pipe. Connect the condenser’s condensate outlet to the feed pump’s suction, and the turbine’s shaft to the generator’s shaft.'] }
];
const DZ_KEY = 'pwr-designer-v1';
let DZ_CUR = 0, DZ_HINT = -1, DZ_DONE = {}, DZ_R = null;
try { DZ_DONE = JSON.parse(localStorage.getItem(DZ_KEY) || '{}') || {}; } catch (e) { DZ_DONE = {}; }
function dzSaveDone() { try { localStorage.setItem(DZ_KEY, JSON.stringify(DZ_DONE)); } catch (e) { } }

function dzBuild() {
  $('dzCtl').innerHTML = '<p class="note" id="dzCtlNote" style="margin:0"></p>' + DZ_CTL.map(c => {
    if (c.h) return `<h4>${c.h}</h4>`;
    if (c.type === 'select') return `<label class="ch-opt" for="dz-${c.k}">${c.l}<select id="dz-${c.k}">${c.opts.map(([v, t]) => `<option value="${v}">${t}</option>`).join('')}</select></label>`;
    if (c.type === 'toggle') return `<div class="row"><span class="note" style="flex:1;color:var(--ink-dim)">${c.l}</span><button class="btn toggle" id="dz-${c.k}" aria-pressed="false">Off</button></div>`;
    return `<label class="slider" for="dz-${c.k}">${c.l} <output id="dzo-${c.k}"></output><input type="range" id="dz-${c.k}" min="${c.min}" max="${c.max}" step="${c.step}"></label>`;
  }).join('');
  for (const c of DZ_CTL) {
    if (!c.k) continue;
    const el = $('dz-' + c.k);
    if (c.type === 'select') el.onchange = () => dzSet(c.k, el.value);
    else if (c.type === 'toggle') el.onclick = () => dzSet(c.k, !DZ[c.k]);
    else el.oninput = () => dzSet(c.k, +el.value);
  }
  $('dzPreset').innerHTML = `<option value="">Load a real design…</option>` + Object.entries(DZ_PRESETS).map(([k, p]) => `<option value="${k}">${p.label}</option>`).join('');
  $('dzPreset').onchange = () => { const k = $('dzPreset').value; $('dzPreset').value = ''; if (!k) return; if (MODE === 'build') bLoadPreset(k); else { DZ = Object.assign({}, DZ_PRESETS[k].d); dzUpdate(); } };
  $('dzHintBtn').onclick = () => { DZ_HINT = Math.min(DZ_CH[DZ_CUR].hints.length - 1, DZ_HINT + 1); dzRenderChallenge(); };
  $('dzStartBtn').onclick = () => { const ch = DZ_CH[DZ_CUR]; if (ch.fault) { if (MODE !== 'build') bSetMode('build'); bLoadFault(ch.fault); return; } if (!ch.start) return; if (MODE === 'build') bLoadPreset(ch.start); else { DZ = Object.assign({}, DZ_PRESETS[ch.start].d); dzUpdate(); } };
  dzSelect(0);
}
function dzSelect(i) {
  DZ_CUR = i; DZ_HINT = -1; const ch = DZ_CH[i];
  if (ch.fault) { if (MODE !== 'build') bSetMode('build'); bLoadFault(ch.fault); return; }
  if (ch.start) { if (MODE === 'build') { bLoadPreset(ch.start); return; } DZ = Object.assign({}, DZ_PRESETS[ch.start].d); }
  dzUpdate();
}
const DZ_DERIVED = ['conv', 'decay', 'cont'];
function dzSet(k, v) { DZ[k] = v; const r = bReactor(); if (MODE === 'build' && r) { r.props[k] = v; bSave(); } dzUpdate(); }
function dzSyncControls() {
  for (const c of DZ_CTL) {
    if (!c.k) continue;
    const el = $('dz-' + c.k), dis = !!(c.dis && c.dis(DZ));
    const wrap = el.closest('label, .row'); if (wrap) wrap.hidden = MODE === 'build' && (DZ_DERIVED.includes(c.k) || !bReactor());
    if (c.type === 'select') el.value = DZ[c.k];
    else if (c.type === 'toggle') { el.setAttribute('aria-pressed', String(!!DZ[c.k])); el.textContent = DZ[c.k] ? 'On' : 'Off'; el.disabled = dis; }
    else { if (document.activeElement !== el) el.value = DZ[c.k]; $('dzo-' + c.k).textContent = c.k === 'tout' && DZ.cool === 'bwr' ? `boils at ${Math.round(dzTsat(DZ.p))} °C` : c.fmt(DZ[c.k]); el.disabled = dis; }
  }
}
function dzUpdate() {
  if (MODE === 'build') bDerive();
  DZ_R = dzCompute(DZ);
  if (MODE === 'build') bAugment(DZ_R);
  dzSyncControls(); dzRender(); dzRenderChallenge();
  if (MODE === 'build') bRender();
  $('dzCtlNote').innerHTML = MODE === 'build' ? (bReactor() ? '<b>Reactor core settings.</b> These belong to the reactor on the canvas. Turbine type, passive cooling and containment come from the components you place.' : 'Add a Reactor core to the canvas to set its fuel, moderator and coolant.') : '';
}
function dzRenderChallenge() {
  const ch = DZ_CH[DZ_CUR], d = DZ, r = DZ_R;
  const res = (MODE === 'build' ? [['Plant fully connected (every loop closed)', () => !!(TOPO && TOPO.ok)]] : []).concat(ch.goals).map(([t, f]) => [t, !!f(d, r)]);
  const all = res.every(x => x[1]);
  if (all && !DZ_DONE[ch.id]) { DZ_DONE[ch.id] = true; dzSaveDone(); toast(`Challenge complete: ${ch.title}`); }
  $('dzChList').innerHTML = DZ_CH.map((c, i) => (c.fault && !(DZ_CH[i - 1] || {}).fault ? '<div class="b-pal-g dz-grp">Fault finding · repair a broken plant</div>' : '')
    + `<button class="eq-toc-btn${i === DZ_CUR ? ' on' : ''}" data-ch="${i}" aria-pressed="${i === DZ_CUR}">${i + 1}. ${c.title}<span>${DZ_DONE[c.id] ? '★ done' : ''}</span></button>`).join('');
  $('dzChList').querySelectorAll('button').forEach(b => b.onclick = () => dzSelect(+b.dataset.ch));
  $('dzChTitle').textContent = ch.title; $('dzChBlurb').textContent = ch.blurb;
  $('dzChNum').textContent = `Challenge ${DZ_CUR + 1} of ${DZ_CH.length}`;
  $('dzGoals').innerHTML = res.map(([t, ok]) => `<li class="obj${ok ? ' done' : ''}"><span class="ic"><b>${ok ? '✓' : ''}</b></span><span class="txt">${t}</span></li>`).join('');
  $('dzDone').hidden = !all;
  $('dzStartBtn').hidden = !(ch.start || ch.fault);
  $('dzStartBtn').textContent = ch.fault ? 'Reload the broken plant' : 'Reload the 1986 RBMK';
  $('dzHintBtn').textContent = DZ_HINT < 0 ? 'Hint' : DZ_HINT < ch.hints.length - 1 ? `Next hint (${DZ_HINT + 2} of ${ch.hints.length})` : 'All hints shown';
  $('dzHintBtn').disabled = DZ_HINT >= ch.hints.length - 1;
  $('dzHints').innerHTML = ch.hints.slice(0, DZ_HINT + 1).map((h, i) => `<div class="hint"><b>Hint ${i + 1}.</b> ${h}</div>`).join('');
}
function dzRender() {
  const d = DZ, r = DZ_R;
  $('dzSvg').parentElement.hidden = MODE === 'build';
  $('dzK').textContent = r.keff.toFixed(3); $('dzK').className = r.keff < 1 ? 'bad' : r.keff < 1.02 ? 'warn' : '';
  $('dzKs').textContent = r.keff < 1 ? 'subcritical: no chain reaction' : `${Math.round(r.rhoEx).toLocaleString()} pcm excess · ~${Math.round(r.months)} months per cycle`;
  $('dzEta').textContent = (r.eta * 100).toFixed(1) + ' %';
  $('dzEtas').textContent = `Carnot limit ${(r.carnot * 100).toFixed(1)}% · ${r.tsteam != null ? 'steam at ' + Math.round(r.tsteam) + ' °C' : 'gas turbine at ' + Math.round(r.tout) + ' °C'}`;
  $('dzMwe').textContent = Math.round(r.mwe).toLocaleString();
  $('dzNet').textContent = (r.net >= 0 ? '+$' : '−$') + Math.abs(r.net).toFixed(2); $('dzNet').className = r.net > 0.5 ? 'bad' : r.net > -0.3 ? 'warn' : '';
  $('dzScore').textContent = r.score; $('dzScore').className = r.fails ? 'bad' : r.warns > 3 ? 'warn' : '';
  $('dzVerdict').textContent = r.fails ? `Not licensable: ${r.fails} failed check${r.fails > 1 ? 's' : ''}` : r.warns > 3 ? `Workable, with ${r.warns} caveats` : r.warns ? `Licensable design, ${r.warns} caveat${r.warns > 1 ? 's' : ''}` : 'Licensable design: every check passed';
  $('dzVerdict').className = 'dz-verdict ' + (r.fails ? 'bad' : r.warns > 3 ? 'warn' : 'ok');
  $('dzMatchT').textContent = r.match[0]; $('dzMatchB').textContent = r.match[1];
  const order = { fail: 0, warn: 1, pass: 2 };
  $('dzChecks').innerHTML = r.checks.slice().sort((a, b) => order[a.st] - order[b.st]).map(c => `<li class="dzc ${c.st}"><span class="dzi" aria-label="${c.st}">${c.st === 'pass' ? '✓' : c.st === 'warn' ? '!' : '✕'}</span><div><b>${c.label}</b><p>${c.msg}</p></div></li>`).join('');
  $('dzSvg').innerHTML = dzSvg(d, r);
  dz3Sync();
}
function dzSvg(d, r) {
  const modCol = { h2o: '#2a5d8a', d2o: '#2f8091', graphite: '#4a4f55', none: '#151a1f' }[d.mod];
  const coolCol = { pwr: '#ee6a3a', bwr: '#ee6a3a', d2o: '#e0883a', he: '#c8d0d6', co2: '#a9b4bc', na: '#f2c443', salt: '#c77dff' }[d.cool];
  const gasTurbine = d.conv === 'brayton' && DZ_GAS(d.cool);
  const direct = d.cool === 'bwr' || gasTurbine;
  const sw = clamp(2 + d.p * 0.45, 2, 13);
  let o = '';
  if (d.cont === 'full') o += `<path d="M18,300 V130 A146,104 0 0 1 310,130 V300 Z" class="dz-cont"/><text x="164" y="18" class="dg-sub" text-anchor="middle">full containment</text>`;
  else if (d.cont === 'confinement') o += `<rect x="18" y="40" width="292" height="260" rx="10" class="dz-conf"/><text x="164" y="32" class="dg-sub" text-anchor="middle">confinement building</text>`;
  else o += `<text x="164" y="32" class="dg-sub dz-none" text-anchor="middle">no containment</text>`;
  o += `<rect x="60" y="92" width="130" height="190" rx="28" fill="${modCol}" fill-opacity=".25" stroke="#93a2ae" stroke-width="${sw.toFixed(1)}"/>`;
  o += `<rect x="80" y="140" width="90" height="110" rx="4" fill="${modCol}" stroke="#5e6d79"/>`;
  for (let i = 0; i < 7; i++) {
    const x = 88 + i * 12;
    o += d.fuel === 'triso' ? [0, 1, 2, 3, 4, 5].map(k => `<circle cx="${x + 2}" cy="${152 + k * 17}" r="3.5" fill="#f2b440"/>`).join('') : `<rect x="${x}" y="146" width="5" height="98" rx="2" fill="${d.fuel === 'metal' ? '#c9cfd4' : '#f2b440'}"/>`;
  }
  if (d.cool === 'bwr' || (r.sub < 0 && (d.cool === 'pwr' || d.cool === 'd2o'))) for (let i = 0; i < 14; i++) o += `<circle cx="${86 + (i * 37) % 80}" cy="${148 + (i * 23) % 50}" r="${2 + (i % 3)}" fill="#e8f2fa" opacity=".8"/>`;
  o += `<text x="125" y="268" class="dg-sub" text-anchor="middle">${r.spectrum.toLowerCase()} neutrons</text>`;
  o += `<text x="125" y="122" class="dg-sub" text-anchor="middle">${d.p.toFixed(1)} MPa vessel</text>`;
  if (direct) {
    o += `<path d="M190,140 H410 V152" fill="none" stroke="${coolCol}" stroke-width="7"/><path d="M410,214 V232 H190" fill="none" stroke="${coolCol}" stroke-opacity=".55" stroke-width="7"/>`;
    o += `<text x="300" y="130" class="dg-sub" text-anchor="middle">${Math.round(r.tout)} °C ${d.cool === 'bwr' ? 'steam, straight from the core' : 'helium, straight from the core'}</text>`;
  } else {
    o += `<path d="M190,140 H240" fill="none" stroke="${coolCol}" stroke-width="7"/><path d="M240,232 H190" fill="none" stroke="${coolCol}" stroke-opacity=".55" stroke-width="7"/>`;
    o += `<rect x="240" y="110" width="44" height="150" rx="18" fill="#19222a" stroke="#93a2ae" stroke-width="2"/><text x="262" y="276" class="dg-sub" text-anchor="middle">${d.cool === 'na' ? 'IHX + steam gen.' : 'steam gen.'}</text>`;
    o += `<text x="215" y="130" class="dg-sub" text-anchor="middle">${Math.round(r.tout)} °C</text>`;
    o += `<path d="M284,140 H410 V152" fill="none" stroke="#b8c6d1" stroke-width="5"/><path d="M410,214 V232 H284" fill="none" stroke="#43bfae" stroke-width="5"/>`;
    o += `<text x="347" y="130" class="dg-sub" text-anchor="middle">steam ${Math.round(r.tsteam)} °C</text>`;
  }
  o += `<path d="M385,155 L440,138 L440,228 L385,211 Z" fill="#19222a" stroke="#93a2ae" stroke-width="2"/><text x="412" y="250" class="dg-sub" text-anchor="middle">${gasTurbine ? 'gas turbine' : 'steam turbine'}</text>`;
  o += `<path d="M440,183 H470" stroke="#93a2ae" stroke-width="4"/><circle cx="494" cy="183" r="24" fill="#19222a" stroke="#93a2ae" stroke-width="2"/><text x="494" y="190" class="dz-g" text-anchor="middle">G</text>`;
  o += `<text x="494" y="128" class="dz-mw" text-anchor="middle">${Math.round(r.mwe).toLocaleString()} MWe</text><text x="494" y="144" class="dg-sub" text-anchor="middle">${(r.eta * 100).toFixed(1)}% efficient</text>`;
  return o;
}

/* =====================================================================
   Plant builder: drag components onto a P&ID canvas, connect their ports
   with pipes, and the designer analyses the layout (closed loops, pumps,
   pressurizer, condenser, cooling water, safety systems, containment).
   ===================================================================== */
// port: [x, y, side, label, kind]   kind: 'f' fluid (default) | 's' shaft
const BT = {
  reactor: { name: 'Reactor core', w: 100, h: 160, group: 'core', ports: { in: [0, 120, 'core', 'coolant inlet'], out: [100, 40, 'core', 'coolant outlet'] },
    desc: 'The vessel and core. Fuel, enrichment, moderator, coolant, pressure, temperature and control rods are set in Reactor core settings below.' },
  pzr: { name: 'Pressurizer', w: 40, h: 90, group: 'core', ports: { p: [20, 90, 'p', 'surge line'] },
    desc: 'Holds a steam bubble that sets the pressure of a pressurized-water loop. Connect its surge line to the hot leg.' },
  pump: { name: 'Pump / compressor', w: 44, h: 44, group: 'core', ports: { in: [0, 22, 'f', 'suction'], out: [44, 22, 'f', 'discharge'] },
    desc: 'Drives flow around a loop: reactor coolant pump, feedwater pump, circulating-water pump, or a gas compressor.' },
  sg: { name: 'Steam generator / heat exchanger', w: 70, h: 170, group: 'core', ports: { pin: [10, 170, 'pri', 'primary inlet (hot)'], pout: [60, 170, 'pri', 'primary outlet'], sout: [70, 20, 'sec', 'steam outlet'], sin: [70, 110, 'sec', 'feedwater inlet'] },
    desc: 'Two separate sides. Hot reactor coolant passes through the primary side (bottom ports); feedwater boils on the secondary side (right ports). The two loops never mix.' },
  valve: { name: 'Valve', w: 40, h: 28, group: 'core', ports: { in: [0, 14, 'f', 'inlet'], out: [40, 14, 'f', 'outlet'] },
    desc: 'An isolation valve. It passes flow and changes nothing in the analysis, but real plants need one wherever a section must be shut off.' },
  turbine: { name: 'Turbine', w: 110, h: 90, group: 'power', ports: { in: [0, 30, 'f', 'inlet'], out: [55, 90, 'f', 'exhaust'], shaft: [110, 45, 'shaft', 'shaft', 's'] },
    desc: 'Turns hot steam or gas into shaft power. Click it to switch between a steam turbine and a gas turbine (Brayton cycle).' },
  gen: { name: 'Generator', w: 60, h: 60, group: 'power', ports: { shaft: [0, 30, 'shaft', 'shaft', 's'] },
    desc: 'Turns shaft power into electricity. Connect its shaft port to the turbine’s shaft port.' },
  cond: { name: 'Condenser / cooler', w: 120, h: 80, group: 'power', ports: { sin: [60, 0, 'h', 'exhaust inlet'], cout: [60, 80, 'h', 'condensate outlet'], cwout: [120, 20, 'cw', 'cooling water out'], cwin: [120, 60, 'cw', 'cooling water in'] },
    desc: 'Rejects the cycle’s waste heat. Turbine exhaust enters at the top and leaves as water at the bottom; cooling water runs through the tubes via the right-hand ports.' },
  tower: { name: 'Cooling tower', w: 90, h: 110, group: 'power', ports: { in: [0, 40, 'cw', 'warm water in'], out: [0, 95, 'cw', 'cool water out'] },
    desc: 'Cools the circulating water by evaporation and sends it back to the condenser.' },
  cont: { name: 'Containment building', w: 380, h: 340, group: 'safety', frame: true, ports: {},
    desc: 'The final barrier. Anything whose centre sits inside counts as contained. Drag it by its label tab. Click to switch between full containment and a vented confinement building.' },
  hpi: { name: 'Safety injection pump', w: 44, h: 44, group: 'safety', ports: { out: [44, 22, 'x', 'injection line'] },
    desc: 'Emergency core cooling: pumps borated water into the primary loop if coolant is lost. Connect it to the reactor inlet.' },
  afw: { name: 'Auxiliary feed pump', w: 44, h: 44, group: 'safety', ports: { out: [44, 22, 'x', 'emergency feed line'] },
    desc: 'Backup feedwater for the steam generator, so decay heat can still be removed if the main feed pump fails. Connect it to the feedwater inlet.' },
  ptank: { name: 'Passive cooling tank', w: 60, h: 70, group: 'safety', ports: { p: [30, 70, 'x', 'passive cooling line'] },
    desc: 'A water tank above the core that cools it by gravity and natural circulation, with no power or operators. Connect it to the reactor or the steam loop.' },
  edg: { name: 'Emergency diesel generator', w: 80, h: 50, group: 'safety', ports: {},
    desc: 'Backup electricity for pumps if the grid is lost. Not needed by a fully passive design.' }
};
const B_GROUPS = [['core', 'Core and primary loop'], ['power', 'Power conversion'], ['safety', 'Safety systems']];
const B_KEY = 'pwr-builder-v1';
let BUILD = { insts: [], pipes: [], nid: 1, sel: null }, MODE = 'build', TOPO = null, BDRAG = null;
const bInst = id => BUILD.insts.find(i => i.id === id);
const bReactor = () => BUILD.insts.find(i => i.type === 'reactor');
function bSave() { try { localStorage.setItem(B_KEY, JSON.stringify({ insts: BUILD.insts, pipes: BUILD.pipes, nid: BUILD.nid, mode: MODE })); } catch (e) { } }
function bLoad() {
  try { const o = JSON.parse(localStorage.getItem(B_KEY) || 'null'); if (o && o.insts) { BUILD = { insts: o.insts, pipes: o.pipes || [], nid: o.nid || 1, sel: null }; MODE = o.mode || 'build'; return true; } } catch (e) { }
  return false;
}
function bAdd(type, x, y, props) {
  const def = BT[type], id = 'c' + (BUILD.nid++);
  const inst = { id, type, x: Math.round((x - def.w / 2) / 10) * 10, y: Math.round((y - def.h / 2) / 10) * 10, props: props || {} };
  if (type === 'reactor' && !props) Object.assign(inst.props, DZ_PRESETS.pwr.d);
  if (type === 'turbine' && !inst.props.kind) inst.props.kind = 'steam';
  if (type === 'cont' && !inst.props.kind) inst.props.kind = 'full';
  inst.x = clamp(inst.x, 0, 1000 - def.w); inst.y = clamp(inst.y, 0, 600 - def.h);
  BUILD.insts.push(inst); return inst;
}
function bPortXY(ref) {
  const [id, p] = ref.split('.'), i = bInst(id); if (!i) return null;
  const pd = BT[i.type].ports[p]; return pd ? [i.x + pd[0], i.y + pd[1]] : null;
}
function bPortKind(ref) { const [id, p] = ref.split('.'), i = bInst(id); return i ? (BT[i.type].ports[p][4] || 'f') : null; }
function bConnect(a, b) {
  if (a === b || a.split('.')[0] === b.split('.')[0]) return 'Connect two different components.';
  if (bPortKind(a) !== bPortKind(b)) return 'Shafts connect only to shafts, and pipes only to pipe ports.';
  if (BUILD.pipes.some(p => (p.a === a && p.b === b) || (p.a === b && p.b === a))) return 'Those ports are already connected.';
  BUILD.pipes.push({ a, b }); return null;
}
function bRemoveSel() {
  const s = BUILD.sel; if (!s) return;
  if (s.t === 'inst') { BUILD.pipes = BUILD.pipes.filter(p => p.a.split('.')[0] !== s.id && p.b.split('.')[0] !== s.id); BUILD.insts = BUILD.insts.filter(i => i.id !== s.id); }
  else BUILD.pipes.splice(s.i, 1);
  BUILD.sel = null; bChanged();
}

/* ---------- templates (also used when a preset or challenge is loaded) ---------- */
function bTemplate(kind, props, o = {}) {
  BUILD = { insts: [], pipes: [], nid: 1, sel: null };
  if (kind === 'empty') return;
  const P = (a, b) => BUILD.pipes.push({ a, b });
  const at = (type, x, y, pr) => { const i = bAdd(type, x + BT[type].w / 2, y + BT[type].h / 2, pr); return i.id; };
  if (kind === 'indirect') {
    if (o.cont) at('cont', 20, 40, { kind: o.cont });
    const R = at('reactor', 60, 200, Object.assign({}, props));
    const S = at('sg', 300, 150), RP = at('pump', 220, 400);
    P(R + '.out', S + '.pin'); P(S + '.pout', RP + '.in'); P(RP + '.out', R + '.in');
    if (o.pzr) { const Z = at('pzr', 190, 80); P(Z + '.p', R + '.out'); }
    if (o.hpi) { const H = at('hpi', 80, 460); P(H + '.out', R + '.in'); }
    if (o.passive) { const T = at('ptank', 60, 70); P(T + '.p', R + '.in'); }
    const TU = at('turbine', 480, 120, { kind: 'steam' }), G = at('gen', 640, 135), C = at('cond', 475, 290), FP = at('pump', 470, 440);
    P(S + '.sout', TU + '.in'); P(TU + '.out', C + '.sin'); P(C + '.cout', FP + '.in'); P(FP + '.out', S + '.sin'); P(TU + '.shaft', G + '.shaft');
    if (o.afw) { const A = at('afw', 440, 520); P(A + '.out', S + '.sin'); }
    const TW = at('tower', 840, 280), CW = at('pump', 700, 420);
    P(C + '.cwout', TW + '.in'); P(TW + '.out', CW + '.in'); P(CW + '.out', C + '.cwin');
    if (o.edg) at('edg', 860, 480);
  } else {
    if (o.cont) at('cont', 20, 60, { kind: o.cont });
    const R = at('reactor', 80, 200, Object.assign({}, props));
    const TU = at('turbine', 420, 120, { kind: o.gas ? 'gas' : 'steam' }), G = at('gen', 580, 135), C = at('cond', 415, 290), FP = at('pump', 300, 430);
    P(R + '.out', TU + '.in'); P(TU + '.out', C + '.sin'); P(C + '.cout', FP + '.in'); P(FP + '.out', R + '.in'); P(TU + '.shaft', G + '.shaft');
    if (o.hpi) { const H = at('hpi', 100, 420); P(H + '.out', R + '.in'); }
    if (o.passive) { const T = at('ptank', 200, 90); P(T + '.p', R + '.in'); }
    const TW = at('tower', 800, 280), CW = at('pump', 660, 420);
    P(C + '.cwout', TW + '.in'); P(TW + '.out', CW + '.in'); P(CW + '.out', C + '.cwin');
    if (o.edg) at('edg', 800, 480);
  }
}
const B_PRESET_LAYOUT = {
  pwr: ['indirect', { cont: 'full', pzr: true, hpi: true, afw: true, edg: true }],
  ap1000: ['indirect', { cont: 'full', pzr: true, hpi: true, afw: true, passive: true }],
  candu: ['indirect', { cont: 'full', pzr: true, hpi: true, afw: true, edg: true }],
  bwr: ['direct', { cont: 'full', hpi: true, edg: true }],
  rbmk: ['direct', { edg: true }],
  agr: ['indirect', { cont: 'confinement', afw: true, edg: true }],
  htgr: ['indirect', { cont: 'confinement', passive: true, afw: true }],
  sfr: ['indirect', { cont: 'full', passive: true, afw: true }],
  fhr: ['indirect', { cont: 'confinement', passive: true, afw: true }]
};
function bLoadPreset(k) {
  const [kind, o] = B_PRESET_LAYOUT[k];
  const pr = Object.assign({}, DZ_PRESETS[k].d);
  bTemplate(kind, pr, o);
  bChanged();
}
/* broken plants for the fault-finding challenges: a working layout with deliberate faults */
function bLoadFault(kind) {
  const ref = (t, n, port) => `${BUILD.insts.filter(i => i.type === t)[n].id}.${port}`;
  const unpipe = (a, b) => { BUILD.pipes = BUILD.pipes.filter(p => !((p.a === a && p.b === b) || (p.a === b && p.b === a))); };
  const pipe = (a, b) => BUILD.pipes.push({ a, b });
  const drop = t => { const i = BUILD.insts.find(x => x.type === t); BUILD.pipes = BUILD.pipes.filter(p => p.a.split('.')[0] !== i.id && p.b.split('.')[0] !== i.id); BUILD.insts = BUILD.insts.filter(x => x !== i); };
  const pwr = () => bTemplate('indirect', Object.assign({}, DZ_PRESETS.pwr.d), B_PRESET_LAYOUT.pwr[1]);
  // indirect layout pumps: 0 reactor coolant, 1 feedwater, 2 circulating water. Direct layout pumps: 0 feedwater, 1 circulating water.
  if (kind === 'loop') { pwr(); unpipe(ref('pump', 0, 'out'), ref('reactor', 0, 'in')); unpipe(ref('pump', 1, 'out'), ref('sg', 0, 'sin')); }
  else if (kind === 'crossed') {
    pwr();
    unpipe(ref('pump', 2, 'out'), ref('cond', 0, 'cwin')); pipe(ref('pump', 2, 'out'), ref('sg', 0, 'sin'));
    unpipe(ref('turbine', 0, 'out'), ref('cond', 0, 'sin')); pipe(ref('turbine', 0, 'out'), ref('pump', 1, 'out'));
  }
  else if (kind === 'missing') { pwr(); drop('pzr'); drop('tower'); }
  else if (kind === 'contam') {
    pwr();
    unpipe(ref('hpi', 0, 'out'), ref('reactor', 0, 'in')); pipe(ref('hpi', 0, 'out'), ref('sg', 0, 'sin'));
    unpipe(ref('afw', 0, 'out'), ref('sg', 0, 'sin')); pipe(ref('afw', 0, 'out'), ref('reactor', 0, 'in'));
    pipe(ref('sg', 0, 'pout'), ref('turbine', 0, 'in'));
  }
  else if (kind === 'final') {
    bTemplate('direct', Object.assign({}, DZ_PRESETS.bwr.d), B_PRESET_LAYOUT.bwr[1]);
    unpipe(ref('cond', 0, 'cout'), ref('pump', 0, 'in'));
    pipe(ref('tower', 0, 'out'), ref('reactor', 0, 'in'));
    unpipe(ref('turbine', 0, 'shaft'), ref('gen', 0, 'shaft'));
  }
  BUILD.sel = null; $('bHint').hidden = true;
  bChanged();
}
function dzTopoOk(id) { return !!(TOPO && TOPO.items.some(x => x.id === id && x.ok)); }

/* ---------- connection analysis ---------- */
function bTopo() {
  const T = { items: [], ok: false, pnet: new Set(), wnet: new Set(), cwnet: new Set(), direct: false };
  const add = (id, ok, label, hint, pal) => T.items.push({ id, ok, label, hint, pal });
  const ins = BUILD.insts, of = t => ins.filter(i => i.type === t);
  const adj = new Map(), link = (a, b) => { if (!adj.has(a)) adj.set(a, []); if (!adj.has(b)) adj.set(b, []); adj.get(a).push(b); adj.get(b).push(a); };
  BUILD.pipes.forEach(p => link(p.a, p.b));
  const internal = [];
  ins.forEach(i => { const sides = {}; for (const [pk, pd] of Object.entries(BT[i.type].ports)) (sides[pd[2]] = sides[pd[2]] || []).push(pk); for (const [side, ps] of Object.entries(sides)) if (ps.length === 2) internal.push({ a: `${i.id}.${ps[0]}`, b: `${i.id}.${ps[1]}`, id: i.id, side }); });
  const reach = (start, skip) => {
    const seen = new Set([start]), q = [start];
    while (q.length) {
      const n = q.shift(), nb = (adj.get(n) || []).slice();
      for (const e of internal) { if (e === skip) continue; if (e.a === n) nb.push(e.b); else if (e.b === n) nb.push(e.a); }
      for (const m of nb) if (!seen.has(m)) { seen.add(m); q.push(m); }
    }
    return seen;
  };
  const through = (inst, side) => { const e = internal.find(x => x.id === inst.id && x.side === side); return !!e && reach(e.a, e).has(e.b); };
  const has = (net, inst, ports) => ports.some(p => net.has(`${inst.id}.${p}`));
  const ctx = { adj, internal, reach, through };
  const reactors = of('reactor');
  add('reactor', reactors.length === 1, reactors.length > 1 ? 'Only one reactor core' : 'A reactor core', reactors.length > 1 ? 'This builder handles one reactor at a time. Delete the extra reactor cores.' : 'Drag a Reactor core from the palette onto the canvas.', ['reactor']);
  const R = reactors[0];
  if (!R) { bDiag(T, ctx, null); T.ok = false; return T; }
  const cool = R.props.cool, pnet = reach(`${R.id}.out`); T.pnet = pnet; T.reactor = R;
  const turbines = of('turbine'), sgs = of('sg'), conds = of('cond'), pumps = of('pump');
  const directT = turbines.find(t => has(pnet, t, ['in', 'out']));
  const sgP = sgs.find(s => has(pnet, s, ['pin', 'pout']));
  T.direct = !!directT && !sgP;
  add('loop', through(R, 'core'), 'Closed loop out of the core and back', 'Connect the reactor’s outlet port (right, near the top) onward, and bring a pipe back to its inlet port (left, near the bottom). Coolant must be able to leave the core and return.', ['sg', 'pump']);
  add('sink', !!(sgP || directT), 'Something takes the heat from the coolant', 'Add a Steam generator / heat exchanger: pipe the reactor outlet to its primary inlet (bottom left) and its primary outlet (bottom right) back toward the reactor. For a boiling-water or gas reactor you can pipe the reactor straight into a Turbine instead.', ['sg', 'turbine']);
  add('pump', pumps.some(p => has(pnet, p, ['in', 'out'])), 'A pump drives the reactor coolant', 'Put a Pump / compressor in the primary loop, for example between the steam generator’s primary outlet and the reactor inlet.', ['pump']);
  if (cool === 'pwr' || cool === 'd2o') add('pzr', of('pzr').some(z => pnet.has(`${z.id}.p`)), 'A pressurizer on the primary loop', 'Pressurized water needs a Pressurizer to hold its pressure. Connect its bottom port to the reactor outlet (the hot leg).', ['pzr']);
  let work = null, wnet = new Set();
  if (T.direct) {
    add('direct', !(cool === 'pwr' || cool === 'd2o' || cool === 'na' || cool === 'salt'), 'The coolant can drive the turbine directly', 'Only boiling water (steam) or a gas can go straight through a turbine. Change the coolant in Reactor core settings, or put a steam generator between the reactor and the turbine.', ['sg']);
    work = directT; wnet = pnet;
    add('cond', conds.some(c => has(pnet, c, ['sin', 'cout'])), 'A condenser or cooler after the turbine', 'Pipe the turbine exhaust (bottom) into the top of a Condenser / cooler, and its bottom outlet back toward the reactor through a pump.', ['cond']);
  } else if (sgP) {
    wnet = reach(`${sgP.id}.sout`);
    work = turbines.find(t => has(wnet, t, ['in', 'out']));
    add('work', through(sgP, 'sec') && !!work, 'A closed steam loop through a turbine', 'Connect the steam generator’s steam outlet (right, near the top) to a Turbine inlet (left), and bring water back to the steam generator’s feedwater inlet (right, lower).', ['turbine']);
    add('cond', conds.some(c => has(wnet, c, ['sin', 'cout'])), 'A condenser after the turbine', 'Pipe the turbine exhaust (bottom) into the top of a Condenser / cooler, then take water from its bottom outlet.', ['cond']);
    add('fpump', pumps.some(p => has(wnet, p, ['in', 'out'])), 'A feedwater pump closes the steam loop', 'Add a Pump / compressor between the condenser’s bottom outlet and the steam generator’s feedwater inlet.', ['pump']);
  } else {
    add('work', false, 'A turbine to make power', 'Once the core’s heat goes to a steam generator, connect a Turbine to the steam generator’s steam outlet.', ['turbine']);
  }
  T.wnet = wnet; T.work = work;
  const gens = of('gen');
  add('gen', !!work && BUILD.pipes.some(p => [p.a, p.b].includes(`${work.id}.shaft`) && gens.some(g => [p.a, p.b].includes(`${g.id}.shaft`))), 'The turbine drives a generator', 'Add a Generator and drag from the turbine’s yellow shaft port (right) to the generator’s shaft port.', ['gen']);
  const cnd = conds.find(c => has(wnet, c, ['sin', 'cout']));
  let cwOk = false;
  if (cnd) { const cw = reach(`${cnd.id}.cwin`); T.cwnet = cw; cwOk = through(cnd, 'cw') && of('tower').some(t => has(cw, t, ['in', 'out'])) && pumps.some(p => has(cw, p, ['in', 'out'])); }
  add('cw', cwOk, 'A cooling-water loop for the condenser', 'Connect the condenser’s right-hand cooling ports to a Cooling tower and back through a Pump / compressor, forming a loop.', ['tower', 'pump']);
  bDiag(T, ctx, cool);
  T.ok = T.items.every(x => x.ok);
  // safety extras
  T.hpi = of('hpi').some(h => pnet.has(`${h.id}.out`));
  T.afw = of('afw').some(a => wnet.has(`${a.id}.out`) && !T.direct);
  T.passive = of('ptank').some(t => pnet.has(`${t.id}.p`) || wnet.has(`${t.id}.p`));
  T.edg = of('edg').length > 0;
  const rc = [R.x + BT.reactor.w / 2, R.y + BT.reactor.h / 2];
  const box = of('cont').find(c => rc[0] > c.x && rc[0] < c.x + BT.cont.w && rc[1] > c.y && rc[1] < c.y + BT.cont.h);
  T.cont = box ? box.props.kind : 'none';
  T.gasTurbine = !!work && work.props.kind === 'gas';
  return T;
}
function bDerive() {
  TOPO = bTopo();
  const R = bReactor();
  if (R) DZ = Object.assign({}, R.props, { conv: TOPO.gasTurbine ? 'brayton' : 'steam', decay: TOPO.passive ? 'passive' : 'active', cont: TOPO.cont });
}
function bAugment(r) {
  const T = TOPO, water = DZ_WATER(DZ.cool), add = (id, label, st, msg) => r.checks.push({ id, label, st, msg });
  if (!bReactor()) { r.checks = []; add('plant', 'Plant layout', 'fail', 'There is no reactor core on the canvas yet. Drag one in from the palette.'); }
  else if (!T.ok) add('plant', 'Plant layout', 'fail', 'The plant is not fully connected: ' + T.items.filter(x => !x.ok).map(x => x.label.toLowerCase()).join('; ') + '. Press What next? for the next step.');
  else add('plant', 'Plant layout', 'pass', 'Every loop is closed: reactor coolant, working fluid and cooling water.');
  if (bReactor()) {
    if (water) add('eccs', 'Emergency core cooling', T.hpi ? 'pass' : 'warn', T.hpi ? 'A safety injection pump can refill the primary loop after a pipe break.' : 'No safety injection pump on the primary loop. If coolant leaks out, nothing replaces it (connect one to the reactor inlet).');
    if (!T.direct && water) add('afw', 'Backup feedwater', T.afw ? 'pass' : 'warn', T.afw ? 'An auxiliary feed pump can keep the steam generator supplied.' : 'No auxiliary feed pump. If the main feed pump fails, the steam generator boils dry (Mission 6).');
    add('power', 'Emergency power', T.edg || DZ.decay === 'passive' ? 'pass' : 'warn', T.edg ? 'Diesel generators can run the safety pumps if the grid is lost.' : DZ.decay === 'passive' ? 'Passive cooling needs no electricity.' : 'No diesel generator and no passive cooling: a station blackout would leave nothing to remove decay heat (Fukushima).');
  }
  if (!T.ok || !bReactor()) r.mwe = 0;
  r.fails = r.checks.filter(c => c.st === 'fail').length; r.warns = r.checks.filter(c => c.st === 'warn').length;
  r.score = Math.round(100 * r.checks.reduce((a, c) => a + (c.st === 'pass' ? 2 : c.st === 'warn' ? 1 : 0), 0) / (2 * Math.max(1, r.checks.length)));
}

/* ---------- drawing ---------- */
/* ---------- per-component diagnosis: open ports, blocked flow, incompatible pipes ---------- */
// flow direction of each port ('both' = either way)
const PDIR = { reactor: { in: 'in', out: 'out' }, pzr: { p: 'both' }, pump: { in: 'in', out: 'out' }, sg: { pin: 'in', pout: 'out', sin: 'in', sout: 'out' }, valve: { in: 'in', out: 'out' },
  turbine: { in: 'in', out: 'out', shaft: 'both' }, gen: { shaft: 'both' }, cond: { sin: 'in', cout: 'out', cwin: 'in', cwout: 'out' }, tower: { in: 'in', out: 'out' }, hpi: { out: 'out' }, afw: { out: 'out' }, ptank: { p: 'both' } };
// which loop each port belongs to: P reactor coolant, W steam/feedwater, C cooling water (pumps, valves and passive tanks take on whatever they join)
const PCLS = { 'reactor.in': 'P', 'reactor.out': 'P', 'pzr.p': 'P', 'sg.pin': 'P', 'sg.pout': 'P', 'hpi.out': 'P', 'sg.sout': 'W', 'sg.sin': 'W', 'turbine.in': 'W', 'turbine.out': 'W',
  'cond.sin': 'W', 'cond.cout': 'W', 'afw.out': 'W', 'cond.cwin': 'C', 'cond.cwout': 'C', 'tower.in': 'C', 'tower.out': 'C' };
const B_NEUTRAL = ['pump', 'valve', 'ptank'];
const B_SIDE_LBL = { core: 'core', pri: 'primary side', sec: 'steam side', f: 'body', h: 'steam side', cw: 'cooling-water side' };
function bDiag(T, ctx, cool) {
  const typeOf = ref => bInst(ref.split('.')[0]).type, pkOf = ref => ref.split('.')[1];
  const cls = ref => PCLS[typeOf(ref) + '.' + pkOf(ref)] || null;
  const dir = ref => (PDIR[typeOf(ref)] || {})[pkOf(ref)] || 'both';
  const plabel = ref => `${BT[typeOf(ref)].name.toLowerCase()} ${BT[typeOf(ref)].ports[pkOf(ref)][3]}`;
  const bad = new Map(), flag = (i, msg) => { if (!bad.has(i)) bad.set(i, msg); };
  const directCapable = cool === 'bwr' || cool === 'he' || cool === 'co2';
  const R = BUILD.insts.find(i => i.type === 'reactor');
  const sgInR = R ? [...ctx.reach(`${R.id}.out`)].some(r => typeOf(r) === 'sg' && cls(r) === 'P') : false;
  // 1) each pipe on its own: flow direction and shafts
  BUILD.pipes.forEach((p, i) => {
    const ta = typeOf(p.a), tb = typeOf(p.b);
    if (bPortKind(p.a) === 's') { if (ta === 'gen' && tb === 'gen') flag(i, 'Two generators are shafted together. A shaft must link a turbine to a generator.'); return; }
    const da = dir(p.a), db = dir(p.b);
    if (da !== 'both' && da === db) flag(i, da === 'out'
      ? `Outlet joined to outlet (${plabel(p.a)} and ${plabel(p.b)}): both push flow into the same pipe, so it has nowhere to go. Connect an outlet to an inlet.`
      : `Inlet joined to inlet (${plabel(p.a)} and ${plabel(p.b)}): nothing pushes flow through this pipe. Connect an outlet to an inlet.`);
  });
  // 2) pipe segments between "real" components (pumps and valves pass through): loops that must stay apart
  const segOf = new Map(), segs = [];
  const neutral = ctx.internal.filter(e => B_NEUTRAL.includes(bInst(e.id).type));
  const ends = new Set(); BUILD.pipes.forEach(p => { ends.add(p.a); ends.add(p.b); });
  for (const start of ends) {
    if (segOf.has(start)) continue;
    const seg = { ports: new Set([start]), pipes: [] }, q = [start]; segOf.set(start, seg); segs.push(seg);
    while (q.length) {
      const n = q.shift(), nb = (ctx.adj.get(n) || []).slice();
      neutral.forEach(e => { if (e.a === n) nb.push(e.b); else if (e.b === n) nb.push(e.a); });
      for (const m of nb) if (!segOf.has(m)) { segOf.set(m, seg); seg.ports.add(m); q.push(m); }
    }
  }
  BUILD.pipes.forEach((p, i) => segOf.get(p.a).pipes.push(i));
  // a stretch of pipework "mixes" loops if it joins cooling water to anything else, or reactor coolant to steam
  // (except a legitimate direct cycle: boiling water or gas going from the reactor straight to the turbine)
  const classesOf = ports => new Set([...ports].map(cls).filter(Boolean));
  const pTypesOf = ports => new Set([...ports].filter(r => cls(r) === 'P').map(typeOf));
  const isMixed = ports => {
    const C = classesOf(ports);
    if (C.has('C') && (C.has('P') || C.has('W'))) return true;
    if (C.has('P') && C.has('W')) { const pt = pTypesOf(ports); return !(pt.has('reactor') && directCapable && !sgInR && !pt.has('pzr') && !pt.has('sg')); }
    return false;
  };
  // split a stretch into pieces with some pipes removed
  const piecesWithout = (seg, skip) => {
    const skipSet = skip instanceof Set ? skip : new Set([skip]);
    const seen = new Map(), pieces = [];
    for (const start of seg.ports) {
      if (seen.has(start)) continue;
      const piece = new Set([start]), q = [start]; seen.set(start, piece); pieces.push(piece);
      while (q.length) {
        const n = q.shift(), nb = [];
        seg.pipes.forEach(k => { if (skipSet.has(k)) return; const p = BUILD.pipes[k]; if (p.a === n) nb.push(p.b); else if (p.b === n) nb.push(p.a); });
        neutral.forEach(e => { if (e.a === n) nb.push(e.b); else if (e.b === n) nb.push(e.a); });
        for (const m of nb) if (seg.ports.has(m) && !seen.has(m)) { seen.set(m, piece); piece.add(m); q.push(m); }
      }
    }
    return { pieces, at: r => seen.get(r) };
  };
  // explain one offending pipe from what sits at each of its ends
  const explain = (a, b, sideA, sideB) => {
    const CA = classesOf(sideA), CB = classesOf(sideB), ends = [typeOf(a), typeOf(b)];
    const cw = (CA.has('C') && (CB.has('P') || CB.has('W'))) || (CB.has('C') && (CA.has('P') || CA.has('W')));
    if (cw) return `Cooling water is joined to the ${(CA.has('P') || CB.has('P')) ? 'reactor coolant' : 'steam and feedwater'}. The cooling-water loop must stay separate: it only runs through the condenser’s tubes and the cooling tower.`;
    if (ends.includes('hpi')) return 'Safety injection belongs on the reactor coolant loop, not on the steam or feedwater side.';
    if (ends.includes('pzr')) return 'The pressurizer belongs on the pressurized reactor coolant loop (the hot leg), not on a steam or feedwater line.';
    if (ends.includes('afw')) return 'Auxiliary feedwater belongs on the steam generator’s feedwater inlet, not on the reactor coolant loop.';
    if (ends.includes('sg')) return 'This joins the steam generator’s two sides: radioactive reactor coolant (bottom ports) would flow into the steam loop (right-hand ports). Keep the two sides in separate loops.';
    if (ends.includes('reactor') && !directCapable) return `${cool ? DZ_COOL[cool] : 'This coolant'} can’t go straight into a turbine or condenser. Put a steam generator between the reactor and the turbine.`;
    if (ends.includes('reactor') && sgInR) return 'The reactor’s coolant already goes through a steam generator; piping it straight into the steam side as well mixes the two loops. Pick one: a direct cycle or a steam generator.';
    return 'This pipe joins the reactor coolant loop to the steam and feedwater loop, which this plant keeps separate.';
  };
  // greedily blame the fewest pipes that separate the loops again. Preference: pipes that directly join two
  // different loops, then the pipe that un-mixes the most, then the most recently added pipe (usually the mistake)
  const score = pcs => { let ports = 0, n = 0; pcs.forEach(pc => { if (isMixed(pc)) { n++; ports += pc.size; } }); return [ports, n]; };
  const less = (a, b) => { for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return a[i] < b[i]; return false; };
  for (const seg of segs) {
    const refs = [...seg.ports]; if (bPortKind(refs[0]) === 's' || !isMixed(seg.ports)) continue;
    const removed = new Set();
    for (let guard = 0; guard < 12; guard++) {
      const cur = score(piecesWithout(seg, removed).pieces);
      if (cur[0] === 0) break;
      let best = null, bestKey = null;
      for (const k of seg.pipes) {
        if (removed.has(k)) continue;
        const sc = score(piecesWithout(seg, new Set([...removed, k])).pieces);
        if (!less(sc, cur)) continue;   // must improve things
        const p = BUILD.pipes[k], ca = cls(p.a), cb = cls(p.b), direct = ca && cb && ca !== cb ? 0 : 1;
        const key = [direct, sc[0], sc[1], -k];
        if (!best && best !== 0 || less(key, bestKey)) { best = k; bestKey = key; }
      }
      if (best === null) break;
      removed.add(best);
    }
    if (!removed.size) { seg.pipes.forEach(k => { const p = BUILD.pipes[k]; flag(k, explain(p.a, p.b, seg.ports, seg.ports)); }); continue; }
    const sp = piecesWithout(seg, removed);
    removed.forEach(k => { const p = BUILD.pipes[k]; flag(k, explain(p.a, p.b, sp.at(p.a), sp.at(p.b))); });
  }
  // 3) each component: incompatible pipes, empty ports, blocked flow
  const issues = new Map(), portState = new Map(), openList = [];
  BUILD.insts.forEach(i => {
    const d = BT[i.type], list = [], ports = Object.keys(d.ports);
    ports.forEach(k => {
      const ref = `${i.id}.${k}`, mine = BUILD.pipes.map((p, ix) => [p, ix]).filter(([p]) => p.a === ref || p.b === ref);
      portState.set(ref, !mine.length ? 'open' : mine.some(([, ix]) => bad.has(ix)) ? 'bad' : 'ok');
    });
    const badMsgs = [...new Set(BUILD.pipes.map((p, ix) => [p, ix]).filter(([p, ix]) => bad.has(ix) && (p.a.split('.')[0] === i.id || p.b.split('.')[0] === i.id)).map(([, ix]) => bad.get(ix)))];
    badMsgs.forEach(m => list.push({ sev: 'bad', msg: m }));
    const open = ports.filter(k => portState.get(`${i.id}.${k}`) === 'open');
    if (open.length) openList.push(d.name.toLowerCase());
    if (ports.length && open.length === ports.length) list.push({ sev: 'warn', msg: 'Not connected to anything yet.' });
    else if (open.length) list.push({ sev: 'warn', msg: `Not connected: ${open.map(k => d.ports[k][3]).join(', ')}.` });
    else {
      const sides = {}; for (const [k, pd] of Object.entries(d.ports)) if ((pd[4] || 'f') === 'f') (sides[pd[2]] = sides[pd[2]] || []).push(k);
      for (const [side, ps] of Object.entries(sides)) if (ps.length === 2 && !ctx.through(i, side)) list.push({ sev: 'warn', msg: `Flow can’t get through its ${B_SIDE_LBL[side] || 'body'}: the loop it sits on is not closed.` });
    }
    if (i.type === 'pzr' && cool && !(cool === 'pwr' || cool === 'd2o')) list.push({ sev: 'warn', msg: 'Only pressurized-water coolants need a pressurizer; this coolant does not.' });
    issues.set(i.id, list);
  });
  T.badPipes = bad; T.issues = issues; T.portState = portState;
  const add = (id, ok, label, hint) => T.items.push({ id, ok, label, hint, pal: [] });
  add('compat', bad.size === 0, 'No incompatible connections', bad.size ? `Fix the red pipe${bad.size > 1 ? 's' : ''} first. ${[...bad.values()][0]} Select the red pipe and press Delete, then reconnect it.` : '');
  add('ports', openList.length === 0, 'Every component hooked up', `Some components still have empty ports (${[...new Set(openList)].join(', ')}). Connect them, or delete what you don’t need.`);
}
const bCompStatus = id => { const l = (TOPO && TOPO.issues && TOPO.issues.get(id)) || []; return l.some(x => x.sev === 'bad') ? 'bad' : l.length ? 'warn' : 'ok'; };
const B_COOL_COL = { pwr: '#ee6a3a', bwr: '#ee6a3a', d2o: '#e0883a', he: '#c8d0d6', co2: '#a9b4bc', na: '#f2c443', salt: '#c77dff' };
function bSym(i) {
  const d = BT[i.type], x = i.x, y = i.y, w = d.w, h = d.h, cx = x + w / 2, cy = y + h / 2;
  const lbl = (t, yy) => `<text x="${cx}" y="${yy}" class="b-lbl" text-anchor="middle">${t}</text>`;
  switch (i.type) {
    case 'reactor': {
      const mc = { h2o: '#2a5d8a', d2o: '#2f8091', graphite: '#4a4f55', none: '#151a1f' }[i.props.mod] || '#2a5d8a';
      let s = `<rect class="sym" x="${x}" y="${y}" width="${w}" height="${h}" rx="40"/><rect x="${x + 18}" y="${y + 60}" width="${w - 36}" height="76" rx="4" fill="${mc}" stroke="#5e6d79"/>`;
      for (let k = 0; k < 5; k++) s += `<rect x="${x + 25 + k * 11}" y="${y + 66}" width="5" height="64" rx="2" fill="#f2b440"/>`;
      for (let k = 0; k < 4; k++) s += `<line x1="${x + 32 + k * 11}" y1="${y + 18}" x2="${x + 32 + k * 11}" y2="${y + 70}" stroke="#cfd8de" stroke-width="2.5"/>`;
      return s + lbl('Reactor', y + h + 16);
    }
    case 'pzr': return `<rect class="sym" x="${x}" y="${y}" width="${w}" height="${h}" rx="20"/><rect x="${x + 3}" y="${y + 40}" width="${w - 6}" height="${h - 44}" rx="16" class="water"/>` + lbl('Pressurizer', y - 6);
    case 'pump': return `<circle class="sym" cx="${cx}" cy="${cy}" r="20"/><path class="tri" d="M${cx - 8},${cy - 11} L${cx + 13},${cy} L${cx - 8},${cy + 11} Z"/>` + lbl('Pump', y + h + 14);
    case 'sg': {
      let s = `<rect class="sym" x="${x}" y="${y}" width="${w}" height="${h}" rx="30"/>`;
      for (let k = 0; k < 3; k++) { const xl = x + 14 + k * 6, xr = x + w - 14 - k * 6, r = (xr - xl) / 2; s += `<path class="tube" d="M${xl},${y + h - 18} V${y + 70 + k * 10 + r} A${r},${r} 0 0 1 ${xr},${y + 70 + k * 10 + r} V${y + h - 18}"/>`; }
      return s + `<path class="stem" d="M${x + 6},${y + h - 18} H${x + w - 6}"/>` + lbl('Steam gen.', y - 6);
    }
    case 'valve': return `<path class="sym vbody" fill-opacity=".12" d="M${x + 6},${y + 4} L${x + w - 6},${y + h - 4} L${x + w - 6},${y + 4} L${x + 6},${y + h - 4} Z"/>` + lbl('Valve', y + h + 14);
    case 'turbine': return `<path class="sym" d="M${x},${y + 18} L${x + w},${y} L${x + w},${y + h} L${x},${y + h - 18} Z"/>` + lbl(i.props.kind === 'gas' ? 'Gas turbine' : 'Steam turbine', y - 6);
    case 'gen': return `<circle class="sym" cx="${cx}" cy="${cy}" r="28"/><text x="${cx}" y="${cy + 7}" class="dz-g" text-anchor="middle">G</text>` + lbl('Generator', y + h + 14);
    case 'cond': {
      let s = `<rect class="sym" x="${x}" y="${y}" width="${w}" height="${h}" rx="8"/>`;
      for (let k = 0; k < 4; k++) s += `<line class="ctube" x1="${x + 12}" y1="${y + 22 + k * 12}" x2="${x + w - 12}" y2="${y + 22 + k * 12}"/>`;
      return s + lbl('Condenser', y + h + 16);
    }
    case 'tower': return `<path class="sym" d="M${x + 4},${y + h} Q${x + 28},${y + h * 0.45} ${x + 16},${y} L${x + w - 16},${y} Q${x + w - 28},${y + h * 0.45} ${x + w - 4},${y + h} Z"/>` + lbl('Cooling tower', y + h + 16);
    case 'cont': return `<rect class="b-frame${i.props.kind === 'full' ? ' full' : ''}" x="${x}" y="${y}" width="${w}" height="${h}" rx="30"/><rect class="b-tab" x="${x + 24}" y="${y - 12}" width="190" height="24" rx="6"/><text x="${x + 119}" y="${y + 4}" class="b-lbl" text-anchor="middle">${i.props.kind === 'full' ? 'Containment (full)' : 'Confinement (vented)'}</text>`;
    case 'hpi': return `<rect class="sym" x="${x - 16}" y="${y + 6}" width="18" height="32" rx="4"/><circle class="sym" cx="${cx}" cy="${cy}" r="18"/><path class="tri" d="M${cx - 7},${cy - 10} L${cx + 12},${cy} L${cx - 7},${cy + 10} Z"/>` + lbl('Safety injection', y + h + 14);
    case 'afw': return `<rect class="sym" x="${x - 16}" y="${y + 6}" width="18" height="32" rx="4"/><circle class="sym" cx="${cx}" cy="${cy}" r="18"/><path class="tri" d="M${cx - 7},${cy - 10} L${cx + 12},${cy} L${cx - 7},${cy + 10} Z"/>` + lbl('Aux. feed', y + h + 14);
    case 'ptank': return `<rect class="sym" x="${x}" y="${y}" width="${w}" height="${h}" rx="8"/><rect x="${x + 3}" y="${y + 20}" width="${w - 6}" height="${h - 23}" rx="5" class="water"/>` + lbl('Passive tank', y - 6);
    case 'edg': return `<rect class="sym" x="${x}" y="${y}" width="${w}" height="${h}" rx="6"/><text x="${cx}" y="${cy + 5}" class="b-lbl" text-anchor="middle">EDG</text>` + lbl('Diesel generator', y + h + 14);
  }
  return '';
}
function bPipePath(a, b) {
  const xm = Math.round((a[0] + b[0]) / 2);
  return `M${a[0]},${a[1]} H${xm} V${b[1]} H${b[0]}`;
}
function bPipeClass(p) {
  const T = TOPO, ka = bPortKind(p.a);
  if (ka === 's') return ['p-shaft', ''];
  const types = [p.a, p.b].map(r => bInst(r.split('.')[0]).type);
  if (types.some(t => t === 'hpi' || t === 'afw' || t === 'ptank')) return ['p-si thin', ''];
  if (T && T.pnet.has(p.a)) return ['', B_COOL_COL[(T.reactor && T.reactor.props.cool) || 'pwr']];
  if (T && T.wnet.has(p.a)) {
    // steam side: steam generator outlet, turbine inlet/exhaust, condenser inlet; everything else in the loop is liquid feedwater
    const steamy = [p.a, p.b].some(r => { const [id, pk] = r.split('.'), t = bInst(id).type; return (t === 'sg' && pk === 'sout') || t === 'turbine' || (t === 'cond' && pk === 'sin'); });
    return [steamy ? 'p-steam' : 'p-feed', ''];
  }
  if (T && T.cwnet.has(p.a)) return ['p-cw', ''];
  return ['b-loose', ''];
}
function bRender() {
  const svg = $('bSvg'); if (!svg) return;
  const sel = BUILD.sel, T = TOPO;
  let o = `<rect class="pid-bg" width="1000" height="600"/><rect class="pid-gridfill" width="1000" height="600"/>`;
  BUILD.insts.filter(i => BT[i.type].frame).forEach(i => { o += `<g class="b-inst${sel && sel.t === 'inst' && sel.id === i.id ? ' sel' : ''}" data-inst="${i.id}">${bSym(i)}</g>`; });
  const marks = [];
  BUILD.pipes.forEach((p, k) => {
    const a = bPortXY(p.a), b = bPortXY(p.b); if (!a || !b) return;
    const badMsg = T && T.badPipes && T.badPipes.get(k);
    const [cls0, col] = bPipeClass(p), cls = badMsg ? 'b-bad' : cls0, d = bPipePath(a, b), on = sel && sel.t === 'pipe' && sel.i === k;
    o += `<path class="pipe ${cls}${on ? ' b-psel' : ''}" d="${d}"${col && !badMsg ? ` style="stroke:${col}"` : ''}/>`;
    if (T && T.ok && !cls.includes('loose') && !cls.includes('shaft')) o += `<path class="flow bflow" d="${d}"/>`;
    o += `<path class="b-phit" data-pipe="${k}" d="${d}"><title>${badMsg ? 'Incompatible: ' + badMsg : 'Pipe: click to select, Delete to remove'}</title></path>`;
    if (badMsg) { const mx = Math.round((a[0] + b[0]) / 2), my = Math.round((a[1] + b[1]) / 2); marks.push(`<g class="b-mark" data-pipe="${k}"><circle cx="${mx}" cy="${my}" r="10"/><text x="${mx}" y="${my + 4.5}" text-anchor="middle">✕</text><title>Incompatible: ${badMsg}</title></g>`); }
  });
  BUILD.insts.filter(i => !BT[i.type].frame).forEach(i => {
    const d = BT[i.type], on = sel && sel.t === 'inst' && sel.id === i.id;
    const st = bCompStatus(i.id), iss = (T && T.issues && T.issues.get(i.id)) || [];
    const tip = iss.length ? iss.map(x => (x.sev === 'bad' ? 'Incompatible: ' : 'Disconnected: ') + x.msg).join('\n') : 'Connected and working';
    const bx = i.x + d.w + 2, by = i.y - 4;
    o += `<g class="b-inst${on ? ' sel' : ''} st-${st}" data-inst="${i.id}"><rect class="b-hit" x="${i.x - 6}" y="${i.y - 6}" width="${d.w + 12}" height="${d.h + 12}" rx="8"/>${bSym(i)}`
      + `<g class="b-badge ${st}"><circle cx="${bx}" cy="${by}" r="9"/><text x="${bx}" y="${by + 4}" text-anchor="middle">${st === 'ok' ? '✓' : st === 'warn' ? '!' : '✕'}</text><title>${d.name}\n${tip}</title></g></g>`;
    for (const [pk, pd] of Object.entries(d.ports)) {
      const ref = `${i.id}.${pk}`, ps = (T && T.portState && T.portState.get(ref)) || 'open';
      const state = ps === 'open' ? 'not connected' : ps === 'bad' ? 'incompatible connection' : 'connected';
      o += `<circle class="b-port${pd[4] === 's' ? ' shaft' : ''} ${ps === 'ok' ? 'used' : ps}" data-port="${ref}" cx="${i.x + pd[0]}" cy="${i.y + pd[1]}" r="7"><title>${d.name}: ${pd[3]} (${state})</title></circle>`;
    }
  });
  o += marks.join('');
  o += `<path id="bRubber" class="b-rubber" d=""/>`;
  if (!BUILD.insts.length) o += `<text x="500" y="290" class="b-empty" text-anchor="middle">Drag components here from the palette</text><text x="500" y="316" class="b-empty sub" text-anchor="middle">Start with a Reactor core, or load a template above</text>`;
  svg.innerHTML = o;
  bRenderSide();
  b3Refresh();
}
function bRenderSide() {
  const T = TOPO, sel = BUILD.sel;
  // connections checklist
  $('bConn').innerHTML = T ? T.items.map(x => `<li class="dzc ${x.ok ? 'pass' : 'fail'}"><span class="dzi">${x.ok ? '✓' : '✕'}</span><div><b>${x.label}</b></div></li>`).join('') : '';
  $('bStatus').textContent = !bReactor() ? 'No reactor yet' : T.ok ? 'Plant connected: every loop closed' : `${T.items.filter(x => !x.ok).length} connection step${T.items.filter(x => !x.ok).length > 1 ? 's' : ''} missing`;
  $('bStatus').className = 'dz-verdict ' + (T && T.ok ? 'ok' : 'warn');
  // component check: every component with a problem, worst first
  const comps = BUILD.insts.filter(i => BT[i.type].ports && Object.keys(BT[i.type].ports).length);
  const rank = { bad: 0, warn: 1, ok: 2 }, probs = comps.filter(i => bCompStatus(i.id) !== 'ok').sort((a, b) => rank[bCompStatus(a.id)] - rank[bCompStatus(b.id)]);
  const nOk = comps.length - probs.length, nBad = probs.filter(i => bCompStatus(i.id) === 'bad').length;
  $('bCompSum').textContent = comps.length ? `${nOk} OK · ${probs.length - nBad} disconnected · ${nBad} incompatible` : '';
  $('bComp').innerHTML = probs.map(i => {
    const st = bCompStatus(i.id), iss = TOPO.issues.get(i.id), first = iss.find(x => x.sev === 'bad') || iss[0];
    return `<li><button class="dzc ${st === 'bad' ? 'fail' : 'warn'} b-crow" data-sel="${i.id}"><span class="dzi">${st === 'bad' ? '✕' : '!'}</span><div><b>${BT[i.type].name} <span class="b-tagst">${st === 'bad' ? 'incompatible' : 'disconnected'}</span></b><p>${first.msg}</p></div></button></li>`;
  }).join('') || (comps.length ? '<li class="note">Every component is connected and compatible.</li>' : '<li class="note">No components yet.</li>');
  $('bComp').querySelectorAll('[data-sel]').forEach(b => b.onclick = () => { BUILD.sel = { t: 'inst', id: b.dataset.sel }; bRender(); });
  // selected component panel
  let h = '';
  if (sel && sel.t === 'inst' && bInst(sel.id)) {
    const i = bInst(sel.id), d = BT[i.type], st = bCompStatus(i.id), iss = (T && T.issues && T.issues.get(i.id)) || [];
    const ports = Object.entries(d.ports).map(([pk, pd]) => { const ps = (T && T.portState && T.portState.get(`${i.id}.${pk}`)) || 'open'; return `<li class="pst-${ps}">${pd[3]} <span class="b-pstate">${ps === 'open' ? 'not connected' : ps === 'bad' ? 'incompatible' : 'connected'}</span></li>`; }).join('');
    const stTxt = st === 'ok' ? '<span class="b-st ok">✓ Connected and compatible</span>' : st === 'bad' ? '<span class="b-st bad">✕ Incompatible connection</span>' : '<span class="b-st warn">! Disconnected</span>';
    h = `<div class="insp-tag">Selected component</div><div class="insp-name">${d.name}</div>${Object.keys(d.ports).length ? stTxt : ''}`
      + (iss.length ? `<ul class="b-issues">${iss.map(x => `<li class="${x.sev}">${x.msg}</li>`).join('')}</ul>` : '')
      + `<p>${d.desc}</p>${ports ? `<div class="insp-k">Ports</div><ul class="b-ports">${ports}</ul>` : ''}`;
    if (i.type === 'turbine') h += `<label class="ch-opt" for="bKind">Turbine type<select id="bKind"><option value="steam">Steam turbine (Rankine cycle)</option><option value="gas">Gas turbine (Brayton cycle)</option></select></label>`;
    if (i.type === 'cont') h += `<label class="ch-opt" for="bKind">Building type<select id="bKind"><option value="full">Full pressure-retaining containment</option><option value="confinement">Confinement building (vented)</option></select></label>`;
    if (i.type === 'reactor') h += `<p class="note">Fuel, moderator, coolant, pressure, temperature and control rods are in <b>Reactor core settings</b> below the canvas.</p>`;
    h += `<button class="btn" id="bDel">Delete component</button>`;
  } else if (sel && sel.t === 'pipe' && BUILD.pipes[sel.i]) {
    const p = BUILD.pipes[sel.i], badMsg = T && T.badPipes && T.badPipes.get(sel.i);
    const end = ref => { const [id, pk] = ref.split('.'), i = bInst(id); return `${BT[i.type].name} · ${BT[i.type].ports[pk][3]}`; };
    h = `<div class="insp-tag">Selected pipe</div><div class="insp-name">Pipe</div>${badMsg ? `<span class="b-st bad">✕ Incompatible</span><ul class="b-issues"><li class="bad">${badMsg}</li></ul>` : '<span class="b-st ok">✓ Compatible</span>'}`
      + `<ul class="b-ports"><li>From: ${end(p.a)}</li><li>To: ${end(p.b)}</li></ul><p>Its colour shows which loop it belongs to: reactor coolant, steam, feedwater, cooling water or a safety line. Grey dashed means it is not part of a working loop yet; red with a ✕ means it is incompatible.</p><button class="btn" id="bDel">Delete pipe</button>`;
  } else h = `<div class="insp-tag">How to build</div><ul class="b-how"><li><b>Add:</b> drag a component from the palette onto the canvas, or click it.</li><li><b>Connect:</b> drag from one port (the small circles) to another. Yellow ports are shafts.</li><li><b>Move:</b> drag a component. <b>Select</b> it to see what it does; press Delete to remove it.</li><li><b>Status badges:</b> <span class="b-st ok">✓</span> connected, <span class="b-st warn">!</span> disconnected (a port is empty or flow can’t get through), <span class="b-st bad">✕</span> incompatible (a pipe joins things that must not meet). Pulsing ports are empty.</li><li>Stuck? Press <b>What next?</b></li></ul>`;
  $('bSel').innerHTML = h;
  if ($('bKind')) { const i = bInst(sel.id); $('bKind').value = i.props.kind; $('bKind').onchange = () => { i.props.kind = $('bKind').value; bChanged(); }; }
  if ($('bDel')) $('bDel').onclick = bRemoveSel;
}
function bChanged() { bSave(); dzUpdate(); }
function bNextHint() {
  const T = TOPO;
  document.querySelectorAll('.b-pal-item.pulse').forEach(e => e.classList.remove('pulse'));
  // incompatible pipes come first: they make everything downstream misleading
  const miss = !T ? null : (T.items.find(x => x.id === 'compat' && !x.ok) || T.items.find(x => !x.ok));
  let txt;
  if (miss && miss.id === 'compat') { const k = [...T.badPipes.keys()][0]; BUILD.sel = { t: 'pipe', i: k }; bRender(); txt = `<b>Fix this first: an incompatible pipe</b> (now selected, in red). ${T.badPipes.get(k)} Press Delete to remove it, then reconnect.`; }
  else if (miss) { txt = `<b>Next step: ${miss.label.toLowerCase()}.</b> ${miss.hint}`; (miss.pal || []).forEach(t => { const el = document.querySelector(`.b-pal-item[data-type="${t}"]`); if (el) el.classList.add('pulse'); }); }
  else {
    const f = DZ_R && DZ_R.checks.find(c => c.st === 'fail'), w = DZ_R && DZ_R.checks.find(c => c.st === 'warn');
    if (f) txt = `<b>The plant is connected. Now fix: ${f.label.toLowerCase()}.</b> ${f.msg}`;
    else if (w) txt = `<b>Everything works. To improve it: ${w.label.toLowerCase()}.</b> ${w.msg}`;
    else txt = '<b>Nothing left to fix.</b> Every loop is closed and every check passes. Try a challenge, or a different kind of reactor.';
  }
  $('bHint').innerHTML = txt; $('bHint').hidden = false;
}

/* ---------- interaction ---------- */
function bPt(e) { const svg = $('bSvg'), pt = svg.createSVGPoint(); pt.x = e.clientX; pt.y = e.clientY; return pt.matrixTransform(svg.getScreenCTM().inverse()); }
function bWire() {
  const pal = $('bPal');
  pal.innerHTML = B_GROUPS.map(([g, t]) => `<div class="b-pal-g">${t}</div>` + Object.entries(BT).filter(([, d]) => d.group === g).map(([k, d]) => `<button class="b-pal-item" data-type="${k}" title="${d.desc.replace(/"/g, '&quot;')}">${bIcon(k)}<span>${d.name}</span></button>`).join('')).join('');
  // palette: pointer-based drag (works for mouse and touch); a plain click adds to a free spot
  pal.querySelectorAll('.b-pal-item').forEach(btn => {
    btn.addEventListener('pointerdown', e => {
      e.preventDefault();
      const type = btn.dataset.type, ghost = document.createElement('div');
      ghost.className = 'b-ghost'; ghost.textContent = BT[type].name; document.body.appendChild(ghost);
      const start = [e.clientX, e.clientY];
      const move = ev => { ghost.style.left = ev.clientX + 12 + 'px'; ghost.style.top = ev.clientY + 12 + 'px'; };
      const up = ev => {
        window.removeEventListener('pointermove', move); window.removeEventListener('pointerup', up); ghost.remove();
        const r = $('bSvg').getBoundingClientRect(), moved = Math.hypot(ev.clientX - start[0], ev.clientY - start[1]) > 6;
        let pt;
        if (moved && ev.clientX >= r.left && ev.clientX <= r.right && ev.clientY >= r.top && ev.clientY <= r.bottom) pt = bPt(ev);
        else if (!moved) pt = { x: 120 + ((BUILD.insts.length * 90) % 760), y: 120 + Math.floor(BUILD.insts.length / 9) * 120 % 380 };
        if (pt) { if (type === 'reactor' && bReactor()) { toast('This builder supports one reactor core. Delete the old one first.'); return; } const i = bAdd(type, pt.x, pt.y); BUILD.sel = { t: 'inst', id: i.id }; $('bHint').hidden = true; bChanged(); }
      };
      move(e); window.addEventListener('pointermove', move); window.addEventListener('pointerup', up);
    });
  });
  const svg = $('bSvg');
  svg.addEventListener('pointerdown', e => {
    const port = e.target.closest('[data-port]'), inst = e.target.closest('[data-inst]'), pipe = e.target.closest('[data-pipe]');
    const p = bPt(e);
    if (port) { BDRAG = { mode: 'wire', from: port.dataset.port }; svg.setPointerCapture(e.pointerId); }
    else if (inst) { const i = bInst(inst.dataset.inst); BUILD.sel = { t: 'inst', id: i.id }; BDRAG = { mode: 'move', id: i.id, dx: p.x - i.x, dy: p.y - i.y, moved: false }; svg.setPointerCapture(e.pointerId); bRender(); }
    else if (pipe) { BUILD.sel = { t: 'pipe', i: +pipe.dataset.pipe }; bRender(); }
    else { BUILD.sel = null; bRender(); }
  });
  svg.addEventListener('pointermove', e => {
    if (!BDRAG) return;
    const p = bPt(e);
    if (BDRAG.mode === 'wire') { const a = bPortXY(BDRAG.from); $('bRubber').setAttribute('d', `M${a[0]},${a[1]} L${p.x},${p.y}`); }
    else { const i = bInst(BDRAG.id), d = BT[i.type]; const nx = clamp(Math.round((p.x - BDRAG.dx) / 10) * 10, 0, 1000 - d.w), ny = clamp(Math.round((p.y - BDRAG.dy) / 10) * 10, 14, 600 - d.h); if (nx !== i.x || ny !== i.y) { i.x = nx; i.y = ny; BDRAG.moved = true; TOPO = bTopo(); bRender(); } }
  });
  const end = e => {
    if (!BDRAG) return;
    const g = BDRAG; BDRAG = null;
    if (g.mode === 'wire') {
      const el = document.elementFromPoint(e.clientX, e.clientY), port = el && el.closest && el.closest('[data-port]');
      if (port) { const err = bConnect(g.from, port.dataset.port); if (err) toast(err); else { $('bHint').hidden = true; bChanged(); return; } }
      bRender();
    } else if (g.moved) bChanged();
  };
  svg.addEventListener('pointerup', end); svg.addEventListener('pointercancel', end);
  document.addEventListener('keydown', e => {
    if ($('dzView').hidden || MODE !== 'build' || !BUILD.sel) return;
    if (/input|select|textarea/i.test(e.target.tagName)) return;
    if (e.key === 'Delete' || e.key === 'Backspace') { e.preventDefault(); bRemoveSel(); }
  });
  $('bNext').onclick = bNextHint;
  $('bTpl').innerHTML = `<option value="">Load a layout…</option><option value="empty">Empty canvas</option>` + Object.keys(B_PRESET_LAYOUT).map(k => `<option value="${k}">${DZ_PRESETS[k].label}</option>`).join('');
  $('bTpl').onchange = () => { const k = $('bTpl').value; $('bTpl').value = ''; if (!k) return; if (k === 'empty') { bTemplate('empty'); bChanged(); } else bLoadPreset(k); $('bHint').hidden = true; };
  $('dzModeBuild').onclick = () => bSetMode('build');
  $('dzModeQuick').onclick = () => bSetMode('quick');
}
function bIcon(k) {
  const icons = {
    reactor: '<rect x="12" y="3" width="20" height="28" rx="9" class="sym"/><rect x="16" y="14" width="12" height="12" fill="#2a5d8a"/>',
    pzr: '<rect x="16" y="3" width="12" height="28" rx="6" class="sym"/><rect x="18" y="16" width="8" height="13" rx="3" class="water"/>',
    pump: '<circle cx="22" cy="17" r="11" class="sym"/><path class="tri" d="M18,11 L29,17 L18,23 Z"/>',
    sg: '<rect x="13" y="2" width="18" height="30" rx="8" class="sym"/><path class="tube" d="M17,28 V16 A5,5 0 0 1 27,16 V28"/>',
    valve: '<path class="sym vbody" fill-opacity=".12" d="M10,10 L34,24 L34,10 L10,24 Z"/>',
    turbine: '<path class="sym" d="M8,13 L36,5 L36,29 L8,21 Z"/>',
    gen: '<circle cx="22" cy="17" r="12" class="sym"/><text x="22" y="21" class="b-ico-t" text-anchor="middle">G</text>',
    cond: '<rect x="6" y="7" width="32" height="20" rx="4" class="sym"/><line class="ctube" x1="10" y1="14" x2="34" y2="14"/><line class="ctube" x1="10" y1="20" x2="34" y2="20"/>',
    tower: '<path class="sym" d="M10,31 Q17,17 13,3 L31,3 Q27,17 34,31 Z"/>',
    cont: '<rect x="4" y="4" width="36" height="26" rx="8" class="b-frame full"/>',
    hpi: '<rect x="5" y="9" width="8" height="16" rx="2" class="sym"/><circle cx="25" cy="17" r="10" class="sym"/><path class="tri" d="M21,11 L31,17 L21,23 Z"/>',
    afw: '<rect x="5" y="9" width="8" height="16" rx="2" class="sym"/><circle cx="25" cy="17" r="10" class="sym"/><path class="tri" d="M21,11 L31,17 L21,23 Z"/>',
    ptank: '<rect x="10" y="4" width="24" height="26" rx="4" class="sym"/><rect x="12" y="12" width="20" height="16" rx="3" class="water"/>',
    edg: '<rect x="6" y="9" width="32" height="18" rx="3" class="sym"/><text x="22" y="22" class="b-ico-t" text-anchor="middle" style="font-size:9px">EDG</text>'
  };
  return `<svg viewBox="0 0 44 34" aria-hidden="true">${icons[k] || ''}</svg>`;
}
function bSetMode(m) {
  MODE = m; bSave();
  $('dzModeBuild').setAttribute('aria-pressed', String(m === 'build')); $('dzModeQuick').setAttribute('aria-pressed', String(m === 'quick'));
  $('bCard').hidden = m !== 'build';
  if (m === 'build' && !bReactor() && !BUILD.insts.length) bLoadPreset('pwr');
  if (m === 'quick' && bReactor()) DZ = Object.assign({}, DZ);   // keep the current reactor settings in quick mode
  dzUpdate();
}

/* =====================================================================
   3D views: the simulator plant, the reactor designer and the plant
   builder as orbitable 3D models (Three.js r128, loaded on first use).
   ===================================================================== */
let THREE_P = null;
function load3D() {
  if (window.THREE) return Promise.resolve(window.THREE);
  if (!THREE_P) THREE_P = new Promise((res, rej) => {
    const s = document.createElement('script');
    s.src = 'https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js';
    s.onload = () => window.THREE ? res(window.THREE) : rej(new Error('3D engine missing'));
    s.onerror = () => { THREE_P = null; s.remove(); rej(new Error('3D engine failed to load')); };
    document.head.appendChild(s);
  });
  return THREE_P;
}
const C3 = { hot: 0xee6a3a, cold: 0x3d8fd9, steam: 0xc9d5de, feed: 0x43bfae, cw: 0x74ad5b, si: 0xa98de0, elec: 0xf2d24b, steel: 0x8b99a5, dark: 0x3b4853, concrete: 0x76808a, water: 0x2a6fa8, accent: 0xf2b440, bad: 0xff5d52, good: 0x57c98b, warn: 0xf2b440, grey: 0x5e6d79 };
const V3KEY = 'pwr-view3d-v1';
let V3PREF = {}; try { V3PREF = JSON.parse(localStorage.getItem(V3KEY) || '{}') || {}; } catch (e) { }
function v3Pref(k, v) { V3PREF[k] = v; try { localStorage.setItem(V3KEY, JSON.stringify(V3PREF)); } catch (e) { } }

/* ---------- small geometry helpers ---------- */
function m3(color, o) { return new THREE.MeshStandardMaterial(Object.assign({ color, roughness: 0.55, metalness: 0.3 }, o || {})); }
function glass3(color, op) { return m3(color, { transparent: true, opacity: op == null ? 0.2 : op, depthWrite: false, side: THREE.DoubleSide, roughness: 0.35, metalness: 0.1 }); }
function mesh3(geo, mat, x, y, z) {
  const m = new THREE.Mesh(geo, mat); m.position.set(x || 0, y || 0, z || 0);
  m.castShadow = !mat.transparent; m.receiveShadow = true; return m;
}
function grp3(x, y, z) { const g = new THREE.Group(); g.position.set(x || 0, y || 0, z || 0); return g; }
// vertical capsule: cylinder of length h with hemispherical heads, centred on y = 0
function capsule3(r, h, mat, seg) {
  seg = seg || 32; const g = new THREE.Group();
  g.add(mesh3(new THREE.CylinderGeometry(r, r, h, seg, 1, true), mat));
  g.add(mesh3(new THREE.SphereGeometry(r, seg, 12, 0, Math.PI * 2, 0, Math.PI / 2), mat, 0, h / 2, 0));
  g.add(mesh3(new THREE.SphereGeometry(r, seg, 12, 0, Math.PI * 2, Math.PI / 2, Math.PI / 2), mat, 0, -h / 2, 0));
  return g;
}
function cylX3(r, len, mat, x, y, z, seg) { const m = mesh3(new THREE.CylinderGeometry(r, r, len, seg || 28), mat, x, y, z); m.rotation.z = Math.PI / 2; return m; }
function box3(w, h, d, mat, x, y, z) { return mesh3(new THREE.BoxGeometry(w, h, d), mat, x, y, z); }
function at3(o, x, y, z) { o.position.set(x, y, z); return o; }
function lerpHex(a, b, t) { const A = new THREE.Color(a), B = new THREE.Color(b); return A.lerp(B, clamp(t, 0, 1)); }
// polyline with rounded corners → a curve for a tube
function path3(pts, rr) {
  const P = pts.map(p => new THREE.Vector3(p[0], p[1], p[2])), cp = new THREE.CurvePath();
  let cur = P[0].clone();
  for (let i = 1; i < P.length; i++) {
    const b = P[i];
    if (i < P.length - 1) {
      const d1 = b.clone().sub(P[i - 1]), d2 = P[i + 1].clone().sub(b), r = Math.min(rr, d1.length() / 2, d2.length() / 2);
      if (r < 0.02 || d1.clone().normalize().dot(d2.clone().normalize()) > 0.999) continue;
      const p1 = b.clone().sub(d1.normalize().multiplyScalar(r)), p2 = b.clone().add(d2.normalize().multiplyScalar(r));
      if (cur.distanceTo(p1) > 1e-3) cp.add(new THREE.LineCurve3(cur, p1));
      cp.add(new THREE.QuadraticBezierCurve3(p1, b.clone(), p2)); cur = p2;
    } else if (cur.distanceTo(b) > 1e-3) cp.add(new THREE.LineCurve3(cur, b.clone()));
  }
  return cp;
}
// a pipe with moving "flow beads" that slide along it
let BEAD_GEO = null;
function pipe3(parent, pts, o) {
  const curve = path3(pts, o.bend != null ? o.bend : Math.max(o.r * 2.5, 0.6)), len = curve.getLength();
  const mat = o.ghost ? m3(o.color, { transparent: true, opacity: 0.5, depthWrite: false }) : m3(o.color, { roughness: 0.45, metalness: 0.35 });
  const tube = mesh3(new THREE.TubeGeometry(curve, Math.max(8, Math.ceil(len * 2.5)), o.r, 12, false), mat);
  const g = new THREE.Group(); g.add(tube); parent.add(g);
  const p = { g, tube, mat, curve, len, off: Math.random(), v: 0, o };
  if (o.flow !== false) {
    if (!BEAD_GEO) BEAD_GEO = new THREE.SphereGeometry(1, 10, 8);
    const n = Math.max(2, Math.round(len / (o.gap || 2.4)));
    const pm = new THREE.InstancedMesh(BEAD_GEO, new THREE.MeshBasicMaterial({ color: o.bead || new THREE.Color(o.color).lerp(new THREE.Color(0xffffff), 0.35) }), n);
    pm.frustumCulled = false; pm.userData.noHi = true; g.add(pm); p.pm = pm; p.n = n;
  }
  return p;
}
const V3_DUMMY = { o: null };
function pipeTick(p, dt, v) {
  if (!p.pm) return;
  p.pm.visible = v > 0.005; if (!p.pm.visible) return;
  if (!RM) p.off = (p.off + dt * (p.o.speed || 7) * Math.min(1.4, v) / p.len) % 1;
  const D = V3_DUMMY.o || (V3_DUMMY.o = new THREE.Object3D()), r = p.o.r * 1.22 * (0.75 + 0.25 * Math.min(1, v));
  for (let i = 0; i < p.n; i++) {
    const t = (i / p.n + p.off) % 1; D.position.copy(p.curve.getPointAt(t)); D.scale.setScalar(r); D.updateMatrix(); p.pm.setMatrixAt(i, D.matrix);
  }
  p.pm.instanceMatrix.needsUpdate = true;
}
// valve: two cones meeting at the seat, stem and actuator; colour shows open (green) → shut (red)
function valve3(parent, x, y, z, axis, r, act) {
  const g = grp3(x, y, z), mat = m3(C3.good, { metalness: 0.2, roughness: 0.5 }), body = new THREE.Group();
  const cg = new THREE.ConeGeometry(r * 1.6, r * 2.2, 18);
  const c1 = mesh3(cg, mat, 0, r * 1.1, 0); c1.rotation.x = Math.PI; const c2 = mesh3(cg, mat, 0, -r * 1.1, 0);
  body.add(c1, c2);
  if (axis === 'x') body.rotation.z = Math.PI / 2; else if (axis === 'z') body.rotation.x = Math.PI / 2;
  g.add(body);
  const up = axis === 'y' ? new THREE.Vector3(1, 0, 0) : new THREE.Vector3(0, 1, 0), am = m3(C3.dark);
  const stem = mesh3(new THREE.CylinderGeometry(r * 0.18, r * 0.18, r * 2.6, 8), am); stem.position.copy(up.clone().multiplyScalar(r * 1.3)); if (axis === 'y') stem.rotation.z = Math.PI / 2; g.add(stem);
  const top = up.clone().multiplyScalar(r * 2.8);
  if (act === 'wheel') { const w = mesh3(new THREE.TorusGeometry(r * 1.1, r * 0.14, 8, 24), am); w.position.copy(top); if (axis !== 'y') w.rotation.x = Math.PI / 2; else w.rotation.y = Math.PI / 2; g.add(w); }
  else if (act === 'spring') { const s = mesh3(new THREE.CylinderGeometry(r * 0.7, r * 0.7, r * 2, 14), am); s.position.copy(up.clone().multiplyScalar(r * 3)); if (axis === 'y') s.rotation.z = Math.PI / 2; g.add(s); }
  else { const a = mesh3(new THREE.SphereGeometry(r * 1.15, 18, 10, 0, Math.PI * 2, 0, Math.PI / 2), m3(0x4c5a66)); a.position.copy(top); if (axis === 'y') a.rotation.z = -Math.PI / 2; g.add(a); }
  parent.add(g);
  c1.userData.noHi = c2.userData.noHi = true;
  return { g, set(f) { mat.color.copy(lerpHex(C3.bad, C3.good, f)); mat.emissive.copy(lerpHex(C3.bad, C3.good, f)).multiplyScalar(0.18); } };
}
// centrifugal pump: volute, motor and a spinning cooling fan on top
function pump3(parent, x, y, z, s, col) {
  const g = grp3(x, y, z); s = s || 1;
  g.add(mesh3(new THREE.CylinderGeometry(0.9 * s, 0.9 * s, 0.9 * s, 24), m3(col || C3.steel), 0, 0, 0));
  g.add(mesh3(new THREE.CylinderGeometry(0.55 * s, 0.62 * s, 1.5 * s, 20), m3(0x55636f), 0, 1.2 * s, 0));
  const fan = new THREE.Group(); fan.position.y = 2.0 * s;
  for (let k = 0; k < 4; k++) { const b = box3(0.9 * s, 0.06 * s, 0.18 * s, m3(C3.accent, { metalness: 0.1 }), 0, 0, 0); b.rotation.y = k * Math.PI / 4; fan.add(b); }
  g.add(fan); parent.add(g);
  return { g, fan, ang: 0 };
}
function spin3(p, dt, rate) { if (!RM) { p.ang += dt * rate; p.fan.rotation.y = p.ang; } }
// cooling tower: a hyperboloid shell (lathe), with a basin
function tower3(parent, x, z, H, R) {
  const g = grp3(x, 0, z), pts = [];
  for (let i = 0; i <= 24; i++) { const y = H * i / 24, th = H * 0.76, r = y < th ? R * (0.56 + 0.44 * Math.pow((th - y) / th, 2)) : R * (0.56 + 0.08 * Math.pow((y - th) / (H - th), 2)); pts.push(new THREE.Vector2(r, y)); }
  const shell = mesh3(new THREE.LatheGeometry(pts, 48), m3(0x8a939b, { side: THREE.DoubleSide, roughness: 0.9, metalness: 0 }));
  g.add(shell);
  g.add(mesh3(new THREE.CylinderGeometry(R * 1.04, R * 1.04, 0.6, 48), m3(0x2c5a7a, { roughness: 0.2 }), 0, 0.3, 0));
  parent.add(g); return g;
}
// rising steam puffs
function plume3(parent, n, color) {
  const g = new THREE.Group(), puffs = [], geo = new THREE.SphereGeometry(1, 12, 10);
  for (let i = 0; i < n; i++) { const m = new THREE.Mesh(geo, new THREE.MeshBasicMaterial({ color: color || 0xe6eef3, transparent: true, opacity: 0, depthWrite: false })); m.userData.noHi = true; g.add(m); puffs.push({ m, ph: i / n }); }
  parent.add(g);
  return { g, puffs };
}
function plumeTick(pl, dt, k, o) {
  for (const p of pl.puffs) {
    if (!RM) p.ph = (p.ph + dt * o.speed) % 1;
    const t = p.ph;
    p.m.position.set(o.x + t * o.drift + Math.sin(t * 7 + p.ph * 13) * o.wob, o.y + t * o.rise, o.z + Math.cos(t * 5) * o.wob);
    p.m.scale.setScalar(o.r0 + t * o.grow); p.m.material.opacity = (1 - t) * o.op * k;
    p.m.visible = k > 0.01;
  }
}
// containment: cylinder wall with a hemispherical dome
function contain3(parent, x, z, R, H, mat) {
  const g = grp3(x, 0, z);
  g.add(mesh3(new THREE.CylinderGeometry(R, R, H, 64, 1, true), mat, 0, H / 2, 0));
  g.add(mesh3(new THREE.SphereGeometry(R, 64, 20, 0, Math.PI * 2, 0, Math.PI / 2), mat, 0, H, 0));
  const ring = mesh3(new THREE.CylinderGeometry(R + 0.6, R + 0.6, 0.8, 64), m3(0x4d5862, { roughness: 0.95, metalness: 0 }), 0, 0.4, 0);
  g.add(ring); parent.add(g); return g;
}
// steam turbine on an x-axis shaft: a see-through casing with a spinning bladed rotor
function turbine3(parent, x0, x1, y, z, r0, r1, col, stages) {
  const g = grp3(0, 0, 0), L = x1 - x0, cx = (x0 + x1) / 2;
  const pts = [new THREE.Vector2(0, -L / 2), new THREE.Vector2(r0 * 1.12, -L / 2), new THREE.Vector2(r1 * 1.12, L / 2), new THREE.Vector2(0, L / 2)];
  const casing = mesh3(new THREE.LatheGeometry(pts, 40), glass3(col || 0x9fb0bd, 0.28), cx, y, z); casing.rotation.z = -Math.PI / 2; g.add(casing);
  const rotor = grp3(cx, y, z); rotor.rotation.order = 'ZYX'; rotor.rotation.z = -Math.PI / 2;
  stages = stages || 6;
  const bm = m3(0xd9dfe4, { metalness: 0.6, roughness: 0.35 }), dm = m3(0x6c7a86, { metalness: 0.5 });
  rotor.add(mesh3(new THREE.CylinderGeometry(0.32, 0.32, L, 12), dm));
  const nb = 14, blade = new THREE.BoxGeometry(0.12, 0.35, 1), im = new THREE.InstancedMesh(blade, bm, stages * nb), D = new THREE.Object3D();
  let k = 0;
  for (let s = 0; s < stages; s++) {
    const t = (s + 0.5) / stages, yy = -L / 2 + t * L, rr = r0 + (r1 - r0) * t, hub = Math.max(0.5, rr * 0.45);
    rotor.add(mesh3(new THREE.CylinderGeometry(hub, hub, 0.35, 20), dm, 0, yy, 0));
    for (let b = 0; b < nb; b++) {
      const a = b / nb * Math.PI * 2, rm = (hub + rr) / 2;
      D.position.set(Math.cos(a) * rm, yy, Math.sin(a) * rm); D.rotation.set(0, Math.PI / 2 - a, 0); D.rotateZ(0.6); D.scale.set(1, 1, rr - hub); D.updateMatrix(); im.setMatrixAt(k++, D.matrix);
    }
  }
  im.castShadow = true; rotor.add(im); g.add(rotor); parent.add(g);
  return { g, rotor, casing };
}

/* ---------- the viewer: camera, orbit/pan/zoom, picking, labels ---------- */
class View3D {
  constructor(host, o) {
    const T = THREE; this.o = o; this.host = host;
    const R = this.R = new T.WebGLRenderer({ antialias: true });
    R.setPixelRatio(Math.min(2, window.devicePixelRatio || 1));
    R.shadowMap.enabled = true; R.shadowMap.type = T.PCFSoftShadowMap;
    this.cv = R.domElement; this.cv.className = 'v3-cv'; host.prepend(this.cv);
    this.lay = document.createElement('div'); this.lay.className = 'v3-lay'; host.appendChild(this.lay);
    this.tip = document.createElement('div'); this.tip.className = 'v3-tip'; this.tip.hidden = true; host.appendChild(this.tip);
    const sc = this.scene = new T.Scene(); sc.background = new T.Color(0x0f161c); sc.fog = new T.Fog(0x0f161c, o.fog[0], o.fog[1]);
    this.cam = new T.PerspectiveCamera(36, 1, 0.5, 3000);
    sc.add(new T.HemisphereLight(0xd3e2ee, 0x1a2229, 0.8));
    const c = o.center, sun = new T.DirectionalLight(0xfff3e2, 0.85);
    sun.position.set(c[0] + 70, 140, c[2] + 90); sun.target.position.set(c[0], 0, c[2]);
    sun.castShadow = true; sun.shadow.mapSize.set(2048, 2048); sun.shadow.bias = -0.0006;
    const sh = sun.shadow.camera, e = o.extent; sh.left = -e; sh.right = e; sh.top = e; sh.bottom = -e; sh.near = 10; sh.far = 500;
    sc.add(sun, sun.target);
    const gs = o.ground;
    const ground = new T.Mesh(new T.PlaneGeometry(gs, gs), new T.MeshStandardMaterial({ color: 0x141c22, roughness: 1, metalness: 0 }));
    ground.rotation.x = -Math.PI / 2; ground.position.set(c[0], 0, c[2]); ground.receiveShadow = true; sc.add(ground);
    const grid = new T.GridHelper(gs, Math.round(gs / 5), 0x26333d, 0x1b252d); grid.position.set(c[0], 0.03, c[2]); sc.add(grid);
    this.root = new T.Group(); sc.add(this.root);
    this.rc = new T.Raycaster();
    this.home = { t: o.target.slice(), r: o.dist, th: o.theta, ph: o.phi };
    this.picks = []; this.labels = []; this.hl = []; this.hlKey = null; this.showLabels = true;
    this.reset(); this._wire();
    this.ro = new ResizeObserver(() => this.resize()); this.ro.observe(host); this.resize();
  }
  reset() { const h = this.home, a = this.W && this.H ? this.W / this.H : 1.6; this.tgt = new THREE.Vector3(h.t[0], h.t[1], h.t[2]); this.r = clamp(h.r * Math.max(1, Math.pow(1.6 / a, 0.7)), this.o.minDist, this.o.maxDist); this.th = h.th; this.ph = h.ph; this.fly = null; this.moved = false; }
  resize() { const w = this.host.clientWidth, h = this.host.clientHeight; if (!w || !h) return; this.R.setSize(w, h, false); this.cam.aspect = w / h; this.cam.updateProjectionMatrix(); this.W = w; this.H = h; if (!this.moved) this.reset(); }
  _pan(dx, dy) {
    const s = this.r * 0.0017, th = this.th;
    this.tgt.x += (-Math.cos(th) * dx - Math.sin(th) * dy) * s;
    this.tgt.z += (Math.sin(th) * dx - Math.cos(th) * dy) * s;
    const b = this.o.bounds; this.tgt.x = clamp(this.tgt.x, b[0], b[1]); this.tgt.z = clamp(this.tgt.z, b[2], b[3]);
  }
  _wire() {
    const cv = this.cv, pts = new Map(); let mode = null, moved = 0, pinch0 = 1, r0 = 0, mid = null, lastHover = 0;
    cv.addEventListener('contextmenu', e => e.preventDefault());
    cv.addEventListener('pointerdown', e => {
      try { cv.setPointerCapture(e.pointerId); } catch (err) { }
      pts.set(e.pointerId, [e.clientX, e.clientY]); this.fly = null; this.tip.hidden = true; this.moved = true;
      if (pts.size === 1) { moved = 0; mode = (e.button === 2 || e.button === 1 || e.shiftKey) ? 'pan' : 'rot'; }
      else if (pts.size === 2) { const [a, b] = [...pts.values()]; mode = 'pinch'; pinch0 = Math.max(1, Math.hypot(a[0] - b[0], a[1] - b[1])); r0 = this.r; mid = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2]; }
    });
    cv.addEventListener('pointermove', e => {
      if (!pts.has(e.pointerId)) { const now = performance.now(); if (now - lastHover > 60) { lastHover = now; this._hover(e); } return; }
      const p = pts.get(e.pointerId), dx = e.clientX - p[0], dy = e.clientY - p[1];
      pts.set(e.pointerId, [e.clientX, e.clientY]); moved += Math.abs(dx) + Math.abs(dy);
      if (mode === 'rot') { this.th -= dx * 0.0065; this.ph = clamp(this.ph - dy * 0.0065, 0.12, 1.5); }
      else if (mode === 'pan') this._pan(dx, dy);
      else if (mode === 'pinch' && pts.size === 2) {
        const [a, b] = [...pts.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]), m = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2];
        this.r = clamp(r0 * pinch0 / Math.max(d, 1), this.o.minDist, this.o.maxDist); this._pan(m[0] - mid[0], m[1] - mid[1]); mid = m;
      }
    });
    const up = e => {
      if (!pts.has(e.pointerId)) return; pts.delete(e.pointerId);
      if (!pts.size) { if (moved < 6 && mode !== 'pinch' && e.type === 'pointerup') this._click(e); mode = null; }
      else { mode = 'rot'; moved = 99; }
    };
    cv.addEventListener('pointerup', up); cv.addEventListener('pointercancel', up);
    cv.addEventListener('pointerleave', () => { this.tip.hidden = true; cv.style.cursor = ''; });
    cv.addEventListener('wheel', e => { e.preventDefault(); this.fly = null; this.moved = true; this.r = clamp(this.r * Math.exp(e.deltaY * 0.0012), this.o.minDist, this.o.maxDist); }, { passive: false });
    cv.addEventListener('dblclick', e => {
      const h = this._ray(e); if (!h) return;
      const b = new THREE.Box3().setFromObject(h.obj), cen = b.getCenter(new THREE.Vector3()), sz = b.getSize(new THREE.Vector3()).length();
      this.fly = { t: cen, r: clamp(sz * 2.4, this.o.minDist, this.o.maxDist) };
    });
  }
  _ray(e) {
    const r = this.cv.getBoundingClientRect();
    const v = new THREE.Vector2(((e.clientX - r.left) / r.width) * 2 - 1, -((e.clientY - r.top) / r.height) * 2 + 1);
    this.rc.setFromCamera(v, this.cam);
    const hits = this.rc.intersectObjects(this.picks, true);
    for (const h of hits) { let o = h.object; while (o && !o.userData.pick) o = o.parent; if (o) return { key: o.userData.pick, obj: o, tip: o.userData.tip }; }
    return null;
  }
  _hover(e) {
    const h = this._ray(e); this.cv.style.cursor = h ? 'pointer' : 'grab';
    if (!h || !h.tip) { this.tip.hidden = true; return; }
    const r = this.host.getBoundingClientRect();
    this.tip.innerHTML = typeof h.tip === 'function' ? h.tip() : h.tip; this.tip.hidden = false;
    const x = clamp(e.clientX - r.left + 14, 4, r.width - this.tip.offsetWidth - 4), y = clamp(e.clientY - r.top + 14, 4, r.height - this.tip.offsetHeight - 4);
    this.tip.style.transform = `translate(${x}px,${y}px)`;
  }
  _click(e) { const h = this._ray(e); if (this.o.onPick) this.o.onPick(h ? h.key : null, h); }
  pick(obj, key, tip) { obj.userData.pick = key; obj.userData.tip = tip; this.picks.push(obj); return obj; }
  label(anchor, html, cls, dy) {
    const el = document.createElement('div'); el.className = 'v3-lbl' + (cls ? ' ' + cls : ''); el.innerHTML = html; this.lay.appendChild(el);
    const L = { el, a: anchor, dy: dy || 0 }; this.labels.push(L); return L;
  }
  highlight(key) {
    if (key === this.hlKey) return;
    for (const [mat, e] of this.hl) mat.emissive.setHex(e);
    this.hl = []; this.hlKey = key; if (!key) return;
    const seen = new Set();
    for (const p of this.picks) if (p.userData.pick === key) p.traverse(m => {
      if (!m.isMesh || m.userData.noHi || !m.material || !m.material.emissive || seen.has(m.material)) return;
      seen.add(m.material); this.hl.push([m.material, m.material.emissive.getHex()]); m.material.emissive.setHex(0x553a0e);
    });
  }
  clear() {
    this.highlight(null);
    this.root.traverse(o => { if (o.geometry && o.geometry !== BEAD_GEO) o.geometry.dispose(); if (o.material) [].concat(o.material).forEach(m => m.dispose()); });
    this.root.clear(); this.picks = []; this.labels.forEach(l => l.el.remove()); this.labels = []; this.hlKey = null;
  }
  visible() { if (!this.host.getClientRects().length) return false; const r = this.host.getBoundingClientRect(); return r.width > 0 && r.bottom > 0 && r.top < innerHeight; }
  render(dt) {
    if (this.fly) {
      const k = 1 - Math.exp(-dt * 5); this.tgt.lerp(this.fly.t, k); this.r += (this.fly.r - this.r) * k;
      if (this.tgt.distanceTo(this.fly.t) < 0.05 && Math.abs(this.r - this.fly.r) < 0.05) this.fly = null;
    }
    const sp = Math.sin(this.ph), c = this.cam;
    c.position.set(this.tgt.x + this.r * sp * Math.sin(this.th), Math.max(0.8, this.tgt.y + this.r * Math.cos(this.ph)), this.tgt.z + this.r * sp * Math.cos(this.th));
    c.lookAt(this.tgt);
    this.R.render(this.scene, c);
    const v = new THREE.Vector3();
    this.lay.hidden = !this.showLabels;
    if (this.showLabels) for (const L of this.labels) {
      if (L.hide || (L.minor && this.r > (this.o.minorAt || 1e9))) { L.el.style.display = 'none'; continue; }
      if (L.a.isObject3D) L.a.getWorldPosition(v); else v.copy(L.a);
      v.y += L.dy; v.project(c);
      if (v.z > 1 || Math.abs(v.x) > 1.1 || Math.abs(v.y) > 1.1) { L.el.style.display = 'none'; continue; }
      L.el.style.display = ''; L.el.style.transform = `translate(${((v.x + 1) / 2 * this.W).toFixed(1)}px,${((1 - v.y) / 2 * this.H).toFixed(1)}px) translate(-50%,-100%)`;
    }
  }
}
// toolbar + help overlay shared by all three views
function v3Chrome(host, extra) {
  const bar = document.createElement('div'); bar.className = 'v3-bar';
  bar.innerHTML = `<button class="btn ghost v3-b" data-a="reset" title="Back to the starting view">Reset view</button>`
    + `<button class="btn ghost toggle v3-b" data-a="labels" aria-pressed="true">Labels</button>`
    + (extra || '')
    + `<button class="btn ghost toggle v3-b" data-a="max" aria-pressed="false" title="Fill the window (Esc to exit)">Expand</button>`;
  const help = document.createElement('div'); help.className = 'v3-help';
  help.textContent = matchMedia('(pointer: coarse)').matches ? 'Drag to orbit · pinch to zoom · two fingers to pan · tap a part to inspect it' : 'Drag to orbit · right-drag or Shift-drag to pan · scroll to zoom · click a part to inspect it, double-click to fly to it';
  const msg = document.createElement('div'); msg.className = 'v3-msg'; msg.textContent = 'Loading the 3D engine…';
  host.append(bar, help, msg);
  return { bar, help, msg };
}
function v3WireBar(host, view, on) {
  host.querySelectorAll('.v3-b').forEach(b => b.onclick = () => {
    const a = b.dataset.a;
    if (a === 'reset') view.reset();
    else if (a === 'labels') { view.showLabels = !view.showLabels; b.setAttribute('aria-pressed', String(view.showLabels)); }
    else if (a === 'max') { const m = !host.classList.contains('v3-max'); host.classList.toggle('v3-max', m); b.setAttribute('aria-pressed', String(m)); document.body.classList.toggle('v3-lock', m); }
    else if (on) on(a, b);
  });
}
addEventListener('keydown', e => {
  if (e.key !== 'Escape') return;
  document.querySelectorAll('.v3-host.v3-max').forEach(h => { h.classList.remove('v3-max'); const b = h.querySelector('[data-a="max"]'); if (b) b.setAttribute('aria-pressed', 'false'); });
  document.body.classList.remove('v3-lock');
});
// start a view in a host element, once Three.js is loaded
function v3Start(host, opts, build, extraBtns, onBtn) {
  const ch = v3Chrome(host, extraBtns), st = { view: null, ready: false, failed: false };
  if (opts.help) ch.help.textContent = opts.help;
  load3D().then(() => {
    try {
      st.view = new View3D(host, opts); v3WireBar(host, st.view, onBtn); build(st.view); ch.msg.remove(); st.ready = true;
    } catch (err) { st.failed = true; ch.msg.textContent = 'Your browser could not start 3D graphics (WebGL). The 2D view still works.'; console.error(err); }
  }).catch(() => { st.failed = true; ch.msg.innerHTML = 'The 3D engine could not be downloaded. Check your internet connection, then switch to 2D and back to try again.'; THREE_P = null; });
  return st;
}

/* =====================================================================
   Simulator: the whole plant in 3D, driven live by the simulation
   ===================================================================== */
let SIM3 = null, PIDVIEW = V3PREF.sim === '3d' ? '3d' : '2d';
function setPidView(v) {
  PIDVIEW = v; v3Pref('sim', v);
  $('pv2d').setAttribute('aria-pressed', String(v === '2d')); $('pv3d').setAttribute('aria-pressed', String(v === '3d'));
  document.querySelector('#pidCard .pid-scroll').hidden = v === '3d';
  $('btnLegend').hidden = v === '3d'; if (v === '3d') $('legend').hidden = true;
  $('pid3d').hidden = v !== '3d';
  $('pidEyebrow').textContent = v === '3d' ? '3D model of the plant · live' : 'Piping & instrumentation diagram · live';
  if (v === '3d' && !SIM3) SIM3 = v3Start($('pid3d'), {
    center: [45, 0, 0], extent: 95, ground: 420, fog: [170, 420], target: [42, 10, 2], dist: 150, theta: -0.42, phi: 1.08,
    minDist: 12, maxDist: 320, bounds: [-40, 130, -60, 60], minorAt: 110,
    onPick: key => { if (key) inspect(key); }
  }, sim3Build, `<button class="btn ghost toggle v3-b" data-a="xray" aria-pressed="true" title="Make the containment and turbine casings see-through">See inside</button>`, (a, b) => {
    if (a === 'xray' && SIM3.m) { const on = b.getAttribute('aria-pressed') !== 'true'; b.setAttribute('aria-pressed', String(on)); SIM3.m.xray(on); }
  });
}
function sim3Build(V) {
  const T = THREE, W = V.root, m = {}, P = [], tip = id => () => `<b>${(COMP[id] || {}).name || id}</b><span>Click to inspect</span>`;
  const part = (key, obj, t) => { W.add(obj); V.pick(obj, key, t || tip(key)); return obj; };
  const pipe = (key, fk, pts, o) => { const p = pipe3(W, pts, o); p.fk = fk; P.push(p); V.pick(p.g, key, o.tip || tip(key)); return p; };
  const deg = a => a * Math.PI / 180, pol = (r, a, y) => [r * Math.cos(deg(a)), y, r * Math.sin(deg(a))];
  const lampMat = () => new T.MeshBasicMaterial({ color: C3.grey });
  const lamp = (parent, x, y, z, r) => { const l = new T.Mesh(new T.SphereGeometry(r || 0.35, 12, 8), lampMat()); l.position.set(x, y, z); l.userData.noHi = true; parent.add(l); return l.material; };

  // --- containment building (see-through) ---
  const cMat = glass3(0x9aa6b0, 0.13), cG = contain3(W, 0, 0, 18, 26, cMat);
  const cEdge = new T.LineSegments(new T.EdgesGeometry(new T.CylinderGeometry(18, 18, 26, 24, 1, true)), new T.LineBasicMaterial({ color: 0x55636f, transparent: true, opacity: 0.5 }));
  cEdge.position.y = 13; cG.add(cEdge);
  W.add(box3(34, 0.6, 34, m3(0x2a333b, { roughness: 1, metalness: 0 }), 0, 0.3, 0));

  // --- reactor vessel, core, control rods (centre of the containment) ---
  const rpv = grp3(0, 0, 0);
  rpv.add(at3(capsule3(2.4, 10, glass3(0xaab7c2, 0.26)), 0, 8, 0));
  rpv.add(mesh3(new T.CylinderGeometry(2.75, 2.75, 0.5, 32), m3(C3.steel), 0, 12.9, 0));
  for (const a of [0, 90, 180, 270]) { const p = pol(2.2, a + 20, 2); rpv.add(mesh3(new T.CylinderGeometry(0.4, 0.5, 4, 10), m3(0x55636f), p[0], 2, p[2])); }
  const fuelMat = m3(0x6b7a86, { metalness: 0.2, roughness: 0.45, emissive: 0x000000 }), fa = [], asz = 0.5;
  for (let i = -3; i <= 3; i++) for (let k = -3; k <= 3; k++) if (Math.hypot(i, k) <= 3.3) fa.push([i * (asz + 0.06), k * (asz + 0.06)]);
  const fuel = new T.InstancedMesh(new T.BoxGeometry(asz, 4.2, asz), fuelMat, fa.length), D = new T.Object3D();
  fa.forEach(([x, z], i) => { D.position.set(x, 6.4, z); D.updateMatrix(); fuel.setMatrixAt(i, D.matrix); });
  fuel.userData.noHi = true; rpv.add(fuel);
  const glow = new T.PointLight(0x4fa8ff, 0, 16, 2); glow.position.set(0, 6.6, 0); rpv.add(glow);
  rpv.add(mesh3(new T.CylinderGeometry(2.05, 2.05, 5, 32, 1, true), glass3(0x6c7a86, 0.25), 0, 6.4, 0));
  const rods = grp3(0, 0, 0), rodMat = m3(0x2b3238, { metalness: 0.6 });
  for (let i = -1; i <= 1; i++) for (let k = -1; k <= 1; k++) {
    const x = i * 1.12, z = k * 1.12;
    rods.add(mesh3(new T.CylinderGeometry(0.12, 0.12, 4.4, 8), rodMat, x, 2.2, z));
    rods.add(mesh3(new T.CylinderGeometry(0.05, 0.05, 8, 6), m3(0x8b99a5), x, 8.4, z));
    rpv.add(mesh3(new T.CylinderGeometry(0.2, 0.2, 3.2, 10), m3(0x4c5a66), x, 15.2, z));
  }
  rpv.add(rods); part('rpv', rpv); m.rods = rods; m.fuelMat = fuelMat; m.glow = glow;

  // --- four coolant loops: each a steam generator, a pump, a hot leg and a cold leg ---
  const LOOPS = [-45, 45, 135, 225]; m.loops = []; m.sgW = [];
  LOOPS.forEach((a, i) => {
    const L = 'ABCD'[i], sgp = pol(9, a, 0), pa = a - 35, pp = pol(6, pa, 0);
    const sg = grp3(sgp[0], 0, sgp[2]), sgShell = glass3(0xaab7c2, 0.22);
    sg.add(mesh3(new T.SphereGeometry(1.8, 28, 12, 0, Math.PI * 2, Math.PI / 2, Math.PI / 2), m3(0x7f8d99), 0, 12.5, 0));
    sg.add(mesh3(new T.CylinderGeometry(1.8, 1.8, 13.5, 32, 1, true), sgShell, 0, 19.25, 0));
    sg.add(mesh3(new T.CylinderGeometry(2.5, 1.8, 2, 32, 1, true), sgShell, 0, 27, 0));
    sg.add(mesh3(new T.CylinderGeometry(2.5, 2.5, 5, 32, 1, true), sgShell, 0, 30.5, 0));
    sg.add(mesh3(new T.SphereGeometry(2.5, 28, 12, 0, Math.PI * 2, 0, Math.PI / 2), sgShell, 0, 33, 0));
    sg.add(mesh3(new T.CylinderGeometry(1.85, 1.85, 0.3, 32), m3(0x6c7a86), 0, 12.6, 0));
    for (let k = 0; k < 3; k++) { const rr = 0.5 + k * 0.4, top = 21.5 + k * 0.4, u = mesh3(new T.TorusGeometry(rr, 0.07, 6, 20, Math.PI), m3(0xb0805e), 0, top, 0); u.rotation.y = -deg(a) + Math.PI / 2; sg.add(u); }
    const w = mesh3(new T.CylinderGeometry(1.72, 1.72, 1, 32), m3(C3.water, { transparent: true, opacity: 0.45, depthWrite: false, roughness: 0.15 }), 0, 13, 0);
    w.userData.noHi = true; sg.add(w); m.sgW.push(w);
    for (const [dx, dz] of [[1.2, 1.2], [-1.2, 1.2], [1.2, -1.2], [-1.2, -1.2]]) sg.add(mesh3(new T.CylinderGeometry(0.15, 0.2, 10.7, 6), m3(0x55636f), dx, 5.35, dz));
    part('sg', sg, () => `<b>Steam generator ${L}</b><span>Loop ${i + 1} of 4 · click to inspect</span>`);
    const pump = pump3(W, pp[0], 11, pp[2], 1.5); V.pick(pump.g, 'rcp', () => `<b>Reactor coolant pump RCP-${L}</b><span>Loop ${i + 1} of 4 · ${S.pumpOn[i] ? 'running' : 'stopped'}</span>`);
    W.add(mesh3(new T.CylinderGeometry(0.4, 0.5, 10, 8), m3(0x55636f), pp[0], 5, pp[2]));
    const lt = lamp(W, pp[0] + 0.9, 13.2, pp[2] + 0.9, 0.3);
    const lp = { pump, lamp: lt, pipes: [] };
    const tipL = () => `<b>Loop ${i + 1} (${L})</b><span>Reactor coolant · pump ${S.pumpOn[i] ? 'running' : 'stopped'}</span>`;
    lp.pipes.push(pipe('sys-primary', 'loop' + i, [pol(2.2, a, 11.6), pol(7.6, a, 11.6)], { r: 0.55, color: C3.hot, speed: 8, tip: tipL }));
    lp.pipes.push(pipe('sys-primary', 'loop' + i, [pol(9, a, 11), pol(9, a, 7.6), [pp[0], 7.6, pp[2]], [pp[0], 10, pp[2]]], { r: 0.5, color: C3.cold, speed: 8, tip: tipL }));
    lp.pipes.push(pipe('sys-primary', 'loop' + i, [pol(5.0, pa, 11), pol(2.2, pa, 11)], { r: 0.5, color: C3.cold, speed: 8, tip: tipL }));
    m.loops.push(lp);
    V.label(new T.Vector3(sgp[0], 37.5, sgp[2]), `<b>${L}</b>`, 'v3-small').minor = true;
  });

  // --- pressurizer (on loop B's hot leg), spray, two PORVs, three safety valves ---
  const pz = grp3(0, 0, 11);
  pz.add(at3(capsule3(1.2, 10, glass3(0xaab7c2, 0.26)), 0, 18, 0));
  for (const dx of [-0.8, 0.8]) pz.add(mesh3(new T.CylinderGeometry(0.15, 0.2, 11.6, 8), m3(0x55636f), dx, 5.8, 0));
  const pzW = mesh3(new T.CylinderGeometry(1.12, 1.12, 1, 28), m3(C3.water, { transparent: true, opacity: 0.5, depthWrite: false }), 0, 14, 0); pzW.userData.noHi = true; pz.add(pzW);
  const htrMat = m3(0x5e6d79, { emissive: 0x000000 }), htr = mesh3(new T.CylinderGeometry(0.8, 0.8, 0.5, 20), htrMat, 0, 13.4, 0); htr.userData.noHi = true; pz.add(htr);
  part('pzr', pz); m.pzW = pzW; m.htrMat = htrMat;
  pipe('sys-primary', 'surge', [[0, 12.8, 11], [0, 11.6, 11], pol(4.5, 45, 11.6)], { r: 0.22, color: C3.hot, bend: 0.5 });
  const sp0 = pol(4, 10, 11);
  pipe('spray', 'spray', [sp0, [sp0[0], 26.5, sp0[2]], [0, 26.5, sp0[2]], [0, 26.5, 10.4], [0, 23.9, 10.4]], { r: 0.16, color: C3.cold, bend: 0.6 });
  m.vSpray = valve3(W, sp0[0], 19, sp0[2], 'y', 0.35, 'dome'); V.pick(m.vSpray.g, 'spray', tip('spray'));
  pipe('porv', 'porv', [[0, 23.9, 11.4], [0, 27.5, 11.4], [0, 27.5, 15], [0, 4, 15]], { r: 0.16, color: C3.steam, bend: 0.6 });
  pipe('porv', 'porv', [[0, 27.5, 12], [1.5, 27.5, 12], [1.5, 27.5, 14.4], [0, 27.5, 14.4]], { r: 0.14, color: C3.steam, bend: 0.4 });
  m.vBlock = [valve3(W, 0, 27.5, 12.8, 'z', 0.3, 'wheel'), valve3(W, 1.5, 27.5, 12.8, 'z', 0.3, 'wheel')];
  m.vPorv = [valve3(W, 0, 27.5, 13.7, 'z', 0.3, 'dome'), valve3(W, 1.5, 27.5, 13.7, 'z', 0.3, 'dome')];
  m.vBlock.forEach(v => V.pick(v.g, 'block', tip('block'))); m.vPorv.forEach(v => V.pick(v.g, 'porv', tip('porv')));
  m.psv = [-0.7, 0, 0.7].map(dx => { W.add(mesh3(new T.CylinderGeometry(0.1, 0.1, 2.2, 6), m3(0x8b99a5), dx, 25.0, 10.6)); const v = valve3(W, dx, 26.4, 10.6, 'y', 0.22, 'spring'); V.pick(v.g, 'porv', () => '<b>Pressurizer safety valve</b><span>One of three · spring-loaded, lifts at 17.2 MPa with no power</span>'); return v; });
  const prt = grp3(0, 2.2, 15); const prtB = capsule3(1.3, 4, m3(0x7f8d99)); prtB.rotation.z = Math.PI / 2; prt.add(prtB); part('prt', prt);

  // --- emergency core cooling: RWST and two HPI trains ---
  const rw = grp3(-27, 0, 14);
  rw.add(mesh3(new T.CylinderGeometry(3.6, 3.6, 13, 32), m3(0xb8c2ca, { roughness: 0.7 }), 0, 6.5, 0));
  rw.add(mesh3(new T.ConeGeometry(3.7, 1, 32), m3(0x8b99a5), 0, 13.5, 0)); part('rwst', rw);
  m.hpi = [8, 11].map((z, i) => {
    const p = pump3(W, -21, 0.9, z, 1, 0x8a74c0); V.pick(p.g, 'hpi', () => `<b>Safety injection train ${'AB'[i]}</b><span>HPI pump on safety bus ${'AB'[i]} · one of two, each 100 %</span>`);
    p.lamp = lamp(W, -20.2, 2.3, z + 0.7, 0.28);
    p.pipes = [pipe('hpi', 'hpi' + i, [[-23.5, 0.9, 14], [-23.5, 0.9, z], [-21.9, 0.9, z]], { r: 0.2, color: C3.si, bend: 0.5 }), pipe('hpi', 'hpi' + i, [[-20.1, 0.9, z], [-16, 0.9, z], [-16, 0.9, 8]], { r: 0.2, color: C3.si, bend: 0.5 })];
    return p;
  });
  m.siHdr = pipe('hpi', 'si', [[-16, 0.9, 8], [-16, 11, 8], [-16, 11, 3.94], [-0.69, 11, 3.94]], { r: 0.22, color: C3.si, bend: 0.8 });
  m.vChk = valve3(W, -16, 6, 8, 'y', 0.35, 'none'); V.pick(m.vChk.g, 'chk', tip('chk'));

  // --- four main steam lines → MSIVs → header → turbine; five safety valves per line ---
  m.steam = []; m.mssv = []; m.relPl = [];
  LOOPS.forEach((a, i) => {
    const s = pol(9, a, 31), zl = i < 2 ? s[2] : (s[2] > 0 ? 10.5 : -10.5);
    const pts = i < 2 ? [s, [24, 31, zl]] : [s, [s[0], 31, zl], [24, 31, zl]];
    m.steam.push(pipe('sys-steam', 'steam', pts, { r: 0.42, color: C3.steam, speed: 12, tip: () => `<b>Main steam line ${i + 1}</b><span>From steam generator ${'ABCD'[i]}</span>` }));
    const v = valve3(W, 20.5, 31, zl, 'x', 0.5, 'dome'); V.pick(v.g, 'msiv', () => `<b>Main steam isolation valve ${'ABCD'[i]}</b><span>One per steam line · click to inspect</span>`); m['msiv' + i] = v;
    for (const dx of [17.4, 18.4]) { W.add(mesh3(new T.CylinderGeometry(0.1, 0.1, 1.6, 6), m3(0x8b99a5), dx, 31.9, zl)); const sv = valve3(W, dx, 33, zl, 'y', 0.25, 'spring'); V.pick(sv.g, 'relief', () => '<b>Main steam safety valves</b><span>Five per steam line in a real plant (two drawn here)</span>'); m.mssv.push(sv); }
    m.relPl.push({ pl: plume3(W, 5), x: 17.9, z: zl });
  });
  pipe('sys-steam', 'turb', [[24, 31, -10.5], [24, 31, 10.5]], { r: 0.6, color: C3.steam, speed: 10, bend: 0.2 });
  m.ms = pipe('sys-steam', 'turb', [[24, 31, 0], [27, 31, 0], [27, 12.6, 0], [29.8, 12.6, 0]], { r: 0.55, color: C3.steam, speed: 12 });
  m.vTcv = valve3(W, 27, 21, 0, 'y', 0.55, 'dome'); V.pick(m.vTcv.g, 'tcv', tip('tcv'));
  pipe('dump', 'dump', [[27, 25, 0], [27, 25, -9], [44, 25, -9], [44, 8.6, -9], [44, 8.6, -4.6]], { r: 0.3, color: C3.steam, speed: 12 });
  m.vDump = valve3(W, 34, 25, -9, 'x', 0.42, 'dome'); V.pick(m.vDump.g, 'dump', tip('dump'));
  m.towPl = plume3(W, 16);

  // --- turbine hall ---
  const hall = new T.LineSegments(new T.EdgesGeometry(new T.BoxGeometry(58, 24, 30)), new T.LineBasicMaterial({ color: 0x3b4853 }));
  hall.position.set(55, 12, 3); W.add(hall);
  W.add(box3(54, 0.8, 16, m3(0x5a646d, { roughness: 0.95, metalness: 0 }), 54, 9.6, 0));
  for (const x of [30, 42, 54, 66, 78]) for (const z of [-7, 7]) W.add(box3(0.9, 9.2, 0.9, m3(0x5a646d, { roughness: 0.95 }), x, 4.6, z));
  const tg = grp3(0, 0, 0); W.add(tg);
  const hp = turbine3(tg, 30, 36.5, 12.6, 0, 1.1, 1.7, 0xc4a77a, 5);
  const lp1 = turbine3(tg, 39, 47.5, 12.6, 0, 1.6, 3.1, 0x9fb0bd, 6), lp2 = turbine3(tg, 49.5, 58, 12.6, 0, 1.6, 3.1, 0x9fb0bd, 6);
  tg.add(cylX3(0.35, 42, m3(0x6c7a86, { metalness: 0.6 }), 51, 12.6, 0));
  V.pick(tg, 'turbine', tip('turbine'));
  const msr = grp3(0, 0, 0); msr.add(cylX3(1.1, 10, m3(0x7f8d99), 38, 13.6, -5.2), cylX3(1.1, 10, m3(0x7f8d99), 38, 13.6, 5.2)); W.add(msr); V.pick(msr, 'turbine', () => '<b>Moisture separator reheaters ×2</b><span>Part of the main turbine · click to inspect</span>');
  pipe('sys-steam', 'turb', [[36.5, 12.6, 0], [36.5, 15.2, 0], [36.5, 15.2, -5.2], [33, 15.2, -5.2], [33, 13.6, -5.2]], { r: 0.35, color: C3.steam, speed: 12, bend: 0.6 });
  pipe('sys-steam', 'turb', [[43, 13.6, -5.2], [45.5, 13.6, -5.2], [45.5, 16.4, -5.2], [45.5, 16.4, 0], [43.2, 16.4, 0], [43.2, 15.6, 0]], { r: 0.35, color: C3.steam, speed: 12, bend: 0.6 });
  pipe('sys-steam', 'turb', [[45.5, 16.4, 0], [53.8, 16.4, 0], [53.8, 15.6, 0]], { r: 0.35, color: C3.steam, speed: 12, bend: 0.6 });
  const gen = grp3(0, 0, 0);
  gen.add(cylX3(2.3, 9, m3(0x3f5d73, { metalness: 0.4 }), 66, 12.6, 0, 36));
  for (let i = 0; i < 7; i++) gen.add(cylX3(2.45, 0.25, m3(0x2d4557), 62.2 + i * 1.25, 12.6, 0, 36));
  gen.add(cylX3(1.2, 2.2, m3(0x55636f), 72.2, 12.6, 0));
  const coup = grp3(60.2, 12.6, 0); for (let k = 0; k < 6; k++) { const b = box3(0.3, 1.6, 0.25, m3(C3.accent, { metalness: 0.2 }), 0, 0, 0); b.rotation.x = k * Math.PI / 6; coup.add(b); } gen.add(coup);
  part('generator', gen); m.coup = coup;
  m.rotors = [hp.rotor, lp1.rotor, lp2.rotor]; m.casings = [hp.casing, lp1.casing, lp2.casing];

  // --- condenser, condensate pump, heater, two main feed pumps, feed ring to the four SGs ---
  const cond = grp3(48.5, 0, 0);
  cond.add(box3(19, 7.4, 8.4, m3(0x6f7d89), 0, 4.9, 0));
  for (let i = 0; i < 4; i++) cond.add(cylX3(0.18, 19.4, m3(C3.cw), 0, 3.4 + i * 1.1, 4.25));
  cond.add(box3(8, 1.2, 6, m3(0x2a5d8a), 0, 0.6, 0));
  part('condenser', cond);
  for (const x of [43.2, 53.8]) pipe('sys-steam', 'turb', [[x, 11, 0], [x, 8.6, 0]], { r: 1.1, color: C3.steam, speed: 6, gap: 1.6 });
  const cp = pump3(W, 48.5, 0.9, 7.5, 0.9); V.pick(cp.g, 'cp', tip('cp')); m.cp = cp;
  const fwh = grp3(36, 3.2, 7.5); fwh.add(cylX3(1, 6, m3(0x7f8d99), 0, 0, 0)); part('fwh', fwh);
  pipe('sys-feed', 'feed', [[48.5, 0.9, 4.2], [48.5, 0.9, 6.7]], { r: 0.3, color: C3.feed });
  pipe('sys-feed', 'feed', [[47.6, 0.9, 7.5], [41, 0.9, 7.5], [41, 3.2, 7.5], [39, 3.2, 7.5]], { r: 0.3, color: C3.feed });
  pipe('sys-feed', 'feed', [[33, 3.2, 7.5], [29, 3.2, 7.5], [29, 0.9, 7.5]], { r: 0.3, color: C3.feed });
  m.mfp = [6.2, 8.8].map((z, i) => {
    const p = pump3(W, 26, 0.9, z, 1); V.pick(p.g, 'mfp', () => `<b>Main feed pump ${'AB'[i]}</b><span>One of two, each 60 % of full-power feed</span>`);
    p.lamp = lamp(W, 26.8, 2.3, z + 0.7, 0.28);
    p.pipes = [pipe('sys-feed', 'mfp' + i, [[29, 0.9, 7.5], [29, 0.9, z], [26.9, 0.9, z]], { r: 0.26, color: C3.feed, bend: 0.4 }), pipe('sys-feed', 'mfp' + i, [[25.1, 0.9, z], [23, 0.9, z], [23, 0.9, 7.5]], { r: 0.26, color: C3.feed, bend: 0.4 })];
    return p;
  });
  m.fw = pipe('sys-feed', 'feed', [[23, 0.9, 7.5], [15, 0.9, 7.5], [15, 20, 7.5], [15, 20, 0], [13, 20, 0]], { r: 0.3, color: C3.feed, bend: 0.8 });
  m.vFcv = valve3(W, 19.5, 0.9, 7.5, 'x', 0.42, 'dome'); V.pick(m.vFcv.g, 'fcv', tip('fcv'));
  const ring = []; for (let k = 0; k <= 32; k++) ring.push(pol(13, k * 360 / 32, 20));
  pipe('sys-feed', 'feed', ring, { r: 0.28, color: C3.feed, bend: 0.4, tip: () => '<b>Feedwater ring header</b><span>Splits feedwater between the four steam generators</span>' });
  LOOPS.forEach(a => pipe('sys-feed', 'feed', [pol(13, a, 20), pol(10.3, a, 20)], { r: 0.24, color: C3.feed }));

  // --- auxiliary feedwater: two motor-driven pumps and one steam-turbine-driven pump ---
  const cst = grp3(33, 0, 17); cst.add(mesh3(new T.CylinderGeometry(3, 3, 9, 28), m3(0xb8c2ca, { roughness: 0.7 }), 0, 4.5, 0)); part('cst', cst);
  pipe('afw', 'afwS', [[30, 0.9, 17], [26, 0.9, 17], [26, 0.9, 11.5]], { r: 0.22, color: C3.feed, bend: 0.5 });
  m.afw = [11.5, 13.5, 15.5].map((z, i) => {
    const p = pump3(W, 22, 0.9, z, 0.9, i === 2 ? 0x7a9a5a : 0x5aa596);
    V.pick(p.g, 'afw', () => `<b>Auxiliary feed pump ${['MD-A', 'MD-B', 'TD'][i]}</b><span>${i === 2 ? 'Driven by a small steam turbine: needs no AC power' : 'Motor-driven, on safety bus ' + 'AB'[i]} · each 100 %</span>`);
    p.lamp = lamp(W, 22.8, 2.2, z + 0.7, 0.26);
    p.pipes = [pipe('afw', 'afw' + i, [[26, 0.9, z], [22.85, 0.9, z]], { r: 0.18, color: C3.feed }), pipe('afw', 'afw' + i, [[21.15, 0.9, z], [16.5, 0.9, z]], { r: 0.18, color: C3.feed })];
    return p;
  });
  W.add(cylX3(0.55, 1.4, m3(0xc4a77a), 22, 0.9, 16.9));
  m.tdSteam = pipe('afw', 'tds', [[24, 31, 10.5], [24, 31, 18.2], [22, 31, 18.2], [22, 2.3, 18.2], [22, 2.3, 16.9], [22, 1.5, 16.9]], { r: 0.14, color: C3.steam, bend: 0.5, tip: () => '<b>Steam supply to the turbine-driven AFW pump</b><span>Uses the reactor’s own steam: works in a station blackout</span>' });
  pipe('afw', 'afwH', [[16.5, 0.9, 15.5], [16.5, 0.9, 8]], { r: 0.2, color: C3.feed });

  // --- circulating water: three pumps between the cooling tower and the condenser ---
  const tw = tower3(W, 112, 0, 46, 17); V.pick(tw, 'tower', tip('tower'));
  pipe('sys-cw', 'cw', [[98, 1.3, 6], [90, 1.3, 6]], { r: 0.8, color: C3.cw, speed: 9, gap: 3 });
  pipe('sys-cw', 'cw', [[90, 1.3, 2.4], [90, 1.3, 9.6]], { r: 0.7, color: C3.cw, flow: false });
  m.cwp = [3, 6, 9].map((z, i) => {
    const p = pump3(W, 80, 1.3, z, 1.15, 0x5f8f4d); V.pick(p.g, 'cwp', () => `<b>Circulating water pump ${i + 1}</b><span>One of three, each about a third of the cooling water</span>`);
    p.lamp = lamp(W, 81, 3.3, z + 0.8, 0.3);
    p.pipes = [pipe('sys-cw', 'cw' + i, [[90, 1.3, z], [81.1, 1.3, z]], { r: 0.55, color: C3.cw, speed: 9, gap: 3 }), pipe('sys-cw', 'cw' + i, [[78.9, 1.3, z], [70, 1.3, z]], { r: 0.55, color: C3.cw, speed: 9, gap: 3 })];
    return p;
  });
  pipe('sys-cw', 'cw', [[70, 1.3, 2.4], [70, 1.3, 9.6]], { r: 0.7, color: C3.cw, flow: false });
  pipe('sys-cw', 'cw', [[70, 1.3, 6], [62, 1.3, 6], [62, 3.4, 6], [58, 3.4, 6], [58, 3.4, 3]], { r: 0.8, color: C3.cw, speed: 9, gap: 3, bend: 1.2 });
  pipe('sys-cw', 'cw', [[58, 6.4, -3], [62, 6.4, -3], [62, 6.4, -6], [100, 6.4, -6]], { r: 0.8, color: new T.Color(C3.cw).lerp(new T.Color(C3.hot), 0.25).getHex(), speed: 9, gap: 3, bend: 1.2 });

  // --- electrical: generator → transformer → switchyard → two independent offsite lines ---
  pipe('generator', 'elec', [[73.3, 12.6, 0], [76, 12.6, 0], [76, 4, 0], [80, 4, 0], [80, 4, -10.2]], { r: 0.35, color: 0x6c5f2a, bead: C3.elec, speed: 14, bend: 0.6 });
  const xf = grp3(80, 0, -12); xf.add(box3(5, 5, 4, m3(0x4c5a66), 0, 2.5, 0));
  for (let i = 0; i < 5; i++) xf.add(box3(0.25, 4, 3.6, m3(0x3b4853), -2.6, 2.6, -1.6 + i * 0.8));
  for (const dx of [-1.4, 0, 1.4]) xf.add(mesh3(new T.CylinderGeometry(0.18, 0.28, 2.4, 8), m3(0xc9b48a), dx, 6.2, 0));
  const brkMat = new T.MeshBasicMaterial({ color: C3.good }); const brk = new T.Mesh(new T.SphereGeometry(0.45, 14, 10), brkMat); brk.position.set(0, 7.8, 1.9); brk.userData.noHi = true; xf.add(brk);
  part('generator', xf); m.brkMat = brkMat;
  W.add(box3(10, 0.4, 18, m3(0x2a333b, { roughness: 1 }), 90, 0.2, -18));
  m.lines = [-12, -24].map((z, li) => {
    const pyl = grp3(96, 0, z), pm = m3(0x8b99a5, { metalness: 0.6 });
    for (const [a, b] of [[-1.5, -1.5], [1.5, -1.5], [-1.5, 1.5], [1.5, 1.5]]) { const l = box3(0.25, 16, 0.25, pm, a * 0.6, 8, b * 0.6); l.rotation.z = -a * 0.025; l.rotation.x = b * 0.025; pyl.add(l); }
    pyl.add(box3(8, 0.3, 0.3, pm, 0, 13, 0), box3(6, 0.3, 0.3, pm, 0, 15.5, 0)); W.add(pyl);
    V.pick(pyl, 'generator', () => `<b>Offsite power line ${li + 1}</b><span>One of two independent grid connections · ${S.red.lines[li] && !S.sbo ? 'energised' : 'DEAD'}</span>`);
    const cond3 = [-0.6, 0, 0.6].map(dz => pipe('generator', 'line' + li, [[li ? 84 : 80, 7.4, (li ? -20 : -12) + dz], [96, 13, z + dz], [150, 13, z + dz]], { r: 0.07, color: 0x7d7354, bead: C3.elec, speed: 18, gap: 4, bend: 0.1 }));
    return cond3;
  });
  W.add(mesh3(new T.CylinderGeometry(0.6, 0.6, 7.4, 10), m3(0x4c5a66), 84, 3.7, -20));

  // --- emergency diesel generators A and B, and the four protection channel cabinets ---
  m.edg = [-6, -13].map((z, i) => {
    const g = grp3(-31, 0, z); g.add(box3(8, 4.6, 5, m3(0x4c5a66, { roughness: 0.8 }), 0, 2.3, 0));
    g.add(mesh3(new T.CylinderGeometry(0.35, 0.35, 3, 10), m3(0x3b4853), 2.5, 6, -1.2), mesh3(new T.CylinderGeometry(0.35, 0.35, 3, 10), m3(0x3b4853), 2.5, 6, 1.2));
    const lm = lamp(g, -4.1, 3.6, 0, 0.45);
    part('edg', g, () => `<b>Emergency diesel generator ${'AB'[i]}</b><span>Powers safety bus ${'AB'[i]} if the grid is lost · click to inspect</span>`);
    return { g, lamp: lm, pl: plume3(W, 6), x: -28.5, z };
  });
  const ctl = grp3(-31, 0, -25); ctl.add(box3(14, 6, 8, m3(0x46525c, { roughness: 0.9 }), 0, 3, 0)); W.add(ctl);
  m.cab = [0, 1, 2, 3].map(i => {
    const g = grp3(-35.5 + i * 3, 0, -20.4); g.add(box3(1.6, 3, 0.9, m3(0x2f3a44), 0, 1.5, 0));
    const lm = lamp(g, 0, 3.4, 0, 0.32); part('rps', g, () => `<b>Protection channel ${['I', 'II', 'III', 'IV'][i]}</b><span>One of four · two must agree to trip the reactor</span>`);
    return lm;
  });
  W.add(box3(200, 0.05, 6, m3(0x1d262d, { roughness: 1 }), 45, 0.05, 34));

  // --- labels: name + a live reading ---
  const L = (pos, id, fn, minor) => { const l = V.label(new T.Vector3(pos[0], pos[1], pos[2]), '', 'v3-live'); l.minor = !!minor; return { id, fn, l }; };
  const R = () => S.red, st = (ok, run, idle) => !ok ? 'FAILED' : run ? 'running' : idle;
  m.labels = [
    L([0, 19, 0], 'Reactor', s => INST['NI-001'].get(s)),
    L([-9, 39, -9], 'Steam generators ×4', s => 'level ' + INST['LT-517'].get(s)),
    L([0, 28, 11], 'Pressurizer', s => INST['PT-455'].get(s), true),
    L([6, 15.5, -9], 'Coolant pumps ×4', s => s.pumpOn.filter(Boolean).length + ' of 4 running', true),
    L([44, 17, 0], 'Turbine', s => INST['ST-600'].get(s)), L([67, 16, 0], 'Generator', s => INST['JT-700'].get(s)),
    L([48.5, 9, 4.5], 'Condenser', s => INST['PT-800'].get(s)), L([112, 48, 0], 'Cooling tower', null),
    L([0, 46, 0], 'Containment', null, true), L([-27, 14.5, 14], 'RWST', null, true),
    L([26, 3.6, 7.5], 'Main feed pumps ×2', s => R().mfpRun.filter(Boolean).length + ' of 2 running', true),
    L([22, 3.2, 13.5], 'Aux feed ×3', s => { const n = R().afwRun.filter(Boolean).length; return n ? n + ' of 3 running' : 'standby'; }, true),
    L([-21, 3.4, 9.5], 'Safety injection ×2', s => { const n = R().hpiRun.filter(Boolean).length; return n ? n + ' of 2 injecting' : 'standby'; }, true),
    L([80, 4.2, 6], 'CW pumps ×3', s => (s.cw ? Math.min(s.lab.cwN, s.cwMax == null ? 3 : s.cwMax) : 0) + ' of 3 running', true),
    L([-31, 7, -6], 'Diesel A', s => st(R().edg[0] && !s.sbo, R().edgRun[0], R().lop ? 'starting' : 'standby')),
    L([-31, 7, -13], 'Diesel B', s => st(R().edg[1] && !s.sbo, R().edgRun[1], R().lop ? 'starting' : 'standby')),
    L([-31, 6.5, -20.4], 'Protection I–IV', s => s.red.ch.map(c => c === 'ok' ? '●' : c === 'trip' ? '✕' : '–').join(' '), true),
    L([96, 18, -18], 'Offsite lines ×2', s => (s.sbo ? 0 : R().lines.filter(Boolean).length) + ' of 2 live')
  ];
  const key = document.createElement('div'); key.className = 'v3-key';
  key.innerHTML = [['hot', 'Hot reactor coolant'], ['cold', 'Cooled reactor coolant'], ['steam', 'Steam'], ['feed', 'Feedwater'], ['cw', 'Cooling water'], ['si', 'Safety injection'], ['elec', 'Electricity']].map(([c, t]) => `<span><i style="background:var(--${c === 'si' ? 'signal' : c})"></i>${t}</span>`).join('')
    + '<span><i style="background:var(--good)"></i>Valve open · unit running</span><span><i style="background:var(--alarm)"></i>Valve shut · unit failed</span><span><i style="background:var(--warn)"></i>Starting · bypassed</span>';
  V.host.appendChild(key);
  m.beacons = {}; m.pipes = P;
  m.xray = on => {
    cMat.opacity = on ? 0.13 : 0.92; cMat.depthWrite = !on; cMat.needsUpdate = true;
    for (const c of m.casings) { c.material.opacity = on ? 0.28 : 0.95; c.material.depthWrite = !on; c.material.needsUpdate = true; }
  };
  m.targets = id => ({ rpv: [0, 19, 0], sg: [6.4, 38, -6.4], pzr: [0, 26, 11], rcp: [1.04, 16, -5.9], porv: [0, 30, 13.7], block: [0, 30, 12.8], spray: [3.94, 21, 0.69], prt: [0, 5, 15], hpi: [-21, 4, 9.5], chk: [-16, 8, 8], rwst: [-27, 16, 14], msiv: [20.5, 33.5, -6.4], relief: [17.9, 35, -6.4], dump: [34, 27.5, -9], tcv: [27, 23.5, 0], turbine: [44, 18, 0], generator: [66, 17, 0], condenser: [48.5, 10, 0], cp: [48.5, 4, 7.5], fwh: [36, 6, 7.5], mfp: [26, 4, 7.5], fcv: [19.5, 3.5, 7.5], afw: [22, 4, 13.5], cst: [33, 11, 17], cwp: [80, 5, 6], tower: [112, 50, 0], 'sys-primary': [3, 14, -3], 'sys-steam': [16, 34, 0], 'sys-feed': [13, 22, 0], 'sys-cw': [90, 9, -6] })[id];
  SIM3.m = m;
  V.update = dt => sim3Tick(V, m, dt);
}
function sim3Tick(V, m, dt) {
  const s = S; if (!s) return;
  const R = s.red, lampSet = (mat, st) => mat.color.setHex(st === 'run' ? C3.good : st === 'fail' ? C3.bad : st === 'warn' ? C3.warn : C3.grey);
  for (const p of m.pipes) if (!/^(loop|mfp|afw|hpi|cw|line)\d$/.test(p.fk) && p.fk !== 'afwS' && p.fk !== 'afwH' && p.fk !== 'tds') pipeTick(p, dt, flowVal(p.fk));
  // the four loops: each pump drives its own loop; with every pump stopped, natural circulation remains
  const nat = s.F < 0.05 ? s.Feff : 0;
  m.loops.forEach((lp, i) => {
    const v = Math.max(s.pumpSp[i], nat); for (const p of lp.pipes) pipeTick(p, dt, v);
    spin3(lp.pump, dt, 9 * s.pumpSp[i]); lampSet(lp.lamp, s.pumpOn[i] ? 'run' : s.pumpLocked[i] ? 'fail' : 'off');
  });
  m.mfp.forEach((p, i) => { const run = R.mfpRun[i]; spin3(p, dt, run ? 9 : 0); lampSet(p.lamp, !R.mfp[i] ? 'fail' : run ? 'run' : 'off'); for (const q of p.pipes) pipeTick(q, dt, run ? s.feedMain / Math.max(1, R.mfpRun.filter(Boolean).length) : 0); });
  m.afw.forEach((p, i) => { const run = R.afwRun[i]; spin3(p, dt, run ? 9 : 0); lampSet(p.lamp, !R.afw[i] ? 'fail' : run ? 'run' : s.afw ? 'warn' : 'off'); for (const q of p.pipes) pipeTick(q, dt, run ? 0.6 : 0); });
  for (const p of m.pipes) if (p.fk === 'afwS' || p.fk === 'afwH') pipeTick(p, dt, s.afwFlow * 4);
  for (const p of m.pipes) if (p.fk === 'tds') pipeTick(p, dt, R.afwRun[2] ? 0.8 : 0);
  m.hpi.forEach((p, i) => { const run = R.hpiRun[i]; spin3(p, dt, run ? 9 : 0); lampSet(p.lamp, !R.hpi[i] ? 'fail' : run ? 'run' : s.siActive ? 'warn' : 'off'); for (const q of p.pipes) pipeTick(q, dt, run ? s.siFlow : 0); });
  const ncw = s.cw ? Math.min(s.lab.cwN, s.cwMax == null ? 3 : s.cwMax) : 0, lim = s.cwMax == null ? 3 : s.cwMax;
  m.cwp.forEach((p, i) => { const run = i < ncw; spin3(p, dt, run ? 7 : 0); lampSet(p.lamp, i >= lim ? 'fail' : run ? 'run' : 'off'); for (const q of p.pipes) pipeTick(q, dt, run ? 0.9 : 0); });
  spin3(m.cp, dt, s.fwPump ? 9 : 0);
  // offsite lines: power flows out while the generator is on line; a dead line goes dark
  m.lines.forEach((cs, li) => { const live = R.lines[li] && !s.sbo; for (const p of cs) { pipeTick(p, dt, live ? Math.max(0.15, flowVal('elec')) : 0); p.mat.color.setHex(live ? 0x9c8a46 : 0x2a2f33); } });
  // diesels: lamp and exhaust while running
  m.edg.forEach((e, i) => { const run = R.edgRun[i]; lampSet(e.lamp, !R.edg[i] || s.sbo ? 'fail' : run ? 'run' : R.lop ? 'warn' : 'off'); plumeTick(e.pl, dt, run ? 1 : 0, { x: e.x, y: 7.5, z: e.z, rise: 8, drift: 3, wob: 0.4, r0: 0.5, grow: 2.2, op: 0.55, speed: 0.6 }); for (const p of e.pl.puffs) p.m.material.color.setHex(0x8a8f94); });
  m.cab.forEach((mat, i) => { const c = R.ch[i], t = c === 'trip' || (c === 'ok' && (s.trip || rpsCause(s))); mat.color.setHex(c === 'byp' ? C3.warn : t ? C3.bad : C3.good); });
  // turbine-generator: slow motion (1/60 of real speed)
  if (!RM) { m.rotAng = (m.rotAng || 0) + dt * (s.rpm / 60) * 2 * Math.PI / 60; for (const r of m.rotors) r.rotation.y = m.rotAng; m.coup.rotation.x = m.rotAng; }
  m.rods.position.y = 4.3 + 4.3 * clamp(s.rod / 100, 0, 1);
  const g = clamp((Math.log10(Math.max(s.n, 1e-9)) + 6) / 6, 0, 1), ft = clamp((s.Tfuel - 300) / 1100, 0, 1);
  m.fuelMat.color.copy(lerpHex(0x6b7a86, 0xff8c46, ft)); m.fuelMat.emissive.setRGB(0.12 * g, 0.42 * g, 0.95 * g);
  m.glow.intensity = 3.2 * g;
  const pzTop = 13.2 + 9.6 * clamp(s.Lp / 100, 0, 1); m.pzW.scale.y = Math.max(0.01, pzTop - 13.2); m.pzW.position.y = 13.2 + (pzTop - 13.2) / 2;
  const hOn = s.Lp < 12 ? 0 : s.htr; m.htrMat.emissive.setRGB(0.9 * hOn, 0.25 * hOn, 0.05 * hOn);
  const sgTop = 12.8 + 17 * clamp(s.Ldisp / 100, 0, 1.15);
  for (const w of m.sgW) { w.scale.y = Math.max(0.01, sgTop - 12.8); w.position.y = 12.8 + (sgTop - 12.8) / 2; }
  m.vSpray.set(s.sprayEff); m.vBlock.forEach(v => v.set(s.block ? 1 : 0)); m.vPorv.forEach(v => v.set(s.porvActual ? 1 : 0));
  m.psv.forEach(v => v.set(s.svFlow > 0 ? 1 : 0)); m.mssv.forEach(v => v.set(s.Srel > 1 ? 1 : 0));
  for (let i = 0; i < 4; i++) m['msiv' + i].set(1);
  m.vTcv.set(s.tv); m.vDump.set(s.dump); m.vFcv.set(s.fwPump ? s.fv : 0); m.vChk.set(s.siFlow > 0.01 ? 1 : 0);
  m.brkMat.color.setHex(s.breaker ? C3.bad : C3.good);
  const heat = clamp((s.Sturb - s.MWe + s.Sdump) / 2000, 0, 1) * (s.cw ? 1 : 0);
  plumeTick(m.towPl, dt, heat, { x: 112, y: 46, z: 0, rise: 42, drift: 16, wob: 2.5, r0: 6, grow: 13, op: 0.32, speed: 0.06 });
  const rel = clamp(s.Srel / 400, 0, 1);
  for (const r of m.relPl) plumeTick(r.pl, dt, rel, { x: r.x, y: 34, z: r.z, rise: 12, drift: 3, wob: 0.5, r0: 0.6, grow: 3, op: 0.7, speed: 0.5 });
  // mission targets not yet inspected: a bobbing marker above each
  const want = new Set(M && M.def.targets ? M.def.targets.filter(t => !M.inspected.has(t)) : []);
  for (const id of want) if (!m.beacons[id] && m.targets(id)) {
    const b = new THREE.Mesh(new THREE.ConeGeometry(0.9, 2, 16), new THREE.MeshBasicMaterial({ color: C3.accent })); b.rotation.x = Math.PI; b.userData.noHi = true;
    const p = m.targets(id); b.position.set(p[0], p[1] + 1.5, p[2]); b.userData.y0 = p[1] + 1.5; V.root.add(b); m.beacons[id] = b;
  }
  for (const id in m.beacons) { const b = m.beacons[id]; if (!want.has(id)) { V.root.remove(b); b.geometry.dispose(); b.material.dispose(); delete m.beacons[id]; } else b.position.y = b.userData.y0 + Math.sin(performance.now() / 260) * 0.6; }
  V.highlight(SEL);
  m.lt = (m.lt || 0) + dt;
  if (m.lt > 0.25) { m.lt = 0; for (const L of m.labels) L.l.el.innerHTML = `<b>${L.id}</b>${L.fn ? `<span>${L.fn(s)}</span>` : ''}`; }
}

// expanded (full-window) mode has no room for the inspector, so a compact card shows the selected part
function sim3Info(V) {
  let el = V.host.querySelector('.v3-info');
  if (!el) { el = document.createElement('div'); el.className = 'v3-info'; V.host.appendChild(el); }
  const c = SEL && COMP[SEL];
  if (!c) { el.innerHTML = '<span class="note">Click a part to see what it does and its live values.</span>'; return; }
  let rows = []; try { rows = c.live(S) || []; } catch (e) { }
  el.innerHTML = `<div class="insp-tag">${c.tag}</div><b>${c.name}</b><p>${c.role}</p><dl>${rows.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join('')}</dl>`;
}

/* =====================================================================
   Reactor designer (quick settings): a 3D model of the design
   ===================================================================== */
let DZ3 = null, DZVIEW = V3PREF.dz === '3d' ? '3d' : '2d';
const DZ3_OPTS = { center: [18, 0, 0], extent: 60, ground: 260, fog: [130, 300], target: [20, 5, 0], dist: 112, theta: -0.5, phi: 1.08, minDist: 10, maxDist: 200, bounds: [-30, 70, -40, 40], help: 'Drag to orbit · right-drag or Shift-drag to pan · scroll or pinch to zoom · point at a part to see what it does' };
function setDzView(v) {
  DZVIEW = v; v3Pref('dz', v);
  $('dv2d').setAttribute('aria-pressed', String(v === '2d')); $('dv3d').setAttribute('aria-pressed', String(v === '3d'));
  dzRender();
}
function dz3Sync() {
  const q = MODE !== 'build', on = q && DZVIEW === '3d';
  $('dzViewSeg').hidden = !q; $('dz3d').hidden = !on;
  if (q) $('dzSvg').parentElement.hidden = on;
  if (!on) return;
  if (!DZ3) DZ3 = v3Start($('dz3d'), DZ3_OPTS, V => { DZ3.key = JSON.stringify(DZ); dz3Build(V, DZ, DZ_R); });
  else if (DZ3.ready) { const k = JSON.stringify(DZ); if (k !== DZ3.key) { DZ3.key = k; dz3Build(DZ3.view, DZ, DZ_R); } }
}
// a reactor core (fuel + glow) shared by the designer and the builder
function core3(parent, o) {
  const T = THREE, g = grp3(o.x, o.y, o.z), rows = [], s = o.r;
  if (o.pebbles) {
    const n = 140, im = new T.InstancedMesh(new T.SphereGeometry(o.r * 0.13, 10, 8), m3(0x3a3f44, { roughness: 0.8, emissive: 0x000000 }), n), D = new T.Object3D();
    for (let i = 0; i < n; i++) { const a = i * 2.39996, rr = Math.sqrt((i % 35) / 35) * s * 0.85, h = Math.floor(i / 35); D.position.set(Math.cos(a) * rr, -o.h / 2 + o.h * (h + 0.5) / 4 + ((i * 7) % 5) * 0.03 * s, Math.sin(a) * rr); D.updateMatrix(); im.setMatrixAt(i, D.matrix); }
    im.userData.noHi = true; g.add(im); g.userData.mat = im.material;
  } else {
    const a = s * 0.26;
    for (let i = -3; i <= 3; i++) for (let k = -3; k <= 3; k++) if (Math.hypot(i, k) <= 3.3) rows.push([i * a * 1.12, k * a * 1.12]);
    const mat = m3(o.fuelCol || 0x6b7a86, { metalness: 0.25, roughness: 0.45, emissive: 0x000000 });
    const im = new T.InstancedMesh(new T.BoxGeometry(a, o.h, a), mat, rows.length), D = new T.Object3D();
    rows.forEach(([x, z], i) => { D.position.set(x, 0, z); D.updateMatrix(); im.setMatrixAt(i, D.matrix); });
    im.userData.noHi = true; g.add(im); g.userData.mat = mat;
  }
  if (o.mod) g.add(mesh3(new T.CylinderGeometry(s * 1.08, s * 1.08, o.h * 1.04, 32, 1, true), glass3(o.mod, 0.35)));
  const light = new T.PointLight(o.glow || 0x4fa8ff, 0, s * 8, 2); g.add(light); g.userData.light = light;
  parent.add(g); return g;
}
function coreGlow(c, k, col) { const m = c.userData.mat, cc = new THREE.Color(col); m.emissive.copy(cc).multiplyScalar(0.9 * k); c.userData.light.intensity = 3 * k; c.userData.light.color.copy(cc); }
function dz3Build(V, d, r) {
  V.clear(); V.dzBub = null;
  const T = THREE, W = V.root, P = [], tip = (t, b) => `<b>${t}</b><span>${b}</span>`, add = (o, t) => { W.add(o); if (t) V.pick(o, 'dz', t); return o; };
  const coolC = new T.Color(B_COOL_COL[d.cool] || '#ee6a3a'), coolHex = coolC.getHex();
  const modHex = { h2o: 0x2a5d8a, d2o: 0x2f8091, graphite: 0x4a4f55, none: 0x1a2026 }[d.mod];
  const gasT = d.conv === 'brayton' && DZ_GAS(d.cool), direct = d.cool === 'bwr' || gasT, pool = d.cool === 'na' || d.cool === 'salt';
  const water = DZ_WATER(d.cool), on = r.keff >= 1, retC = water ? new T.Color(C3.cold) : coolC.clone().lerp(new T.Color(0x667788), 0.35);
  const fuelCol = d.fuel === 'metal' ? 0xc9cfd4 : d.fuel === 'triso' ? 0x3a3f44 : 0xd9a441;
  const glowCol = d.mod === 'h2o' || d.mod === 'd2o' ? 0x4fa8ff : 0xff7a3a;
  let core, out = [3, 11, 0], ret = [3, 5, 0], top = 14, rx = 0;
  const vesselTip = tip('Reactor', `${DZ_MOD[d.mod]} moderator · ${DZ_COOL[d.cool].toLowerCase()} · ${d.p.toFixed(1)} MPa`);
  // ---- reactor, by type ----
  if (pool) {
    const g = grp3(0, 0, 0);
    g.add(mesh3(new T.CylinderGeometry(4.5, 4.5, 9, 40, 1, true), glass3(0xaab7c2, 0.25), 0, 4.5, 0));
    g.add(mesh3(new T.CylinderGeometry(4.4, 4.4, 8, 40), m3(coolHex, { transparent: true, opacity: 0.4, depthWrite: false, emissive: coolHex, emissiveIntensity: 0.12 }), 0, 4, 0));
    g.add(mesh3(new T.CylinderGeometry(4.9, 4.9, 0.6, 40), m3(0x55636f), 0, 9.3, 0));
    core = core3(g, { x: 0, y: 3, z: 0, r: 1.9, h: 3.2, fuelCol, pebbles: d.fuel === 'triso' });
    add(g, vesselTip); out = [4.4, 7.4, 0]; ret = [4.4, 2.2, 0]; top = 10;
  } else if (d.mod === 'd2o') {
    const g = grp3(0, 0, 0);
    g.add(cylX3(3.2, 6, glass3(0xaab7c2, 0.28), 0, 6, 0, 40));
    g.add(cylX3(3.1, 5.9, m3(modHex, { transparent: true, opacity: 0.3, depthWrite: false }), 0, 6, 0, 40));
    for (let i = -2; i <= 2; i++) for (let k = -2; k <= 2; k++) if (Math.hypot(i, k) <= 2.3) g.add(cylX3(0.16, 9, m3(coolHex), 0, 6 + i * 1.05, k * 1.05, 10));
    for (const [x, z] of [[-4.5, -3], [4.5, -3]]) g.add(box3(0.6, 12, 0.6, m3(0x55636f), x, 6, z), box3(0.6, 12, 0.6, m3(0x55636f), x, 6, -z));
    core = core3(g, { x: 0, y: 6, z: 0, r: 1.6, h: 0.01, fuelCol }); core.visible = true;
    add(g, tip('Calandria', 'Heavy-water moderator tank pierced by horizontal pressure tubes that carry the fuel and coolant')); out = [4.5, 8.5, 0]; ret = [4.5, 3.5, 0]; top = 9.5;
  } else if (d.mod === 'graphite' && water) {
    const g = grp3(0, 0, 0);
    g.add(mesh3(new T.CylinderGeometry(5.5, 5.5, 4.5, 40), m3(0x3e4348, { roughness: 0.9, emissive: 0x000000 }), 0, 4.75, 0));
    const ch = new T.InstancedMesh(new T.CylinderGeometry(0.16, 0.16, 2, 6), m3(0x9aa6b0, { metalness: 0.5 }), 120), D = new T.Object3D(); let n = 0;
    for (let i = -6; i <= 6; i++) for (let k = -6; k <= 6; k++) if (Math.hypot(i, k) <= 6.2 && n < 120) { D.position.set(i * 0.8, 7.8, k * 0.8); D.updateMatrix(); ch.setMatrixAt(n++, D.matrix); }
    ch.count = n; g.add(ch);
    core = core3(g, { x: 0, y: 4.75, z: 0, r: 2.5, h: 0.01, fuelCol }); core.visible = true;
    g.userData.block = g.children[0];
    for (const z of [-7, 7]) g.add(cylX3(1.1, 9, m3(0x7f8d99), 0, 10.5, z));
    add(g, tip('Graphite stack', `Graphite blocks with ${d.cool === 'bwr' ? 'boiling-water' : ''} pressure tubes: there is no single pressure vessel`)); out = [4.5, 10.5, -7]; ret = [5.5, 3.5, 0]; top = 12;
  } else {
    const g = grp3(0, 0, 0), gas = DZ_GAS(d.cool);
    const shellMat = glass3(gas && d.mod === 'graphite' ? 0x8f9aa3 : 0xaab7c2, 0.26), wall = clamp(0.1 + d.p / 25 * 0.5, 0.1, 0.6);
    g.add(at3(capsule3(2.6, 8, shellMat), 0, 7, 0));
    const fl = mesh3(new T.TorusGeometry(2.6, wall, 8, 40), m3(0x8b99a5), 0, 11, 0); fl.rotation.x = Math.PI / 2; g.add(fl);
    core = core3(g, { x: 0, y: 5.4, z: 0, r: 1.9, h: 3.6, fuelCol, pebbles: d.fuel === 'triso', mod: d.mod === 'graphite' ? 0x4a4f55 : d.mod === 'h2o' ? null : null });
    add(g, vesselTip); out = [2.4, 9.6, 0]; ret = [2.4, 4.2, 0]; top = 13.6;
    if (d.cool === 'bwr' || (r.sub < 0 && water)) { V.dzBub = { g, n: 40, y0: 4, y1: 11, r: 1.7 }; }
  }
  // control rods above the core
  const nr = clamp(Math.round(d.rods / 3000), 1, 12);
  for (let i = 0; i < nr; i++) { const a = i / nr * Math.PI * 2, rr = nr > 1 ? 1.1 : 0; W.add(mesh3(new T.CylinderGeometry(0.17, 0.17, 2.6, 8), m3(d.scram === 'none' ? 0x6c4a3a : 0x4c5a66), Math.cos(a) * rr, top + 1.3, Math.sin(a) * rr)); }
  // ---- containment ----
  if (d.cont === 'full') { const c = contain3(W, 3, 0, 11, 15, glass3(0x9aa6b0, 0.12)); V.pick(c, 'dz', tip('Full containment', 'A sealed, pressure-retaining building: the last barrier between radioactivity and the public')); }
  else if (d.cont === 'confinement') {
    const g = grp3(3, 0, 0); g.add(box3(22, 14, 22, glass3(0x9aa6b0, 0.12), 0, 7, 0));
    for (const x of [-5, 0, 5]) g.add(box3(2, 1.2, 2, m3(0x55636f), x, 14.6, 0));
    add(g, tip('Confinement building', 'A vented building: it keeps weather out and filters releases, but is not built to hold high pressure'));
  } else {
    const ring = new T.Mesh(new T.RingGeometry(10.6, 11, 64), new T.MeshBasicMaterial({ color: C3.bad, side: T.DoubleSide, transparent: true, opacity: 0.8 }));
    ring.rotation.x = -Math.PI / 2; at3(ring, 3, 0.06, 0); W.add(ring);
    V.label(new T.Vector3(3, 1.2, 11), '<b>No containment</b><span>nothing holds back a release</span>', 'st-bad');
  }
  // ---- primary loop, steam generator / intermediate loop ----
  const pipe = (pts, o) => { const p = pipe3(W, pts, o); P.push(p); return p; };
  let toTurb, fromTurb, tIn = [22, 7, 0];
  if (direct) {
    toTurb = pipe([out, [out[0] + 3, out[1], out[2]], [out[0] + 3, 16, out[2]], [19, 16, 0], [19, 7, 0], [21.6, 7, 0]], { r: 0.45, color: gasT ? coolHex : C3.steam, speed: 10 });
    fromTurb = pipe([[33, 2.2, 3], [33, 1, 3], [8, 1, 3], [8, ret[1], ret[2]], ret], { r: 0.4, color: retC.getHex(), speed: 8 });
  } else {
    let sgx = 9;
    if (d.cool === 'na') {
      const ihx = grp3(7.5, 0, -2); ihx.add(at3(capsule3(1.1, 4, m3(0x7f8d99)), 0, 4, 0)); add(ihx, tip('Intermediate heat exchanger', 'Radioactive primary sodium heats a clean, non-radioactive sodium loop, so sodium can never meet water near the core'));
      pipe([out, [7.5, out[1], out[2]], [7.5, 6.2, -2]], { r: 0.35, color: coolHex, speed: 7 });
      pipe([[7.5, 1.6, -2], [7.5, 1, -2], [4.4, 1, -2], [4.4, ret[1], 0], ret], { r: 0.35, color: coolC.clone().lerp(new T.Color(0x667788), 0.4).getHex(), speed: 7 });
      sgx = 12.5;
      pipe([[8.6, 5, -2], [12.5, 5, -2], [12.5, 10, 0]], { r: 0.3, color: 0xe7c35a, speed: 7 });
      pipe([[12.5, 3, 0], [10, 3, 0], [10, 3, -2], [8.6, 3, -2]], { r: 0.3, color: 0xb59a48, speed: 7 });
    } else {
      pipe(out[2] ? [out, [sgx, out[1], out[2]], [sgx, out[1], -0.8]] : [out, [sgx - 1.4, out[1], 0]], { r: 0.5, color: coolHex, speed: 8 });
      pipe([[sgx, 2.5, 0], [sgx, 1.2, 0], [sgx - 2.5, 1.2, 0], [sgx - 2.5, ret[1], ret[2]], ret], { r: 0.5, color: retC.getHex(), speed: 8 });
      pump3(W, sgx - 2.5, 1.2, 2.2, 0.8);
    }
    const sg = grp3(sgx, 0, 0); sg.add(at3(capsule3(1.5, 9, glass3(0xaab7c2, 0.3)), 0, 7.5, 0));
    sg.add(mesh3(new T.CylinderGeometry(1.42, 1.42, 4.5, 24), m3(C3.water, { transparent: true, opacity: 0.4, depthWrite: false }), 0, 5.3, 0));
    add(sg, tip(d.cool === 'na' ? 'Steam generator' : 'Steam generator', 'Hot coolant gives up its heat through thousands of tubes, boiling the separate feedwater into steam'));
    toTurb = pipe([[sgx, 13, 0], [sgx, 16, 0], [19, 16, 0], [19, 7, 0], [21.6, 7, 0]], { r: 0.4, color: C3.steam, speed: 10 });
    fromTurb = pipe([[30, 1, 5], [sgx + 2, 1, 5], [sgx + 2, 6, 0], [sgx + 1.4, 6, 0]], { r: 0.3, color: C3.feed, speed: 8 });
  }
  // ---- power conversion ----
  const hall = new T.LineSegments(new T.EdgesGeometry(new T.BoxGeometry(24, 15, 16)), new T.LineBasicMaterial({ color: 0x3b4853 })); hall.position.set(31, 7.5, 0); W.add(hall);
  let tb;
  if (gasT) {
    const g = grp3(0, 0, 0);
    tb = turbine3(g, 22, 28, 7, 0, 1.1, 2.0, 0xc4a77a, 5);
    const comp = turbine3(g, 28.6, 33, 7, 0, 1.6, 0.9, 0x9fb0bd, 5);
    g.add(cylX3(0.3, 14, m3(0x6c7a86, { metalness: 0.6 }), 29, 7, 0));
    add(g, tip('Gas turbine and compressor', 'Hot gas from the core spins the turbine directly (Brayton cycle); the same shaft drives the compressor'));
    V.dzRot = [tb.rotor, comp.rotor];
    const pc = grp3(33, 0, 4.5); pc.add(box3(4, 3, 3, m3(0x6f7d89), 0, 1.5, 0)); add(pc, tip('Precooler and recuperator', 'Cools the gas before it is compressed again and recovers heat from the exhaust'));
  } else {
    const g = grp3(0, 0, 0);
    tb = turbine3(g, 22, 26, 7, 0, 0.9, 1.4, 0xc4a77a, 4);
    const lp = turbine3(g, 27, 33, 7, 0, 1.4, 2.6, 0x9fb0bd, 5);
    g.add(cylX3(0.3, 14, m3(0x6c7a86, { metalness: 0.6 }), 29, 7, 0));
    add(g, tip('Steam turbine', `Steam at about ${Math.round(r.tsteam || 0)} °C expands through high- and low-pressure stages, turning the shaft`));
    V.dzRot = [tb.rotor, lp.rotor];
    const cd = grp3(30, 0, 0); cd.add(box3(7, 3.4, 5, m3(0x6f7d89), 0, 2.2, 0)); add(cd, tip('Condenser', 'Turns the exhausted steam back into water by passing it over tubes of cooling water'));
  }
  const gen = grp3(0, 0, 0); gen.add(cylX3(1.6, 5, m3(0x3f5d73, { metalness: 0.4 }), 38.5, 7, 0, 32)); add(gen, tip('Generator', `${Math.round(r.mwe).toLocaleString()} MWe at ${(r.eta * 100).toFixed(1)} % efficiency`));
  W.add(box3(18, 0.6, 6, m3(0x5a646d, { roughness: 0.95 }), 31, 4.3, 0));
  // waste heat → cooling tower
  const tw = tower3(W, 56, 0, 24, 9); V.pick(tw, 'dz', tip('Cooling tower', `Rejects about ${Math.round(Math.max(0, d.pth - r.mwe)).toLocaleString()} MW of waste heat to the air`));
  pipe([[33, 2, -2.5], [36, 2, -2.5], [49, 2, -2.5]], { r: 0.5, color: new T.Color(C3.cw).lerp(new T.Color(C3.hot), 0.25).getHex(), speed: 8 });
  pipe([[49, 1, 2.5], [36, 1, 2.5], [33.5, 1, 2.5]], { r: 0.5, color: C3.cw, speed: 8 });
  V.dzPl = plume3(W, 12);
  // ---- safety systems ----
  if (d.decay === 'passive') {
    const y0 = d.cont === 'full' ? 26.5 : 17, g = grp3(3, 0, 0);
    g.add(mesh3(new T.CylinderGeometry(3, 3, 2.6, 32), m3(0xb8c2ca, { roughness: 0.7 }), 0, y0, 0));
    if (d.cont !== 'full') for (const [x, z] of [[-2, -2], [2, -2], [-2, 2], [2, 2]]) g.add(box3(0.35, y0, 0.35, m3(0x55636f), x, y0 / 2, z));
    add(g, tip('Passive cooling tank', 'Water stored high up drains or circulates by gravity to cool the core with no pumps, power or operators'));
    pipe([[3, y0 - 1.3, 2], [3, top + 0.5, 2], [0.8, top - 0.5, 1]], { r: 0.2, color: C3.si, flow: false });
  }
  for (const z of [-9, 9]) { const g = grp3(-12, 0, z); g.add(box3(5, 3.2, 3.2, m3(0x4c5a66), 0, 1.6, 0), mesh3(new T.CylinderGeometry(0.3, 0.3, 3, 8), m3(0x3b4853), 1.6, 4.5, 0)); add(g, tip('Emergency diesel generator', 'Backup power for pumps and instruments if the grid is lost')); }
  if (d.boron && water) { const g = grp3(-8, 0, -14); g.add(mesh3(new T.CylinderGeometry(1.6, 1.6, 4, 24), m3(0xa98de0, { roughness: 0.7 }), 0, 2, 0)); add(g, tip('Boron tank', 'Boric acid dissolved in the coolant absorbs neutrons; adjusting it trims reactivity slowly')); }
  // ---- labels ----
  const kTxt = on ? `k = ${r.keff.toFixed(3)}` : 'subcritical: no chain reaction';
  V.label(new T.Vector3(0, top + 3.4, 0), `<b>${r.match[0]}</b><span>${kTxt} · ${Math.round(r.tout)} °C ${d.cool === 'bwr' ? 'steam' : 'coolant'}</span>`, on ? '' : 'st-bad');
  V.label(new T.Vector3(34, 10, 0), `<b>${Math.round(r.mwe).toLocaleString()} MWe</b><span>${gasT ? 'gas turbine, ' + Math.round(r.tout) + ' °C gas' : 'steam turbine, ' + Math.round(r.tsteam || 0) + ' °C steam'} · ${(r.eta * 100).toFixed(1)} %</span>`);
  V.label(new T.Vector3(56, 16, 8), `<b>Cooling tower</b><span>${Math.round(Math.max(0, d.pth - r.mwe)).toLocaleString()} MW waste heat</span>`);
  // ---- animation ----
  if (V.dzBub) { const b = V.dzBub, geo = new T.SphereGeometry(0.12, 8, 6), mat = new T.MeshBasicMaterial({ color: 0xe8f2fa, transparent: true, opacity: 0.8 }); b.list = []; for (let i = 0; i < b.n; i++) { const m = new T.Mesh(geo, mat); m.userData.noHi = true; b.g.add(m); b.list.push({ m, ph: Math.random(), a: Math.random() * 6.28, rr: Math.random() * b.r }); } }
  V.update = dt => {
    const k = on ? 1 : 0;
    for (const p of P) pipeTick(p, dt, k);
    coreGlow(core, on ? 0.8 : 0, glowCol);
    if (!RM && on) { V.dzAng = (V.dzAng || 0) + dt * 6; for (const rr of V.dzRot) rr.rotation.y = V.dzAng; }
    plumeTick(V.dzPl, dt, on && !gasT ? 1 : on ? 0.35 : 0, { x: 56, y: 24, z: 0, rise: 22, drift: 8, wob: 1.2, r0: 3, grow: 7, op: 0.3, speed: 0.07 });
    if (V.dzBub && V.dzBub.list) { const b = V.dzBub; for (const q of b.list) { if (!RM) q.ph = (q.ph + dt * 0.4 * k) % 1; q.m.position.set(Math.cos(q.a) * q.rr, b.y0 + q.ph * (b.y1 - b.y0), Math.sin(q.a) * q.rr); q.m.visible = on; } }
  };
}

/* =====================================================================
   Plant builder: the canvas layout as a 3D plant on a floor plan
   ===================================================================== */
let B3 = null, BVIEW = V3PREF.b === '3d' ? '3d' : '2d';
function setBView(v) {
  BVIEW = v; v3Pref('b', v);
  $('bv2d').setAttribute('aria-pressed', String(v === '2d')); $('bv3d').setAttribute('aria-pressed', String(v === '3d'));
  document.querySelector('#bCard .b-grid').hidden = v === '3d'; $('b3d').hidden = v !== '3d';
  if (v === '3d' && !B3) B3 = v3Start($('b3d'), {
    center: [0, 0, 0], extent: 70, ground: 260, fog: [120, 300], target: [0, 2, 4], dist: 125, theta: 0, phi: 0.95, minDist: 10, maxDist: 220, bounds: [-60, 60, -40, 40],
    onPick: key => {
      if (!key) BUILD.sel = null;
      else if (key.startsWith('i:')) BUILD.sel = { t: 'inst', id: key.slice(2) };
      else if (key.startsWith('p:')) BUILD.sel = { t: 'pipe', i: +key.slice(2) };
      bRender();
    }
  }, b3Build);
  else if (v === '3d' && B3.ready) b3Build(B3.view);
}
function b3Refresh() { if (BVIEW === '3d' && B3 && B3.ready) b3Build(B3.view); }
function b3Build(V) {
  V.clear(); const GM = new Map();
  const T = THREE, W = V.root, P = [], Tp = TOPO, X = px => (px - 500) / 10, Z = py => (py - 300) / 10;
  const R = bReactor(), coolHex = new T.Color(B_COOL_COL[(R && R.props.cool) || 'pwr']).getHex();
  const tipOf = i => { const d = BT[i.type], st = bCompStatus(i.id), iss = (Tp && Tp.issues && Tp.issues.get(i.id)) || []; return `<b>${d.name}</b><span>${iss.length ? iss.map(x => (x.sev === 'bad' ? 'Incompatible: ' : 'Disconnected: ') + x.msg).join('<br>') : (Object.keys(d.ports).length ? 'Connected and working' : d.desc)}</span>`; };
  // floor outline of the canvas
  const edge = new T.LineSegments(new T.EdgesGeometry(new T.BoxGeometry(100, 0.01, 60)), new T.LineBasicMaterial({ color: 0x3b4853 })); edge.position.y = 0.05; W.add(edge);
  for (const i of BUILD.insts) {
    const d = BT[i.type], cx = X(i.x + d.w / 2), cz = Z(i.y + d.h / 2), fw = d.w / 10, fd = d.h / 10, mn = Math.min(fw, fd);
    const g = grp3(cx, 0, cz); let topY = 4;
    switch (i.type) {
      case 'reactor': {
        const rr = Math.min(mn * 0.36, 3.4), L = 6; g.add(at3(capsule3(rr, L, glass3(0xaab7c2, 0.28)), 0, rr + L / 2 + 0.3, 0));
        const c = core3(g, { x: 0, y: rr + 1.8, z: 0, r: rr * 0.72, h: 3, fuelCol: 0xd9a441, pebbles: i.props.fuel === 'triso' });
        coreGlow(c, Tp && Tp.ok ? 0.8 : 0.25, i.props.mod === 'h2o' || i.props.mod === 'd2o' ? 0x4fa8ff : 0xff7a3a);
        for (let k = 0; k < 5; k++) { const a = k / 5 * 6.28; g.add(mesh3(new T.CylinderGeometry(0.14, 0.14, 2.4, 8), m3(0x4c5a66), Math.cos(a) * rr * 0.4, rr * 2 + L + 1.3, Math.sin(a) * rr * 0.4)); }
        topY = rr * 2 + L + 2.6; break;
      }
      case 'pzr': { const rr = Math.min(mn * 0.4, 1.5); g.add(at3(capsule3(rr, 5, glass3(0xaab7c2, 0.3)), 0, rr + 2.8, 0)); g.add(mesh3(new T.CylinderGeometry(rr * 0.92, rr * 0.92, 3, 20), m3(C3.water, { transparent: true, opacity: 0.45, depthWrite: false }), 0, rr + 1.8, 0)); topY = rr * 2 + 5.6; break; }
      case 'sg': { const rr = Math.min(mn * 0.32, 2.2); g.add(at3(capsule3(rr, 9, glass3(0xaab7c2, 0.3)), 0, rr + 4.8, 0)); g.add(mesh3(new T.CylinderGeometry(rr * 0.94, rr * 0.94, 5, 24), m3(C3.water, { transparent: true, opacity: 0.4, depthWrite: false }), 0, rr + 3, 0)); topY = rr * 2 + 9.8; break; }
      case 'pump': case 'hpi': case 'afw': { const p = pump3(g, 0, 1.1, 0, Math.min(mn / 4.4, 1.2) * 1.1, i.type === 'hpi' ? 0x8a74c0 : i.type === 'afw' ? 0x5aa596 : null); g.userData.pump = p; topY = 3.8; break; }
      case 'valve': { valve3(g, 0, 1.2, 0, 'x', 0.55, 'wheel').set(1); topY = 3.4; break; }
      case 'turbine': { const gas = i.props.kind === 'gas'; const t = turbine3(g, -fw / 2, fw / 2, 3, 0, 1, Math.min(fd / 2.2, 2.8), gas ? 0xc4a77a : 0x9fb0bd, 6); g.userData.rotor = t.rotor; topY = 6.6; break; }
      case 'gen': { g.add(cylX3(Math.min(mn * 0.36, 2.2), fw * 0.9, m3(0x3f5d73, { metalness: 0.4 }), 0, 3, 0, 32)); topY = 5.6; break; }
      case 'cond': { g.add(box3(fw, 4, fd, m3(0x6f7d89), 0, 2, 0)); for (let k = 0; k < 3; k++) g.add(cylX3(0.15, fw + 0.2, m3(C3.cw), 0, 1.2 + k, fd / 2)); topY = 4.6; break; }
      case 'tower': { tower3(g, 0, 0, 11, mn / 2); g.userData.plume = true; topY = 12; break; }
      case 'ptank': { const rr = mn * 0.4; g.add(mesh3(new T.CylinderGeometry(rr, rr, 3.5, 24), m3(0xb8c2ca, { roughness: 0.7 }), 0, 6.5, 0)); for (const [a, b] of [[-1, -1], [1, -1], [-1, 1], [1, 1]]) g.add(box3(0.3, 5, 0.3, m3(0x55636f), a * rr * 0.6, 2.5, b * rr * 0.6)); topY = 8.8; break; }
      case 'edg': { g.add(box3(fw, 3, fd, m3(0x4c5a66), 0, 1.5, 0), mesh3(new T.CylinderGeometry(0.3, 0.3, 2.5, 8), m3(0x3b4853), fw / 3, 4.2, 0)); topY = 5.6; break; }
      case 'cont': {
        if (i.props.kind === 'confinement') g.add(box3(fw, 16, fd, glass3(0x9aa6b0, 0.1), 0, 8, 0));
        else { const c = grp3(0, 0, 0); c.scale.set(fw / 2, 1, fd / 2); c.add(mesh3(new T.CylinderGeometry(1, 1, 16, 64, 1, true), glass3(0x9aa6b0, 0.1), 0, 8, 0)); const dm = mesh3(new T.SphereGeometry(1, 64, 16, 0, Math.PI * 2, 0, Math.PI / 2), glass3(0x9aa6b0, 0.1), 0, 16, 0); dm.scale.y = 9; c.add(dm); g.add(c); }
        topY = i.props.kind === 'confinement' ? 17 : 26; break;
      }
    }
    W.add(g);
    if (!d.frame) { V.pick(g, 'i:' + i.id, () => tipOf(i)); const st = bCompStatus(i.id); if (Object.keys(d.ports).length) V.label(new T.Vector3(cx, topY, cz), st === 'ok' ? '✓' : st === 'warn' ? '!' : '✕', 'v3-badge st-' + st); }
    else V.label(new T.Vector3(cx - fw / 2 + 4, 1.5, cz - fd / 2 + 1), `<b>${i.props.kind === 'confinement' ? 'Confinement' : 'Containment'}</b>`, 'v3-small');
    if (g.userData.plume) { g.userData.pl = plume3(W, 10); }
    GM.set(i.id, g);
    // open or incompatible ports
    for (const [pk, pd] of Object.entries(d.ports)) {
      const ps = (Tp && Tp.portState && Tp.portState.get(`${i.id}.${pk}`)) || 'open'; if (ps === 'ok') continue;
      const mk = new T.Mesh(new T.SphereGeometry(0.5, 14, 10), new T.MeshBasicMaterial({ color: ps === 'bad' ? C3.bad : C3.warn })); mk.userData.noHi = true;
      at3(mk, X(i.x + pd[0]), pd[4] === 's' ? 3 : 1.2, Z(i.y + pd[1])); W.add(mk); mk.userData.pulse = true;
    }
  }
  // pipes and shafts
  const ok = Tp && Tp.ok, clsCol = { 'p-steam': C3.steam, 'p-feed': C3.feed, 'p-cw': C3.cw, 'p-si thin': C3.si, 'p-shaft': 0x8b99a5 };
  BUILD.pipes.forEach((p, k) => {
    const a = bPortXY(p.a), b = bPortXY(p.b); if (!a || !b) return;
    const shaft = bPortKind(p.a) === 's', h = shaft ? 3 : 1.2, xm = Math.round((a[0] + b[0]) / 2);
    const pts = [[X(a[0]), h, Z(a[1])], [X(xm), h, Z(a[1])], [X(xm), h, Z(b[1])], [X(b[0]), h, Z(b[1])]].filter((q, j, arr) => !j || Math.hypot(q[0] - arr[j - 1][0], q[2] - arr[j - 1][2]) > 0.01);
    if (pts.length < 2) return;
    const bad = Tp && Tp.badPipes && Tp.badPipes.get(k), [cls, col] = bPipeClass(p), loose = cls === 'b-loose';
    const color = bad ? C3.bad : col ? new T.Color(col).getHex() : (clsCol[cls] != null ? clsCol[cls] : C3.grey);
    const pp = pipe3(W, pts, { r: shaft ? 0.3 : cls.includes('thin') ? 0.22 : 0.38, color, ghost: loose && !bad, flow: !shaft && !loose && !bad, speed: 7, bend: 0.8 });
    pp.on = ok; P.push(pp); V.pick(pp.g, 'p:' + k, bad ? `<b>Incompatible pipe</b><span>${bad}</span>` : loose ? '<b>Pipe</b><span>Not part of a working loop yet</span>' : '<b>Pipe</b><span>Click to select</span>');
    if (bad) { const m = pp.curve.getPointAt(0.5); V.label(new T.Vector3(m.x, m.y + 1.2, m.z), '✕', 'v3-badge st-bad'); }
  });
  if (!BUILD.insts.length) V.label(new T.Vector3(0, 2, 0), '<b>Nothing built yet</b><span>Switch to 2D canvas to add components</span>');
  const sel = BUILD.sel; V.highlight(sel ? (sel.t === 'inst' ? 'i:' + sel.id : 'p:' + sel.i) : null);
  const gs = [...GM.values()], turbs = gs.filter(g => g.userData.rotor), pumps = gs.filter(g => g.userData.pump), towers = gs.filter(g => g.userData.pl);
  const marks = []; W.traverse(o => { if (o.userData.pulse) marks.push(o); });
  V.update = dt => {
    for (const p of P) pipeTick(p, dt, p.on ? 1 : 0);
    if (!RM && ok) { V.bAng = (V.bAng || 0) + dt * 5; for (const g of turbs) g.userData.rotor.rotation.y = V.bAng; for (const g of pumps) spin3(g.userData.pump, dt, 8); }
    const s = 1 + 0.25 * Math.sin(performance.now() / 220); for (const mk of marks) mk.scale.setScalar(s);
    for (const g of towers) { plumeTick(g.userData.pl, dt, ok ? 1 : 0, { x: g.position.x, y: 11, z: g.position.z, rise: 12, drift: 4, wob: 0.6, r0: 1.6, grow: 4, op: 0.3, speed: 0.08 }); }
  };
}
// render whichever 3D views are on screen
function v3Frame(dt) {
  for (const st of [SIM3, DZ3, B3]) if (st && st.ready && st.view.visible()) {
    const V = st.view;
    if (V.update) V.update(dt);
    if (st === SIM3 && (V.host.classList.contains('v3-max'))) { V.infoT = (V.infoT || 0) + dt; if (V.infoT > 0.3) { V.infoT = 0; sim3Info(V); } }
    V.render(dt);
  }
}

/* =====================================================================
   Redundancy board: every backup train in the plant, live, with
   fail / repair buttons. Real plants are built so that any single
   failure still leaves enough equipment to shut down and cool the core.
   ===================================================================== */
const RED_ST = { run: 'Running', stby: 'Standby', start: 'Starting', fail: 'Failed', nopwr: 'No power', nosteam: 'No steam', off: 'Stopped', trip: 'Tripped', byp: 'Bypassed', ok: 'In service', lift: 'Lifting', shut: 'Closed', open: 'Open' };
const RED_ICON = {
  pump: '<circle cx="14" cy="14" r="10"/><path d="M10,8 L21,14 L10,20 Z" class="f"/>',
  gen: '<circle cx="14" cy="14" r="10"/><path d="M9,14 q2.5,-5 5,0 t5,0" fill="none"/>',
  line: '<path d="M8,25 L14,3 L20,25 M9.5,19 H18.5 M11,12 H17" fill="none"/>',
  cab: '<rect x="7" y="3" width="14" height="22" rx="2"/><circle cx="14" cy="10" r="2.6" class="f"/><path d="M10,17 H18 M10,20.5 H18" fill="none"/>',
  valve: '<path d="M4,8 L24,20 L24,8 L4,20 Z"/>',
  td: '<path d="M4,9 L13,6 L13,22 L4,19 Z"/><circle cx="20" cy="14" r="6"/><path d="M17.5,10.5 L24,14 L17.5,17.5 Z" class="f"/>'
};
const RED_GROUPS = [
  { id: 'grid', t: 'Offsite power', n: '2 independent lines', icon: 'line',
    rule: 'Two separate transmission lines bring power from the grid. Either one alone runs the whole plant.',
    units: [0, 1].map(i => ({ l: 'Line ' + (i + 1), sub: 'grid connection', st: s => s.sbo ? 'off' : s.red.lines[i] ? 'run' : 'fail', click: s => redFlip(s, 'lines', i, `Offsite line ${i + 1}`) })),
    need: () => 1, note: s => s.red.offsite ? '' : 'Both lines lost: the diesel generators must power the safety buses.' },
  { id: 'edg', t: 'Emergency diesel generators', n: '2 × 100 %', icon: 'gen',
    rule: 'One diesel per safety bus. They wait in standby and start in about 10 seconds if offsite power is lost. Either one powers enough equipment to cool the core.',
    units: ['A', 'B'].map((k, i) => ({ l: 'EDG-' + k, sub: 'safety bus ' + k, st: s => { const R = s.red; return !R.edg[i] || s.sbo ? 'fail' : R.edgRun[i] ? 'run' : R.lop ? 'start' : 'stby'; }, click: s => redFlip(s, 'edg', i, 'Diesel generator ' + k) })),
    need: s => s.red.offsite ? 0 : 1, note: s => s.sbo ? 'Station blackout: neither diesel started.' : '' },
  { id: 'rcp', t: 'Reactor coolant loops', n: '4 loops, 25 % each', icon: 'pump',
    rule: 'Each loop has its own steam generator and pump. At power all four must run: below 90 % flow the reactor trips on purpose. After a trip, natural circulation alone carries decay heat.',
    units: [0, 1, 2, 3].map(i => ({ l: 'RCP-' + 'ABCD'[i], sub: 'loop ' + (i + 1), st: s => s.pumpLocked[i] && !s.pumpOn[i] ? 'nopwr' : s.pumpOn[i] ? (s.pumpSp[i] > 0.9 ? 'run' : 'start') : 'off',
      click: s => { if (s.pumpLocked[i]) return; s.pumpOn[i] = !s.pumpOn[i]; log(`RCP-${'ABCD'[i]} ${s.pumpOn[i] ? 'started' : 'stopped'}`, s.pumpOn[i] ? 'info' : 'warn'); } })),
    need: s => s.trip || s.n < 0.1 ? 0 : 4, avail: s => s.pumpOn.filter(Boolean).length },
  { id: 'mfp', t: 'Main feedwater pumps', n: '2 × 60 %', icon: 'pump',
    rule: 'Two pumps share the load. Lose one and the turbine automatically runs back to 55 % power, which one pump can still feed. Lose both and auxiliary feedwater takes over.',
    units: ['A', 'B'].map((k, i) => ({ l: 'MFP-' + k, sub: 'feedwater', st: s => !s.red.mfp[i] ? 'fail' : s.red.lop || s.sbo ? 'nopwr' : s.fwPump ? 'run' : 'off', click: s => redFlip(s, 'mfp', i, 'Main feed pump ' + k) })),
    need: s => s.trip ? 0 : s.loadFrac > 0.6 ? 2 : 1 },
  { id: 'afw', t: 'Auxiliary feedwater', n: '3 × 100 %', icon: 'pump',
    rule: 'Two motor-driven pumps, one on each safety bus, plus a steam-turbine-driven pump that runs on the reactor’s own steam and needs no AC power. Any one keeps the steam generators supplied.',
    units: [['MD-A', 'motor · bus A'], ['MD-B', 'motor · bus B'], ['TD', 'steam turbine']].map(([l, sub], i) => ({ l, sub, icon: i === 2 ? 'td' : null,
      st: s => { const R = s.red; return !R.afw[i] ? 'fail' : R.afwRun[i] ? 'run' : !s.afw ? 'stby' : i === 2 ? 'nosteam' : 'nopwr'; }, click: s => redFlip(s, 'afw', i, 'Auxiliary feed pump ' + l) })),
    need: () => 1 },
  { id: 'hpi', t: 'High-pressure injection', n: '2 trains × 100 %', icon: 'pump',
    rule: 'Two complete, physically separated trains, each with its own pump, valves and power supply. Either one can refill the reactor coolant system after a leak.',
    units: ['A', 'B'].map((k, i) => ({ l: 'Train ' + k, sub: 'HPI pump · bus ' + k, st: s => { const R = s.red; return !R.hpi[i] ? 'fail' : R.hpiRun[i] ? 'run' : !s.siActive ? 'stby' : 'nopwr'; }, click: s => redFlip(s, 'hpi', i, 'Safety injection train ' + k) })),
    need: () => 1 },
  { id: 'rps', t: 'Reactor protection', n: '4 channels, 2-out-of-4 voting', icon: 'cab', wide: true,
    rule: 'Every trip signal is measured four times by separate channels. Two must agree to trip the reactor, so one failed channel can neither cause a false trip nor block a real one. Only one channel may be bypassed, for testing. Click a channel: fail it tripped → bypass it → back in service.',
    units: ['I', 'II', 'III', 'IV'].map((k, i) => ({ l: 'Channel ' + k, sub: 'protection set', st: s => { const c = s.red.ch[i]; return c === 'trip' ? 'trip' : c === 'byp' ? 'byp' : (rpsCause(s) || s.trip ? 'trip' : 'ok'); }, click: s => redChan(s, i) })),
    need: () => 2, avail: s => s.red.ch.filter(c => c !== 'byp').length },
  { id: 'cw', t: 'Circulating-water pumps', n: '3 × 33 %', icon: 'pump',
    rule: 'Three pumps push cooling water through the condenser. Losing one raises condenser pressure and costs some output, but the plant keeps running. Set how many run in the Thermodynamics lab.',
    units: [0, 1, 2].map(i => ({ l: 'CWP-' + (i + 1), sub: 'cooling water', st: s => { const lim = s.cwMax == null ? 3 : s.cwMax; return i >= lim ? 'fail' : !s.cw ? (s.red.lop || s.sbo ? 'nopwr' : 'off') : i < s.lab.cwN ? 'run' : 'off'; } })),
    need: s => s.trip ? 0 : 2 },
  { id: 'relief', t: 'Overpressure protection', n: 'many valves', icon: 'valve',
    rule: 'Relief and safety valves need no power to open: springs set the lifting pressure. The reactor coolant system has a relief valve and three safety valves; each of the four steam lines has five safety valves.',
    units: [{ l: 'PORV', sub: 'relief valve', st: s => s.porvActual ? 'open' : 'shut' }, { l: 'PSV ×3', sub: 'pressurizer safety', st: s => s.svFlow > 0 ? 'lift' : 'shut' }, { l: 'MSSV ×20', sub: 'steam-line safety', st: s => s.Srel > 1 ? 'lift' : 'shut' }],
    need: () => 0 }
];
const RED_GOOD = new Set(['run', 'ok', 'stby', 'shut']), RED_DOWN = new Set(['fail', 'nopwr', 'nosteam', 'byp']);
function redFlip(s, key, i, name) {
  const R = s.red; R[key][i] = !R[key][i];
  log(`${name} ${R[key][i] ? 'repaired and back in service' : 'FAILED'}`, R[key][i] ? 'good' : 'alarm');
  if (key === 'mfp' && !R.mfp[i] && R.mfp.filter(Boolean).length === 1 && s.fwPump && s.breaker && s.loadSet > 60) {
    s.loadSet = 55; s.rodAuto = true; log('TURBINE RUNBACK to 55 %: one main feed pump cannot feed full power. Rods placed in automatic.', 'warn');
  }
}
function redChan(s, i) {
  const R = s.red, c = R.ch[i], k = ['I', 'II', 'III', 'IV'][i];
  if (c === 'ok') { R.ch[i] = 'trip'; log(`Protection channel ${k} failed in the tripped state`, 'alarm'); }
  else if (c === 'trip') {
    if (R.ch.some((x, j) => j !== i && x === 'byp')) { R.ch[i] = 'ok'; log(`Channel ${k} back in service (another channel is already bypassed, so it cannot be bypassed too)`, 'info'); }
    else { R.ch[i] = 'byp'; log(`Protection channel ${k} bypassed for testing: trip logic is now 2-out-of-3`, 'warn'); }
  } else { R.ch[i] = 'ok'; log(`Protection channel ${k} back in service`, 'good'); }
}
function redRepairAll(s) {
  const R = s.red; R.lines = [true, true]; R.edg = [true, true]; R.hpi = [true, true]; R.afw = [true, true, true]; R.mfp = [true, true]; R.ch = ['ok', 'ok', 'ok', 'ok'];
  log('All redundant equipment repaired and returned to service', 'good');
}
function buildRed() {
  $('redGrid').innerHTML = RED_GROUPS.map(g => `<div class="red-g${g.wide ? ' wide' : ''}" id="rg-${g.id}">
    <div class="red-gh"><div><b>${g.t}</b><span class="note">${g.n}</span></div><span class="red-m" id="rm-${g.id}"></span></div>
    <div class="red-units">${g.units.map((u, k) => `<button class="red-u" id="ru-${g.id}-${k}"${u.click ? '' : ' disabled'} title="${u.click ? 'Click to fail or repair' : 'Display only'}">
      <svg viewBox="0 0 28 28" class="red-ic" aria-hidden="true">${RED_ICON[u.icon || g.icon]}</svg><span class="red-ul">${u.l}</span><span class="red-us">${u.sub}</span><span class="red-st" id="rs-${g.id}-${k}"></span></button>`).join('')}</div>
    <p class="red-rule">${g.rule}</p><p class="red-note" id="rn-${g.id}"></p></div>`).join('');
  RED_GROUPS.forEach(g => g.units.forEach((u, k) => { if (u.click) $(`ru-${g.id}-${k}`).onclick = () => { u.click(S); updateRed(); }; }));
  $('redRepair').onclick = () => { redRepairAll(S); updateRed(); };
  $('redToggle').onclick = () => { const on = $('redBody').hidden; $('redBody').hidden = !on; $('redToggle').setAttribute('aria-pressed', String(on)); $('redToggle').textContent = on ? 'Hide' : 'Show'; try { localStorage.setItem('pwr-red-open', on ? '1' : '0'); } catch (e) { } };
  try { if (localStorage.getItem('pwr-red-open') === '0') $('redToggle').click(); } catch (e) { }
  $('redPower').innerHTML = `
    <text class="rd-h" x="10" y="16">Electrical power: where every pump gets its electricity</text>
    <g id="rdL1"><path class="rd-w" d="M40,46 V86"/><path class="rd-pyl" d="M32,46 L40,28 L48,46 M34,40 H46"/><text class="rd-t" x="50" y="40">Line 1</text></g>
    <g id="rdL2"><path class="rd-w" d="M100,46 V86"/><path class="rd-pyl" d="M92,46 L100,28 L108,46 M94,40 H106"/><text class="rd-t" x="110" y="40">Line 2</text></g>
    <path class="rd-w" id="rdSwy" d="M40,86 H100 M70,86 V120"/><text class="rd-t" x="114" y="90">switchyard</text>
    <path class="rd-w" id="rdNS" d="M70,120 H330"/><text class="rd-t" x="200" y="114" text-anchor="middle">non-safety buses</text>
    <g id="rdNSl"><path class="rd-w" d="M120,120 V146 M190,120 V146 M260,120 V146 M320,120 V146"/>
    <text class="rd-t" x="120" y="160" text-anchor="middle">RCP ×4</text><text class="rd-t" x="190" y="160" text-anchor="middle">MFP ×2</text><text class="rd-t" x="260" y="160" text-anchor="middle">CW ×3</text><text class="rd-t" x="320" y="160" text-anchor="middle">heaters</text></g>
    <path class="rd-w" id="rdTA" d="M70,120 V190 H110"/><path class="rd-w" id="rdTB" d="M70,190 V240 H110"/>
    <path class="rd-w" id="rdBA" d="M110,190 H360"/><text class="rd-tb" x="116" y="184">Safety bus A</text>
    <path class="rd-w" id="rdBB" d="M110,240 H360"/><text class="rd-tb" x="116" y="234">Safety bus B</text>
    <g id="rdEA"><path class="rd-w" d="M380,190 H360"/><circle class="rd-g" cx="398" cy="190" r="16"/><text class="rd-t" x="398" y="194" text-anchor="middle">G</text><text class="rd-t" x="420" y="194">EDG-A</text></g>
    <g id="rdEB"><path class="rd-w" d="M380,240 H360"/><circle class="rd-g" cx="398" cy="240" r="16"/><text class="rd-t" x="398" y="244" text-anchor="middle">G</text><text class="rd-t" x="420" y="244">EDG-B</text></g>
    <path class="rd-w" id="rdLA" d="M200,190 V206 M290,190 V206"/><text class="rd-t" x="200" y="218" text-anchor="middle">HPI-A</text><text class="rd-t" x="290" y="218" text-anchor="middle">AFW MD-A</text>
    <path class="rd-w" id="rdLB" d="M200,240 V256 M290,240 V256"/><text class="rd-t" x="200" y="268" text-anchor="middle">HPI-B</text><text class="rd-t" x="290" y="268" text-anchor="middle">AFW MD-B</text>
    <path class="rd-st" id="rdTD" d="M515,60 V100"/><text class="rd-t" x="515" y="52" text-anchor="middle">steam</text><rect class="rd-g" x="497" y="100" width="36" height="22" rx="4"/><text class="rd-t" x="515" y="115" text-anchor="middle">TD</text><text class="rd-t" x="515" y="138" text-anchor="middle">AFW pump:</text>
    <text class="rd-t" x="515" y="152" text-anchor="middle">no AC</text><text class="rd-t" x="515" y="166" text-anchor="middle">needed</text>`;
  $('redLogic').innerHTML = `
    <text class="rd-h" x="10" y="16">Trip logic: two of four channels must agree</text>
    ${[0, 1, 2, 3].map(i => `<g id="rdC${i}"><rect class="rd-ch" x="14" y="${34 + i * 50}" width="96" height="36" rx="5"/><circle class="rd-lamp" cx="32" cy="${52 + i * 50}" r="7"/><text class="rd-t" x="46" y="${56 + i * 50}">Ch. ${['I', 'II', 'III', 'IV'][i]}</text><path class="rd-sig" d="M110,${52 + i * 50} H136 L170,142"/></g>`).join('')}
    <rect class="rd-gate" id="rdGate" x="170" y="110" width="72" height="64" rx="8"/><text class="rd-gt" x="206" y="140" text-anchor="middle">2 / 4</text><text class="rd-t" x="206" y="160" text-anchor="middle" id="rdVotes">0 votes</text>
    <path class="rd-sig" id="rdOut" d="M242,142 H262"/>
    <rect class="rd-ch" x="262" y="108" width="166" height="68" rx="5"/><text class="rd-tb" x="345" y="128" text-anchor="middle">Reactor trip breakers</text><text class="rd-t" x="345" y="145" text-anchor="middle">A and B, in series</text><text class="rd-t" x="345" y="164" text-anchor="middle" id="rdBrk">closed</text>
    <text class="rd-t" x="262" y="200">Either breaker opening</text><text class="rd-t" x="262" y="215">drops every control rod</text><text class="rd-t" x="262" y="230">by gravity.</text>
    <text class="rd-t" x="14" y="262" id="rdCause"></text>`;
}
function updateRed() {
  const s = S; if (!s || !s.red || $('redBody').hidden) { if (s && s.red) redSummary(s); return; }
  for (const g of RED_GROUPS) {
    let down = 0;
    g.units.forEach((u, k) => {
      const st = u.st(s), el = $(`ru-${g.id}-${k}`);
      el.className = 'red-u st-' + st; $(`rs-${g.id}-${k}`).textContent = RED_ST[st] || st;
      if (RED_DOWN.has(st)) down++;
    });
    const need = g.need(s), have = g.avail ? g.avail(s) : g.units.length - down, m = $('rm-' + g.id);
    if (g.id === 'relief') { m.textContent = 'passive'; m.className = 'red-m ok'; }
    else if (g.id === 'rcp' && need === 4) { m.textContent = have >= 4 ? 'all 4 needed at power' : 'trip: flow too low'; m.className = 'red-m ' + (have >= 4 ? 'warn' : 'bad'); }
    else if (g.id === 'rps') { const sp = have - 2, ft = s.red.ch.filter(c => c === 'trip').length; if (ft && !s.trip) { m.textContent = ft + ' in trip · one more trips the reactor'; m.className = 'red-m warn'; } else { m.textContent = sp >= 2 ? '2 of 4 · 2 spare' : sp === 1 ? '2 of 3 · 1 spare' : 'protection lost'; m.className = 'red-m ' + (sp >= 2 ? 'ok' : sp === 1 ? 'warn' : 'bad'); } }
    else if (!need) { m.textContent = `${have} of ${g.units.length} ready · none needed now`; m.className = 'red-m ok'; }
    else { const sp = have - need; m.textContent = sp > 0 ? `needs ${need} · ${sp} spare` : sp === 0 ? `needs ${need} · no spare` : `needs ${need} · only ${Math.max(0, have)}`; m.className = 'red-m ' + (sp > 0 ? 'ok' : sp === 0 ? 'warn' : 'bad'); }
    const n = g.note ? g.note(s) : ''; $('rn-' + g.id).textContent = n; $('rn-' + g.id).hidden = !n;
  }
  // power one-line: energised = yellow, dead = grey
  const R = s.red, on = (id, v) => { const el = $(id); if (el) el.classList.toggle('live', !!v); };
  on('rdL1', R.lines[0] && !s.sbo); on('rdL2', R.lines[1] && !s.sbo); on('rdSwy', R.offsite); on('rdNS', R.offsite); on('rdNSl', R.offsite);
  on('rdTA', R.offsite); on('rdTB', R.offsite); on('rdBA', R.busA); on('rdBB', R.busB); on('rdLA', R.busA); on('rdLB', R.busB);
  on('rdEA', R.edgRun[0]); on('rdEB', R.edgRun[1]); on('rdTD', R.afwRun[2]);
  $('rdEA').classList.toggle('dead', !R.edg[0] || s.sbo); $('rdEB').classList.toggle('dead', !R.edg[1] || s.sbo);
  // trip logic
  const cause = rpsCause(s); let votes = 0;
  R.ch.forEach((c, i) => { const t = c === 'trip' || (c === 'ok' && (cause || s.trip)); if (t) votes++; $('rdC' + i).setAttribute('class', c === 'byp' ? 'byp' : t ? 'trip' : 'ok'); });
  $('rdVotes').textContent = votes + (votes === 1 ? ' vote' : ' votes'); $('rdGate').classList.toggle('trip', votes >= 2 || s.trip); $('rdOut').classList.toggle('trip', votes >= 2 || s.trip);
  $('rdBrk').textContent = s.trip ? 'OPEN: reactor tripped' : 'closed'; $('rdCause').textContent = s.trip ? 'Cause: ' + s.tripCause : cause ? 'Signal: ' + cause : 'No trip signal';
  redSummary(s);
}
function redSummary(s) {
  const R = s.red, bad = [...R.lines, ...R.edg, ...R.hpi, ...R.afw, ...R.mfp].filter(x => !x).length + R.ch.filter(c => c !== 'ok').length;
  $('redSum').textContent = bad ? `${bad} unit${bad > 1 ? 's' : ''} out of service` : 'All trains available';
  $('redSum').className = 'red-sum ' + (bad ? 'warn' : 'ok');
}

/* =====================================================================
   Main loop
   ===================================================================== */
let last = performance.now(), lastUI = 0, lastTr = 0;
function frame(now) {
  const dtr = Math.min(0.1, (now - last) / 1000); last = now;
  const boardOpen = !$('board').hidden || !$('debrief').hidden || TOUR_I >= 0;
  if (TOUR_I >= 0) animate(dtr);
  if (SPEED > 0 && !M.finished && !boardOpen) {
    const simDt = dtr * SPEED, n = Math.max(1, Math.ceil(simDt / 0.01)), h = simDt / n;
    for (let i = 0; i < n; i++) step(S, h);
    missionTick(simDt);
    histAcc += simDt;
    while (histAcc >= 0.5) { histAcc -= 0.5; sampleTrend(); }
  }
  if (TOUR_I < 0) animate(SPEED > 0 && !boardOpen ? dtr : 0);
  if (!$('chView').hidden) chTick(dtr);
  if (!$('howView').hidden) genTick(dtr);
  v3Frame(dtr);
  if (now - lastUI > 140) { lastUI = now; updateUI(); }
  if (now - lastTr > 250) { lastTr = now; TRENDS.forEach((t, i) => $('tc' + i).textContent = t.cur(S)); drawTrends(); drawTS(); updateEqLive(); updateHow(); }
  requestAnimationFrame(frame);
}

buildPID(); buildLegend(); buildReadouts(); buildAnn(); buildTrends(); buildLab(); wireControls(); buildRed();
FLOWS = [...document.querySelectorAll('#pid .flow')].map(el => ({ el, k: el.dataset.flow, off: 0 }));
wireTour();
$('tabSim').onclick = () => { if (location.hash) history.replaceState(null, '', location.pathname + location.search); route(); };
$('tabHow').onclick = () => { location.hash = 'how-it-works'; };
document.querySelectorAll('#howView .see').forEach(b => b.onclick = () => seeInSim(b.dataset.see));
document.querySelectorAll('.loop-tab').forEach(b => b.onclick = () => selectLoop(+b.dataset.loop));
selectLoop(1);
genBuild();
document.querySelectorAll('#howView [data-mission]').forEach(b => b.onclick = () => { $('tabSim').click(); startMission(MISSIONS.find(m => m.id === b.dataset.mission)); window.scrollTo(0, 0); });
document.querySelectorAll('#howToc button').forEach(b => b.onclick = () => $(b.dataset.go).scrollIntoView({ block: 'start' }));
$('tabEq').onclick = () => { location.hash = 'equations'; };
$('tabCh').onclick = () => { location.hash = 'chernobyl'; };
$('tabDz').onclick = () => { location.hash = 'designer'; };
if (!bLoad()) { bTemplate('indirect', Object.assign({}, DZ_PRESETS.pwr.d), B_PRESET_LAYOUT.pwr[1]); }
bWire();
dzBuild();
bSetMode(MODE);
chBuild();
$('pv2d').onclick = () => setPidView('2d'); $('pv3d').onclick = () => setPidView('3d');
$('dv2d').onclick = () => setDzView('2d'); $('dv3d').onclick = () => setDzView('3d');
$('bv2d').onclick = () => setBView('2d'); $('bv3d').onclick = () => setBView('3d');
if (PIDVIEW === '3d') setPidView('3d');
if (BVIEW === '3d') setBView('3d');
if (DZVIEW === '3d') setDzView('3d');
document.querySelectorAll('[data-goch]').forEach(b => b.onclick = () => { location.hash = 'chernobyl'; window.scrollTo(0, 0); });
addEventListener('hashchange', route);
startMission(MISSIONS[0]);
let tourSeen = false; try { tourSeen = localStorage.getItem(TKEY) === '1'; } catch (e) { }
route();
if (!tourSeen && !location.hash) openTour(0);
requestAnimationFrame(frame);
