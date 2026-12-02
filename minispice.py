#!/usr/bin/env python3
"""
minispice.py - a tiny circuit simulator for ONE circuit: the EE315 BC547
common-emitter amplifier (voltage-divider bias, unbypassed RE, RL = 10k).

It does what SPICE does, just for this circuit:
  * DC operating point: Newton-Raphson on the nodal (KCL) equations, with
    source stepping, using the Gummel-Poon BJT model (NXP BC547B parameters,
    identical to the .model card in ee315.cir).
  * AC small-signal: linearise about the operating point, add jwC for the
    coupling capacitors, solve the complex nodal system -> |Av| vs frequency.
  * Transient: trapezoidal integration of the capacitors, full nonlinear
    Newton solve at every 5 us step, 1 kHz sine input.

Junction capacitances are left out: they only matter in the MHz range, far
above the 1 kHz test frequency (the AC sweep stops at 100 kHz for that reason).

Pure standard library. Run:  python3 minispice.py
Outputs go to ./out/ (results.md, *.svg, *.csv).
"""
import cmath
import csv
import math
import os

# ---------------------------------------------------------------- constants
T_K = 300.15                                    # 27 C, SPICE's default TNOM
VT = 1.380649e-23 * T_K / 1.602176634e-19       # thermal voltage, ~25.87 mV
GMIN = 1e-12                                    # SPICE's tiny junction leak

# NXP BC547B Gummel-Poon parameters (DC-relevant subset of the .model card)
BJT = dict(IS=2.39e-14, NF=1.008, ISE=3.545e-15, NE=1.541, BF=294.3,
           IKF=0.1357, VAF=63.2, NR=1.004, ISC=6.272e-14, NC=1.243,
           BR=7.946, IKR=0.1144, VAR=25.9, RB=1.0, RE=0.4683, RC=0.85)

C_COUPLE = 10e-6
F_TEST = 1000.0
VIN_PP = 19.4e-3          # what was actually applied in the lab (Table 4)

# ------------------------------------------------------- the configurations
NOMINAL = dict(VCC=9.0, R1=5.6e3, R2=1.0e3, RE=330.0, RC=2.2e3, RL=10e3)
MEASURED = dict(VCC=9.196, R1=5.57e3, R2=0.982e3, RE=330.0, RC=2.14e3, RL=9.50e3)
DAY2 = dict(MEASURED, R1=2.05e3)

CONFIGS = [
    dict(key="designed", name="As designed (nominal parts)", reversed=False, **NOMINAL),
    dict(key="plan", name="According to plan (measured parts, correct orientation)",
         reversed=False, **MEASURED),
    dict(key="rev", name="Transistor reversed (measured parts)", reversed=True, **MEASURED),
    dict(key="d2", name="Day 2: R1 = 2.05k, correct orientation", reversed=False, **DAY2),
    dict(key="d2rev", name="Day 2: R1 = 2.05k, transistor reversed", reversed=True, **DAY2),
]

# Measured values from the report (Table 2, Table 4)
MEAS = {
    "day1": dict(VB=1.20, VE=0.532, VC=6.07, VBE=0.668, VCE=5.54, IC=1.46e-3,
                 IE=1.61e-3, IB="150-210", beta="7-10"),
    "day2": dict(VB=2.36, VE=0.57, VC=4.60, VBE=0.68, VCE=4.70, IC=2.15e-3,
                 IE=1.73e-3, IB="1930 (KCL 2380)", beta="~1"),
    "gain": -4.14,
}


# --------------------------------------------------------------- BJT model
def _pnexp(v, n):
    """exp(v/nVt) - 1 with a linear continuation above 40 to avoid overflow."""
    x = v / (n * VT)
    if x > 40.0:
        return math.exp(40.0) * (1.0 + x - 40.0) - 1.0
    return math.exp(x) - 1.0


def gummel_poon(vbe, vbc):
    """Intrinsic Gummel-Poon DC currents (SPICE3 bjtload.c form).
    Returns (ic, ib): currents flowing INTO the collector and base terminals."""
    m = BJT
    ibf = m["IS"] * _pnexp(vbe, m["NF"])
    ibr = m["IS"] * _pnexp(vbc, m["NR"])
    ile = m["ISE"] * _pnexp(vbe, m["NE"])
    ilc = m["ISC"] * _pnexp(vbc, m["NC"])
    q1 = 1.0 / (1.0 - vbc / m["VAF"] - vbe / m["VAR"])
    q2 = ibf / m["IKF"] + ibr / m["IKR"]
    qb = 0.5 * q1 * (1.0 + math.sqrt(max(1.0 + 4.0 * q2, 0.0)))
    ic = (ibf - ibr) / qb - ibr / m["BR"] - ilc - GMIN * vbc
    ib = ibf / m["BF"] + ile + ibr / m["BR"] + ilc + GMIN * (vbe + vbc)
    return ic, ib


# ----------------------------------------------------------- linear algebra
def solve(A, b):
    """Gaussian elimination with partial pivoting (real or complex)."""
    n = len(b)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        if abs(M[p][k]) == 0:
            raise ZeroDivisionError("singular matrix")
        M[k], M[p] = M[p], M[k]
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            if f:
                for j in range(k, n + 1):
                    M[i][j] -= f * M[k][j]
    x = [0] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s / M[i][i]
    return x


# ------------------------------------------------------------- the circuit
class Circuit:
    # Unknown node voltages. b/cr/er are the circuit's base/collector/emitter
    # nodes (where the probes go); bi/ci/ei are inside the transistor, behind
    # its parasitic RB/RC/RE. "vcc" and "in" are driven by sources.
    NODES = ["b", "bi", "ci", "ei", "cr", "er", "out"]

    def __init__(self, cfg):
        self.cfg = cfg
        self.idx = {n: i for i, n in enumerate(self.NODES)}
        # If reversed, the device's collector pin sits where the emitter should be.
        pin_c, pin_e = ("er", "cr") if cfg["reversed"] else ("cr", "er")
        self.res = [
            ("vcc", "b", cfg["R1"]), ("b", "0", cfg["R2"]),
            ("vcc", "cr", cfg["RC"]), ("er", "0", cfg["RE"]),
            ("out", "0", cfg["RL"]),
            ("b", "bi", BJT["RB"]), (pin_c, "ci", BJT["RC"]), (pin_e, "ei", BJT["RE"]),
        ]
        self.caps = [("in", "b", C_COUPLE), ("cr", "out", C_COUPLE)]

    def voltages(self, x, fixed):
        v = dict(zip(self.NODES, x))
        v.update(fixed)
        v["0"] = 0.0
        return v

    def residual(self, x, fixed, capstate=None):
        """KCL: sum of currents leaving each unknown node (zero at a solution)."""
        v = self.voltages(x, fixed)
        f = [0.0] * len(self.NODES)
        idx = self.idx

        def add(n, i):
            if n in idx:
                f[idx[n]] += i

        for a, b, r in self.res:
            i = (v[a] - v[b]) / r
            add(a, i)
            add(b, -i)
        ic, ib = gummel_poon(v["bi"] - v["ei"], v["bi"] - v["ci"])
        add("ci", ic)
        add("bi", ib)
        add("ei", -(ic + ib))
        if capstate is not None:                       # transient: trapezoidal
            dt, vprev, iprev = capstate
            for k, (a, b, c) in enumerate(self.caps):
                i = (2 * c / dt) * (v[a] - v[b] - vprev[k]) - iprev[k]
                add(a, i)
                add(b, -i)
        return f

    def jacobian(self, x, fixed, capstate=None, h=1e-6):
        n = len(x)
        J = [[0.0] * n for _ in range(n)]
        for j in range(n):
            xp = list(x); xp[j] += h
            xm = list(x); xm[j] -= h
            fp = self.residual(xp, fixed, capstate)
            fm = self.residual(xm, fixed, capstate)
            for i in range(n):
                J[i][j] = (fp[i] - fm[i]) / (2 * h)
        return J

    def newton(self, x, fixed, capstate=None, max_step=0.2):
        for _ in range(300):
            f = self.residual(x, fixed, capstate)
            dx = solve(self.jacobian(x, fixed, capstate), [-fi for fi in f])
            big = max(abs(d) for d in dx)
            s = min(1.0, max_step / big) if big > 0 else 1.0
            x = [xi + s * di for xi, di in zip(x, dx)]
            if big < 1e-10 and max(abs(fi) for fi in f) < 1e-12:
                return x
        raise RuntimeError("Newton did not converge")

    # ------------------------------------------------------------ analyses
    def op(self):
        """DC operating point (capacitors open), by ramping VCC up from 0."""
        x = [0.0] * len(self.NODES)
        for k in range(1, 21):
            x = self.newton(x, {"vcc": self.cfg["VCC"] * k / 20, "in": 0.0})
        self.x_op = x
        return x

    def op_report(self):
        c = self.cfg
        v = self.voltages(self.x_op, {"vcc": c["VCC"], "in": 0.0})
        ic = (c["VCC"] - v["cr"]) / c["RC"]             # into the collector node
        ie = v["er"] / c["RE"]                           # out of the emitter node
        ir1, ir2 = (c["VCC"] - v["b"]) / c["R1"], v["b"] / c["R2"]
        ib = ir1 - ir2
        # region of the device itself (its own B-E and B-C junctions)
        dvbe, dvbc = v["bi"] - v["ei"], v["bi"] - v["ci"]
        on_be, on_bc = dvbe > 0.5, dvbc > 0.5
        region = ("saturation" if on_be and on_bc else "active" if on_be
                  else "reverse-active" if on_bc else "cutoff")
        return dict(VCC=c["VCC"], VB=v["b"], VE=v["er"], VC=v["cr"], VBE=v["b"] - v["er"],
                    VCE=v["cr"] - v["er"], IC=ic, IE=ie, IB=ib, beta=ic / ib,
                    IR1=ir1, IR2=ir2, region=region, dev_vbe=dvbe, dev_vbc=dvbc)

    def ac_gain(self, freq):
        """Small-signal v(out)/v(in) at one frequency."""
        fixed = {"vcc": self.cfg["VCC"], "in": 0.0}
        J = self.jacobian(self.x_op, fixed)
        A = [[complex(a) for a in row] for row in J]
        rhs = [0j] * len(self.NODES)
        w = 2 * math.pi * freq
        for a, b, c in self.caps:
            y = 1j * w * c
            for p, q in ((a, b), (b, a)):               # current leaving p = y(vp-vq)
                if p in self.idx:
                    A[self.idx[p]][self.idx[p]] += y
                    if q in self.idx:
                        A[self.idx[p]][self.idx[q]] -= y
                    elif q == "in":
                        rhs[self.idx[p]] += y           # v(in) = 1 V small-signal
        return solve(A, rhs)[self.idx["out"]]

    def transient(self, t_stop=10e-3, dt=5e-6, vin_pp=VIN_PP, freq=F_TEST):
        c = self.cfg
        x = list(self.x_op)
        v0 = self.voltages(x, {"vcc": c["VCC"], "in": 0.0})
        vprev = [v0[a] - v0[b] for a, b, _ in self.caps]
        iprev = [0.0] * len(self.caps)
        rows = [self._row(0.0, v0)]
        steps = int(round(t_stop / dt))
        for n in range(1, steps + 1):
            t = n * dt
            fixed = {"vcc": c["VCC"], "in": 0.5 * vin_pp * math.sin(2 * math.pi * freq * t)}
            x = self.newton(x, fixed, (dt, vprev, iprev))
            v = self.voltages(x, fixed)
            for k, (a, b, cap) in enumerate(self.caps):
                vab = v[a] - v[b]
                iprev[k] = (2 * cap / dt) * (vab - vprev[k]) - iprev[k]
                vprev[k] = vab
            rows.append(self._row(t, v))
        return rows

    TRAN_COLS = ["t_s", "v_in_V", "v_out_V", "v_C_V", "v_B_V", "v_E_V", "i_R1_A", "i_R2_A",
                 "i_RC_A", "i_RE_A", "i_RL_A", "i_B_A", "i_C1_A"]

    def _row(self, t, v):
        c = self.cfg
        ir1, ir2 = (c["VCC"] - v["b"]) / c["R1"], v["b"] / c["R2"]
        irc, ire, irl = (c["VCC"] - v["cr"]) / c["RC"], v["er"] / c["RE"], v["out"] / c["RL"]
        ib = (v["b"] - v["bi"]) / BJT["RB"]
        ic1 = ir2 + ib - ir1                      # KCL at the base node
        return (t, v["in"], v["out"], v["cr"], v["b"], v["er"], ir1, ir2, irc, ire, irl, ib, ic1)


def simulate(cfg, vin_pp=VIN_PP, freq=F_TEST, cycles=10, per_cycle=200):
    """Run every analysis on one configuration and return plain data."""
    ckt = Circuit(cfg)
    ckt.op()
    r = ckt.op_report()
    av = ckt.ac_gain(freq)
    r["Av_ac"] = abs(av) * (1 if av.real > 0 else -1)
    rows = ckt.transient(t_stop=cycles / freq, dt=1 / (freq * per_cycle), vin_pp=vin_pp, freq=freq)
    tail = rows[len(rows) // 2:]
    vin = [row[1] for row in tail]
    vout = [row[2] for row in tail]
    r["vin_pp"] = max(vin) - min(vin)
    r["vout_pp"] = max(vout) - min(vout)
    mean_out = sum(vout) / len(vout)
    corr = sum(a * (b - mean_out) for a, b in zip(vin, vout))
    r["Av_tran"] = (-1 if corr < 0 else 1) * r["vout_pp"] / max(r["vin_pp"], 1e-15)
    r["sweep"] = [(f, abs(ckt.ac_gain(f))) for f in [10 ** (k / 20) for k in range(0, 101)]]
    r["rows"] = rows
    return r


# ------------------------------------------------------------- SVG charts
INK, INK2, GRID, AXIS, SURF = "#191919", "#666666", "#e6e6e6", "#a0a0a0", "#ffffff"
S1, S2 = "#257de0", "#f47230"                 # categorical slots 1 and 2
FONT = "font-family='Helvetica, Arial, sans-serif'"


def nice_ticks(lo, hi, n=6):
    span = hi - lo
    raw = span / n
    mag = 10 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw)
    start = math.ceil(lo / step - 1e-9) * step
    ticks, t = [], start
    while t <= hi + 1e-9 * step:
        ticks.append(round(t, 10))
        t += step
    return ticks


def fmt(v):
    return f"{v:g}"


def svg_chart(path, title, subtitle, xlabel, ylabel, series, xlim, ylim,
              xlog=False, points=(), right_labels=True, legend=True):
    W, H = 760, 440
    L, R, T, B = 70, 150 if right_labels else 30, 92, 56
    pw, ph = W - L - R, H - T - B

    def X(x):
        if xlog:
            return L + pw * (math.log10(x) - math.log10(xlim[0])) / (math.log10(xlim[1]) - math.log10(xlim[0]))
        return L + pw * (x - xlim[0]) / (xlim[1] - xlim[0])

    def Y(y):
        return T + ph * (1 - (y - ylim[0]) / (ylim[1] - ylim[0]))

    o = [f"<svg xmlns='http://www.w3.org/2000/svg' width='{W}' height='{H}' viewBox='0 0 {W} {H}' {FONT}>",
         f"<rect width='{W}' height='{H}' fill='{SURF}'/>",
         f"<text x='{L}' y='26' font-size='17' font-weight='600' fill='{INK}'>{title}</text>",
         f"<text x='{L}' y='46' font-size='12.5' fill='{INK2}'>{subtitle}</text>"]
    # grid + ticks
    xt = ([10 ** k for k in range(round(math.log10(xlim[0])), round(math.log10(xlim[1])) + 1)]
          if xlog else nice_ticks(*xlim))
    for t in xt:
        lbl = (f"{t/1000:g}k" if t >= 1000 else fmt(t)) if xlog else fmt(t)
        o.append(f"<line x1='{X(t):.1f}' y1='{T}' x2='{X(t):.1f}' y2='{T+ph}' stroke='{GRID}'/>")
        o.append(f"<text x='{X(t):.1f}' y='{T+ph+18}' font-size='11.5' fill='{INK2}' text-anchor='middle'>{lbl}</text>")
    for t in nice_ticks(*ylim):
        o.append(f"<line x1='{L}' y1='{Y(t):.1f}' x2='{L+pw}' y2='{Y(t):.1f}' stroke='{GRID}'/>")
        o.append(f"<text x='{L-8}' y='{Y(t)+4:.1f}' font-size='11.5' fill='{INK2}' text-anchor='end'>{fmt(t)}</text>")
    y0 = Y(0) if ylim[0] <= 0 <= ylim[1] else T + ph
    o.append(f"<line x1='{L}' y1='{y0:.1f}' x2='{L+pw}' y2='{y0:.1f}' stroke='{AXIS}'/>")
    o.append(f"<text x='{L+pw/2}' y='{H-14}' font-size='12.5' fill='{INK2}' text-anchor='middle'>{xlabel}</text>")
    o.append(f"<text transform='translate(18,{T+ph/2}) rotate(-90)' font-size='12.5' fill='{INK2}' text-anchor='middle'>{ylabel}</text>")
    # legend row
    if legend and len(series) > 1:
        lx = L
        for s in series:
            dash = f" stroke-dasharray='{s['dash']}'" if s.get("dash") else ""
            o.append(f"<line x1='{lx}' y1='68' x2='{lx+18}' y2='68' stroke='{s['color']}' stroke-width='2.5'{dash}/>")
            o.append(f"<text x='{lx+24}' y='72' font-size='12' fill='{INK}'>{s['name']}</text>")
            lx += 24 + 7.0 * len(s["name"]) + 22
    # series
    o.append(f"<clipPath id='plot'><rect x='{L}' y='{T}' width='{pw}' height='{ph}'/></clipPath>")
    label_y = []
    for s in series:
        pts = " ".join(f"{X(x):.2f},{Y(y):.2f}" for x, y in zip(s["xs"], s["ys"]))
        dash = f" stroke-dasharray='{s['dash']}'" if s.get("dash") else ""
        o.append(f"<polyline clip-path='url(#plot)' points='{pts}' fill='none' stroke='{s['color']}' "
                 f"stroke-width='2' stroke-linejoin='round' stroke-linecap='round'{dash}/>")
        if right_labels and s.get("label"):
            ly = Y(s["label_y"] if "label_y" in s else s["ys"][-1])
            for prev in label_y:                       # nudge apart
                if abs(ly - prev) < 15:
                    ly = prev + 15 if ly >= prev else prev - 15
            label_y.append(ly)
            o.append(f"<text x='{L+pw+8}' y='{ly+4:.1f}' font-size='12' fill='{INK}'>{s['label']}</text>")
    # labelled points (Q-points)
    for p in points:
        cx, cy = X(p["x"]), Y(p["y"])
        if p.get("hollow"):
            o.append(f"<circle cx='{cx:.1f}' cy='{cy:.1f}' r='5' fill='{SURF}' stroke='{INK}' stroke-width='2'/>")
        else:
            o.append(f"<circle cx='{cx:.1f}' cy='{cy:.1f}' r='6' fill='{INK}' stroke='{SURF}' stroke-width='2'/>")
        dx, anchor = (10, "start") if p.get("side", "r") == "r" else (-10, "end")
        o.append(f"<text x='{cx+dx:.1f}' y='{cy+p.get('dy', 4):.1f}' font-size='11.5' fill='{INK}' "
                 f"text-anchor='{anchor}'>{p['name']}</text>")
    o.append("</svg>")
    with open(path, "w") as fh:
        fh.write("\n".join(o))


# --------------------------------------------------------------------- main
def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "out")
    os.makedirs(out, exist_ok=True)

    results = {}
    for cfg in CONFIGS:
        r = simulate(cfg)
        rows = r["rows"]
        results[cfg["key"]] = r
        with open(os.path.join(out, f"tran_{cfg['key']}.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(Circuit.TRAN_COLS)
            w.writerows(rows)
        print(f"{cfg['name']}: IC={r['IC']*1e3:.3f} mA  VCE={r['VCE']:.3f} V  "
              f"beta={r['beta']:.1f}  Av={r['Av_tran']:.2f}")

    # ---- results table
    def mA(v):
        return f"{v*1e3:.2f}"

    keys = ["designed", "plan", "rev", "d2", "d2rev"]
    hdr = ["Quantity", "As designed", "**According to plan**", "Reversed (meas. parts)",
           "Measured day 1", "R1=2.05k", "R1=2.05k reversed", "Measured day 2"]
    lines = ["# EE315 BC547 CE amplifier - minispice results", "",
             "Simulated with minispice.py (Gummel-Poon, NXP BC547B model, 27 C). "
             "\"According to plan\" = measured resistor values + VCC = 9.196 V, transistor the right way round. "
             f"Input {VIN_PP*1e3:.1f} mVp-p at 1 kHz (as in Table 4).", "",
             "| " + " | ".join(hdr) + " |", "|" + "---|" * len(hdr)]
    d1, d2 = MEAS["day1"], MEAS["day2"]
    spec = [("V_B (V)", "VB", lambda v: f"{v:.3f}"), ("V_E (V)", "VE", lambda v: f"{v:.3f}"),
            ("V_C (V)", "VC", lambda v: f"{v:.3f}"), ("V_BE (V)", "VBE", lambda v: f"{v:.3f}"),
            ("V_CE (V)", "VCE", lambda v: f"{v:.3f}"), ("I_C (mA)", "IC", mA),
            ("I_E (mA)", "IE", mA), ("I_B (uA)", "IB", lambda v: f"{v*1e6:.1f}"),
            ("beta = I_C/I_B", "beta", lambda v: f"{v:.1f}")]
    for label, k, f in spec:
        def m(d):
            v = d.get(k)
            return "" if v is None else (v if isinstance(v, str) else f(v))
        cells = [f(results[x][k]) for x in keys]
        lines.append(f"| {label} | {cells[0]} | **{cells[1]}** | {cells[2]} | {m(d1)} | "
                     f"{cells[3]} | {cells[4]} | {m(d2)} |")
    g = [results[x] for x in keys]
    lines.append(f"| v_out (mVp-p) | {g[0]['vout_pp']*1e3:.1f} | **{g[1]['vout_pp']*1e3:.1f}** | "
                 f"{g[2]['vout_pp']*1e3:.1f} | | {g[3]['vout_pp']*1e3:.1f} | {g[4]['vout_pp']*1e3:.1f} | 80.4 |")
    lines.append(f"| A_v, transient | {g[0]['Av_tran']:.2f} | **{g[1]['Av_tran']:.2f}** | {g[2]['Av_tran']:.2f} | | "
                 f"{g[3]['Av_tran']:.2f} | {g[4]['Av_tran']:.2f} | {MEAS['gain']} |")
    sac = [r["Av_ac"] for r in g]
    lines.append(f"| A_v, small-signal AC | {sac[0]:.2f} | **{sac[1]:.2f}** | {sac[2]:.2f} | | "
                 f"{sac[3]:.2f} | {sac[4]:.2f} | |")
    lines += ["", "Measured gain (-4.14) is listed under day 2, as in the report. "
              "I_C/I_E/I_B are taken from the voltages across R_C, R_E and R1/R2, like in the lab."]
    with open(os.path.join(out, "results.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

    # ---- figure 1: waveform, according to plan (last 3 cycles)
    p = results["plan"]
    rows = [row for row in p["rows"] if row[0] >= 7e-3 - 1e-12]
    t = [(row[0] - 7e-3) * 1e3 for row in rows]
    vin = [row[1] * 1e3 for row in rows]
    vout0 = sum(row[2] for row in rows) / len(rows)
    vout = [(row[2] - vout0) * 1e3 for row in rows]
    lim = math.ceil(max(map(abs, vout)) / 10) * 10 + 10
    svg_chart(os.path.join(out, "fig_waveform_plan.svg"),
              "Simulated input and output at 1 kHz, according to plan",
              f"v_in {p['vin_pp']*1e3:.1f} mVp-p, v_out {p['vout_pp']*1e3:.1f} mVp-p, "
              f"A_v = {p['Av_tran']:.2f} (inverted). minispice, BC547B model",
              "Time (ms)", "Voltage (mV)",
              [dict(name="v_in", label="v_in", xs=t, ys=vin, color=S1, label_y=max(vin)),
               dict(name="v_out", label="v_out", xs=t, ys=vout, color=S2, label_y=min(vout))],
              (0, 3), (-lim, lim))

    # ---- figure 2: load lines with Q-points
    c = CONFIGS[1]
    rdc, rac = c["RC"] + c["RE"], c["RC"] * c["RL"] / (c["RC"] + c["RL"]) + c["RE"]
    pl = results["plan"]
    icq, vceq = pl["IC"] * 1e3, pl["VCE"]
    vce_ac_max = vceq + icq * 1e-3 * rac
    pts = [dict(name=f"Simulated, plan ({vceq:.2f} V, {icq:.2f} mA)", x=vceq, y=icq, side="l", dy=-10),
           dict(name=f"Simulated, reversed ({results['rev']['VCE']:.2f} V, {results['rev']['IC']*1e3:.2f} mA)",
                x=results["rev"]["VCE"], y=results["rev"]["IC"] * 1e3, side="l", dy=20),
           dict(name=f"Measured day 1 ({d1['VCE']} V, {d1['IC']*1e3:.2f} mA)", x=d1["VCE"],
                y=d1["IC"] * 1e3, hollow=True, dy=-10),
           dict(name=f"Measured day 2 ({d2['VCE']} V, {d2['IC']*1e3:.2f} mA)", x=d2["VCE"],
                y=d2["IC"] * 1e3, hollow=True, dy=-10)]
    svg_chart(os.path.join(out, "fig_loadlines.svg"),
              "DC and AC load lines with simulated and measured Q-points",
              f"Measured parts, V_CC = {c['VCC']} V. R_DC = R_C + R_E = {rdc:.0f} ohm, "
              f"R_AC = R_C||R_L + R_E = {rac:.0f} ohm",
              "V_CE (V)", "I_C (mA)",
              [dict(name="DC load line", label="DC load line", xs=[0, c["VCC"]],
                    ys=[c["VCC"] / rdc * 1e3, 0], color=S1, label_y=0.35),
               dict(name="AC load line", label="AC load line", xs=[0, vce_ac_max],
                    ys=[icq + vceq / rac * 1e3, 0], color=S2, dash="6 4", label_y=0.9)],
              (0, 10), (0, 6), points=pts, right_labels=False)

    # ---- figure 3: gain vs frequency
    ser = [dict(name="According to plan", label=f"Plan ({abs(results['plan']['Av_ac']):.2f})",
                xs=[f for f, _ in results["plan"]["sweep"]],
                ys=[a for _, a in results["plan"]["sweep"]], color=S1),
           dict(name="Transistor reversed", label=f"Reversed ({abs(results['rev']['Av_ac']):.2f})",
                xs=[f for f, _ in results["rev"]["sweep"]],
                ys=[a for _, a in results["rev"]["sweep"]], color=S2)]
    top = math.ceil(max(max(s["ys"]) for s in ser)) + 1
    svg_chart(os.path.join(out, "fig_gain_vs_freq.svg"),
              "Simulated gain magnitude vs frequency",
              "Small-signal |v_out / v_in|, measured parts. 1 kHz is in the flat mid-band; "
              "low-frequency roll-off is the 10 uF coupling caps",
              "Frequency (Hz)", "|A_v| (V/V)", ser, (1, 1e5), (0, top), xlog=True)

    print("\nwrote", out)


if __name__ == "__main__":
    main()
