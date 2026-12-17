"""Paper 73: phase transfer J = 1 + dF/dTheta_i from 64 initial phases.
(A) surface values; (B) free regime (V = 0 after the surface) with external radiation rho_r = r E_s, closed solution, infinite time;
(C) energy-conserving matching (fraction f of the radial kinetic energy becomes radiation), closed solution, infinite time;
(D) full potential kept, external radiation r = 1000: F at n = 8 (plateau) and n = 14 (late surface), numerical;
(E) full potential kept, energy-conserving matching with f = 1: F at n = 6, 7, 8, 10, numerical.
Usage: [J73_RHO=0.01] [J73_B=1e-7] [J73_XS=0.05] python3 j73.py [N_phases] [skipD]
"""
import sys, time, numpy as np, tam68 as m, f70
from scipy.integrate import solve_ivp
from multiprocessing import Pool
from dogrula73_lib import surface, closed, Bv, rho_i, XS
TAG = "%g_B%g" % (rho_i, Bv) + ("" if XS == 0.05 else "_x%g" % XS)
NPH = int(sys.argv[1]) if len(sys.argv) > 1 else 64
SKIPD = len(sys.argv) > 2
NM = 16
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush(); open("j73_%s_cikti.txt" % TAG, "w").write("\n".join(out) + "\n")
def matched(ys, f):
    q = m.QQ; s_, sg, x, u, pr, pi_ = ys[1:7]; sd, sgd, xd, ud, prd, pid = ys[7:13]; D = 2*s_ - 4*q*x*x; rho = np.hypot(pr, pi_)
    rhod = (pr*prd + pi_*pid)/rho; thd = (pr*pid - pi_*prd)/rho**2; Dd = 2*sd - 8*q*x*xd
    Krad = Dd**2/(4*D*D) + (2*q/D)*xd*xd + rhod**2
    c = np.sqrt(1 - f); y2 = ys.copy(); rd2 = c*rhod
    y2[7] = c*sd; y2[9] = c*xd; y2[11] = rd2*pr/rho - thd*pi_; y2[12] = rd2*pi_/rho + thd*pr
    return y2, f*Krad
def one(j):
    """All quantities for the phase Theta_i = 2 pi j / NPH."""
    res = phase(2*np.pi*j/NPH); res["j"] = j
    try:
        open("j73_%s_fazlar.txt" % TAG, "a").write(repr(res) + "\n")
    except OSError as e:
        print("save failed", e)
    return res
def phase(th):
    t0 = time.time(); ts, ys = surface(th); g0, d0 = f70.parts(ys); Fs = g0 + d0
    Vs = m.V(ys[1:7], Bv, 0.0, "full"); Es = m.Lkf(*ys[1:7], *ys[7:13]) + Vs
    res = dict(th=th, ts=ts, Fs=Fs, VsK=Vs/(Es - Vs), pas=f70.st(ys, Bv)["pa"], B=[], C=[], D=None)
    for r in (1.0, 10.0, 100.0, 1000.0):
        res["B"].append(closed(ys, r*Es, np.inf))
    for f in (0.5, 0.9, 0.99, 0.999, 1.0):
        y2, rr0 = matched(ys, f); res["C"].append(closed(y2, rr0 + Vs, np.inf))   # free regime: V_s goes into the radiation, so H is continuous
    if not SKIPD:
        st0 = f70.st(ys, Bv)
        def full(y0, rr0, ns):
            """Full potential kept after the surface, radiation rr0 (A_s/A)^4; variable ln t; states at n = ln(A/A_s) in ns."""
            Ns = y0[0]
            def rhs(lt, y):
                t = np.exp(lt); qv, qd = y[1:7], y[7:13]; L = m.Lkf(*qv, *qd)
                V = m.V(qv, Bv, 0.0, "full"); H = np.sqrt((L + V + rr0*np.exp(-4*(y[0] - Ns)))/3)
                qdd = -np.array(m.accf(*qv, *qd), float) - 3*H*qd - 0.5*np.array(m.Gif(*qv), float) @ m.gradV(qv, Bv, 0.0, "full")
                return t*np.concatenate([[H], qd, qdd, [qv[2]*qd[3], m.AS*(qd[1] - 4*m.QQ*qv[2]*qd[3]), -6*H*L]])
            evs = [(lambda nn: (lambda lt, y: y[0] - Ns - nn))(n) for n in ns]; evs[-1].terminal = True
            sol = solve_ivp(rhs, [np.log(ts), np.log(ts) + 60], y0, method="DOP853", rtol=1e-10, atol=1e-26, events=evs)
            ok = sol.status == 1 and all(len(e) == 1 for e in sol.t_events); D = []
            if ok:
                for i in range(len(ns)):
                    y = sol.y_events[i][0]; g, d = f70.parts(y); st = f70.st(y, Bv)
                    rr = rr0*np.exp(-4*(y[0] - Ns)); Vn = m.V(y[1:7], Bv, 0.0, "full"); D.append((g + d - Fs, st["pa"], st["x"], st["Delta"], Vn/rr, rr/(rr + m.Lkf(*y[1:7], *y[7:13]) + Vn)))
            return (ok, sol.message, [len(e) for e in sol.t_events], D)
        res["D"] = full(ys, 1000.0*Es, (8, 14))
        y2, rr0 = matched(ys, 1.0); res["E"] = full(y2, rr0, (6, 7, 8, 10))
    res["sec"] = time.time() - t0
    return res
def line(name, v, xs=None, Ds=None):
    a, b, c, _, _ = f70.jstats(v, NM); a8, b8, c8, _, _ = f70.jstats(v, 8)
    s = "    %-22s  %+.6e  %+.6e  %.6e   [%+.6e  %+.6e]   %+.6e .. %+.6e" % (name, a, b, c, a8, b8, v.min(), v.max())
    if xs is not None: s += "   x_max %.5f  Delta_min %.4f  Delta_max %.4f" % (xs.max(), Ds.min(), Ds.max())
    p_(s)
if __name__ == "__main__":
    open("j73_%s_fazlar.txt" % TAG, "w").close()                    # per-phase record of this run
    with Pool(2) as pool: R = pool.map(one, range(NPH), chunksize=1)
    R.sort(key=lambda d: d["j"])
    p_("Paper 73, J = 1 + dF/dTheta_i from %d phases; rho_i = %g, B = %g, surface x = %g; Fourier harmonics up to %d (in brackets: up to 8)" % (NPH, rho_i, Bv, XS, NM))
    p_("    quantity                J(0) - 1       J(pi) - 1      <J^2> - 1       [J(0) - 1       J(pi) - 1]      range of the quantity over the phases")
    Fs = np.array([d["Fs"] for d in R]); line("(A) F_s (surface)", Fs)
    p_("    V_s/K_s over the phases: %.3e .. %.3e" % (min(d["VsK"] for d in R), max(d["VsK"] for d in R)))
    p_("(B) free regime, external radiation rho_r = r E_s, infinite time: tail F_inf - F_s alone, then total F_inf")
    for i, r in enumerate((1, 10, 100, 1000)):
        T = np.array([d["B"][i][0] for d in R]); xs = np.array([d["B"][i][1] for d in R]); Ds = np.array([d["B"][i][2] for d in R])
        line("r = %-5g tail" % r, T, xs, Ds); line("r = %-5g total" % r, Fs + T)
    p_("(C) energy-conserving matching, fraction f of the radial kinetic energy (plus V_s) into radiation, infinite time")
    for i, f in enumerate((0.5, 0.9, 0.99, 0.999, 1.0)):
        T = np.array([d["C"][i][0] for d in R]); xs = np.array([d["C"][i][1] for d in R]); Ds = np.array([d["C"][i][2] for d in R])
        line("f = %-5g tail" % f, T, xs, Ds); line("f = %-5g total" % f, Fs + T)
    if not SKIPD:
        bad = [d["j"] for d in R if not d["D"][0]]
        p_("(D) full potential, external radiation r = 1000; integrations that did not reach both surfaces: %s" % (bad if bad else "none"))
        if not bad:
            for i, n in enumerate((8, 14)):
                T = np.array([d["D"][3][i][0] for d in R]); pr = np.array([d["D"][3][i][1] for d in R]); xs = np.array([d["D"][3][i][2] for d in R]); Ds = np.array([d["D"][3][i][3] for d in R]); vr = np.array([d["D"][3][i][4] for d in R])
                line("n = %-2d tail" % n, T, xs, Ds); line("n = %-2d total" % n, Fs + T)
                pm = max(abs(d["pas"]) for d in R)
                p_("        p_alpha/max|p_alpha,s|: %+.4e .. %+.4e    V/rho_r: %.3e .. %.3e" % (pr.min()/pm, pr.max()/pm, vr.min(), vr.max()))
    if not SKIPD:
        bad = [d["j"] for d in R if not d["E"][0]]
        p_("(E) full potential, energy-conserving matching f = 1; integrations that did not reach all surfaces: %s" % (bad if bad else "none"))
        if not bad:
            for i, n in enumerate((6, 7, 8, 10)):
                T = np.array([d["E"][3][i][0] for d in R]); pr = np.array([d["E"][3][i][1] for d in R]); xs = np.array([d["E"][3][i][2] for d in R]); Ds = np.array([d["E"][3][i][3] for d in R]); vr = np.array([d["E"][3][i][4] for d in R])
                line("n = %-2d tail" % n, T, xs, Ds); line("n = %-2d total" % n, Fs + T)
                pm = max(abs(d["pas"]) for d in R); k = NPH//4
                p_("        p_alpha/max|p_alpha,s|: %+.4e .. %+.4e    V/rho_r: %.3e .. %.3e    Theta_i = pi/2: tail %+.9e  p_alpha/p_s %+.6f" % (pr.min()/pm, pr.max()/pm, vr.min(), vr.max(), T[k], pr[k]/R[k]["pas"]))
    p_("    seconds per phase: %.1f .. %.1f" % (min(d["sec"] for d in R), max(d["sec"] for d in R)))
