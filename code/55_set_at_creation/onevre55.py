# -*- coding: utf-8 -*-
"""onevre55.py — Sonlu ön evre: yaratılıştan CMB kiplerinin çıkışına N_ön k-e-kat geçmişse beş sınama + doğrudan kayma ölçütü.
Gözlenen n_s = 0,9682 sabit tutulur; potansiyel (tek parametreli biçim, γ) öyle seçilir ki CMB çıkışındaki yerel eğim bu değeri versin.
Sınamalar sinama53k ile aynı; üsler ölçekleme değerleri yerine eyer tarihinin X(N_k)'sı üzerinden integrallenir:
   q = (ε_l - 2nX/c)/(ε_l - 1),  g_L = (2/3)(n - m)(X/c)/(ε_l - 1),  ε_l = X²/2;  duvardaki dönüşüm X = XS·c başlangıç hızıyla (karma55).
Kullanım: python onevre55.py 100 300"""
import runpy, numpy as np, time, csv, os, sys
from scipy.optimize import brentq
here = os.path.dirname(os.path.abspath(__file__))
E = runpy.run_path(os.path.join(here, "eyer55.py"), run_name="lib"); history = E["history"]
os.chdir(here); H = runpy.run_path(os.path.join(here, "hacim55.py"), run_name="lib"); corner = H["corner"]; CG = corner.__globals__
T = H["tests"].__globals__; KG = H["setup"].__globals__; FAM = KG["FAM"]; Ntop, T_of_H, Pz, MP, M11, Lr = T["Ntop"], T["T_of_H"], T["Pz"], T["MP"], T["M11"], T["Lr"]
NS = 0.9682; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
def fam(g): n = 1.5 + g/3; m = 1.5 - g; return n, m, n*n + m*m/3
def build(Npre):
    def loc(g):
        n, m, eps = fam(g); c, tc, XW, sol = history(eps, smax=1.5*(Npre + 90) + 60)
        se = brentq(lambda s: sol(s)[1].real - Npre, 9.5, 1.5*(Npre + 80)); X = sol(se)[0].real
        return 1 + 2*(X*X/2 - 2*n*X/c)/(X*X/2 - 1), (n, m, eps, c, sol, se)
    g = brentq(lambda g: loc(g)[0] - NS, 0.03, 0.2, xtol=1e-6); n, m, eps, c, sol, se = loc(g)[1]
    ss = np.linspace(se, se + 1.5*82, 6000); Y = np.array([sol(s) for s in ss]); X = Y[:, 0].real; Nk = Y[:, 1].real - Npre; el = X*X/2
    q = (el - 2*n*X/c)/(el - 1); gL = (2/3)*(n - m)*(X/c)/(el - 1); cum = lambda f: np.concatenate([[0], np.cumsum(0.5*(f[1:] + f[:-1])*np.diff(Nk))])
    return dict(g=g, n=n, m=m, eps=eps, c=c, Nk=Nk, X=X, Q=cum(q), G=cum(gL), Ecum=cum(el/(el - 1)), sol=sol, se=se)
def make_tests(B):
    I = lambda arr, x: np.interp(x, B["Nk"], arr)
    def tests(thd, Aw, c):
        def parts(lnT):
            Nt = Ntop(np.exp(lnT)); dN = brentq(lambda d: d + np.log(Lr) + I(B["G"], d) - Nt, 1.0, 80.0); Nd = Nt - dN; ew = I(B["X"], dN)**2/2
            Hd = np.sqrt(Pz)*2*np.pi/(abs(c["n1"])*Aw*np.sqrt(2)*(ew - 1)*np.exp(-I(B["Q"], dN))); return dN, Nd, Hd, Hd*np.exp(1.5*Nd)
        try: lnT = brentq(lambda x: x - np.log(T_of_H(parts(x)[3])), np.log(1e3), np.log(1e19))     # üst sınır: ΔN_k ≤ 80 (tablolanan aralık)
        except ValueError: return None
        dN, Nd, Hd, Huv = parts(lnT)
        d = dict(Hd=Hd, Hk=Hd*np.exp(-I(B["Ecum"], dN)), Ra=np.sqrt(0.001/0.999)*abs(c["n1"]), need=Hd*MP*Lr*np.exp(I(B["G"], dN)), Huv=Huv, gw=(2/np.pi**2)*Huv**2,
                 Trh=np.exp(lnT), Nd=Nd, drift=np.exp(1.5*abs(c["kmed"])*Nd), driftmax=np.exp(1.5*c["kmax"]*Nd), dN=dN)
        d["ok"] = bool(d["Hk"] < 1.8e-4 and d["need"] < M11 and Huv <= 0.1 and d["gw"] < 0.05 and -11.1 < c["fnl"] < 9.3 and d["drift"] <= 2 and 0.7 < c["rr"] < 1.3)
        return d
    return tests
t0 = time.time(); rows = []
for Npre in [float(x) for x in sys.argv[1:]]:
    B = build(Npre); n, m, c = B["n"], B["m"], B["c"]; thd = float(np.degrees(np.arctan(m/(np.sqrt(3)*n))))
    Xw = B["sol"](B["se"] + 1.5*61.6 - 23.7)[0].real; KG["XS"] = Xw/c; FAM[thd] = (n, m); CG["tests"] = make_tests(B); CG["BG"].clear()
    p_(f"N_ön = {Npre:.0f}: γ = {B['g']:.4f}, θ = {thd:.3f}°, (n, m) = ({n:.4f}, {m:.4f}), çekici ε - 3 = {B['eps']-3:.5f};  CMB çıkışında ε_etkin - 3 = {B['X'][0]**2/2-3:.5f}, duvarda {np.interp(61.6, B['Nk'], B['X'])**2/2-3:.5f};  XS = {Xw/c:.5f}")
    s = []
    for rho_ in [1/6, 0.2, 0.28]:
        for Aw in [1.5, 2.0, 2.5, 3.0, 4.0]:
            for beta in [0.01, 0.015, 0.02, 0.025, 0.03]:
                for r in [0.5, 1.0]:
                    x = corner(thd, Aw, beta, r, rho_)
                    if x is not None: s.append(dict(Npre=Npre, gamma=B["g"], theta=thd, rho=round(rho_, 3), Aw=Aw, beta=beta, r=r, **x))
    rows += s; ok = [x for x in s if x["ok_direct"]]; cnt = lambda k: sum(x[k] for x in s)
    fails = dict(S4=int(sum(x["need"] >= M11 for x in s)), S5=int(sum(x["Huv"] > 0.1 or x["gw"] >= 0.05 for x in s)), fNL=int(sum(not (-11.1 < x["fnl"] < 9.3) for x in s)), yorunge=int(sum(not (0.7 < x["rr"] < 1.3) for x in s)))
    p_(f"   {len(s)} köşe: temel {cnt('base')}, doğrudan {cnt('ok_direct')};  kalma: {fails}" + (f";  geçenlerde ΔN_k = {min(x['dN'] for x in ok):.1f}–{max(x['dN'] for x in ok):.1f}, N_d = {min(x['Nd'] for x in ok):.2f}–{max(x['Nd'] for x in ok):.2f}, H_UV ≤ {max(x['Huv'] for x in ok):.3f}, M11 = {min(x['need'] for x in ok):.2e}–{max(x['need'] for x in ok):.2e}, f_NL = {min(x['fnl'] for x in ok):+.1f}…{max(x['fnl'] for x in ok):+.1f}" if ok else "") + f"   [{time.time()-t0:.0f} s]")
tag = "_".join(sys.argv[1:])
with open(os.path.join(here, f"onevre55_tablo_{tag}.csv"), "w", newline="", encoding="utf-8") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
open(os.path.join(here, f"onevre55_cikti_{tag}.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
