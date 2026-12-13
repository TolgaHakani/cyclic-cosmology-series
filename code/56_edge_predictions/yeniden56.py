# -*- coding: utf-8 -*-
"""yeniden56.py — Makale 55'in iki tablosu yerel türevli f_NL ile yeniden (150 köşelik ızgara, 36 evre, 5 noktalı sonlu fark).
   python yeniden56.py ns 0.9649      ölçekleme çözümü, potansiyel n_s ile sabit (ns55'in karşılığı)
   python yeniden56.py pre 300        gözlenen n_s = 0,9682, sonlu ön evre (onevre55'in karşılığı)
Sayılan: (a) Makale 54 ölçütü: α0 = π/2'de beş sınama + f_NL'si Planck 2σ'da olan bütün evrelerde hacim ≤ 2;  (b) en az bir evrede geçen köşe;  (c) geçen evre payı."""
import runpy, numpy as np, csv, os, sys, time
from scipy.optimize import brentq
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here); mode, val = sys.argv[1], float(sys.argv[2])
S = runpy.run_path(os.path.join(here, "sinama55k.py"), run_name="lib"); tests0, BG, setup, traj, fG, S2 = S["tests"], S["BG"], S["setup"], S["traj"], S["fG"], S["S2"]
T = tests0.__globals__; KG = setup.__globals__; FAM = KG["FAM"]; Ntop, T_of_H, Pz, MP, M11, Lr = T["Ntop"], T["T_of_H"], T["Pz"], T["MP"], T["M11"], T["Lr"]
fam = lambda g: (1.5 + g/3, 1.5 - g, (1.5 + g/3)**2 + (1.5 - g)**2/3); ns_of = lambda g: 1 + 2*(-2*g/3 + 4*g*g/9)/(2 + 4*g*g/9)
if mode == "ns":
    g = brentq(lambda g: ns_of(g) - val, 0, 0.5); n, m, eps = fam(g); T["NS"] = val; tests = tests0; info = f"n_s = {val}: γ = {g:.4f}"
else:
    E = runpy.run_path(os.path.join(here, "eyer55.py"), run_name="lib"); history = E["history"]; NS = 0.9682
    def loc(g):
        n, m, eps = fam(g); c, tc, XW, sol = history(eps, smax=1.5*(val + 90) + 60); se = brentq(lambda s: sol(s)[1].real - val, 9.5, 1.5*(val + 80)); X = sol(se)[0].real
        return 1 + 2*(X*X/2 - 2*n*X/c)/(X*X/2 - 1), (c, sol, se)
    g = brentq(lambda g: loc(g)[0] - NS, 0.03, 0.2, xtol=1e-6); n, m, eps = fam(g); c, sol, se = loc(g)[1]
    ss = np.linspace(se, se + 1.5*82, 6000); Y = np.array([sol(s) for s in ss]); X = Y[:, 0].real; Nk = Y[:, 1].real - val; el = X*X/2
    cum = lambda f: np.concatenate([[0], np.cumsum(0.5*(f[1:] + f[:-1])*np.diff(Nk))]); Q = cum((el - 2*n*X/c)/(el - 1)); G = cum((2/3)*(n - m)*(X/c)/(el - 1)); Ec = cum(el/(el - 1)); I = lambda arr, x: np.interp(x, Nk, arr)
    def tests(thd, Aw, cc):
        def parts(lnT):
            Nt = Ntop(np.exp(lnT)); dN = brentq(lambda d: d + np.log(Lr) + I(G, d) - Nt, 1.0, 80.0); Nd = Nt - dN; ew = I(X, dN)**2/2
            Hd = np.sqrt(Pz)*2*np.pi/(abs(cc["n1"])*Aw*np.sqrt(2)*(ew - 1)*np.exp(-I(Q, dN))); return dN, Nd, Hd, Hd*np.exp(1.5*Nd)
        try: lnT = brentq(lambda x: x - np.log(T_of_H(parts(x)[3])), np.log(1e3), np.log(1e19))
        except ValueError: return None
        dN, Nd, Hd, Huv = parts(lnT); return dict(Hd=Hd, Hk=Hd*np.exp(-I(Ec, dN)), need=Hd*MP*Lr*np.exp(I(G, dN)), Huv=Huv, gw=(2/np.pi**2)*Huv**2, Trh=np.exp(lnT), Nd=Nd)
    KG["XS"] = sol(se + 1.5*61.6 - 23.7)[0].real/c; info = f"N_ön = {val:.0f}: γ = {g:.4f}, XS = {KG['XS']:.5f}"
thd = float(np.degrees(np.arctan(m/(np.sqrt(3)*n)))); FAM[thd] = (n, m); M = 36; al = np.linspace(0, 2*np.pi, M, endpoint=False); h = al[1] - al[0]; q = M//4
xs_of = lambda y: np.exp(y[0]/S2)*np.cosh(2*max(y[2], 0)/np.sqrt(6))**1.5; t0 = time.time(); rows = []
for rho_ in [1/6, 0.2, 0.28]:
    for Aw in [1.5, 2.0, 2.5, 3.0, 4.0]:
        if (thd, Aw) not in BG: BG[(thd, Aw)] = setup(thd, Aw)
        Vbg, n_, m_, P0, Pw, rw = BG[(thd, Aw)]
        for beta in [0.01, 0.015, 0.02, 0.025, 0.03]:
            for r in [0.5, 1.0]:
                B = beta*rw*np.exp(2*S2*Pw)/abs(fG(Pw, 1e-14, rho_)[2]); par = (B, r, rho_, Aw)
                yw = traj(Vbg, n_, m_, P0, par, np.pi/2, want="wall"); rr = yw[1]/rw if yw[0] is not None else np.nan
                Y_ = [traj(Vbg, n_, m_, P0, par, a0, rho_stop=np.log(rw) + 24.0)[0] for a0 in al]
                if any(y is None for y in Y_): continue
                N = np.array([y[8] for y in Y_]); R = lambda s: np.roll(N, -s); N1 = (-R(2) + 8*R(1) - 8*R(-1) + R(-2))/(12*h); N2 = (-R(2) + 16*R(1) - 30*N + 16*R(-1) - R(-2))/(12*h*h)
                with np.errstate(divide="ignore", invalid="ignore"): f = (5/6)*N2/N1**2
                Tt = [tests(thd, Aw, dict(n1=abs(N1[j]), kmed=0.0, kmax=0.0, fnl=f[j], rr=rr)) if abs(N1[j]) > 1e-6 else None for j in range(M)]
                if Tt[q] is None: continue
                Na = Tt[q]["Nd"]/2; y0, _ = traj(Vbg, n_, m_, P0, None, 0.0, rho_stop=np.log(rw) + 6*Na); s0 = xs_of(y0)
                lr = np.array([abs(np.log(xs_of(traj(Vbg, n_, m_, P0, par, a0, rho_stop=np.log(rw) + 6*Na)[0])/s0)) for a0 in al]); okf = np.abs(f + 0.9) < 10.2
                bs = np.array([bool(t is not None and t["Hk"] < 1.8e-4 and t["need"] < M11 and t["Huv"] <= 0.1 and t["gw"] < 0.05 and -11.1 < f[j] < 9.3 and 0.7 < rr < 1.3) for j, t in enumerate(Tt)]); dr = bs & (lr < np.log(2))
                rows.append(dict(mode=mode, val=val, gamma=g, theta=thd, rho=round(rho_, 3), Aw=Aw, beta=beta, r=r, f90=f[q], base90=bool(bs[q]), ok54=bool(bs[q] and okf.any() and lr[okf].max() < np.log(2)), direct90=bool(dr[q]), nphase=int(dr.sum()),
                                 Huv90=Tt[q]["Huv"], need90=Tt[q]["need"], Nd90=Tt[q]["Nd"], fmed=float(np.median(f[dr])) if dr.any() else np.nan))
c_ = lambda k: sum(x[k] for x in rows); fp = [x["fmed"] for x in rows if x["nphase"] > 0]
line = f"{info}, θ = {thd:.3f}°: {len(rows)} köşe; π/2'de temel {c_('base90')}; Makale 54 ölçütü {c_('ok54')}; π/2 evresi kendi ölçütüyle {c_('direct90')}; en az bir evrede {sum(x['nphase'] > 0 for x in rows)}; geçen evre payı {c_('nphase')/(M*len(rows)):.3f}; geçen köşelerde f_NL ortancası {np.median(fp):+.2f}   [{time.time()-t0:.0f} s]"
print(line, flush=True); tag = f"{mode}_{sys.argv[2]}"
with open(os.path.join(here, f"yeniden56_tablo_{tag}.csv"), "w", newline="", encoding="utf-8") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
open(os.path.join(here, f"yeniden56_cikti_{tag}.txt"), "w", encoding="utf-8").write(line + "\n")
