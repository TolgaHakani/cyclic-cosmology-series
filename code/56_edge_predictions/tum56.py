# -*- coding: utf-8 -*-
"""tum56.py — Makale 53/54'ün 300 köşesi, evre evre: 48 aksiyon evresinin her birinde yerel türevlerle (5 noktalı sonlu fark)
   f_NL = (5/6) N''/N'^2,  g_NL = (25/54) N'''/N'^3,  genlik |N'(α0)|
ve o evrenin kendi genliğiyle beş sınama (sinama53k.tests) + doğrudan kayma ölçütü (hacim54t ile aynı ölçü: s = Re f_+ çarpışmada, β = 0 yörüngesine oranı ≤ 2).
Makale 52–55 yalnız α0 = π/2'yi, iki harmonikli N(α0) ile sınamıştı.   Kullanım: python tum56.py 0 2   (parça 0, toplam 2 parça)"""
import runpy, numpy as np, csv, os, sys, time
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
S = runpy.run_path(os.path.join(here, "sinama53k.py"), run_name="lib"); tests, BG, setup, traj, fG, S2 = S["tests"], S["BG"], S["setup"], S["traj"], S["fG"], S["S2"]
part, nparts = int(sys.argv[1]), int(sys.argv[2]); M = 48; al = np.linspace(0, 2*np.pi, M, endpoint=False); h = al[1] - al[0]
xs_of = lambda y: np.exp(y[0]/S2)*np.cosh(2*max(y[2], 0)/np.sqrt(6))**1.5
grid = [(thd, rho_, Aw, beta, r) for thd in [28.9, 28.7] for rho_ in [1/6, 0.2, 0.28] for Aw in [1.5, 2.0, 2.5, 3.0, 4.0] for beta in [0.01, 0.015, 0.02, 0.025, 0.03] for r in ([0.5, 1.0, 2.0] if thd == 28.9 else [1.0])]
t0 = time.time(); rows = []
for ic, (thd, rho_, Aw, beta, r) in enumerate(grid):
    if ic % nparts != part: continue
    if (thd, Aw) not in BG: BG[(thd, Aw)] = setup(thd, Aw)
    Vbg, n, m, P0, Pw, rw = BG[(thd, Aw)]; B = beta*rw*np.exp(2*S2*Pw)/abs(fG(Pw, 1e-14, rho_)[2]); par = (B, r, rho_, Aw)
    yw = traj(Vbg, n, m, P0, par, np.pi/2, want="wall"); rr = yw[1]/rw if yw[0] is not None else np.nan
    Y = [traj(Vbg, n, m, P0, par, a0, rho_stop=np.log(rw) + 24.0)[0] for a0 in al]
    if any(y is None for y in Y): print("atlandı", ic, flush=True); continue
    N = np.array([y[8] for y in Y]); R = lambda s: np.roll(N, -s)
    N1 = (-R(2) + 8*R(1) - 8*R(-1) + R(-2))/(12*h); N2 = (-R(2) + 16*R(1) - 30*N + 16*R(-1) - R(-2))/(12*h*h); N3 = (-R(3) + 8*R(2) - 13*R(1) + 13*R(-1) - 8*R(-2) + R(-3))/(8*h**3)
    with np.errstate(divide="ignore", invalid="ignore"): f = (5/6)*N2/N1**2; g = (25/54)*N3/N1**3
    T = [tests(thd, Aw, dict(n1=abs(N1[j]), kmed=0.0, kmax=0.0, fnl=f[j], rr=rr)) if abs(N1[j]) > 1e-6 else None for j in range(M)]
    nd = [t["Nd"] for t in T if t is not None]; Na = (T[M//4]["Nd"] if T[M//4] is not None else np.median(nd))/2 if nd else 1.85
    y0, _ = traj(Vbg, n, m, P0, None, 0.0, rho_stop=np.log(rw) + 6*Na); s0 = xs_of(y0)
    for j, a0 in enumerate(al):
        yc, _ = traj(Vbg, n, m, P0, par, a0, rho_stop=np.log(rw) + 6*Na); rat = xs_of(yc)/s0 if yc is not None else np.inf; t = T[j]
        base = bool(t is not None and t["Hk"] < 1.8e-4 and t["need"] < 4e16 and t["Huv"] <= 0.1 and t["gw"] < 0.05 and -11.1 < f[j] < 9.3 and 0.7 < rr < 1.3)
        rows.append(dict(ic=ic, theta=thd, rho=round(rho_, 3), Aw=Aw, beta=beta, r=r, j=j, alpha=a0, N=N[j], N1=N1[j], N2=N2[j], N3=N3[j], f=f[j], g=g[j], rat=rat, rr=rr,
                         Hd=t["Hd"] if t else np.nan, Hk=t["Hk"] if t else np.nan, need=t["need"] if t else np.nan, Huv=t["Huv"] if t else np.nan, Trh=t["Trh"] if t else np.nan, Nd=t["Nd"] if t else np.nan,
                         base=base, direct=bool(base and abs(np.log(rat)) < np.log(2))))
    print(f"köşe {ic} [{time.time()-t0:.0f} s]", flush=True)
with open(os.path.join(here, f"tum56_parca{part}.csv"), "w", newline="", encoding="utf-8") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
