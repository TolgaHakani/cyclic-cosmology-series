# -*- coding: utf-8 -*-
"""hacim54t.py — Makale 53'ün 300 köşesi, CY kayması vekil üs yerine doğrudan izlenerek.
Her aksiyon evresi için s = Re f_+ çarpışmada (duvardan N_d k-e-kat = N_d/2 a-e-kat sonra) okunur ve β = 0 yörüngesindeki değere bölünür.
Ölçüt (doğrudan): f_NL'si Planck 2σ aralığında olan evrelerin hepsinde hacim 2 kat içinde kalır.  Diğer sınamalar sinama53k (sürüm 2) ile aynı.
Karşılaştırma: vekil ölçütler  e^{|κ|N_d} ≤ 2 (M53 sürüm 1),  e^{1,5|κ|N_d} ≤ 2 (sürüm 2); ikisinde de κ duvardan 4 a-e-kat sonra, yani çarpışmanın ötesinde okunur."""
import runpy, numpy as np, time, csv, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
S = runpy.run_path(os.path.join(here, "sinama55k.py"), run_name="lib"); tests, BG, setup, traj, fG, S2, e_s = S["tests"], S["BG"], S["setup"], S["traj"], S["fG"], S["S2"], S["e_s"]
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
al = np.linspace(0, 2*np.pi, 24, endpoint=False); a0g = np.linspace(0, 2*np.pi, 2000, endpoint=False)
xs_of = lambda y: np.exp(y[0]/S2)*np.cosh(2*max(y[2], 0)/np.sqrt(6))**1.5
def corner(thd, Aw, beta, r, rho_):
    if (thd, Aw) not in BG: BG[(thd, Aw)] = setup(thd, Aw)
    Vbg, n, m, P0, Pw, rw = BG[(thd, Aw)]
    B = beta*rw*np.exp(2*S2*Pw)/abs(fG(Pw, 1e-14, rho_)[2]); par = (B, r, rho_, Aw)
    yw = traj(Vbg, n, m, P0, par, np.pi/2, want="wall"); rr = yw[1]/rw if yw[0] is not None else np.nan
    Nv, kv = [], []
    for a0 in al:
        yf, nb = traj(Vbg, n, m, P0, par, a0, rho_stop=np.log(rw) + 24.0)
        if yf is None: return None
        v = np.array([yf[1], yf[3]]); v /= np.linalg.norm(v); kv.append((2/np.sqrt(3))*(v @ e_s)); Nv.append(yf[8])
    ck = np.fft.rfft(np.array(Nv))/len(al); n1 = 2*ck[1].real; n2 = 2*ck[2].real
    N1 = -n1*np.sin(a0g) - 2*n2*np.sin(2*a0g); N2 = -n1*np.cos(a0g) - 4*n2*np.cos(2*a0g)
    with np.errstate(divide="ignore"): f = (5/6)*N2/N1**2
    kv = np.array(kv); c = dict(n1=n1, n2=n2, fnl=(5/6)*4*n2/n1**2, win=np.mean(np.abs(f + 0.9) < 10.2), kmed=np.median(kv), kmax=np.max(np.abs(kv)), rr=rr)
    t = tests(thd, Aw, c)
    if t is None: return None
    Na = t["Nd"]/2; y0, _ = traj(Vbg, n, m, P0, None, 0.0, rho_stop=np.log(rw) + 6*Na); s0 = xs_of(y0); rat = []
    for a0 in al:
        yc, _ = traj(Vbg, n, m, P0, par, a0, rho_stop=np.log(rw) + 6*Na); rat.append(xs_of(yc)/s0 if yc is not None else np.inf)
    rat = np.array(rat); lr = np.abs(np.log(rat))
    f24 = (5/6)*(-n1*np.cos(al) - 4*n2*np.cos(2*al))/(-n1*np.sin(al) - 2*n2*np.sin(2*al) + 1e-300)**2; okf = np.abs(f24 + 0.9) < 10.2
    d = dict(vmed=float(np.median(rat)), vmax=float(np.exp(lr.max())), vmaxP=float(np.exp(lr[okf].max())) if okf.any() else np.nan, pvol=float(np.mean(lr < np.log(2))), pfnl=float(okf.mean()), pjoint=float(np.mean((lr < np.log(2)) & okf)))
    base = bool(t["Hk"] < 1.8e-4 and t["need"] < 4e16 and t["Huv"] <= 0.1 and t["gw"] < 0.05 and -11.1 < c["fnl"] < 9.3 and 0.7 < rr < 1.3)
    d["ok_v1"] = bool(base and np.exp(abs(c["kmed"])*t["Nd"]) <= 2); d["ok_v2"] = bool(base and t["drift"] <= 2)
    d["ok_direct"] = bool(base and okf.any() and d["vmaxP"] <= 2); d["base"] = base
    return {**c, **t, **d}
if __name__ == "__main__":
    t0 = time.time(); rows = []
    for thd in [28.9, 28.7]:
        for rho_ in [1/6, 0.2, 0.28]:
            for Aw in [1.5, 2.0, 2.5, 3.0, 4.0]:
                for beta in [0.01, 0.015, 0.02, 0.025, 0.03]:
                    for r in ([0.5, 1.0, 2.0] if thd == 28.9 else [1.0]):
                        x = corner(thd, Aw, beta, r, rho_)
                        if x is not None: rows.append(dict(theta=thd, rho=round(rho_, 3), Aw=Aw, beta=beta, r=r, **x))
        p_(f"θ={thd} bitti [{time.time()-t0:.0f} s], satır {len(rows)}")
    with open(os.path.join(here, "hacim54t_tablo.csv"), "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
    cnt = lambda k, s=rows: sum(x[k] for x in s)
    p_(f"Toplam {len(rows)} köşe.  Kayma ölçütü olmadan geçen: {cnt('base')};  vekil e^{{|κ|N_d}}: {cnt('ok_v1')};  vekil e^{{1,5|κ|N_d}}: {cnt('ok_v2')};  doğrudan: {cnt('ok_direct')}")
    for thd in [28.9, 28.7]:
        for rho_ in [0.167, 0.2, 0.28]:
            for r in ([0.5, 1.0, 2.0] if thd == 28.9 else [1.0]):
                s = [x for x in rows if x["theta"] == thd and x["rho"] == rho_ and x["r"] == r]
                p_(f" θ={thd} ρ={rho_} r={r}: temel {cnt('base', s)}, v1 {cnt('ok_v1', s)}, v2 {cnt('ok_v2', s)}, doğrudan {cnt('ok_direct', s)} / {len(s)}")
    ok = [x for x in rows if x["ok_direct"]]
    if ok:
        g = lambda k: (min(x[k] for x in ok), max(x[k] for x in ok))
        p_("Doğrudan ölçütle geçenlerde:  " + ";  ".join(f"{k} ∈ [{g(k)[0]:.3g}, {g(k)[1]:.3g}]" for k in ["beta", "Aw", "n1", "fnl", "win", "Hd", "Huv", "need", "Trh", "vmed", "vmaxP", "vmax", "pvol", "pjoint"]))
    b = [x for x in rows if x["base"]]
    p_(f"Temel sınamaları geçen {len(b)} köşede: Planck evrelerinde en büyük hacim çarpanı ortanca {np.nanmedian([x['vmaxP'] for x in b]):.2f}, en çok {np.nanmax([x['vmaxP'] for x in b]):.2f};  bütün evrelerde en çok {max(x['vmax'] for x in b):.2f};  P(hacim 2 kat içinde) ∈ [{min(x['pvol'] for x in b):.2f}, {max(x['pvol'] for x in b):.2f}]")
    p_("A_w = 3, r = 1 köşeleri (θ ρ β | f_NL pencere | vekil v2 | hacim: ortanca, Planck evrelerinde en çok, hepsinde en çok | P(hacim) | v1 v2 doğrudan):")
    for x in rows:
        if x["Aw"] == 3.0 and x["r"] == 1.0 and x["beta"] in (0.02, 0.03):
            p_(f"  {x['theta']} {x['rho']} {x['beta']} | {x['fnl']:+.1f} %{100*x['win']:.0f} | ×{x['drift']:.2f} | ×{x['vmed']:.2f}, ×{x['vmaxP']:.2f}, ×{x['vmax']:.2f} | {x['pvol']:.2f} | {x['ok_v1']} {x['ok_v2']} {x['ok_direct']}")
    open(os.path.join(here, "hacim54t_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
