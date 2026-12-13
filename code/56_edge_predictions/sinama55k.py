# -*- coding: utf-8 -*-
"""sinama53k.py — karma53 (her branda bir yoğuşma) ızgara taraması + Makale 52'nin beş sınaması (ölçütler sinama52 ile aynı).
Genlik: P_ζ = n₁² c1² P_δy, A_w = c1 x_+(duvar).
Sürüm 2: CY kayması e^{1,5|κ|N_d} (V_CY ∝ |t|^{-κ}, kinasyonda k e-kat N = (2/3) ln(t_duvar/t)); sürüm 1'de üs e^{|κ|N_d} alınmıştı."""
import runpy, numpy as np, time, csv
from scipy.optimize import brentq
K = runpy.run_path("karma55.py", run_name="lib")
setup, traj, fG, S2, e_s, FAM = K["setup"], K["traj"], K["fG"], K["S2"], K["e_s"], K["FAM"]
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
al = np.linspace(0, 2*np.pi, 24, endpoint=False); a0g = np.linspace(0, 2*np.pi, 2000, endpoint=False)
NS = 0.9682; Pz = 2.1e-9; T0 = 2.348e-13; H0 = 1.437e-42; MP = 2.435e18; gst = 106.75; gs0 = 3.91; M11 = 4e16; Lr = 10.0
def ns_of(eps, th): p = (1 - 2*np.sqrt(eps)*np.cos(th))/(eps - 1); return 4 - abs(2*p - 1)
def Ntop(T): return np.log(T0*T*np.sqrt(np.pi**2*gst/90)/(MP*H0)) + np.log((gs0/gst)**(1/3))
def T_of_H(H): return (90*(H*MP)**2*MP**2/(np.pi**2*gst))**0.25
BG = {}
def conv(thd, Aw, beta, r, rho_):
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
    kv = np.array(kv)
    return dict(n1=n1, n2=n2, fnl=(5/6)*4*n2/n1**2, win=np.mean(np.abs(f + 0.9) < 10.2), kmed=np.median(kv), kmax=np.max(np.abs(kv)), rr=rr)
def tests(thd, Aw, c):
    th = np.radians(thd); eps = brentq(lambda e: ns_of(e, th) - NS, 3 + 1e-9, 4.5)
    n = np.sqrt(eps)*np.cos(th); m = np.sqrt(3)*n*np.tan(th); qs = (eps - 2*n)/(eps - 1); gL = (2/3)*(n - m)/(eps - 1)
    def parts(lnT):
        Nt = Ntop(np.exp(lnT)); dN = (Nt - np.log(Lr))/(1 + gL); Nd = Nt - dN
        Hd = np.sqrt(Pz)*2*np.pi/(abs(c["n1"])*Aw*np.sqrt(2)*(eps - 1)*np.exp(-qs*dN)); return dN, Nd, Hd, Hd*np.exp(1.5*Nd)
    try: lnT = brentq(lambda x: x - np.log(T_of_H(parts(x)[3])), np.log(1e3), np.log(1e40))
    except ValueError: return None
    dN, Nd, Hd, Huv = parts(lnT)
    d = dict(Hd=Hd, Hk=Hd*np.exp(-eps*dN/(eps - 1)), Ra=np.sqrt(0.001/0.999)*abs(c["n1"]), need=Hd*MP*Lr*np.exp(gL*dN), Huv=Huv, gw=(2/np.pi**2)*Huv**2,
             Trh=np.exp(lnT), Nd=Nd, drift=np.exp(1.5*abs(c["kmed"])*Nd), driftmax=np.exp(1.5*c["kmax"]*Nd))
    d["ok"] = bool(d["Hk"] < 1.8e-4 and d["need"] < M11 and Huv <= 0.1 and d["gw"] < 0.05 and -11.1 < c["fnl"] < 9.3 and d["drift"] <= 2 and 0.7 < c["rr"] < 1.3)
    return d
if __name__ == "__main__":
    t0 = time.time(); rows = []
    for thd in [28.9, 28.7]:
        for rho_ in [1/6, 0.2, 0.28]:
            for Aw in [1.5, 2.0, 2.5, 3.0, 4.0]:
                for beta in [0.01, 0.015, 0.02, 0.025, 0.03]:
                    for r in ([0.5, 1.0, 2.0] if thd == 28.9 else [1.0]):
                        c = conv(thd, Aw, beta, r, rho_)
                        if c is None: continue
                        t = tests(thd, Aw, c)
                        if t is None: continue
                        rows.append(dict(theta=thd, rho=round(rho_, 3), Aw=Aw, beta=beta, r=r, **c, **t))
        p_(f"θ={thd} bitti [{time.time()-t0:.0f} s], satır {len(rows)}")
    with open("sinama53k_tablo.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
    ok = [x for x in rows if x["ok"]]
    p_(f"Toplam {len(rows)} köşe; geçen {len(ok)}")
    for thd in [28.9, 28.7]:
        for rho_ in [0.167, 0.2, 0.28]:
            s = [x for x in rows if x["theta"] == thd and x["rho"] == rho_]; so = [x for x in s if x["ok"]]
            p_(f" θ={thd} ρ={rho_}: {len(so)}/{len(s)} geçer" + (f";  f_NL ∈ [{min(x['fnl'] for x in so):+.1f}, {max(x['fnl'] for x in so):+.1f}], pencere %{100*min(x['win'] for x in so):.0f}–{100*max(x['win'] for x in so):.0f}, H_UV ∈ [{min(x['Huv'] for x in so):.3f}, {max(x['Huv'] for x in so):.3f}], M11 ∈ [{min(x['need'] for x in so):.1e}, {max(x['need'] for x in so):.1e}]" if so else ""))
    p_("Geçen köşeler (θ ρ A_w β r | n1 f_NL pencere | H_duvar H_UV gerekenM11 T_rh | kayma ort/en kötü | ρ_d/ρ_0):")
    for x in ok:
        p_(f"  {x['theta']} {x['rho']:.3f} {x['Aw']:.1f} {x['beta']:.3f} {x['r']:.1f} | {x['n1']:+.4f} {x['fnl']:+.1f} %{100*x['win']:.0f} | {x['Hd']:.1e} {x['Huv']:.3f} {x['need']:.1e} {x['Trh']:.1e} | ×{x['drift']:.2f}/×{x['driftmax']:.2f} | {x['rr']:.3f}")
    fails = {"S4 (M11)": sum(x["need"] >= M11 for x in rows), "S5 (H_UV)": sum(x["Huv"] > 0.1 for x in rows), "f_NL": sum(not (-11.1 < x["fnl"] < 9.3) for x in rows), "kayma": sum(x["drift"] > 2 for x in rows), "yörünge": sum(not (0.7 < x["rr"] < 1.3) for x in rows)}
    p_("Kalma nedenleri (köşe sayısı, örtüşebilir):", fails)
    open("sinama53k_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
