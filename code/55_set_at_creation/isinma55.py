# -*- coding: utf-8 -*-
"""isinma55.py — İlk ateşin sıcaklığı ve e-kat bütçesi.
(a) Çarpışmada ρ = 3 H_UV² M_P²; banyo 11 boyutluysa ρ_4 = a_11 T^11 Vol_7, Vol_7 = M_P²/M_11^9  =>  T = M_11 [3 H_UV²/(a_11 M_11²)]^(1/11).
(b) E-kat bütçesi ΔN kadar kayarsa (11B entropisi: +; geç entropi üretimi: -) Makale 54'ün 300 köşesi.
(c) Isıl dengeye giren gravitino (Y ≈ 4e-3): baskınlık T_dom = (4/3) m Y, bozunum T_d ≈ 0,5 (Γ M_P)^(1/2), Γ ≈ m³/(4 M_P²)  — mertebe tahmini."""
import os, runpy, csv, numpy as np
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
os.chdir(here); S = runpy.run_path(os.path.join(here, "sinama53k.py"), run_name="lib"); tests = S["tests"]; G = tests.__globals__; Ntop0 = G["Ntop"]; MP = 2.435e18; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
R = list(csv.DictReader(open(os.path.join(here, "hacim54t_tablo.csv"), encoding="utf-8"))); f = lambda x, k: float(x[k]); ok = [x for x in R if x["ok_direct"] == "True"]
a11 = (128 + 128*(1 - 2**-10))*52.3428*1.000494*10/np.pi**5.5
p_(f"(a) geçen {len(ok)} köşe;  a_11 = {a11:.1f}")
for M11 in (None, 4e16):
    T = []; hm = []
    for x in ok:
        M = f(x, "need") if M11 is None else M11; H = f(x, "Huv")*MP; T.append((3*H*H/(a11*M*M))**(1/11)); hm.append(H/M)
    p_(f"  M11 = {'gereken alt sınır' if M11 is None else '4e16 GeV'}: H_UV/M11 = {min(hm):.1f}–{max(hm):.1f};  T/M11 = {min(T):.2f}–{max(T):.2f}  (birim çarpanları 10^±3 değişse T ×{1e3**(1/11):.2f})")
p_(f"  4B formülüyle T_rh = {min(f(x,'Trh') for x in ok):.2e}–{max(f(x,'Trh') for x in ok):.2e} GeV;  ρ^(1/4) = {min((3*f(x,'Huv')**2)**.25*MP for x in ok):.2e}–{max((3*f(x,'Huv')**2)**.25*MP for x in ok):.2e} GeV")
dN = [(1/3)*np.log((11/10)/(4/3)*f(x, "Trh")/((3*(f(x, "Huv")*MP)**2/(a11*4e16**2))**(1/11)*4e16)) for x in ok]; p_(f"  11B entropisiyle e-kat bütçesi kayması ΔN = +{min(dN):.2f} … +{max(dN):.2f}")
p_("(b) e-kat bütçesi ΔN kadar kayarsa geçen köşe (300'de; doğrudan kayma ölçütü tablodan)")
for d in (+1.0, 0.0, -1.0, -2.0, -3.5, -5.0, -7.0):
    G["Ntop"] = lambda T, d=d: Ntop0(T) + d; nb = nd = 0
    for x in R:
        c = dict(n1=f(x, "n1"), kmed=f(x, "kmed"), kmax=f(x, "kmax"), fnl=f(x, "fnl"), rr=f(x, "rr")); t = tests(f(x, "theta"), f(x, "Aw"), c)
        if t is None: continue
        b = t["Hk"] < 1.8e-4 and t["need"] < 4e16 and t["Huv"] <= 0.1 and t["gw"] < 0.05 and -11.1 < c["fnl"] < 9.3 and 0.7 < c["rr"] < 1.3
        nb += b; nd += bool(b and x["vmaxP"] != "nan" and f(x, "vmaxP") <= 2)
    p_(f"  ΔN = {d:+.1f}: temel {nb}, doğrudan {nd}")
G["Ntop"] = Ntop0
p_("(c) ısıl dengeye giren gravitino")
for m in (5e4, 1e7, 1e10, 1e13, 2e15):
    Td = (m**3/(4*MP**2)*MP)**.5*0.5; Tdom = (4/3)*m*4e-3; D = max(1.0, Tdom/Td); p_(f"  m32 = {m:.0e} GeV: T_bozunum ≈ {Td:.1e} GeV, T_baskın ≈ {Tdom:.1e} GeV, entropi seyreltmesi ≈ {D:.1e}, ΔN ≈ {-np.log(D)/3:+.1f}")
open(os.path.join(here, "isinma55_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
