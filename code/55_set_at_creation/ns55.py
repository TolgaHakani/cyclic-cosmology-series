# -*- coding: utf-8 -*-
"""ns55.py — Kenar okuması güncel n_s değerlerinde: tek parametreli biçim V = -C e^{K/2} g_+^2 L^γ her n_s için (n, m, θ)'yı sabitler;
Makale 53/54'ün beş sınaması + doğrudan kayma ölçütü (hacim54t.corner) o noktada yinelenir.  Izgara: ρ ∈ {1/6; 0,2; 0,28}, A_w ∈ {1,5…4}, β ∈ {0,01…0,03}, r ∈ {0,5; 1} (150 köşe)."""
import runpy, numpy as np, time, csv, os, sys
from scipy.optimize import brentq
here = os.path.dirname(os.path.abspath(__file__))
H = runpy.run_path(os.path.join(here, "hacim54t.py"), run_name="lib"); corner = H["corner"]; G = H["tests"].__globals__; FAM = H["setup"].__globals__["FAM"]
ns_of = lambda g: 1 + 2*(-2*g/3 + 4*g*g/9)/(2 + 4*g*g/9); out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
t0 = time.time(); rows = []
for ns in [float(x) for x in sys.argv[1:]]:
    g = brentq(lambda g: ns_of(g) - ns, 0, 0.5); n = 1.5 + g/3; m = 1.5 - g; thd = float(np.degrees(np.arctan(m/(np.sqrt(3)*n))))
    G["NS"] = ns; FAM[thd] = (n, m); s = []
    for rho_ in [1/6, 0.2, 0.28]:
        for Aw in [1.5, 2.0, 2.5, 3.0, 4.0]:
            for beta in [0.01, 0.015, 0.02, 0.025, 0.03]:
                for r in [0.5, 1.0]:
                    x = corner(thd, Aw, beta, r, rho_)
                    if x is not None: s.append(dict(ns=ns, gamma=g, theta=thd, rho=round(rho_, 3), Aw=Aw, beta=beta, r=r, **x))
    rows += s; ok = [x for x in s if x["ok_direct"]]; c = lambda k: sum(x[k] for x in s)
    fails = dict(S2=sum(x["Hk"] >= 1.8e-4 for x in s), S4=sum(x["need"] >= 4e16 for x in s), S5=sum(x["Huv"] > 0.1 or x["gw"] >= 0.05 for x in s), fNL=sum(not (-11.1 < x["fnl"] < 9.3) for x in s), yorunge=sum(not (0.7 < x["rr"] < 1.3) for x in s))
    p_(f"n_s={ns}: γ={g:.4f} θ={thd:.3f}° (n, m)=({n:.4f}, {m:.4f}) | {len(s)} köşe: temel {c('base')}, doğrudan {c('ok_direct')} | kalma: {fails}" + (f" | geçenlerde H_UV ∈ [{min(x['Huv'] for x in ok):.3f}, {max(x['Huv'] for x in ok):.3f}], M11 ∈ [{min(x['need'] for x in ok):.2e}, {max(x['need'] for x in ok):.2e}], T_rh ∈ [{min(x['Trh'] for x in ok):.2e}, {max(x['Trh'] for x in ok):.2e}], N_d ∈ [{min(x['Nd'] for x in ok):.2f}, {max(x['Nd'] for x in ok):.2f}], f_NL ∈ [{min(x['fnl'] for x in ok):+.1f}, {max(x['fnl'] for x in ok):+.1f}]" if ok else "") + f"   [{time.time()-t0:.0f} s]")
tag = "_".join(sys.argv[1:])
with open(os.path.join(here, f"ns55_tablo_{tag}.csv"), "w", newline="", encoding="utf-8") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
open(os.path.join(here, f"ns55_cikti_{tag}.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
