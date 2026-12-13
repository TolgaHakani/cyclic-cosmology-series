# -*- coding: utf-8 -*-
"""kacis55d.py — kacis54 taraması (eşit kesme ölçekleri, r = (C2/C1) e^{-ρA_w}/ξ, 360 köşe), kayma doğrudan ölçülerek (hacim54t.corner)."""
import runpy, numpy as np, time, csv, os
here = os.path.dirname(os.path.abspath(__file__))
corner = runpy.run_path(os.path.join(here, "hacim54t.py"), run_name="lib")["corner"]; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
G1 = [("SU(5)", 5), ("SO(10)", 8), ("E6", 12)]; G2 = [("E8", 30), ("E7", 18)]; t0 = time.time(); rows = []
for g1, C1 in G1:
    for g2, C2 in G2:
        rho = C1/C2
        for xi in [1.0, 0.3]:
            for Aw in [2.0, 3.0, 4.0, 5.0, 6.0, 8.0]:
                r = (C2/C1)*np.exp(-rho*Aw)/xi
                for beta in [0.01, 0.015, 0.02, 0.025, 0.03]:
                    x = corner(28.9, Aw, beta, r, rho)
                    if x is not None: rows.append(dict(G1=g1, G2=g2, rho=round(rho, 4), xi=xi, Aw=Aw, beta=beta, r=r, **x))
            s = [x for x in rows if x["G1"] == g1 and x["G2"] == g2 and x["xi"] == xi]
            p_(f"{g1:6s} | {g2} | ρ={rho:.3f} ξ={xi}: temel {sum(x['base'] for x in s)}, v2 {sum(x['ok_v2'] for x in s)}, doğrudan {sum(x['ok_direct'] for x in s)} / {len(s)}   [{time.time()-t0:.0f} s]")
p_(f"Toplam {len(rows)}: temel {sum(x['base'] for x in rows)}, v2 {sum(x['ok_v2'] for x in rows)}, doğrudan {sum(x['ok_direct'] for x in rows)}")
for x in rows:
    if x["base"]: p_(f"  temel geçen: {x['G1']} {x['G2']} ξ={x['xi']} A_w={x['Aw']} β={x['beta']} r={x['r']:.3f} f_NL={x['fnl']:+.1f} pencere %{100*x['win']:.0f} v2 ×{x['drift']:.2f} doğrudan: Planck evrelerinde ×{x['vmaxP']:.2f}, hepsinde ×{x['vmax']:.2f} -> {x['ok_direct']}")
with open(os.path.join(here, "kacis55d_tablo.csv"), "w", newline="", encoding="utf-8") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
open(os.path.join(here, "kacis55d_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
