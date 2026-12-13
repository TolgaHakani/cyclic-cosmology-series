# -*- coding: utf-8 -*-
"""ince56.py — N(α0) ince örneklemeyle (720 evre) üç köşede: duvar temas sayısı, süreksizlikler, yerel türevler (5 noktalı fark)."""
import runpy, numpy as np, os, sys
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
S = runpy.run_path(os.path.join(here, "sinama53k.py"), run_name="lib"); BG, setup, traj, fG, S2 = S["BG"], S["setup"], S["traj"], S["fG"], S["S2"]
M = 720; al = np.linspace(0, 2*np.pi, M, endpoint=False); res = {}
for name, (thd, rho_, Aw, beta, r) in {"tipik": (28.9, 0.2, 2.5, 0.02, 1.0), "enkotu": (28.9, 0.2, 4.0, 0.03, 0.5), "m52": (28.9, 1/6, 3.0, 0.03, 1.0), "kucuk": (28.9, 1/6, 2.0, 0.01, 0.5)}.items():
    Vbg, n, m, P0, Pw, rw = setup(thd, Aw); B = beta*rw*np.exp(2*S2*Pw)/abs(fG(Pw, 1e-14, rho_)[2]); par = (B, r, rho_, Aw); Nv = []; nb = []
    for a0 in al:
        yf, k = traj(Vbg, n, m, P0, par, a0, rho_stop=np.log(rw) + 24.0); Nv.append(yf[8]); nb.append(k)
    res[name + "_N"] = np.array(Nv); res[name + "_nb"] = np.array(nb); print(name, "tamam", flush=True)
np.savez(os.path.join(here, "ince56.npz"), al=al, **res)
import csv
with open(os.path.join(here, "ince56_tablo.csv"), "w", newline="", encoding="utf-8") as fh:
    wr = csv.writer(fh); ks = [k[:-2] for k in res if k.endswith("_N")]; wr.writerow(["alpha"] + [f"N_{k}" for k in ks])
    for i in range(M): wr.writerow([f"{al[i]:.8f}"] + [f"{res[k + '_N'][i]:.12e}" for k in ks])
