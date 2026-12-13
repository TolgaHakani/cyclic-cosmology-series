# -*- coding: utf-8 -*-
"""kose52d.py — Makale 52'nin iki köşesi (θ = 28,7° ve 28,9°, A_w = 3, β = 0,03, L_kip = 10 ℓ11), Makale 48/51'in model terimiyle,
CY kayması doğrudan izlenerek: s = Re f_+ çarpışmada (duvardan N_d/2 a-e-kat sonra) okunur, β = 0 yörüngesine bölünür (hacim54t ile aynı ölçü)."""
import numpy as np, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
_p48 = "/home/" + "claude/m48/kod/donusum48.py"     # donusum51 içindeki eski yol; paketteki kopyayla değiştirilir
src = open(os.path.join(here, "donusum51.py"), encoding="utf-8").read().replace(_p48, os.path.join(here, "donusum48.py"))
exec(src[:src.index("al = np.linspace")])     # yalnız tanımlar (donusum51 ve donusum48 Makale 51/48 paketlerinden, değişmeden)
FAM[28.7] = (1.5226, 1.4438); out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
al = np.linspace(0, 2*np.pi, 24, endpoint=False)
xs_of = lambda y: np.exp(y[0]/S2)*np.cosh(2*max(y[2], 0)/np.sqrt(6))**1.5
for thd, Nd in [(28.9, 3.67), (28.7, 3.91)]:
    cfg, th_arr = setup(thd, 3.0); Vbg, n, m, P0, Pw, rw = cfg
    for beta in [0.03, 0.01]:
        B = beta*rw*np.exp(2*S2*Pw)
        rr = [final(cfg, beta, a0) for a0 in al]; Nv = np.array([r[1] for r in rr]); kv = np.array([r[0] for r in rr])
        ck = np.fft.rfft(Nv)/len(al); n1 = 2*ck[1].real; n2 = 2*ck[2].real
        f24 = (5/6)*(-n1*np.cos(al) - 4*n2*np.cos(2*al))/(-n1*np.sin(al) - 2*n2*np.sin(2*al) + 1e-300)**2; okf = np.abs(f24 + 0.9) < 10.2
        stop = np.log(rw) + 6*Nd/2; y0, _ = traj(Vbg, n, m, P0, 0.0, 0.0, rho_stop=stop); s0 = xs_of(y0)
        rat = np.array([xs_of(traj(Vbg, n, m, P0, B, a0, rho_stop=stop)[0])/s0 for a0 in al]); lr = np.abs(np.log(rat))
        p_(f"θ={thd} β={beta} N_d={Nd}: n1={n1:+.5f} f_NL(π/2)={(5/6)*4*n2/n1**2:+.2f}  κ ortanca {np.median(kv):+.3f}  vekil v1 ×{np.exp(abs(np.median(kv))*Nd):.2f}  v2 ×{np.exp(1.5*abs(np.median(kv))*Nd):.2f} | doğrudan: ortanca ×{np.median(rat):.2f}, Planck evrelerinde en çok ×{np.exp(lr[okf].max()):.2f} ({okf.sum()} evre), bütün evrelerde en çok ×{np.exp(lr.max()):.2f}, P(hacim 2 kat içinde)={np.mean(lr < np.log(2)):.2f}, P(ortak)={np.mean((lr < np.log(2)) & okf):.2f}")
open(os.path.join(here, "kose52d_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
