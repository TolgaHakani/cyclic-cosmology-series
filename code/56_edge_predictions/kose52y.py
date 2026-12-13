# -*- coding: utf-8 -*-
"""kose52y.py — Makale 52'nin iki köşesi (Makale 48/51 model terimi): f_NL yerel türevle (48 evre) ve iki harmonikle."""
import numpy as np, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
_p48 = "/home/" + "claude/m48/kod/donusum48.py"
src = open(os.path.join(here, "donusum51.py"), encoding="utf-8").read().replace(_p48, os.path.join(here, "donusum48.py")); exec(src[:src.index("al = np.linspace")])
FAM[28.7] = (1.5226, 1.4438); M = 48; al = np.linspace(0, 2*np.pi, M, endpoint=False); h = al[1] - al[0]; out = []
for thd in (28.9, 28.7):
    cfg, th_arr = setup(thd, 3.0)
    for beta in (0.03, 0.02, 0.01):
        N = np.array([final(cfg, beta, a0)[1] for a0 in al]); R = lambda s: np.roll(N, -s); N1 = (-R(2) + 8*R(1) - 8*R(-1) + R(-2))/(12*h); N2 = (-R(2) + 16*R(1) - 30*N + 16*R(-1) - R(-2))/(12*h*h); N3 = (-R(3) + 8*R(2) - 13*R(1) + 13*R(-1) - 8*R(-2) + R(-3))/(8*h**3)
        f = (5/6)*N2/N1**2; g = (25/54)*N3/N1**3; ck = np.fft.rfft(N)/M; n1, n2 = 2*ck[1].real, 2*ck[2].real; ok = np.abs(f + 0.9) < 10.2; q = M//4
        s = f"θ={thd} β={beta}: f_NL(π/2) yerel {f[q]:+.2f}, iki harmonik {(5/6)*4*n2/n1**2:+.2f};  g_NL(π/2) {g[q]:+.0f};  |N'(π/2)|/n1 = {abs(N1[q]/n1):.3f};  Planck 2σ'da izinli evre payı {ok.mean():.2f};  izinli evrelerde f_NL ortanca {np.median(f[ok]):+.2f}"
        print(s, flush=True); out.append(s)
open(os.path.join(here, "kose52y_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
