# -*- coding: utf-8 -*-
"""
duvarates48.py — "Duvar ateşi" hipotezi için çözümsel destek: duvara yaklaşırken iki branın kendi çerçevelerindeki büyüklükler.

LMT kaldırma bağıntıları: b_± = a Ω_±,  Ω_+ = e^{−P/2√2} cosh^{1/4} w,  Ω_- = e^{−P/2√2} sinh^{1/4} w,  w = 2u/√6;
CY hacimleri V_+ ∝ cosh^{3/2} w, V_- ∝ sinh^{3/2} w (ayar bağlaşımı g² ∝ 1/V).  Bran çerçevesinde Hubble hızı:
     H_± = (1/Ω_±) [H + d ln Ω_±/dt] = (H/Ω_±) [1 − (√3/2) X_P + (X_u/2) {tanh w ; coth w}],   X = (Ṗ, u̇)/(√6 H).
Arka plan: sabit eğimli potansiyel (n = 1,9766), ölçekleme çekicisinden duvara (durma48'deki denklemler).
Bu betik bir hipotezi SINAMAZ; yalnız duvarda hangi branın tekil davrandığını sayıya döker.
"""
import numpy as np
from scipy.integrate import solve_ivp
src = open("./durma48.py", encoding="utf-8").read()
exec(src[:src.index('p_("(a) Duvara')])
out = []
n = 1.9766; c = n*np.sqrt(2); X = c/S6
sol = solve_ivp(rhs, [0, 600], [X*e_s[0], X*e_s[1], 28.0, 0.0, 0.0], args=(n, 0.0), events=[wall], rtol=1e-11, atol=1e-13,
                method="DOP853", dense_output=True)
nw = sol.t_events[0][0]; lkw = sol.y_events[0][0][4]
ng = np.linspace(0, nw, 400001); Y = sol.sol(ng)
xi = 1 - np.tanh(2*np.clip(Y[2], 0, None)/S6)**1.5
p_("Duvara yaklaşırken iki bran (sabit eğimli arka plan, n = 1,9766; ξ = 1 − V_-/V_+)")
p_("     ξ        duvara kalan e-kat (k)   b_-/b_+    V_-/V_+     g_-²/g_+²     H_+Ω_+/H     H_-Ω_-/H     |H_-|/|H_+|")
for xt in [0.01, 0.1, 0.5, 0.9, 0.99, 0.999, 0.9999]:
    i = np.argmin(np.abs(xi - xt)); X1, X2, u, P, lk = Y[:, i]; w = 2*u/S6
    hp = 1 - (np.sqrt(3)/2)*X1 + (X2/2)*np.tanh(w); hm = 1 - (np.sqrt(3)/2)*X1 + (X2/2)/np.tanh(w)
    p_(f"   {xi[i]:.4f}        {lkw - lk:8.3f}           {np.tanh(w)**0.25:.4f}     {np.tanh(w)**1.5:.2e}    {1/np.tanh(w)**1.5:9.3g}     {hp:7.3f}     {hm:9.3g}      {abs(hm/hp)/np.tanh(w)**0.25:9.3g}")
p_("=> ayna (pozitif gerilimli) branın büyüklükleri duvarda sonlu kalır; bizim (negatif gerilimli) branımızda ölçek çarpanı ve")
p_("   Calabi–Yau hacmi sıfıra gider, ayar bağlaşımı ve bran çerçevesindeki Hubble hızı ıraksar (|H_-|/|H_+| ∝ w^{-5/4}).")
p_("   Duvar teması çarpışmadan ÖNCE gelir (LMT: negatif gerilimli bran bükülme çarpanının sıfırından seker).")
open("./duvarates48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
