# -*- coding: utf-8 -*-
"""
yarat48_iki.py — (a) yaratılan evrenin ölçekleme çekicisine hangi yandan yaklaştığı (X = φ̇/H, c = 2√2 ile karşılaştırma)
                 ve bunun tayfa etkisi; (b) iki modüllü (P, u) LMT yarı düzleminde aynı anlıkhal (zayıf bağlaşımda başlangıç).
"""
import numpy as np
from scipy.integrate import solve_ivp
src = open("./yarat48_ekp.py", encoding="utf-8").read()
exec(src[:src.index("# ------------------------------------------------------------------ (1)")])
out = []

c = 2*np.sqrt(2.0); p = 2/c**2
phiI = -1.48094
a0, tc, t, Yv, p, co = a0_of(c, phiI, 1.0595 - 0.6117j)
X = Yv[0]*Yv[3]/Yv[1]                         # φ̇/H = a φ'/a'
p_("(a) Yaratılan evren çekiciye hangi yandan yaklaşıyor?  X = φ̇/H, ölçeklemede X = c = 2,8284")
K4 = 0.8346
for tt in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7]:
    i = np.argmin(np.abs(-t - tt)) if tt <= 0.05 else 0
    N = (1 - p)*np.log(1/(-t[i]))
    d = c - X[i].real
    p_(f"   −t = {-t[i]:.1e} (N = {N:5.2f}): Re X = {X[i].real:.5f}, Im X = {X[i].imag:+.1e}; δ = c − X = {d:+.5f}; "
       f"asimptotik yasa: n_s − 1 ≈ −K δ = {-K4*d:+.5f}")
m = (-t > 1e-7) & (-t < 1e-3)
sl = np.polyfit(np.log(-t[m]), np.log(np.abs(c - X[m].real)), 1)[0]
p_(f"   |δ| ∝ (−t)^{sl:.3f} = k^(−{sl/(1-p):.3f}) (beklenen 1/4 ve 1/3)")
i0 = np.argmin(np.abs(-t - 1e-6)); N0 = (1 - p)*np.log(1e6); d0 = c - X[i0].real
for N in [15, 20, 30, 60]:
    dN = d0*np.exp(-(N - N0)/3)
    p_(f"   yaratılıştan N = {N} e-kat sonra çıkan kip: δ ≈ {dN:+.2e} → n_s − 1 ≈ {-K4*dN:+.2e}")
p_("   => δ'nın işareti negatifse (X > c) bu, geçmişi tekil olan 'mavi dal'dır; burada tekillik yerine sınırsızlık başlığı var.")

# ------------------------------------------------------------------ (b) iki modül
p_("\n(b) İki modül: V = −e^{−√2P} cosh^{−3}(2u/√6); güney kutbunda P' = u' = 0; sanal kısım dilaton yönünde (ê_s)")
S6 = np.sqrt(6.0)
def f2(y):
    a, ap, P, Pp, u, up, J = y
    w = 2*u/S6
    V = -np.exp(-np.sqrt(2)*P)/np.cosh(w)**3
    VP = -np.sqrt(2)*V; Vu = -S6*np.tanh(w)*V
    return np.array([ap, -(a/3)*(Pp*Pp + up*up + V), Pp, -3*ap/a*Pp + VP, up, -3*ap/a*up + Vu, a**3*V - 3*a])
def seg2(y, t0, t1):
    d = t1 - t0
    return solve_ivp(lambda l, yy: d*f2(yy), [0, 1], y, rtol=1e-12, atol=1e-14, method="DOP853").y[:, -1]
for uR in [12.0, 6.0, 3.0]:
    PR = (np.log(8.0) - S6*uR)/np.sqrt(2)               # zayıf bağlaşımda V(SP, gerçek kısım) = −1
    P0 = PR + 1j*phiI*0.5; u0 = uR + 1j*phiI*np.sqrt(3)/2
    w0 = 2*u0/S6; V0 = -np.exp(-np.sqrt(2)*P0)/np.cosh(w0)**3
    VP0 = -np.sqrt(2)*V0; Vu0 = -S6*np.tanh(w0)*V0
    e0 = -1e-3j
    y = np.array([e0 - V0*e0**3/18, 1 - V0*e0**2/6, P0 + VP0*e0**2/8, VP0*e0/4, u0 + Vu0*e0**2/8, Vu0*e0/4, V0*e0**4/4 - 1.5*e0**2], dtype=complex)
    Y = 1.0
    y = seg2(y, e0, -1j*Y); y = seg2(y, -1j*Y, tc.real - 1j*Y)
    xi_sp = 1 - np.tanh(2*uR/S6)**1.5
    line = f"   u_SP = {uR:4.1f} (ξ_SP = {xi_sp:.1e}):"
    prev = tc.real - 1j*Y
    for tt in [1e-1, 1e-2, 1e-3]:
        nxt = tc - 1j*tt
        y = seg2(y, prev, nxt); prev = nxt
        phis = y[2]*0.5 + y[4]*np.sqrt(3)/2; phiT = y[2]*np.sqrt(3)/2 - y[4]*0.5
        xi = 1 - np.tanh(2*y[4].real/S6)**1.5
        line += f"  [−t={tt:.0e}: Im a/Re a = {y[0].imag/y[0].real:+.3f}, Im φ_s = {phis.imag:+.3f}, Im φ_T = {phiT.imag:+.1e}, Re u = {y[4].real:.2f}, ξ = {xi:.1e}]"
    p_(line)
i1 = [np.argmin(np.abs(-t - tt)) for tt in (1e-2, 1e-3)]
p_("   tek alan karşılaştırması: " + ", ".join(f"−t={-t[i]:.0e}: Im a/Re a = {Yv[0][i].imag/Yv[0][i].real:+.3f}, Im φ = {Yv[2][i].imag:+.3f}" for i in i1))
open("./yarat48_iki_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
