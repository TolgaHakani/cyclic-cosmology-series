# -*- coding: utf-8 -*-
"""
wdw48.py — Makale 48 hazırlığı: modül uzayında Wheeler–DeWitt denklemi (düz uzay kesitleri, zayıf bağlaşım).

Minisüperuzay (konformal zaman, birim eşyürür hacim, M_Pl = 1):  L = ½ a² (−A'² + φ_s'² + φ_T'²) − a⁴ V,
   A = √6 ln a,  V = −V0 e^{−2√2 φ_s}  (tek döngü).
Kısıt:  −π_A² + π_s² + π_T² + 2 a⁶ V = 0   →   WDW:  (∂_A² − ∂_s² − ∂_T² + 2 e^{√6 A} V) Ψ = 0   (Laplace–Beltrami sıralaması).
Öteleme (hız √3/2):  T = 2A − √3 φ_s,  X = √3 A − 2 φ_s  →  2a⁶V = −2V0 e^{√2 X}:
   (∂_T² − ∂_X² − ∂_{φT}² − 2V0 e^{√2X}) Ψ = 0,   Ψ = e^{−iET + ikφ_T} ψ(X),   ψ'' + (E² − k² + 2V0 e^{√2X}) ψ = 0
   ψ = Z_{iν}(z),  z = 2√V0 e^{X/√2},  ν = √2 ω,  ω² = E² − k²   (Bessel).
"""
import numpy as np, mpmath as mp, sympy as sp
from scipy.integrate import solve_ivp
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
mp.mp.dps = 30
c = 2*np.sqrt(2.0); V0 = 1.0
s3, s6 = np.sqrt(3.0), np.sqrt(6.0)

# ------------------------------------------------------------------ (A) klasik denetim
p_("(A) Klasik yörüngeler (T, X) düzleminde: kısıt Ẋ² = E² + 2V0 e^{√2X}, Ṫ = −E (korunan)")
r_ = sp.symbols("r", real=True)
Xph_s = sp.sqrt(6)*(sp.sqrt(3)*r_ + 2)/(2*r_ + sp.sqrt(3))               # r = E/Ẋ
lhs = sp.diff(Xph_s, r_)*(-(r_/sp.sqrt(2))*(1 - r_**2))/((2*r_ + sp.sqrt(3))/sp.sqrt(6))
rhs_ = -(3 - Xph_s**2/2)*(2*sp.sqrt(2) - Xph_s)
p_("   sympy: dX_ph/dn + (3 − X_ph²/2)(c − X_ph) =", sp.simplify(lhs - rhs_), "  (X_ph = φ̇_s/H, n = −ln a, r = E/Ẋ)")
Xg = np.linspace(-40, 20, 600001)
for E, lab in [(+1.0, "E > 0"), (-1.0, "E < 0")]:
    sol = solve_ivp(lambda X, T: [-E/np.sqrt(E*E + 2*V0*np.exp(np.sqrt(2)*X))], [-40, 20], [0.0], t_eval=Xg,
                    rtol=1e-12, atol=1e-14, method="DOP853")
    T = sol.y[0]; Xd = np.sqrt(E*E + 2*V0*np.exp(np.sqrt(2)*Xg)); Td = -E
    Ad = 2*Td - s3*Xd; sd = s3*Td - 2*Xd                                 # A = 2T − √3X, φ_s = √3T − 2X
    Xph = s6*sd/Ad; n = -(2*T - s3*Xg)/s6
    with np.errstate(all="ignore"):
        dX = np.gradient(Xph, Xg)/np.gradient(n, Xg)
    m = (np.abs(Xph) < 20); m[:50] = False; m[-50:] = False
    err = np.nanmax(np.abs(dX[m] + (3 - Xph[m]**2/2)*(c - Xph[m]))/(1 + np.abs(dX[m])))
    turn = int(np.sum(np.diff(np.sign(Ad)) != 0))
    i6 = np.argmin(np.abs(Xg - 6.0))
    p_(f"   {lab}: uzak geçmişte (X → −∞) φ̇_s/H = {Xph[0]:+.4f}, evren {'büzülüyor' if Ad[0] < 0 else 'genişliyor'}; "
       f"a'nın dönüş sayısı = {turn}; X = 6'da δ = c − φ̇_s/H = {c - Xph[i6]:+.2e} ({'kırmızı' if c - Xph[i6] > 0 else 'mavi'} yan); "
       f"sonda φ̇_s/H = {Xph[-1]:.6f}; faz denklemiyle sayısal fark ≤ {err:.1e}")
p_("   => düz uzayda iki sınıf, T yönündeki momentumun (E) işaretiyle ayrılır: biri büzülen kinasyondan gelen, geçmişi tam")
p_("      (kırmızı) dal; öteki tekil bir genişlemeden dönen (mavi) dal. E = 0 tam ölçekleme çözümüdür. Yasak bölge yok (k = 0).")

# ------------------------------------------------------------------ (B) Bessel çözümü, kısmi türevli denklem artığı, yansıma
p_("\n(B) Dalga fonksiyonu: Ψ = e^{−iET + ikφ_T} H^(1)_{iν}(z)")
def Psi(A, fs, fT, E, k):
    X = mp.sqrt(3)*A - 2*fs; T = 2*A - mp.sqrt(3)*fs
    nu = mp.sqrt(2)*mp.sqrt(E*E - k*k)
    return mp.e**(-1j*E*T + 1j*k*fT)*mp.hankel1(1j*nu, 2*mp.sqrt(V0)*mp.e**(X/mp.sqrt(2)))
for (E, k, A, fs, fT) in [(1.3, 0.0, 0.4, 0.7, 0.0), (2.0, 0.9, -0.8, -1.1, 0.5), (0.7, 0.69, 1.5, 0.2, -0.3)]:
    h = mp.mpf("1e-6")
    d2 = lambda i: (Psi(A + h*(i == 0), fs + h*(i == 1), fT + h*(i == 2), E, k) - 2*Psi(A, fs, fT, E, k)
                    + Psi(A - h*(i == 0), fs - h*(i == 1), fT - h*(i == 2), E, k))/h**2
    pot = 2*V0*mp.e**(mp.sqrt(6)*A - 2*mp.sqrt(2)*fs)
    res = d2(0) - d2(1) - d2(2) - pot*Psi(A, fs, fT, E, k)
    p_(f"   E = {E}, k = {k}, (A, φ_s, φ_T) = ({A}, {fs}, {fT}): |(∂_A² − ∂_s² − ∂_T² + 2a⁶V)Ψ| / |2a⁶V Ψ| = {float(abs(res)/abs(pot*Psi(A, fs, fT, E, k))):.1e}")
def psi(X, nu): return mp.hankel1(1j*nu, 2*mp.sqrt(V0)*mp.e**(X/mp.sqrt(2)))
for nu in [0.5, 1.0, 2.0, 4.0]:
    w = nu/mp.sqrt(2); X1, X2 = mp.mpf(-60), mp.mpf(-61.3)
    M = mp.matrix([[mp.e**(1j*w*X1), mp.e**(-1j*w*X1)], [mp.e**(1j*w*X2), mp.e**(-1j*w*X2)]])
    ap, am = mp.lu_solve(M, mp.matrix([psi(X1, nu), psi(X2, nu)]))
    R = min(abs(ap), abs(am))**2/max(abs(ap), abs(am))**2
    p_(f"   ν = {nu}: X → −∞'da iki düzlem dalganın şiddet oranı = {float(R):.6e};  e^(−2πν) = {float(mp.e**(-2*mp.pi*nu)):.6e}")
p_("   => X → +∞'da (ateşe doğru) yalnız giden dalga koşulu, geçmişte e^(−2πν) olasılıklı ikinci bir bileşen bırakır:")
p_("      dilatonun potansiyel uçurumuna varmadan geri döndüğü (ateşe ulaşmayan) büzülme. ν = √2 ω.")
p_("      Hubble hacmi için |E| ~ √6 (M_Pl/H)²: H ≤ 1e-5 M_Pl → ν ≳ 1e10 → olasılık e^(−6e10): sıfır.")

# ------------------------------------------------------------------ (C) T momentumu ve 30° eşiği
p_("\n(C) T yönündeki momentum k: uzak geçmişte ω² = E² − k²; kinasyon yönü tan ψ = k/(√3 E + 2ω)")
def psi_deg(w):                                   # w = ω/E
    return np.degrees(np.arctan(np.sqrt(1 - w*w)/(s3 + 2*w)))
for w in [1.0, 0.8, 0.5, 0.2, 0.05, 0.0]:
    ps = psi_deg(w); p_(f"   ω/E = {w:4.2f} (k/E = {np.sqrt(1-w*w):.4f}): ψ = {ps:7.3f}°, kinasyonda aksiyon tayfı n_s = 4 − 2√3 cos ψ = {4 - 2*s3*np.cos(np.radians(ps)):.4f}")
from scipy.optimize import brentq
w_obs = brentq(lambda w: 4 - 2*s3*np.cos(np.radians(psi_deg(w))) - 0.9682, 0.0, 0.5)
p_(f"   n_s = 0,9682 ⇔ ψ = {psi_deg(w_obs):.3f}° ⇔ ω/E = {w_obs:.5f} (k/E = {np.sqrt(1-w_obs**2):.5f})")
p_("   |k| > |E| (ψ > 30°): ω sanal → uzak geçmiş klasik olarak YASAK; düzgün çözüm J_μ(z), μ = √2·√(k² − E²) (gerçek, X → −∞'da söner).")
for mu in [0.5, 2.0]:
    f = lambda X: mp.besselj(mu, 2*mp.sqrt(V0)*mp.e**(X/mp.sqrt(2)))
    X = mp.mpf(-3); h = mp.mpf("1e-5")
    res = (f(X + h) - 2*f(X) + f(X - h))/h**2 + (-(mu*mu/2) + 2*V0*mp.e**(mp.sqrt(2)*X))*f(X)
    p_(f"      μ = {mu}: ψ'' + (−μ²/2 + 2V0 e^(√2X))ψ artığı = {float(abs(res)):.1e};  ψ(−30)/ψ(−3) = {float(f(-30)/f(-3)):.1e}")
p_("   => yayılan (klasik) geçmişlerin penceresi 0° ≤ ψ ≤ 30°: üst sınır tam LMT yönüdür (ω = 0).")

# ------------------------------------------------------------------ (D) E = 0 durumu
p_("\n(D) E = k = 0: ψ = J_0(z) — gerçek, X → −∞'da sonlu (→ 1); WKB evresi ±z: Ṫ = 0, yani tam ölçekleme çözümü")
f = lambda X: mp.besselj(0, 2*mp.sqrt(V0)*mp.e**(X/mp.sqrt(2)))
for X in [-8.0, 0.0, 4.0]:
    h = mp.mpf("1e-5"); X = mp.mpf(X)
    res = (f(X + h) - 2*f(X) + f(X - h))/h**2 + 2*V0*mp.e**(mp.sqrt(2)*X)*f(X)
    p_(f"   X = {float(X):+.1f}: J_0 = {float(f(X)):+.6f}, denklem artığı = {float(abs(res)):.1e}")
open("./wdw48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
