# -*- coding: utf-8 -*-
"""
yarat48_ekp.py — Makale 48 hazırlığı: kapalı evrende "yoktan" ekpirotik yaratılış (sınırsızlık eyer noktası).

Battarra & Lehners 2014 (arXiv:1407.4814) kurulumu: S_E = −∫√g (R/2 − (∂φ)²/2 − V), V = −e^{−cφ}, κ = 1,
ds² = dτ² + a(τ)² dΩ_3².  Denklemler (τ karmaşık):
   a'' = −(a/3)(φ'² + V),   φ'' + 3(a'/a)φ' = V_φ,   a'² = 1 + (a²/3)(φ'²/2 − V)
Güney kutbu: a = 0, a' = 1, φ' = 0, φ = φ_SP = i·φI (kaydırma simetrisiyle Re φ_SP = 0).
Çöküş yakınında ölçekleme çekicisi: τ = τ_c + i t (t < 0),  a → a0 (−t)^p, p = 1/ε = 2/c², e^{cφ} → t²/(p(1−3p)).
Ayar: φI öyle seçilir ki a0 gerçek olsun. BL'nin ε = 4 örneği: φI = −1,481; bu bizim tek döngü dilaton değerimizdir.
On-shell eylem: S_E = 4π² ∫dτ (a³V − 3a).
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

def make(c):
    def f(y):
        a, ap, ph, php, J = y
        V = -np.exp(-c*ph)
        return np.array([ap, -(a/3)*(php*php + V), php, -3*ap/a*php - c*V, a**3*V - 3*a])
    return f

def seg(f, y, t0, t1, rtol=1e-12):
    d = t1 - t0
    sol = solve_ivp(lambda l, yy: d*f(yy), [0, 1], y, rtol=rtol, atol=1e-14, method="DOP853")
    return sol.y[:, -1]

def start(c, phiI, direction=-1j, e0=1e-3):
    phi0 = 1j*phiI; V = -np.exp(-c*phi0); Vp = -c*V
    tau = e0*direction
    a = tau - V*tau**3/18; ap = 1 - V*tau**2/6
    ph = phi0 + Vp*tau**2/8; php = Vp*tau/4
    J = V*tau**4/4 - 1.5*tau**2
    return tau, np.array([a, ap, ph, php, J], dtype=complex)

def crunch(c, phiI, guess, Y=1.0, verbose=False):
    """τ_c'yi Newton ile bul; sonra çöküşe log-zamanla yaklaş. Döndürür: τ_c, örnekler (t, a, φ, J)."""
    f = make(c); p = 2/c**2
    tau0, y0 = start(c, phiI)
    yA = seg(f, y0, tau0, -1j*Y)                        # aşağı
    tc = complex(guess)
    for d in [0.1, 0.03, 0.01, 3e-3, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]:
        yB = seg(f, yA, -1j*Y, tc.real - 1j*Y)          # yatay
        tp = tc - 1j*d
        yC = seg(f, yB, tc.real - 1j*Y, tp)             # yukarı
        u_over_du = 1.0/((c/2)*yC[3])                   # u = e^{cφ/2}, u/u' = 1/((c/2)φ')
        tc_new = tp - u_over_du
        if verbose: p_(f"      d = {d:.0e}: τ_c = {tc_new.real:.10f} {tc_new.imag:+.10f} i")
        tc = tc_new
    yB = seg(f, yA, -1j*Y, tc.real - 1j*Y)
    d0 = 0.05
    yC = seg(f, yB, tc.real - 1j*Y, tc - 1j*d0)
    s0, s1 = -np.log(d0), -np.log(1e-9)
    sol = solve_ivp(lambda s, yy: 1j*np.exp(-s)*f(yy), [s0, s1], yC, rtol=1e-12, atol=1e-14, method="DOP853",
                    dense_output=True)
    ss = np.linspace(s0, s1, 400); Yv = sol.sol(ss); t = -np.exp(-ss)
    return tc, t, Yv, p

def a0_of(c, phiI, guess):
    tc, t, Yv, p = crunch(c, phiI, guess)
    Q = Yv[0]*(-t)**(-p)
    m = (-t > 1e-7) & (-t < 1e-3)
    x = (-t[m])**((1 - 3*p)/1.0)                        # sönen kip: δ ∝ a^{ε−3} = (−t)^{(ε−3)/ε} = (−t)^{1−3p}
    co = np.polyfit(x, Q[m], 3)
    return co[-1], tc, t, Yv, p, co

def F(c, phiI, guess):
    a0, tc, *_ = a0_of(c, phiI, guess)
    return a0.imag/abs(a0)

# ------------------------------------------------------------------ (1) BL örneği, ε = 4
p_("(1) Battarra–Lehners ekpirotik anlıkhali: ε = c²/2 = 4 (c = 2√2) — tek döngü dilaton potansiyelinin değeri")
c = 2*np.sqrt(2.0); guess = 1.07 - 0.61j
tc, t, Yv, p = crunch(c, -1.481, guess, verbose=True)
p_(f"   φI = −1,481 (BL): τ_c = {tc.real:.6f} {tc.imag:+.6f} i   (BL Şek. 10–11: Re ≈ 1,0–1,15, Im ≈ −0,56…−0,66)")
grid = np.linspace(-1.60, -1.36, 13)
Fv = []
for g in grid:
    try: Fv.append(F(c, g, tc))
    except Exception as e: Fv.append(np.nan)
p_("   φI taraması, Im(a0)/|a0|:", ", ".join(f"{g:.2f}:{v:+.4f}" for g, v in zip(grid, Fv)))
sgn = np.sign(Fv); idx = [i for i in range(len(grid) - 1) if sgn[i]*sgn[i+1] < 0]
phiI_star = brentq(lambda g: F(c, g, tc), grid[idx[0]], grid[idx[0]+1], xtol=1e-7)
a0, tc, t, Yv, p, co = a0_of(c, phiI_star, tc)
p_(f"   ayarlı değer: φI* = {phiI_star:.5f}   (BL: −1,481);  τ_c = {tc.real:.6f} {tc.imag:+.6f} i;  a0 = {a0.real:.6f} {a0.imag:+.1e} i")
R = np.exp(c*Yv[2])*p*(1 - 3*p)/t**2
for tt in [1e-2, 1e-4, 1e-6, 1e-8]:
    i = np.argmin(np.abs(-t - tt))
    N = (1 - p)*np.log(1/tt)
    p_(f"   −t = {tt:.0e} (N ≈ {N:5.2f} e-kat aH): Im a/Re a = {Yv[0][i].imag/Yv[0][i].real:+.2e}; Im φ = {Yv[2][i].imag:+.2e}; "
       f"e^(cφ)p(1−3p)/t² = {R[i].real:.6f} {R[i].imag:+.1e} i; Re S_E = {4*np.pi**2*Yv[4][i].real:+.4f}")
# sanal kısmın sönme üssü
m = (-t > 1e-8) & (-t < 1e-4)
sl = np.polyfit(np.log(-t[m]), np.log(np.abs(Yv[0][m].imag/Yv[0][m].real)), 1)[0]
p_(f"   |Im a/Re a| ∝ (−t)^{sl:.3f}  → e-kat (aH) başına e^(−{sl/(1-p):.3f} N); beklenen (ε−3)/(ε−1) = {(c*c/2-3)/(c*c/2-1):.3f}")
SE = 4*np.pi**2*Yv[4].real
dS = np.polyfit(np.log(-t[m]), SE[m], 1)
p_(f"   Re S_E'nin ln(−t)'ye göre eğimi: {dS[0]:+.4f}  (0 ise sabit; değilse logaritmik sürüklenme); −t = 1e-4'te Re S_E = {SE[np.argmin(np.abs(-t-1e-4))]:+.3f}")
s4 = SE[np.argmin(np.abs(-t - 1e-4))]
p_(f"   ağırlık: Ψ*Ψ ~ exp[−2 Re S_E] = exp[{-2*s4:+.1f}/|V(φ_SP)|]  (|V| Planck birimlerinde; küçük |V| = zayıf bağlaşım tercih edilir)")

# ------------------------------------------------------------------ (2) ε taraması (BL Şek. 16–17 ile karşılaştırma)
p_("\n(2) ε'ye göre: ayarlı φI, τ_c ve Re S_E (BL Şek. 16–17: φI ≈ −1,8…−0,8; s(ε) ≈ −250…−50 aralığında)")
tc_g = tc; ph_g = phiI_star
for eps in [4.0, 5.0, 6.0, 8.0, 10.0]:
    cc = np.sqrt(2*eps)
    try:
        gg = np.linspace(ph_g - 0.25, ph_g + 0.25, 11)
        fv = [F(cc, g, tc_g) for g in gg]
        ii = [i for i in range(len(gg) - 1) if np.sign(fv[i])*np.sign(fv[i+1]) < 0]
        ps = brentq(lambda g: F(cc, g, tc_g), gg[ii[0]], gg[ii[0]+1], xtol=1e-6)
        a0_, tc_, t_, Yv_, p__, _ = a0_of(cc, ps, tc_g)
        se = 4*np.pi**2*Yv_[4][np.argmin(np.abs(-t_ - 1e-4))].real
        p_(f"   ε = {eps:4.1f}: φI* = {ps:.4f}; τ_c = {tc_.real:.4f} {tc_.imag:+.4f} i; Re S_E(−t=1e-4) = {se:+.2f}")
        tc_g, ph_g = tc_, ps
    except Exception as e:
        p_(f"   ε = {eps}: bulunamadı ({type(e).__name__}: {e})")

open("./yarat48_ekp_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
