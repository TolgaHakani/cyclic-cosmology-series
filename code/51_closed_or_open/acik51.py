# -*- coding: utf-8 -*-
"""
acik51.py — Makale 51 hazırlığı: yaratılış eyerinin Hawking–Turok açık sürdürmesi ve eğrilik–mavi kalıntı bağı.

(1) Gerçel O(4) Öklid çözümü (V = −e^{−cφ}, φ_SP gerçel) kapanıyor mu?  (Hawking–Turok tipi kompakt instanton var mı?)
(2) Tek alan: kapalı eyerin (cφI = −πε/(ε−1)) açık sürdürmesi a_açık(t) = −i a_E(it).  Beklenen: c·Im φ → ±π (V → −V).
(3) İki alan, q = 175 (Makale 48 v2 eyeri, η = −3,2926545e−5): aynı sınama.
(4) Eğrilik ↔ mavi kalıntı: N_b = −½ ln|Ω_K| + ln(k*/a0H0) + D.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import norm
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
s2 = np.sqrt(2.0)

# ---------------------------------------------------------------- tek alan
def rhs1(c):
    def F(y):
        a, ap, ph, php, J = y
        V = -np.exp(-c*ph)
        return np.array([ap, -(a/3)*(php*php + V), php, -3*ap/a*php - c*V, a**3*V - 3*a])
    return F
def start1(c, ph0, tau):
    V = -np.exp(-c*ph0); Vp = -c*V
    return np.array([tau - V*tau**3/18, 1 - V*tau**2/6, ph0 + Vp*tau**2/8, Vp*tau/4, V*tau**4/4 - 1.5*tau**2], complex)

p_("(1) Gerçel Öklid çözümü, φ_SP = 0 (|V_SP| = 1): kapanıyor mu?")
for eps in [4.0, 5.0, 6.0, 8.0, 10.0]:
    c = np.sqrt(2*eps); F = rhs1(c)
    ev = lambda t, y: y[0].real - 1e-9; ev.terminal = True; ev.direction = -1
    s = solve_ivp(lambda t, y: F(y).real, [1e-4, 50.0], start1(c, 0.0, 1e-4).real, rtol=1e-12, atol=1e-14,
                  method="DOP853", events=ev)
    p_(f"   ε = {eps:4.1f}: τ = {s.t[-1]:.1f}'e kadar a = {s.y[0][-1]:.2f}, a' = {s.y[1][-1]:.4f}, φ = {s.y[2][-1]:.3f}  "
       f"→ {'kapanıyor' if s.status == 1 else 'kapanmıyor (kompakt instanton yok)'}")

p_("\n(2) Tek alan: kapalı eyerin açık sürdürmesi (Hawking–Turok), a_açık(t) = −i a_E(it)")
for eps in [4.0, 5.0, 6.0, 8.0]:
    c = np.sqrt(2*eps); phiI = -np.pi*eps/((eps - 1)*c); F = rhs1(c)
    s = solve_ivp(lambda u, y: 1j*F(y), [1e-4, 200.0], start1(c, 1j*phiI, 1e-4j), rtol=1e-12, atol=1e-14,
                  method="DOP853", dense_output=True)
    row = []
    for tt in [10, 30, 100, 200]:
        a, ap, ph, php, J = s.sol(tt); ao = -1j*a; V = -np.exp(-c*ph)
        row.append(f"t={tt}: Im a/Re a={ao.imag/ao.real:+.1e}, c·Imφ/π={c*ph.imag/np.pi:+.4f}, V={V.real:+.2e}")
    a, ap, *_ = s.sol(200.0)
    p_(f"   ε = {eps:3.1f}:  " + ";  ".join(row) + f";  da/dt(200) = {ap.real:.4f}")

# ---------------------------------------------------------------- iki alan
def model2(q, nU=3.0):
    dl = (2 - nU)/(q - 4); A = 1/(1 - 4/q); B = 4*A/q
    def V(ph, rh):
        v1 = -A*np.exp(-2*s2*ph - 4*rh); v2 = B*np.exp(-nU*s2*ph - q*rh)
        return v1 + v2, -(2*s2*v1 + nU*s2*v2), -(4*v1 + q*v2), v1, v2
    def F(y):
        a, ap, ph, php, rh, rhp = y
        v, vp, vr, _, _ = V(ph, rh)
        return np.array([ap, -(a/3)*(php*php + rhp*rhp + v), php, -3*ap/a*php + vp, rhp, -3*ap/a*rhp + vr])
    return V, F, dl
q = 175.0; V2, F2, dl = model2(q); n = 2 + 4*dl; ceff = s2*n
eps_eff = n*n/(1 + 2*dl*dl); th0 = np.pi*eps_eff/(2*(eps_eff - 1)); phiI = -2*th0/(s2*n)
p_(f"\n(3) İki alan, q = 175: n = {n:.6f}, c_etkin = √2 n = {ceff:.5f}, ε_etkin = {eps_eff:.5f}, φI = {phiI:+.6f}")
for lab, eta in [("η ayarlı (Makale 48 v2)", -3.2926545e-5), ("η = 0 (Makale 48 v1)", 0.0)]:
    phSP = 1j*phiI; rhSP = eta + 1j*dl*s2*phiI
    v, vp, vr, _, _ = V2(phSP, rhSP); tau = 1e-4j
    y0 = np.array([tau - v*tau**3/18, 1 - v*tau**2/6, phSP + vp*tau**2/8, vp*tau/4, rhSP + vr*tau**2/8, vr*tau/4], complex)
    s = solve_ivp(lambda u, y: 1j*F2(y), [1e-4, 200.0], y0, rtol=1e-12, atol=1e-14, method="DOP853", dense_output=True)
    p_(f"   {lab}:")
    for tt in [10, 30, 100, 200]:
        a, ap, ph, php, rh, rhp = s.sol(tt); ao = -1j*a; vv, _, _, v1, v2 = V2(ph, rh)
        p_(f"      t = {tt:3d}: a = {ao.real:8.3f}, Im a/Re a = {ao.imag/ao.real:+.1e}, c_etkin·Im φ/π = {ceff*ph.imag/np.pi:+.4f}, "
           f"Im(ρ−δ√2φ) = {(rh - dl*s2*ph).imag:+.1e}, V = {vv.real:+.2e}{vv.imag:+.0e}i, |v2/v1| = {abs(v2/v1):.1e}")

# ---------------------------------------------------------------- eğrilik ↔ mavi kalıntı
p_("\n(4) Eğrilik ↔ mavi kalıntı (ε = 4 kapalı eyer; Makale 48 kapali48/olcu48 tanımları)")
c = 2*s2; eps = 4.0; p = 1/eps; phiI = -np.pi*eps/((eps - 1)*c); F = rhs1(c)
# eyer: Makale 48'in yarat48_ekp.py yordamı (τ_c Newton ile bulunur, sonra çöküşe log-zamanla)
_src = open("yarat48_ekp.py", encoding="utf-8").read()
_ns = {}; exec(_src[:_src.index("# ------------------------------------------------------------------ (1)")], _ns)
tc, t, Yv, _p = _ns["crunch"](c, phiI, 1.223409*np.exp(-1j*np.pi/6))
off = (1 - p)*np.log(1/(-t)) - np.log(np.abs(Yv[1]))
m = (-t < 1e-6) & (-t > 1e-9); D = off[m].mean()
p_(f"   N_b − ln(a|H|) = {off[np.argmin(np.abs(-t-1e-4))]:.3f} (−t=1e-4), {off[np.argmin(np.abs(-t-1e-6))]:.3f} (1e-6), "
   f"{off[np.argmin(np.abs(-t-1e-8))]:.3f} (1e-8);  D ≈ {D:.3f} (yavaş sürükleniyor; belirsizlik ~0,05)")
L = np.log(0.05*2997.92458/0.6766)
p_(f"   ln(k*/a0H0) = {L:.3f} (k* = 0,05/Mpc, h = 0,6766)  ⇒  N_b = −½ ln|Ω_K| + {L + D:.2f}")
K4, d0, N0 = 0.8346, 0.02482, 10.38
b_of = lambda N: K4*d0*np.exp(-(N - N0)/3); Nb = lambda OK: -0.5*np.log(OK) + L + D
for OK in [1e-2, 5e-3, 2.1e-3, 1e-3, 1e-4, 1e-5]:
    p_(f"     |Ω_K| = {OK:.1e}: N_b = {Nb(OK):5.2f}, b = {b_of(Nb(OK)):.4f}")
p_(f"   Planck mavi kalıntı sınırı N_b > 8,5 ⇒ |Ω_K| < {np.exp(-2*(8.5 - L - D)):.4f};  en iyi uyum N_b = 11,5 ⇒ |Ω_K| = {np.exp(-2*(11.5 - L - D)):.1e}")
p_(f"   Makale 48'deki N_h ≥ 3,11 aynı ölçekte N_b ≥ {3.11 + L + D:.2f} demektir.")
for mu, sg, lab in [(2.1e-3, 1.1e-3, "DESI DR2 IV (Lyα) + CMB"), (2.3e-3, 1.1e-3, "DESI DR2 BAO + CMB")]:
    z0 = norm.cdf(-mu/sg); x = -(mu + sg*norm.ppf(0.05*z0))
    p_(f"   {lab}: kapalı dal önseli (Ω_K ≤ 0) ile %95: |Ω_K| < {x:.2e} ⇒ N_b > {Nb(x):.2f}, b < {b_of(Nb(x)):.4f};  "
       f"Ω_K = 0 merkezden {mu/sg:.2f}σ")
# ---------------------------------------------------------------- brane ile kapatma
p_("\n(5) Gerçel çözümün (cφI = 0) Öklid kesitini σ_b'de uç brane ile kapatma: T = 2a'/a, γ_gerekli = φ'a/(2a'),")
p_("    S_E = −2π²∫a³V dσ − 2π² a_b² a'_b (birim |V_SP| = 1). Ölçekle uyumlu gerilim: γ = c/2.")
for eps in [4.0, 5.0, 6.0, 8.0]:
    c = np.sqrt(2*eps)
    def Fb(t, y):
        a, ap, ph, php, I = y
        V = -np.exp(-c*ph)
        return [ap, -(a/3)*(php**2 + V), php, -3*ap/a*php - c*V, a**3*V]
    e0 = 1e-4
    sb_ = solve_ivp(Fb, [e0, 200.0], [e0 + e0**3/18, 1 + e0**2/6, c*e0**2/8, c*e0/4, -e0**4/4], rtol=1e-12, atol=1e-14,
                    method="DOP853", dense_output=True)
    sg = np.geomspace(1e-2, 200, 4000); a, ap, ph, php, I = sb_.sol(sg)
    g = php*a/(2*ap); S = 2*np.pi**2*(-I) - 2*np.pi**2*a*a*ap; i = np.argmax(g)
    p_(f"   ε = {eps}: γ_gerekli ≤ {g[i]:.4f} (en büyük, σ_b = {sg[i]:.2f}); σ_b → ∞: γ → {g[-1]:.4f} (1/c = {1/c:.4f}); "
       f"ölçekle uyumlu c/2 = {c/2:.4f} hiç sağlanmıyor;  S_E(σ_b = 3, 10, 100) = "
       f"{S[np.argmin(abs(sg-3))]:+.1f}, {S[np.argmin(abs(sg-10))]:+.1f}, {S[np.argmin(abs(sg-100))]:+.0f}")
# ---------------------------------------------------------------- genel sınır ve heterotik M-kuramı duvarları
p_("\n(6) Genel sınır: Hamilton kısıtı a'² = 1 + (a²/3)(Σφ_A'²/2 − V), V ≤ 0 ⇒ |φ'|a/(2a') < √(3/2) = 1.2247.")
p_("    Birleşim: φ_A' = γ_A T, T = 2a'/a ⇒ |φ'|a/(2a') = |γ| = |∇ ln T|.  Sayısal en büyük oran (tek üstel, c taraması):")
def maxratio(c, smax=400.0, e0=1e-4):
    def Fm(t, y):
        a, ap, ph, php = y
        V = -np.exp(-c*ph)
        return [ap, -(a/3)*(php**2 + V), php, -3*ap/a*php - c*V]
    s = solve_ivp(Fm, [e0, smax], [e0 + e0**3/18, 1 + e0**2/6, c*e0**2/8, c*e0/4], rtol=1e-11, atol=1e-13,
                  method="DOP853", dense_output=True)
    sg = np.geomspace(1e-2, s.t[-1], 6000); a, ap, ph, php = s.sol(sg)
    return (php*a/(2*ap)).max()
row = []
for c in [0.5, 1.0, 1.5, 2.0, 2*s2, 4.0, 6.0]:
    gm = maxratio(c); row.append(f"c={c:.2f}: {gm:.3f} (c·max={c*gm:.2f})")
p_("   " + ";  ".join(row))
p_("    t'ye potansiyel V ∝ −s⁻² t⁻ᵐ (hareket (2√2, m√(2/3)) yönünde): izinli |γ|:")
p_("   " + ";  ".join(f"m={m}: ≤{maxratio(np.sqrt(8 + 2*m*m/3)):.3f}" for m in [0, 1, 2, 3, 6]))
for lab, gs, gt in [("3-çevrim M5 (BPS akı duvarı)", 1/s2, 1.5*np.sqrt(2/3)), ("2-çevrim×aralık M5", s2, 0.5*np.sqrt(2/3)),
                    ("sarılmamış M2", s2, 1.5*np.sqrt(2/3))]:
    p_(f"   {lab}: T ∝ e^(−{gs:.3f}φ_s − {gt:.3f}φ_T), |γ| = {np.hypot(gs, gt):.3f} > 1.2247; hizalanma için m = {2*np.sqrt(3)*gt/gs:.0f}")
open("acik51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
