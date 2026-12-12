# -*- coding: utf-8 -*-
"""
acikdal51.py — Makale 51: VARSAYIM K altında açık doğum dalı.
Varsayım K: gerilimi T = λ e^{−γφ} (0 < γ ≤ γ_max) olan, t'ye bağlanmayan (ya da t'si tutulmuş) bir uç duvar vardır;
gerçel çözümün (φ_SP gerçel) Öklid kesitini σ_b'de kapatır. Hawking–Turok sürdürmesinde içerideki evren, gerçel,
büzülen açık çözümdür (V = −e^{−cφ}, k = −1, düzgün merkez, T_c'de çöküş = ilk ateş).
(1) Açık dalda eğrilik: Ω_K = +1/ȧ²; N_b (çöküşe kalan zamandan, (1−p)ln(1/x)) ile ln ȧ arasındaki kayma D_açık.
(2) Açık dalın mavi kalıntısı: δ = c − X, X = φ̇/H = aφ̇/ȧ; n_s − 1 ≈ −K δ (Makale 48, K = 0,8346).
(3) Ölçü: açık ağırlık exp(−S_açık(γ)/|V_SP|) ile kapalı exp(+367,1/|V_SP|); eşik γ*.
(4) Gözlem: DESI Ω_K = (2,1 ± 1,1)×10⁻³; Planck mavi kalıntı profili (Makale 48 v2: b < 0,039).
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
eps = 4.0; c = np.sqrt(2*eps); p = 1/eps; K4 = 0.8346

# ---------------------------------------------------------------- (1)-(2) gerçel açık çözüm
def rhsL(t, y):                           # Lorentz, k = −1: ä = −(a/3)(φ̇² − V), φ̈ + 3(ȧ/a)φ̇ + V_φ = 0
    a, ad, ph, phd = y
    V = -np.exp(-c*ph)
    return [ad, -(a/3)*(phd*phd - V), phd, -3*ad/a*phd + c*V]
t0 = 1e-4; V0 = -1.0
y0 = [t0 + V0*t0**3/18, 1 + V0*t0**2/6, c*V0*t0**2/8, c*V0*t0/4]
def small(t, y): return y[3] + 40.0/c
small.terminal = True; small.direction = -1
s1 = solve_ivp(rhsL, [t0, 50], y0, events=[small], rtol=1e-13, atol=1e-16, method="DOP853")
T1, y1 = s1.t[-1], s1.y[:, -1]
Tc = T1 + 1.0/((c/2)*(-y1[3]))
for _ in range(60):
    x1 = Tc - T1
    so = solve_ivp(lambda sg, y: np.exp(-sg)*np.array(rhsL(0, y)), [-np.log(x1), -np.log(1e-10)], y1,
                   rtol=1e-13, atol=1e-16, method="DOP853", dense_output=True)
    ye = so.y[:, -1]; xe = np.exp(-so.t[-1])
    Tn = (Tc - xe) + 1.0/((c/2)*(-ye[3]))
    if abs(Tn - Tc) < 1e-14: break
    Tc = Tn
p_(f"(1) Gerçel açık çözüm (ε = 4): T_c = {Tc:.8f} (Makale 48: 1,22341)")
sg = np.linspace(so.t[0], so.t[-1], 3000); Y = so.sol(sg); x = np.exp(-sg)
a, ad, ph, phd = Y
Nb = (1 - p)*np.log(1/x); lnad = np.log(np.abs(ad)); OmK = 1/ad**2
X = a*phd/ad                                # φ̇/H (büzülmede ikisi de negatif → X > 0)
delta = c - X
p_("      x = T_c − T     N_b      ln|ȧ|     Ω_K = 1/ȧ²       X = φ̇/H     δ = c − X     n_s − 1 ≈ −Kδ")
for xx in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]:
    i = np.argmin(np.abs(x - xx))
    p_(f"      {x[i]:.1e}       {Nb[i]:6.2f}   {lnad[i]:7.3f}   {OmK[i]:+.3e}     {X[i]:.5f}      {delta[i]:+.5f}      {-K4*delta[i]:+.5f}")
m = (x < 1e-6) & (x > 1e-9); D = (Nb - lnad)[m].mean()
p_(f"   D_açık = N_b − ln|ȧ| = {D:.4f} ± {(Nb - lnad)[m].std():.1e}  (kapalı dal: ≈ 0,447)")
m2 = (x < 1e-4) & (x > 1e-8)
sl = np.polyfit(np.log(x[m2]), np.log(np.abs(delta[m2])), 1)[0]
i0 = np.argmin(np.abs(Nb - 10.38)); d0o = delta[i0]
p_(f"   kalıntı: |δ| ∝ x^{sl:.3f};  N_b = 10,38'de δ = {d0o:+.5f}  (kapalı dal: −0,02482; işaret {'aynı (mavi)' if d0o*(-0.02482) > 0 else 'TERS (kırmızı)'})")
b_open = lambda N: -K4*d0o*np.exp(-(N - 10.38)/3)       # n_s−1'e katkının genliği (pozitif → mavi)
b_closed = lambda N: K4*0.02482*np.exp(-(N - 10.38)/3)
L = np.log(0.05*2997.92458/0.6766)
Nb_of = lambda OK: -0.5*np.log(OK) + L + D
p_(f"   açık dal: N_b = −½ ln Ω_K + {L + D:.3f}   (ln(k*/a0H0) = {L:.3f})")

# ---------------------------------------------------------------- (3) ölçü: brane kapatma eylemi
def rhsE(t, y):
    a, ap, ph, php, I = y
    V = -np.exp(-c*ph)
    return [ap, -(a/3)*(php**2 + V), php, -3*ap/a*php - c*V, a**3*V]
e0 = 1e-4
sE = solve_ivp(rhsE, [e0, 400.0], [e0 + e0**3/18, 1 + e0**2/6, c*e0**2/8, c*e0/4, -e0**4/4],
               rtol=1e-12, atol=1e-14, method="DOP853", dense_output=True)
sgb = np.geomspace(1e-2, 400, 40000); aE, apE, phE, phpE, IE = sE.sol(sgb)
g = phpE*aE/(2*apE); S = -2*np.pi**2*IE - 2*np.pi**2*aE**2*apE
S_cl = -2*183.56                                      # kapalı dal: |Ψ|² = exp(−2 Re S_E) = exp(+367,1/|V_SP|)
p_(f"\n(3) Ölçü.  Kapalı dal: −2 Re S_E = +{-S_cl:.1f}/|V_SP|.  Açık dal (tam instanton): −S_açık(σ_b)/|V_SP|, γ = φ'a/(2a') σ_b'de")
p_("      γ        çözümler σ_b (g(σ_b) = γ)                     en büyük −S_açık     baskın dal")
def roots(gam):
    r = []
    for i in range(len(sgb) - 1):
        if (g[i] - gam)*(g[i+1] - gam) < 0:
            j = i; r.append(sgb[j] + (sgb[j+1] - sgb[j])*(gam - g[j])/(g[j+1] - g[j]))
    return r
gstar = None
for gam in [0.10, 0.20, 0.30, 0.34, 0.35, 0.352, 0.3535, 0.355, 0.36, 0.365, 0.37, 0.375]:
    rr = roots(gam)
    if not rr: p_(f"      {gam:.4f}   çözüm yok"); continue
    Ss = [np.interp(r, sgb, S) for r in rr]; best = -min(Ss)
    p_(f"      {gam:.4f}   {', '.join(f'{r:.2f}' for r in rr[:6])}{' …' if len(rr) > 6 else ''} ({len(rr)} kök)   {best:+12.1f}         {'AÇIK' if best > -S_cl else 'kapalı'}")
# yükselen koldaki eşik: −S = 367,1
k = np.argmax(g); f = lambda sb: -np.interp(sb, sgb, S) - (-S_cl)
sb_star = brentq(f, 1.0, sgb[k]); gstar = np.interp(sb_star, sgb, g)
p_(f"   yükselen kolda eşik: σ_b* = {sb_star:.3f}, γ* = {gstar:.4f}; γ_max = {g[k]:.4f} (σ_b = {sgb[k]:.2f}); σ_b → ∞: γ → {g[-1]:.4f} ≈ 1/c = {1/c:.4f}")
p_("   Not: σ_b büyüdükçe −S sınırsız büyür; γ ≈ 1/c civarında birçok kök vardır (salınım). Karşılaştırma Gibbons–Hawking ve")
p_("   yarım/tam instanton kurallarına duyarlıdır: açık ağırlık exp(−S_tam), kapalı exp(−2 Re S_yarım) alındı (Hawking–Turok).")

# ---------------------------------------------------------------- (4) gözlem
p_("\n(4) Gözlem (açık dal baskınsa: Ω_K > 0).  Ölçü her iki dalda N → ∞ ister (|V_SP| ∝ e^{−8N/3}) ⇒ Ω_K → 0⁺, ölçülemez.")
p_("    Ölçülebilir eğrilik ancak bir kesme/koşul ile; o zaman açık dalın bağıntısı:")
for OK in [1e-2, 5e-3, 2.1e-3, 1e-3, 1e-4]:
    N = Nb_of(OK)
    p_(f"      Ω_K = +{OK:.1e}: N_b = {N:5.2f}, kalıntı genliği (n_s−1 katkısı, pivot) = {b_open(N):+.4f}  [kapalı dalda aynı N: {b_closed(N):+.4f}]")
mu, sgm = 2.1e-3, 1.1e-3
Nc = Nb_of(mu); Nlo = Nb_of(mu + 2*sgm); Nhi = Nb_of(max(mu - 2*sgm, 1e-6))
p_(f"    DESI merkez Ω_K = +2,1e-3 ⇒ N_b = {Nc:.2f}, b = {b_open(Nc):+.4f};  2σ aralığı Ω_K ∈ [{max(mu-2*sgm,0):.1e}, {mu+2*sgm:.1e}] ⇒ N_b ∈ [{Nlo:.2f}, ∞)")
p_(f"    Planck kalıntı sınırı b < 0,039 (Makale 48 v2, kapalı dal biçimi): açık dalda b(N_b) < 0,039 ⇒ N_b > {10.38 + 3*np.log(abs(b_open(10.38))/0.039) if b_open(10.38) > 0 else float('nan'):.2f}")
open("acikdal51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
