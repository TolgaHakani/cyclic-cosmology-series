# -*- coding: utf-8 -*-
"""
bes48.py — Makale 48 hazırlığı: beş boyut sınamaları.

(1) "Yoktan baloncuk"un Hořava–Witten uyarlaması (5B LOSW eylemi, Aoyanagi–Maeda normalleştirmesi, β = 1):
    düzgün merkezli O(5) topu bir "dünyanın sonu" branıyla kapatılabilir mi?  Bran gerilimi λ = Λ e^{−γφ} ise iki birleşme
    koşulunun oranı  g(r) ≡ φ' b/(6 b') = γ  verir (BPS: γ = β ⇔ W = 0).  g(r)'nin aldığı değerler = izinli γ.
    Gerilimin BPS değerine oranı:  λ/λ_BPS = 3√2 (b'/b) e^{βφ}/v.
(2) Karmaşık sınırsızlık anlıkhalinin (Battarra–Lehners) 5B'ye kaldırılması: LMT bağıntıları (hep-th/0612026, denk. 3.19–3.21)
    b_± = a e^{−√3ψ/2}{cosh^{1/4}2χ, sinh^{1/4}2χ},  e^{φ±} = e^{√3ψ}{cosh^{3/2}2χ, sinh^{3/2}2χ},
    d = ⅓ e^{√3ψ−3χ}[(1+e^{4χ})^{3/2} − (e^{4χ}−1)^{3/2}]   ((2α) çarpanları düşürüldü).
(3) Kaldırma bağıntılarının denetimi: LMT (hep-th/0611259) denk. 3.11, b_ττ/b + φ_τ²/12 = 0, kinasyon çözümlerinde.
"""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
src = open("./yarat48_ekp.py", encoding="utf-8").read()
exec(src[:src.index("# ------------------------------------------------------------------ (1)")])
out = []

# ------------------------------------------------------------------ (1)
p_("(1) 5B'de yoktan baloncuk: düzgün O(5) topu ve dünyanın-sonu branı (β = 1, v = 1, φ(0) = 0)")
be = 1.0
def Vf(p): return (be**2 - 2/3)*np.exp(-2*be*p)
def rhs(rr, y):
    bb, bp, pp, ppp = y
    return [bp, -bb/12*(1.5*ppp**2 + Vf(pp)), ppp, -4*bp/bb*ppp - 2*be*Vf(pp)]
r0 = 1e-4; dV0 = -2*be*Vf(0.0)
y0 = [r0, 1.0, dV0*r0**2/10, dV0*r0/5]
def stop(rr, y): return y[0] - 1e-3 if rr > 0.1 else 1.0
stop.terminal = True; stop.direction = -1
def blow(rr, y): return 60 - abs(y[2])
blow.terminal = True
sol = solve_ivp(rhs, [r0, 400], y0, events=[stop, blow], rtol=1e-11, atol=1e-13, method="DOP853", dense_output=True)
rr = np.linspace(sol.t[0], sol.t[-1], 400001); b, bp, ph, php = sol.sol(rr)
ieq = np.argmax(b); g = php*b/(6*bp); lam = 3*np.sqrt(2)*(bp/b)*np.exp(be*ph)
p_(f"   top: r ∈ [0, {rr[-1]:.3f}], ekvator r = {rr[ieq]:.3f} (b_max = {b[ieq]:.4f}); φ' her yerde {'negatif' if php[5:].max() < 0 else 'işaret değiştirir'}")
p_("     r        b       b'       φ       g = γ_gereken    λ/λ_BPS")
for rv in [0.5, 1.5, 3.0, 0.9*rr[ieq], 1.05*rr[ieq], 1.2*rr[ieq], 0.5*(rr[ieq] + rr[-1]), 0.9*rr[-1] + 0.1*rr[ieq]]:
    i = np.argmin(np.abs(rr - rv))
    p_(f"   {rr[i]:6.3f}  {b[i]:7.4f}  {bp[i]:+7.4f}  {ph[i]:+7.4f}    {g[i]:+10.4f}      {lam[i]:+9.4f}")
m1 = np.arange(len(rr)) < ieq - 50; m2 = np.arange(len(rr)) > ieq + 50
p_(f"   ekvatordan önce (b' > 0, pozitif gerilimli bran): γ ∈ ({g[m1][10:].min():.3f}, {g[m1][10:].max():.4f});  λ/λ_BPS ∈ ({lam[m1][10:].min():.3f}, {lam[m1][10:].max():.1f})")
p_(f"   ekvatordan sonra (b' < 0, negatif gerilimli bran): γ ∈ ({g[m2].min():.4f}, {g[m2].max():.1f});  λ/λ_BPS ∈ ({lam[m2].min():.3f}, {lam[m2].max():.4f})")
# negatif gerilimli dal: λ = −|λ_BPS| e^{−φ} + μ e^{−γ'φ} (bran üzerinde pozitif ek enerji): x = μe^{−γ'φ}/(|λ_BPS|e^{−φ}) = 1 − |λ/λ_BPS|,
# γ_etkin = (1 − γ'x)/(1 − x) = g  →  γ' = (1 − g(1 − x))/x
xx = 1 - np.abs(lam[m2]); gp = (1 - g[m2]*(1 - xx))/xx
ok = (xx > 1e-3) & (xx < 0.999)
p_(f"   negatif gerilimli (bizim) bran + pozitif ek enerji μ e^(−γ'φ):  pay x = μ-terimi/BPS-terimi ∈ ({xx[ok].min():.3f}, {xx[ok].max():.3f}) için γ' ∈ ({gp[ok].min():.3f}, {gp[ok].max():.3f})")
for xv in [0.1, 0.3, 0.5, 0.7, 0.9]:
    i = np.argmin(np.abs(xx - xv)); p_(f"      x = {xx[i]:.2f}: γ' = {gp[i]:+.4f}  (r_b = {rr[m2][i]:.3f}, bran yarıçapı b = {b[m2][i]:.3f})")
p_("   => BPS üssü γ = β = 1 hiçbir r'de sağlanmaz (W > 0). Baloncuk için ya γ < 0 olan POZİTİF gerilimli, ya da γ > 1 olan")
p_("      NEGATİF gerilimli bir uç bran gerekir; gerilimin büyüklüğünü ölçeklemek (aynı üsle) yetmez.")

# ------------------------------------------------------------------ (2)
p_("\n(2) Sınırsızlık anlıkhalinin 5B'ye kaldırılması (iki modül; güney kutbundan klasikleşmeye)")
S6 = np.sqrt(6.0); c = 2*np.sqrt(2.0); phiI = -1.48094; tc = 1.0595 - 0.6117j
def f2(y):
    a, ap, P, Pp, u, up, J = y
    w = 2*u/S6
    V = -np.exp(-np.sqrt(2)*P)/np.cosh(w)**3
    return np.array([ap, -(a/3)*(Pp*Pp + up*up + V), Pp, -3*ap/a*Pp - np.sqrt(2)*V, up, -3*ap/a*up - S6*np.tanh(w)*V, a**3*V - 3*a])
def seg2(y, t0, t1):
    d = t1 - t0
    return solve_ivp(lambda l, yy: d*f2(yy), [0, 1], y, rtol=1e-12, atol=1e-14, method="DOP853").y[:, -1]
def lift(a, P, u):
    w = 2*u/S6
    Op = np.exp(-P/(2*np.sqrt(2)))*np.cosh(w)**0.25; Om = np.exp(-P/(2*np.sqrt(2)))*np.sinh(w)**0.25
    Vp = np.exp(P/np.sqrt(2))*np.cosh(w)**1.5; Vm = np.exp(P/np.sqrt(2))*np.sinh(w)**1.5
    d = np.exp(P/np.sqrt(2) - 1.5*w)*((1 + np.exp(2*w))**1.5 - (np.exp(2*w) - 1)**1.5)/3
    return a*Op, a*Om, Vp, Vm, d, Op, Om
ph_ = lambda z: np.degrees(np.angle(z))
for uR in [12.0, 6.0]:
    PR = (np.log(8.0) - S6*uR)/np.sqrt(2)
    P0 = PR + 1j*phiI*0.5; u0 = uR + 1j*phiI*np.sqrt(3)/2
    w0 = 2*u0/S6; V0c = -np.exp(-np.sqrt(2)*P0)/np.cosh(w0)**3
    VP0 = -np.sqrt(2)*V0c; Vu0 = -S6*np.tanh(w0)*V0c
    bp_, bm_, Vp_, Vm_, d_, Op_, Om_ = lift(1.0, P0, u0)
    p_(f"   u_SP = {uR} (ξ_SP = {1 - np.tanh(2*uR/S6)**1.5:.1e}): güney kutbunda b_± ≈ Ω_± τ:")
    p_(f"      |Ω_+| = {abs(Op_):.4e}, evre {ph_(Op_):+.2f}°;  Ω_-/Ω_+ − 1 = {abs(Om_/Op_ - 1):.1e};  CY hacmi evresi {ph_(Vp_):+.2f}°;  bran aralığı d: evre {ph_(d_):+.2f}°")
    e0 = -1e-3j
    y = np.array([e0 - V0c*e0**3/18, 1 - V0c*e0**2/6, P0 + VP0*e0**2/8, VP0*e0/4, u0 + Vu0*e0**2/8, Vu0*e0/4, V0c*e0**4/4 - 1.5*e0**2], dtype=complex)
    bq = lift(y[0], y[2], y[4]); p_(f"      τ = {e0}: b_+/τ = {bq[0]/e0:.6e}  (Ω_+ = {Op_:.6e}) → bran geometrisi kutupta düzgün")
    y = seg2(y, e0, -1j); y = seg2(y, -1j, tc.real - 1j); prev = tc.real - 1j
    for tt in [1e-1, 1e-2, 1e-3, 1e-4]:
        nxt = tc - 1j*tt; y = seg2(y, prev, nxt); prev = nxt
        bp_, bm_, Vp_, Vm_, d_, Op_, Om_ = lift(y[0], y[2], y[4])
        p_(f"      −t = {tt:.0e}: evreler  b_+ {ph_(bp_):+7.3f}°, b_- {ph_(bm_):+7.3f}°, V_+ {ph_(Vp_):+7.3f}°, d {ph_(d_):+7.3f}°;  b_-/b_+ = {abs(bm_/bp_):.8f};  |d| = {abs(d_):.4e}")
p_("   => 5B'de eyer noktası (dört boyutlu top) × (aralık): iki bran ve aralarındaki kütle birlikte ortaya çıkar; bran")
p_("      geometrileri kutupta düzgün, bran aralığı sıfırdan farklı; bütün 5B büyüklükler aynı hızla gerçekleşir.")
p_("   Denetim koşulu (çözümsel): H/m_KK(aralık) ∝ |V|^{1/2} t^{3/2}, H/m_KK(CY) ∝ |V|^{1/2}(s t)^{1/2}·s^{-1}... → |V_SP| → 0 ile küçülür.")

# ------------------------------------------------------------------ (3)
p_("\n(3) Kaldırma bağıntılarının denetimi: LMT 3.11 (bran üzerinde G_55), kinasyon çözümleri a² = 2τ, ψ = (q_ψ/2) ln τ, χ = (q_χ/2) ln(τ/τ_0)")
tau, qpsi, qchi, tau0 = sp.symbols("tau q_psi q_chi tau_0", positive=True)
a_ = sp.sqrt(2*tau); psi_ = qpsi/2*sp.log(tau); chi_ = qchi/2*sp.log(tau/tau0)
for name, fac, vol in [("b_+", sp.cosh(2*chi_)**sp.Rational(1, 4), sp.cosh(2*chi_)**sp.Rational(3, 2)),
                       ("b_-", sp.sinh(2*chi_)**sp.Rational(1, 4), sp.sinh(2*chi_)**sp.Rational(3, 2))]:
    bb = a_*sp.exp(-sp.sqrt(3)*psi_/2)*fac; phi_ = sp.log(sp.exp(sp.sqrt(3)*psi_)*vol)
    res = sp.diff(bb, tau, 2)/bb + sp.diff(phi_, tau)**2/12
    fn = sp.lambdify((tau, qpsi, qchi, tau0), res*tau**2, "mpmath")
    vals = []
    for th in [10.0, 30.0, 60.0, 80.0]:
        qp, qc = np.cos(np.radians(th)), np.sin(np.radians(th))
        vals.append(f"açı {th:.0f}°: {float(fn(3.7, qp, qc, 0.9)):+.2e}")
    p_(f"   {name}: τ²·(b_ττ/b + φ_τ²/12) = " + "; ".join(vals) + "   (q_ψ = cos, q_χ = sin; q_ψ² + q_χ² = 1)")
open("./bes48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
