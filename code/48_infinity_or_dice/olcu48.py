# -*- coding: utf-8 -*-
"""
olcu48.py — Makale 48 hazırlığı: yaratılış dalının ölçüsü ve kapalı (Battarra–Lehners) ile açık (baloncuk içi) çözümün bağı.

(1) Ölçekleme simetrisi φ → φ + Δ, τ → e^{cΔ/2} τ, a → e^{cΔ/2} a karmaşık Δ için de geçerlidir. Güney kutbunda φ = iφI olan
    çözüm, φ_SP = 0 olan GERÇEK çözümün z = τ e^{−icφI/2} ışını boyunca değeridir. Gerçek çözümün sanal eksendeki değeri
    (z = iT) negatif potansiyelli AÇIK evrendir: a_açık(T), çöküş T_c. Bundan:
        c φI = −π ε/(ε − 1),   τ_c = T_c e^{−iπ/(2(ε−1))},   a0 = α_açık,   Re S_E = 4π² cos(πε/(ε−1)) · I_düz
    I_düz: ∫_0^T (a³V + 3a) dT'nin çöküşteki sonlu kısmı.  Sınama: yarat48_ekp.py'nin bağımsız sayısal ayarıyla karşılaştır.
(2) Ağırlık exp(−2 Re S_E) ∝ exp(+|2 Re S_E|/|V_SP|) ve yaratılıştan KMA kiplerine kadar e-kat sayısı N.
(3) Ölçü seçenekleri altında n_s ve Ω_k.
"""
import numpy as np
from scipy.integrate import solve_ivp
src = open("./yarat48_ekp.py", encoding="utf-8").read()
exec(src[:src.index("# ------------------------------------------------------------------ (1)")])
out = []

def open_universe(c):
    """V = −e^{−cφ}, k = −1, düzgün merkez: a = T, φ = 0. Döndürür: T_c, α_açık, I_düz."""
    p = 2/c**2
    def rhs(t, y):
        a, ad, ph, phd, I = y
        V = -np.exp(-c*ph)
        return [ad, -(a/3)*(phd*phd - V), phd, -3*ad/a*phd + c*V, a**3*V + 3*a]
    t0 = 1e-4; V0 = -1.0
    y0 = [t0 + V0*t0**3/18, 1 + V0*t0**2/6, c*V0*t0**2/8, c*V0*t0/4, V0*t0**4/4 + 1.5*t0**2]
    def small(t, y): return y[3] + 40.0/c            # φ' = −2/(c x) → x ≈ 0,05
    small.terminal = True; small.direction = -1
    sol = solve_ivp(rhs, [t0, 50], y0, events=[small], rtol=1e-13, atol=1e-16, method="DOP853")
    t1 = sol.t[-1]; y1 = sol.y[:, -1]
    # çöküş zamanı: u = e^{cφ/2} → 0 doğrusal; Newton
    Tc = t1 + 1.0/((c/2)*(-y1[3]))
    for _ in range(40):
        x1 = Tc - t1
        # log-zaman: x = e^{−σ}
        s0, s1 = -np.log(x1), -np.log(1e-11)
        so = solve_ivp(lambda s, y: -np.exp(-s)*np.array(rhs(0, y))*(-1.0), [s0, s1], y1, rtol=1e-13, atol=1e-16,
                       method="DOP853", dense_output=True)
        ye = so.y[:, -1]; xe = np.exp(-so.t[-1])
        Tn = (Tc - xe) + 1.0/((c/2)*(-ye[3]))            # u/u' ile düzeltme: φ' → −2/(c x)
        if abs(Tn - Tc) < 1e-13: break
        Tc = Tn
    ss = np.linspace(max(-np.log(1e-3), so.t[0]), -np.log(1e-7), 400); Y = so.sol(ss); x = np.exp(-ss)
    q = x**(1 - 3*p)
    # I(x) = c_ırak x^{3p−1} + I_düz + c1 q + c2 q² + c3 x^{2−2p} x^{3p−1};  c_ırak = −α³ p
    Bm = np.vstack([x**(3*p - 1), np.ones_like(x), q, q*q, x**(2 - 2*p)*x**(3*p - 1)]).T
    co, *_ = np.linalg.lstsq(Bm, Y[4], rcond=None)
    Ireg = co[1]; al = (-co[0]/p)**(1/3)
    return Tc, al, Ireg

p_("(1) Kapalı evren anlıkhali (Battarra–Lehners) = açık evren çözümünün karmaşık ölçekleme dönüşümü")
p_("    ε      c φI (kapalı form)   F(φI) = Im a0/|a0|     T_c (açık)    |τ_c|, arg τ_c (sayısal)      beklenen arg     α_açık    a0 (kapalı)   4π²cos·I_düz")
for eps, guess in [(4.0, 1.07 - 0.61j), (5.0, None), (6.0, None), (8.0, None)]:
    c = np.sqrt(2*eps); p = 1/eps
    phiI = -np.pi*eps/((eps - 1)*c)
    Tc, al, Ireg = open_universe(c)
    g = Tc*np.exp(-1j*np.pi/(2*(eps - 1)))
    try:
        a0, tc, t, Yv, pp, co = a0_of(c, phiI, g)
        Fv = a0.imag/abs(a0)
        ReS = 4*np.pi**2*np.cos(np.pi*eps/(eps - 1))*Ireg
        p_(f"   {eps:4.1f}   {c*phiI:+.6f}          {Fv:+.1e}           {Tc:.6f}     {abs(tc):.6f}, {np.degrees(np.angle(tc)):+.4f}°         {-90/(eps-1):+.4f}°     {al:.5f}    {a0.real:.5f}     {ReS:+.2f}")
    except Exception as e:
        p_(f"   {eps}: hata {e}")
p_("    (önceki bağımsız sayısal ayar: ε = 4: φI = −1,48094 → cφI = −4,18873; −4π/3 = −4,18879; karmaşık yoldan doğrudan Re S_E: −182,4 (ε=4), −96,2 (6), −64,9 (8); yöntem hatası ~%1)")

p_("\n(2) Ağırlık ve süre.  |V_SP|/|V_*| = 16 e^{−(8/3)N}  (ε = 4; N: yaratılıştan KMA kiplerinin çıkışına e-kat, k cinsinden)")
c = 2*np.sqrt(2.0); Tc, al, Ireg = open_universe(c); S180 = -4*np.pi**2*np.cos(np.pi*4/3)*Ireg
p_(f"    Re S_E = {-S180:.2f}/|V_SP|, |2 Re S_E| = {2*S180:.1f}/|V_SP|  (M_Pl = 1; |V_SP|: güney kutbundaki potansiyel)")
K4 = 0.8346; d0, N0 = -0.02482, 10.38
p_("      N      ln(ağırlık)·|V_*|      Ω_k(çıkışta) ~ e^{−2N}      n_s − 1 (yaratılış kalıntısı)     kayma α_s")
for N in [8, 10, 15, 20, 30, 60]:
    lnw = 2*S180/16*np.exp(8*N/3); dN = d0*np.exp(-(N - N0)/3); dns = -K4*dN
    p_(f"     {N:3d}      {lnw:10.3e}            {np.exp(-2.0*N):9.2e}               {dns:+.2e}                 {-dns/3:+.1e}")
p_("    => sınırsızlık ağırlığı N ile çift üstel büyür: olasılık, kesme ne olursa olsun kesmenin kendisinde toplanır (N → ∞).")

p_("\n(3) Ölçü seçenekleri (yaratılış dalı; T hızı sıfır ⇒ yön eğimi yok)")
for lab, N in [("çıplak sınırsızlık (Hartle–Hawking) ağırlığı, N → ∞", 200), ("tünelleme (ters işaretli) ağırlığı, en kısa: N ≈ 8", 8),
               ("düzlük koşullu (|Ω_k| < 0,005 ⇒ N ≳ 7,6) + sınırsızlık ağırlığı", 200)]:
    dN = d0*np.exp(-(N - N0)/3); dns = -K4*dN
    p_(f"    {lab}: potansiyel tek döngü (n = 2) ise n_s = {1 + dns:.4f};  sabit eğimli potansiyel (n = 1,9766) ise n_s = {0.9682 + dns:.4f}")
p_("    Gözlem: n_s = 0,9682 ± 0,0032.")
open("./olcu48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
