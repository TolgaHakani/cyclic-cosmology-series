# -*- coding: utf-8 -*-
"""
yamulma48.py — Makale 48 hazırlığı: yön eğimi (saf kinasyon) okumasında yamulma (shear) sınaması.

Bianchi I, kütlesiz modüller: a_i ∝ |t|^{p_i}, Σp_i = 1, Σp_i² = 1 − (dφ/d ln|t|)²  (M_Pl = 1).
Küçük yamulma: p_i = 1/3 + e_i, Σe_i = 0;  yamulma payı Ω_σ ≡ (3/2)Σe_i²  (alan payı 1 − Ω_σ).
Dilaton aksiyonu: kinetik fonksiyon ∝ e^{−2√2 φ_s} ∝ |t|^{−β},  β = 2√2 cosθ √(2/3) √(1 − Ω_σ).
i ekseni boyunca kip:  χ'' + ((1−β)/t) χ' + k² |t|^{−2p_i} χ = 0  →  χ = |t|^{β/2} Z_μ(x),  x = k|t|^{1−p_i}/(1−p_i),  μ_i = β/(2(1−p_i))
   →  n_s(i) − 1 = 3 − β/(1 − p_i):  eğim YÖNE bağlıdır.
(1) yamulma payının evrimi (kinasyon / ölçekleme);  (2) formülün sayısal denetimi;  (3) istatistiksel eşyönlülük sınırı;
(4) kuantum taban;  (5) üç okumanın karşılaştırması.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import hankel1
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

p_("(1) Yamulma payının evrimi: Ω_σ ∝ a^(2ε−6); k cinsinden e-kat başına üs (2ε−6)/(ε−1)")
for lab, eps in [("saf kinasyon (yön eğimi)", 3.0), ("sabit eğimli potansiyel (n = 1,9766)", 1.9766**2), ("tek döngü ölçekleme", 4.0)]:
    ex = (2*eps - 6)/(eps - 1)
    p_(f"   {lab:38s} ε = {eps:.3f}: üs = {ex:.3f} → 60 e-katta Ω_σ × {np.exp(-60*ex):.1e}")
p_("   => saf kinasyonda yamulma ne söner ne büyür: başlangıçta ne ise sonda da odur.")

th = np.radians(28.931)
def beta_of(Os): return 2*np.sqrt(2)*np.cos(th)*np.sqrt(2/3)*np.sqrt(1 - Os)
p_("\n(2) Yöne bağlı eğimin sayısal denetimi (eksenel simetri: e = (e, e, −2e); kip denklemi doğrudan çözülür, Wronskian normu k'den bağımsız)")
def ns_num(p, beta):
    """iki k değeri için kip denklemini çöz, geç zamandaki |χ|²'den n_s − 1 = 3 + d ln|χ|²/d ln k"""
    mu = beta/(2*(1 - p)); vals = []
    for k in [1.0, np.e]:
        t0 = -(40.0*(1 - p)/k)**(1/(1 - p))                     # x0 = 40
        x0 = k*abs(t0)**(1 - p)/(1 - p)
        f = lambda t: abs(t)**(beta/2)*hankel1(mu, k*abs(t)**(1 - p)/(1 - p))
        h = 1e-6*abs(t0); c0 = f(t0); d0 = (f(t0 + h) - f(t0 - h))/(2*h)
        def rhs(t, y):
            return [y[1], -(1 - beta)/t*y[1] - k*k*abs(t)**(-2*p)*y[0]]
        sol = solve_ivp(rhs, [t0, -1e-7], [c0, d0], rtol=1e-11, atol=1e-14, method="DOP853")
        vals.append(abs(sol.y[0, -1])**2)
    return 3 + np.log(vals[1]/vals[0])
p_("     e          Ω_σ        eksen      p_i       n_s − 1 (formül)   n_s − 1 (sayısal)")
for e in [0.0, 1e-3, 1e-2]:
    Os = 1.5*(6*e*e); be = beta_of(Os)
    for lab, p in [("x,y", 1/3 + e), ("z", 1/3 - 2*e)]:
        p_(f"   {e:7.0e}   {Os:9.2e}     {lab:4s}   {p:.5f}     {3 - be/(1 - p):+.6f}          {ns_num(p, be):+.6f}")
dn = 2*np.sqrt(3)*np.cos(th)*1.5
p_(f"   küçük e: n_s(i) − ⟨n_s⟩ ≈ −{dn:.3f}·e_i;  eksenler arası fark Δn_s = {dn:.3f}·Δe")

p_("\n(3) İstatistiksel eşyönlülük: iki eksen arasındaki güç oranı P_i/P_j = (k/k_son)^(−Δn_s) = exp(Δn_s · N_k)")
p_("    (N_k: kipin çıkışından kinasyonun sonuna e-kat; P = P_0(1 + g cos²ϑ) için g ≈ ln(P_z/P_x), Δe = e_z − e_x = 3e)")
for gmax in [0.02, 0.01]:
    for Nk in [10, 55]:
        De = gmax/(dn*Nk); e = De/3; Os = 1.5*6*e*e
        p_(f"    |g| < {gmax}, N_k = {Nk:2d}: Δe < {De:.1e} → Ω_σ < {Os:.1e};  eğim farkı Δn_s < {dn*De:.1e}")
p_("    Karşılaştırma: Makale 48 notundaki kinasyon hafızası senaryosunda yamulma bastırması: en büyük ölçekte 0,15; pivotta 0,008.")

p_("\n(4) Kuantum taban: ufuktan büyük kütleçekim dalgaları bir yamayı yamultur; kinasyonda tensör tayfı mavidir (n_T ≈ 3),")
p_("    bu yüzden pay en geç çıkan kiplerden gelir: Ω_σ(kuantum) ~ P_T ~ (2/π²)(H/M_Pl)² (çıkışta)")
for H in [1e-5, 1e-6, 1e-8]:
    p_(f"    H_çıkış = {H:.0e} M_Pl: Ω_σ(kuantum) ~ {2/np.pi**2*H*H:.1e}")
p_("    => H_çıkış ≲ 1e-5 M_Pl için kuantum taban, eşyönlülük sınırının (~1e-8…1e-9) altında kalır; klasik yamulma ise bir")
p_("       sınır koşuludur (düz dalda zaten tam sıfır istenir); dinamik bir açıklaması yoktur.")

p_("\n(5) Üç okuma")
p_("    okuma                 Planck (n_s = 0,9682 sabit)   kayma     yamulmayı bastırır mı        çarpışma κ    yaratılış dalında")
p_("    yön eğimi             Δχ² ≈ +0,7                    0         hayır (üs 0)                 +0,02         yok")
p_(f"    sabit eğim            Δχ² ≈ +0,7                    0         evet (60 e-katta {np.exp(-60*(2*1.9766**2-6)/(1.9766**2-1)):.0e})        +0,49         var")
p_("    kinasyon hafızası     Δχ² = +6,6                    +0,0095   kısmen (0,15 / 0,008)        +0,48         yok")
open("./yamulma48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
