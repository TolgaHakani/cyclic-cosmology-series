# -*- coding: utf-8 -*-
"""
dnk51.py — Varsayım D kabul edildi (son ℓ₁₁ evresinde CY hacmi donar; UV sınır koşulu).
(A) İzotropi: eğik yaratılış ailesinde kayma seyrelmesi, kuantum tabanı ve Planck istatistiksel izotropi sınırı.
(B) κ ≳ (2/3)(1−n_s) bağlamında D'nin yükü: etkin kuram evresinde CY hacminin kayması exp[κ·ln(t_duvar/t_UV)].
(C) ΔN_k bütçesi (b): kip çıkışından (en büyük ölçek, k₀ = a₀H₀) duvara, duvardan çarpışmaya (L → L_UV ~ ℓ₁₁).
Bağıntılar (uzak bölge, çekici yönü −ĉ, c = n√2 ê_s + m√(2/3) ê_T, |c|² = 2ε):
   d ln L/dN_k (duvar öncesi) = g = (2/3)(n − m)/(ε − 1)      [L = t s^{−1/3}; θ=0: 4/9]
   duvar sonrası kinasyon (son yön v, κ küçük): d ln L/dN_k = v·ê_T − (v·ê_s)/√3 ≈ −1
   ⇒ N_top = ΔN_k (1 + g) + ln(L_kip/L_UV),   N_k(duvar→çarpışma) = N_top − ΔN_k
   N_top = ln(k_UV/k₀), k_UV = a_c|H_c| çarpışmada, anında ısınma T_rh:  ln(k_UV/a₀H₀) = ln(T₀ T_rh √(π²g*/90) /(M_P H₀)) + ⅓ln(g_s0/g_s*)
   Kayma: Ω_σ ∝ a^{2ε−6}, N_a = N_k/(ε − 1).
"""
import numpy as np
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
NS = 0.9682
def ns_of(eps, th):
    p = (1 - 2*np.sqrt(eps)*np.cos(th))/(eps - 1); return 4 - abs(2*p - 1)
fam = []
kap_tab = {0.0: 0.4918, 10.0: 0.2742, 20.0: 0.0951, 24.0: 0.0489, 27.0: 0.0280, 28.0: 0.0239, 28.5: 0.0225, 28.9: 0.0216}   # bag51_cikti.txt
for thd, kap in kap_tab.items():
    th = np.radians(thd); eps = brentq(lambda e: ns_of(e, th) - NS, 3 + 1e-9, 4.5)
    n = np.sqrt(eps)*np.cos(th); m = np.sqrt(3)*n*np.tan(th)
    fam.append((thd, eps, n, m, kap, (2/3)*(n - m)/(eps - 1)))

# (A) izotropi
p_("(A) İzotropi. Planck sınırı (Makale 48, |g*| ≲ 0,02, N_k = 55): Ω_σ(kip çıkışı) < 6,4e-9.  Kuantum tabanı ≈ (2/π²)(H/M_P)².")
p_("    Yaratılışta kutupta hızlar sıfır → klasik kayma 0; geriye kuantum tabanı kalır. Kip çıkışı boyunca (55 e-kat k) seyrelme:")
p_("    θ_çekici    ε       N_a(55 k-e-kat)   seyrelme e^{−(2ε−6)N_a}")
for thd, eps, n, m, kap, g in fam:
    Na = 55/(eps - 1); p_(f"    {thd:5.1f}°   {eps:6.4f}      {Na:6.2f}            {np.exp(-(2*eps - 6)*Na):.2e}")
Hmax = np.sqrt(6.4e-9*np.pi**2/2)
p_(f"    Sınır, seyrelme olmasa bile (ε → 3) taban < 6,4e-9 ⇔ H_kip < {Hmax:.2e} M_P.  H = 1e-5 M_P için taban = {(2/np.pi**2)*1e-10:.1e} (sınırın {6.4e-9/((2/np.pi**2)*1e-10):.0f}'de biri).")
p_("    Not: taban, ufuk dışına çıkan kütleçekim dalgalarının yerel kayma olarak etkisidir; homojen kaymayla eşdeğerliği kaba bir yaklaşımdır.")

# (C) e-kat bütçesi
T0 = 2.348e-13; H0 = 1.437e-42; MP = 2.435e18; gst = 106.75; gs0 = 3.91
def Ntop(Trh):
    return np.log(T0*Trh*np.sqrt(np.pi**2*gst/90)/(MP*H0)) + np.log((gs0/gst)**(1/3))
p_("\n(C) ΔN_k bütçesi.  N_top = ln(k_UV/a₀H₀) (en büyük ölçekten çarpışmaya, anında ısınma):")
for T in [1e9, 1e12, 1e15, 1e16]: p_(f"    T_rh = {T:.0e} GeV: N_top = {Ntop(T):5.1f}")
p_("    ΔN_k = [N_top − ln(L_kip/L_UV)]/(1 + g);  N_k(duvar→çarpışma) = N_top − ΔN_k.   L_UV = ℓ₁₁; L_kip/ℓ₁₁ = 10 ve 1000.")
p_("    θ_çekici   g=dlnL/dN_k   T_rh   L_kip/ℓ₁₁ |  ΔN_k   N_k(duvar→ç.)   ln(t_d/t_UV)   (B) CY kayması e^{κ·ln}")
res = []
for thd, eps, n, m, kap, g in fam:
    for T in [1e9, 1e16]:
        for Lr in [10.0, 1000.0]:
            Nt = Ntop(T); dNk = (Nt - np.log(Lr))/(1 + g); Nwc = Nt - dNk
            # duvar sonrası ln(t_d/t_UV): s neredeyse donuk (κ küçük) iken ≈ ln(L_d/L_UV) = N_k(duvar→ç.)
            drift = np.exp(kap*Nwc)
            res.append((thd, T, Lr, dNk, Nwc, drift))
            p_(f"    {thd:5.1f}°     {g:+.4f}     {T:.0e}  {Lr:6.0f}   | {dNk:6.1f}      {Nwc:6.1f}          {Nwc:6.1f}         ×{drift:.3g}")
p_("    (θ=0 için duvar sonrası yön κ = 0,49 olduğundan ln(t_d/t_UV) ≈ N_k yaklaşığı kaba; kayma büyüklüğü mertebe olarak geçerli.)")

# gözlenen pencerenin sığması
kmax = np.log(1.0/2.27e-4)
p_(f"\n    Gözlem penceresi: k₀ = a₀H₀ ≈ 2,3e-4 Mpc⁻¹'den 1 Mpc⁻¹'e ln = {kmax:.1f} e-kat; 10 Mpc⁻¹'e {np.log(10/2.27e-4):.1f}. Hepsi ΔN_k içinde (ölçekleme evresinde) kalmalı.")
open("dnk51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
