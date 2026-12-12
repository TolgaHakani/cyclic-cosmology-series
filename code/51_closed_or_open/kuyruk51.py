# -*- coding: utf-8 -*-
"""
kuyruk51.py — Duvar→çarpışma evresinde (kinasyon, yön ≈ −ê_T) çıkan kiplerin izi: bağlayıcı mı?
Aksiyon eğimi bu evrede (ε = 3, θ_hareket ≈ 90° dilatondan; κ ≈ 0,02): n_s − 1 = 3 − 2√3 cos θ ≈ 3 (çok mavi).
Tensör (z = a, ε = 3): n_t ≈ 3.
Eğer aksiyon tümüyle eğriliğe dönüşürse: P(k) = P_CMB · (k/k_duvar)^3, k_duvar..k_UV aralığında, P_CMB = 2,1e-9.
İlkel kara delik (PBH) eşiği P ≳ 1e-2 (kaba). Kütle = yeniden girişteki ufuk kütlesi M_H = 4π M_P²/H (radyasyon evresi; γ ≈ 1 alındı).
Buharlaşma süresi ≈ 4e-? ölçek: t_ev ≈ 3,2e17 s · (M / 5e14 g)^3  (M < 1e9 g ⇒ BBN'den önce buharlaşır).
ΔN_k ve N_k(duvar→ç.) dnk51 bağıntılarından: N_top = ΔN_k(1+g) + ln(L_kip/ℓ₁₁).
"""
import numpy as np
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
T0 = 2.348e-13; H0 = 1.437e-42; MP = 2.435e18; gst = 106.75; gs0 = 3.91
Mpc_inv = 6.39e-39            # GeV
gram = 5.61e23                # GeV
k0 = 2.27e-4                  # Mpc⁻¹ (a₀H₀)
def Ntop(Trh): return np.log(T0*Trh*np.sqrt(np.pi**2*gst/90)/(MP*H0)) + np.log((gs0/gst)**(1/3))
def Mpbh_g(k_mpc):
    kG = k_mpc*Mpc_inv
    T = kG*MP/((gs0/gst)**(1/3)*T0*np.sqrt(np.pi**2*gst/90))
    H = np.sqrt(np.pi**2*gst/90)*T**2/MP
    return 4*np.pi*MP**2/H/gram, T
def tev(Mg): return 3.2e17*(Mg/5e14)**3
p_("Duvar→çarpışma kuyruğu (aksiyon tümüyle eğriliğe dönüşürse en kötü durum).  P(k_UV) = 2,1e-9·e^{3 N_k(duvar→ç.)}")
p_("  θ      g      T_rh    L_kip/ℓ₁₁  ΔN_k  N_kd   k_duvar[Mpc⁻¹]  k_UV      P(k_UV)    M(k_duvar)[g]  M(k_UV)[g]  t_ev(M_duvar)[s]  yargı")
for thd, g in [(28.9, 0.0222), (24.0, 0.1112), (20.0, 0.1754)]:
    for T in [1e9, 1e12, 1e15, 1e16]:
        for Lr in [10.0, 100.0, 1000.0]:
            Nt = Ntop(T); dN = (Nt - np.log(Lr))/(1 + g); Nkd = Nt - dN
            kw = k0*np.exp(dN); ku = k0*np.exp(Nt)
            P = 2.1e-9*np.exp(3*Nkd)
            Mw, _ = Mpbh_g(kw); Mu, _ = Mpbh_g(ku)
            if P < 1e-2: v = "PBH yok"
            elif Mw < 1e9: v = "PBH var ama BBN öncesi buharlaşır"
            else: v = "BAĞLAYICI: uzun ömürlü PBH"
            p_(f"  {thd:4.1f}° {g:.3f}  {T:.0e}  {Lr:6.0f}   {dN:5.1f} {Nkd:5.1f}   {kw:9.2e}   {ku:9.2e}  {P:9.2e}   {Mw:9.2e}     {Mu:9.2e}   {tev(Mw):9.2e}   {v}")
p_("\nGözlenebilir en küçük ölçekler: μ-bozulması k ≲ 1e4 Mpc⁻¹; PBH sınırları M ≳ 1e9 g (BBN, γ-ışını, CMB, mikromercek).")
p_("Tensör kuyruğu: P_t(k_UV) ≈ (2/π²)(H_UV/M_P)²; T_rh = 1e16 GeV'de H_UV/M_P ≈ %.1e ⇒ Ω_GW payı ≈ %.0e (BBN sınırı ~ 0,05)."
   % (np.sqrt(np.pi**2*gst/90)*1e16**2/MP/MP, (2/np.pi**2)*(np.sqrt(np.pi**2*gst/90)*1e16**2/MP/MP)**2))
open("kuyruk51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
