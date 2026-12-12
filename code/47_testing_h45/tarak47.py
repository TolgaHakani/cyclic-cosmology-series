# -*- coding: utf-8 -*-
"""Makale 47 / Paper 47 — yeniden tutusmalarin kutlecekim dalgasi arka plani ("tarak").

Kaynak: bulk branin bizim brana yutulmasi uzayda esanli degildir (bran dalgalanmalari). Ilgi uzunlugu l
olan, enerjisi delta kadar homojen olmayan bir tutusma icin (Caprini & Figueroa 2018, denk. 334 bicimi):
    Omega_* ~ (H_* l)^2 delta^2 ,   f_*/H_* ~ 1/(H_* l)
Bugune tasima (entropi korunumu; T0 = 2.7255 K, g_s0 = 3.91, g_0 = 3.36):
    h^2 Omega_0 = h^2 Omega_r0 (g_*/g_0)(g_s0/g_s*)^{4/3} Omega_* ,   f_0 = f_* a_*/a_0
Ardisik tutusmalar: i. tutusmadan sonra bizim isinimimiz X_{i} kat artar. Daha onceki her tepe icin
    Omega -> Omega / X ,   f -> f X^{-1/4}   (ayni T_0'a ulasmak icin genisleme X^{1/4} kat fazla)
Komsu iki tepe (esit verimle): k_i/k_{i+1} = (a_{i+1}/a_i) X_{i+1}^{-1/2},  Omega_i/Omega_{i+1} = X_{i+1}^{-1}.
Cikti: tarak47_cikti.txt, tarak47_veri.npz
"""
import numpy as np

out = []; p_ = out.append
MPL = 1.2209e19                 # GeV
GEV_HZ = 1.519267e24            # 1 GeV / hbar [1/s]
T0 = 2.7255*8.617333e-14        # GeV
GS0, G0 = 3.909, 3.363
H100 = 100/3.0857e19            # 100 km/s/Mpc [1/s]
h2Or = 2.473e-5*(1 + 0.2271*3.046)   # foton + 3 notrino (kutlesiz) h^2 Omega_r0

def gstar(T):                   # kaba g_* (= g_s) [GeV]
    return 106.75 if T > 170 else 86.25 if T > 5 else 75.75 if T > 1.5 else 61.75 if T > 0.2 else 17.25 if T > 1e-3 else 10.75

def H_of_T(T):  return 1.66*np.sqrt(gstar(T))*T*T/MPL      # GeV
def f0_peak(T, Hl=1.0):
    fstar = H_of_T(T)/Hl                                     # GeV
    return fstar*(GS0/gstar(T))**(1/3)*T0/T*GEV_HZ
def h2O0(Ostar, T):
    return h2Or*(gstar(T)/G0)*(GS0/gstar(T))**(4/3)*Ostar

# Tarak ornekleri
def comb(T_last, Xs, a_ratio, delta=1e-2, Hl=1.0):
    """Xs: [X_1..X_N] (X_1 ilk tutusmadan onceki seyreltilmis isinima gore; etkisi yok), a_ratio: ardisik tutusmalar arasi genisleme."""
    N = len(Xs)
    Tp = [0.0]*N; Tp[-1] = T_last
    for i in range(N-2, -1, -1):
        Tp[i] = Tp[i+1]*Xs[i+1]**(-0.25)*a_ratio
    peaks = []
    for i in range(N):
        sup = np.prod([Xs[j] for j in range(i+1, N)]) if i < N-1 else 1.0
        f = f0_peak(Tp[i], Hl)*sup**(-0.25)
        O = h2O0((Hl*delta)**2, Tp[i])/sup
        peaks.append((Tp[i], f, O))
    return peaks

def main():
    data = {}
    p_("(0) Formul sinamasi: T = 100 GeV, g = 100 benzeri, H l = 1")
    p_(f"    f_0 = {f0_peak(100.0):.3e} Hz  (Caprini & Figueroa: 1.65e-5 Hz (T/100 GeV)(g/100)^(1/6))")
    p_(f"    h^2 Omega_0 / Omega_* = {h2O0(1, 100.0):.3e}  (1.6e-5 (100/g)^(1/3) ile)")

    # Esikler
    A_ng, f_yr = 2.4e-15, 1/3.15576e7
    h2O_pta = 2*np.pi**2/(3*H100**2)*f_yr**2*A_ng**2
    p_("\n(1) Esikler")
    p_(f"    NANOGrav 15 yil, A = 2.4e-15 (1/yil): h^2 Omega(1/yil) = {h2O_pta:.2e}")
    for lab, thr in (("LISA kural (1e-12)", 1e-12), ("LISA 6 bag (2e-13)", 2e-13), ("NANOGrav duzeyi", h2O_pta)):
        for T in (0.1, 100.0):
            d = np.sqrt(thr/h2O0(1, T))
            p_(f"    {lab:22s} T={T:6.1f} GeV, H l = 1: delta > {d:.1e}   (H l = 0.1: delta > {d/0.1:.1e})")
    dNeff = 0.107                   # Makale 44'te kullanilan 2026 siniri (Goldstein & Hill 2026)
    h2O_N = 2.473e-5*(7/8)*(4/11)**(4/3)*dNeff
    p_(f"    Karanlik isinim siniri: h^2 Omega_GW(toplam) < 5.62e-6 Delta N_eff = {h2O_N:.1e} (Delta N_eff < {dNeff})")
    for T in (0.1, 100.0):
        p_(f"      T={T:6.1f} GeV, H l = 1: delta < {np.sqrt(h2O_N/h2O0(1, T)):.2f}")
    p_("    zeta_CMB ~ 5e-5 duzeyinde dalgalanma: h^2 Omega_0 ~ " + f"{h2O0(5e-5**2, 100.0):.1e} (T=100 GeV), {h2O0(5e-5**2, 0.1):.1e} (T=0.1 GeV)")

    # Hangi T hangi bant
    p_("\n(2) Son tutusmanin sicakligi -> tepe frekansi (H l = 1)")
    for T in (0.005, 0.02, 0.1, 0.3, 1, 10, 100, 1e3, 1e5, 1e7):
        p_(f"    T = {T:9.3g} GeV : f_0 = {f0_peak(T):.2e} Hz")
    p_("    PTA ~ 1e-9 - 1e-7 Hz,  LISA ~ 1e-4 - 1e-1 Hz,  ET/CE ~ 1 - 1e3 Hz")

    p_("\n(3) Tarak ornekleri (delta = 1e-2, H l = 1, son tutusma T = 0.2 GeV, tutusmalar arasi genisleme a_{i+1}/a_i)")
    data = {}
    for X in (3.0, 10.0, 1e3):
        for ar in (1e2, 1e4):
            pk = comb(0.2, [1e6, X, X], ar)
            p_(f"    X = {X:g}, a-orani = {ar:g}: " + ";  ".join(f"T+={t:.3g} GeV f0={f:.2e} Hz h2O={o:.1e}" for t, f, o in pk))
            data[f"X{X:g}_a{ar:g}"] = np.array(pk)
    p_("    Komsu tepeler: Omega orani = 1/X; frekans orani = (a_{i+1}/a_i) X^{-1/2}.")
    p_("    Onceki tepe LISA'da (1e-12) gorulebilsin diye: X < h2O(son)/1e-12.")

    np.savez("tarak47_veri.npz", **data)
    open("tarak47_cikti.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))

if __name__ == "__main__":
    main()
