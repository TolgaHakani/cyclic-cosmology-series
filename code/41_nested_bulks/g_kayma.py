"""H41 dynamic test: a drifting clock ratio changes Newton's constant.

With our pair normalised to b = 1, M_Pl^2 = M6^4 (int b^3 dz)(int a^2 dy), and
int b^3 dz = W_ours + sum_i W_i. Exactly, for an arch of half-width d:
    W(d) = B^3 [sinh d + sinh^3 d / 3],  B = 1/cosh d1 ,
so W_i / W_ours -> omega_i^3 for d >> 1. Hence G = G_* / (1 + sum omega_i^3) and
    Gdot/G = - sum 3 omega_i^3 (omegadot_i/omega_i) / (1 + sum omega_i^3),
    G_then/G_now = (1 + sum omega_i^3(now)) / (1 + sum omega_i^3(then)).
Bounds used: planetary ephemerides |Gdot/G| < 4.6e-14 /yr (Fienga et al. 2021,
upper end of -2.9e-14..4.6e-14); BBN G_BBN/G_0 = 0.99 +0.06 -0.05 (2 sigma,
Alvey et al. 2020).
"""
import numpy as np

GDOT = 4.6e-14
BBN_LO, BBN_HI = 0.94, 1.05


def W(d, d1):
    B = 1 / np.cosh(d1)
    return B**3 * (np.sinh(d) + np.sinh(d)**3 / 3)


def omega(d1, d2):
    return np.cosh(d2) / np.cosh(d1)


if __name__ == "__main__":
    print("exact W_other/W_ours vs omega^3:")
    for d1, d2 in [(4, 4), (6, 3), (5, 8), (10, 7)]:
        print(f"  d1={d1} d2={d2}: {W(d2,d1)/W(d1,d1):.4e}  vs  {omega(d1,d2)**3:.4e}")
    print("\npresent drift allowed: |omegadot/omega| < Gdot (1+w^3)/(3 w^3)")
    for w in [1e-2, 0.1, 0.46, 1.0, 2.0]:
        lim = GDOT * (1 + w**3) / (3 * w**3)
        print(f"  omega={w:<5}: |omegadot/omega| < {lim:.2e} /yr  (= {lim*1.38e10:.2e} per Hubble time)")
    print("\nsince BBN: allowed fractional change of omega, one neighbour")
    for w in [0.1, 0.46, 1.0]:
        # G_BBN/G_0 = (1+w0^3)/(1+wB^3) within [0.94,1.05]
        wB_hi = ((1 + w**3) / BBN_LO - 1)**(1/3)
        wB_lo = max((1 + w**3) / BBN_HI - 1, 0)**(1/3)
        print(f"  omega_now={w}: omega_BBN in [{wB_lo:.3f}, {wB_hi:.3f}]")
