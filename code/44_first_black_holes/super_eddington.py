"""Paper 44 - super-Eddington growth of the earliest black holes, in our sector
and through the mirror.

Mass growth with dimensionless accretion rate mdot = Mdot c^2 / L_Edd,
radiative efficiency eps and duty cycle D:
    d ln M / dt = D (1 - eps) mdot / t_E,   t_E = sigma_T c / (4 pi G m_p) = 0.45 Gyr.
Standard Eddington growth (eps = 0.1, L = L_Edd) is mdot = 10, i.e.
G = D (1-eps) mdot = 9; Paper 44's k is G/9.
Model-independent requirement: <G> = ln(M/M_seed) t_E / Dt.
No slim-disk luminosity fit is assumed; super-Eddington growth enters only
through mdot (and the low eps of photon-trapping flows).
Mirror: a sector at warp a adds f = a^3 (G'/9) to k (gizli_buyume.py), so the
mirror alone supplies k - 1 = Delta if its own <G'> = 9 Delta / w^3.
"""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from ortak_kd import age_gyr

T_E = 0.45  # Gyr
OBJ = [("UHZ1", 10.3, 4e7), ("GN-z11", 10.6, 1.6e6), ("QSO1", 7.04, 10**7.7), ("J0313-1806", 7.64, 1.6e9)]
SEEDS = [("100 Msun z=25", 100.0, 25.0), ("1e5 Msun z=20", 1e5, 20.0)]


def G_req(z, M, Ms, zs):
    return np.log(M/Ms)*T_E/(age_gyr(z) - age_gyr(zs))


if __name__ == "__main__":
    print("1. Required time-averaged growth parameter <G> = <D(1-eps) mdot> (Eddington, eps=0.1: G=9)")
    for name, z, M in OBJ:
        out = []
        for sn, Ms, zs in SEEDS:
            g = G_req(z, M, Ms, zs)
            out.append(f"{sn}: <G>={g:5.1f} (k={g/9:.2f})")
        print(f"  {name:11s} " + "; ".join(out))

    print("\n2. UHZ1 from a 100 Msun seed: duty cycle needed for a given accretion state")
    g = G_req(10.3, 4e7, 100, 25)
    for lab, eps, md in [("thin, Eddington", 0.1, 10), ("thin, eps=0.057 (a=0)", 0.057, 1/0.057),
                         ("mildly super-Eddington", 0.05, 30), ("super-Eddington", 0.03, 100),
                         ("strongly super-Eddington", 0.02, 300), ("hyper-Eddington", 0.01, 3000)]:
        Gon = (1-eps)*md
        print(f"  {lab:26s} mdot={md:6.0f} eps={eps:.3f}: G_on={Gon:7.1f} -> D >= {min(g/Gon, 9.99):.3f}")
    print("  jet-regulated episodic growth (effective 0.1-0.5 Eddington, Regan et al. 2019): G = 0.9-4.5 -> fails")

    print("\n3. Mirror only (stabilised radion), sustained mirror <G'> needed to give UHZ1 its k-1 = 0.99")
    for q in (1.537, 2.0, 2.602):
        w = (q-1)/(q+1)
        print(f"  q={q:.3f}, w={w:.3f}: <G'> = {9*0.99/w**3:7.0f}  (= {0.99/w**3:5.0f} x Eddington, for 324 Myr in mirror units)")
