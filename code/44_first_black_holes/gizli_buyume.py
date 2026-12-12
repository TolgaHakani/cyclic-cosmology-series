"""Paper 44 - can hidden sectors grow the earliest black holes in this series?

A black hole larger than a few Planck lengths spans our brane, the mirror and
neighbouring pairs (Paper 42). Matter accreted in another sector enlarges the
common horizon. Following the horizon bookkeeping of Lin (arXiv:2606.03414,
Eqs. 5, 7, 27): for a brane at warp a relative to ours, G'/G = a^2, the mass
it infers is M' = M/a, its proper time runs as dT' = a dt, and
dM/dt = (G'/G) dM'/dT'.
If that sector accretes at its own Eddington rate (identical microphysics in
local units, Salpeter time proportional to 1/G'), then
    dM/dt = a^3 M / t_Sal,
so a sector at warp a adds a fraction f = a^3 s of our Eddington growth rate,
with s <= 1 the fraction of its Eddington rate that its gas supply sustains.
The mirror (stabilised radion, Paper 36) has a = w = (q-1)/(q+1); a neighbour
pair of H41 has a = omega (the same a^3 is the Yukawa weight alpha = omega^3
of Paper 41). Growth over a time Dt: M/M_seed = exp(k Dt / t_Sal), k = 1 + sum f.
"""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from ortak_kd import age_gyr

T_SAL = 0.050          # Gyr, radiative efficiency 0.1
DNEFF = 0.107          # 95% bound, Goldstein & Hill 2026 (arXiv:2603.13226)

OBJ = [("UHZ1", 10.3, 4e7), ("GN-z11", 10.6, 1.6e6), ("QSO1", 7.04, 10**7.7),
       ("QSO1 (-0.3 dex)", 7.04, 10**7.4), ("J0313-1806", 7.64, 1.6e9)]
SEEDS = [("light 100 Msun, z=25", 100.0, 25.0), ("heavy 1e5 Msun, z=20", 1e5, 20.0)]


def k_needed(z, M, Ms, zs):
    dt = age_gyr(z) - age_gyr(zs)
    return np.log(M/Ms)*T_SAL/dt, dt


if __name__ == "__main__":
    print("1. Growth factor k needed (k = 1: Eddington growth in our sector alone)")
    for name, z, M in OBJ:
        row = []
        for sn, Ms, zs in SEEDS:
            k, dt = k_needed(z, M, Ms, zs)
            row.append(f"{sn}: k={k:.2f} (Dt={1e3*dt:.0f} Myr)")
        print(f"  {name:16s} z={z:5.2f} M={M:.1e}  " + "; ".join(row))

    print("\n2. Mirror sector, stabilised radion: f = w^3 (s = 1, upper bound)")
    for lab, (q1, q2) in [("H31 window 2025 (Paper 34)", (1.448, 2.762)),
                          ("H31 window 2026 (Paper 44)", (1.537, 2.602))]:
        w1, w2 = (q1-1)/(q1+1), (q2-1)/(q2+1)
        print(f"  {lab}: w = {w1:.3f}-{w2:.3f} -> f = {w1**3:.4f}-{w2**3:.3f}, k <= {1+w2**3:.3f}")
    print("  (light-radion branch: excluded by Yp 2026 and N_eff, Paper 44)")

    print("\n3. Hot neighbour pairs (x = 1), f = omega^3 each, Delta N_eff = 6.25 N omega^4 < %.3f" % DNEFF)
    om_max = (DNEFF/6.25)**0.25
    print(f"  single hot neighbour: omega <= {om_max:.3f}, f <= {om_max**3:.4f}")
    for F in (0.1, 0.5, 1.0):
        om = DNEFF/6.25/F          # largest omega allowing sum f = F within the N_eff budget
        N = F/om**3
        print(f"  sum f = {F}: needs omega <= {om:.4f} and N >= {N:.3g} neighbours")

    print("\n4. Cold neighbours (x small), f = omega^3 s: sum f = 1 needs")
    for s in (1.0, 0.3, 0.1):
        print(f"  supply s = {s}: one neighbour with omega >= {(1/s)**(1/3):.2f}, cold enough that x < {om_max:.3f}/omega")
