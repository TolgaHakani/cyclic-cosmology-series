"""H41 item 4: black holes as black membranes spanning pairs and mirrors.

Stability along z: the slices are AdS5 of physical radius b(z)/c, and a horizon
of radius r_s (our units) has physical radius r_s b(z) at z. The ratio
r_s b / (b/c) = r_s c is the same at every z, so by the Hirayama-Kang criterion
(AdS-sliced black strings are stable when the horizon exceeds the slice AdS
radius) a black hole with r_s > O(1)/c spans the whole z interval. Along y the
mirror brane cuts off the Gregory-Laflamme instability (Seahra, Clarkson,
Maartens) once r_s w >> 1/k, with w = e^{-kL} the warp at the mirror.

Hawking emission into a brane with warp w (relative to ours): local temperature
T_H/w, local horizon area w^2 A, local power ~ g T_H^4 A / w^2; converted to our
energy (x w) and our time (x w) the power is g T_H^4 A: the same per degree of
freedom on every brane. A black hole spanning N pairs (2N sectors, each with g
equal) sends 1/(2N) of its energy into each sector.

Early evaporating PBHs then feed hidden sectors: if PBHs hold a fraction F of
the energy when they evaporate, the hidden-to-visible energy ratio is
F (1 - 1/(2N)) / (1 - F + F/(2N)), and an SM-like hidden radiation gives
Delta N_eff = 6.25 x (that ratio) (Paper 26 normalisation; entropy dumps after
evaporation ignored).
"""
import numpy as np
from scipy.optimize import brentq

L_P = 1.616e-35  # m

if __name__ == "__main__":
    print("threshold for spanning the mirror (H31 warp w = 0.13-0.51, 1/k ~ l_P):")
    for w in (0.13, 0.51):
        print(f"  w = {w}: r_s > ~{1/w:.1f} l_P = {L_P/w:.1e} m")
    for name, M_g in [("PBH 1e9 g", 1e9), ("1 Msun", 1.989e33)]:
        rs = 2 * 6.674e-8 * M_g / (2.998e10)**2 / 100  # m
        print(f"  {name}: r_s = {rs:.1e} m  -> spans pairs and mirror")
    for lim, lab in [(0.28, "Planck + BAO"), (0.06, "CMB-S4 forecast")]:
        print(f"\nPBH energy fraction allowed at evaporation (Delta N_eff < {lim}, {lab}):")
        for N in (1, 2, 5, 10):
            f = lambda F: 6.25 * F * (1 - 1/(2*N)) / (1 - F + F/(2*N)) - lim
            print(f"  N = {N:2d} pairs ({2*N} sectors): F < {brentq(f, 1e-6, 0.999):.4f}")
