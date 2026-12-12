"""Paper 43 - shared black holes: numbers for sections 3-6.

Democratic emission: a black hole spanning 2N identical sectors radiates into
each the standard four-dimensional Hawking power, so its total power is 2N
times the standard one and its lifetime 2N times shorter; each sector receives
1/(2N) of its mass over the lifetime.

A  Late Hawking radiation carrying a fraction f of the next aeon's radiation:
   Delta N_eff = 6.25 f (1-1/2N)/(1-f+f/2N).
B  Multi-sector Eddington growth: k sectors feeding one hole grow it k times
   faster than its luminosity in our light allows (Salpeter time 50 Myr).
C  PBHs: M_* = 1.02e15 (f_tot/15.35)^(1/3) g with f_tot -> 2N f_* (Carr et al.
   2021, Eq. 16), so M_* grows by (2N)^(1/3); present-day emission per hole is
   unchanged; time-integrated bounds on holes that have already evaporated
   relax by 2N.
D  Democratic baryogenesis: Omega_DM/Omega_b = w + sum omega_i (1 + w).
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad


def neff(f, N):
    return 6.25 * f * (1 - 1/(2*N)) / (1 - f + f/(2*N))


def fmax(N, lim):
    return brentq(lambda f: neff(f, N) - lim, 1e-8, 0.999)


def age_gyr(z, h=0.674, Om=0.315):
    H0 = 100*h/3.0857e19*3.156e16
    return quad(lambda a: 1/(a*H0*np.sqrt(Om/a**3+1-Om)), 0, 1/(1+z))[0]


if __name__ == "__main__":
    print("A: largest share of late Hawking radiation in the next aeon")
    for N in (1, 2, 3, 10):
        print(f"  N={N:2d}: f < {fmax(N,0.28):.3f} (Delta N_eff<0.28), < {fmax(N,0.06):.4f} (CMB-S4)")
    print("\nB: multi-sector growth (100 Msun seed at z=25, efficiency 0.1)")
    tS = 0.45*0.1/0.9
    for z, M in [(10.3, 4e7), (7.5, 1e9)]:
        av = age_gyr(z) - age_gyr(25); need = tS*np.log(M/100)
        print(f"  z={z}, M={M:.0e} Msun: {av*1e3:.0f} Myr available, {need*1e3:.0f} Myr at Eddington -> k >= {need/av:.2f}")
    print("\nC: primordial black holes")
    for N in (1, 2, 3):
        print(f"  N={N}: M_* = {5.1e14*(2*N)**(1/3):.2e} g (x{(2*N)**(1/3):.2f}); "
              f"bounds on already-evaporated holes relax by {2*N}")
    print("\nD: democratic baryogenesis, Omega_DM/Omega_b = 5.36 needs")
    for w in (0.13, 0.51):
        n = (5.36 - w)/(0.46*(1+w))
        print(f"  mirror warp {w}: {n:.1f} neighbours at omega=0.46 -> Delta N_eff (hot) = {n*6.25*0.46**4:.1f}")
