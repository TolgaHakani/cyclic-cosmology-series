"""Paper 41 - observational tests of nested universe-mirror pairs.

Inputs (sources in the paper):
  Eot-Wash (Lee et al. 2020): gravitational-strength Yukawa excluded for
      lambda > 38.6 micron (95%)  ->  m > hbar c / 38.6 um.
  Planck 2018 + BAO: Delta N_eff < 0.28 (as used in Papers 26-27); one SM-like
      sector at temperature ratio x contributes 6.25 x^4 (Paper 26 normalisation:
      x < 0.46 <-> 0.28).
  GW170817 (Pardo et al. 2018): d_GW = d_EM^gamma, gamma = 0.99 +0.03 -0.05.
Model results (spektrum.py): mu1 = 9.03 sqrt(1+omega^-3) e^{-2.5 d1} kappa,
  m1(ours) = mu1/sqrt2, alpha1(ours) = omega^3, omega = cosh d2 / cosh d1.
Energy of another pair in our 4D Einstein frame: rho_eff = omega^4 rho_local.
"""
import numpy as np

hbar_c_eVm = 1.973269804e-7          # eV m
m_EW = hbar_c_eVm / 38.6e-6          # eV
C_NEFF, NEFF_MAX = 0.28 / 0.46**4, 0.28


def mu1_over_kappa(d1, omega):
    return np.sqrt(256 / np.pi * (1 + omega**-3)) * np.exp(-2.5 * d1)


def d1_max(kappa_eV, omega):
    """Largest distance (in AdS radii) of our pair from the warp minimum for
    which the ultralight inter-pair graviton stays above the Eot-Wash range."""
    return np.log(np.sqrt(256 / np.pi * (1 + omega**-3)) * kappa_eV / (np.sqrt(2) * m_EW)) / 2.5


def omega_max_neff(x, n_pairs=1):
    return (NEFF_MAX / (C_NEFF * n_pairs))**0.25 / x


if __name__ == "__main__":
    print(f"Eot-Wash mass threshold m > {m_EW:.3e} eV")
    for kap_GeV in [1e19, 1e16, 1e3]:
        k = kap_GeV * 1e9
        print(f"kappa = {kap_GeV:.0e} GeV: d1_max(omega=1) = {d1_max(k,1):.1f}, "
              f"d1_max(omega=10) = {d1_max(k,10):.1f}, d1_max(omega=1e3) = {d1_max(k,1e3):.1f}")
    print("alpha1(ours)=omega^3: omega=0.1 ->", 0.1**3, "; omega=1e-4 ->", 1e-12)
    for x in [1.0, 0.5, 0.2]:
        print(f"N_eff: one SM-like neighbour with local T-ratio x={x}: omega < {omega_max_neff(x):.2f};"
              f" ten such: omega < {omega_max_neff(x,10):.2f}")
    print("GW leakage: compact z, normalisable zero mode -> gamma = 1 exactly; "
          "Pardo et al.: 0.99 +0.03 -0.05 (consistent)")
    # clock ratios that pass both bounds for a hot SM-like neighbour
    print("Hot (x=1) neighbour must be slower: omega <", round(omega_max_neff(1.0), 3),
          "-> alpha1(ours) <", round(omega_max_neff(1.0)**3, 3))
