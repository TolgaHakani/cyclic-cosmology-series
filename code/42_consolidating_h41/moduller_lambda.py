"""Paper 42 - clocks fixed by tension, and dark energy from a slower neighbour.

(1) Israel condition at a pair's 4-brane (an AdS5 slice of AdS6):
        t_i = kappa_6^2 T_i / (8 kappa) = tanh(kappa d_i),  0 < t_i < 1,
    so every pair sits at a distance fixed by its tension (no flat direction),
    and since cosh(kappa d) = 1/sqrt(1 - t^2),
        omega = cosh(kappa d2)/cosh(kappa d1) = sqrt((1 - t1^2)/(1 - t2^2)).
    Sensitivity: d ln(omega)/d ln(T2) = t2^2/(1 - t2^2) = sinh^2(kappa d2).
    Deficit for large d: 1 - t = 2 e^{-2 kappa d} (to leading order).
(3) Shared 4D metric: rho_Lambda = rho_ours + sum_i omega_i^4 rho_i. A slower
    neighbour (omega << 1) with vacuum M_n^4 gives (omega M_n)^4; for an
    untuned neighbour (t2 of order 1/2) omega << 1 requires our own tension to
    be tuned: 1 - t1^2 = omega^2 (1 - t2^2).
"""
import numpy as np

L_OBS = 2.25e-3   # eV

def omega(t1, t2):
    return np.sqrt((1 - t1**2) / (1 - t2**2))

if __name__ == "__main__":
    print("(1) closed form vs geometry")
    for d1, d2 in [(3, 1), (5, 8), (8, 5)]:
        t1, t2 = np.tanh(d1), np.tanh(d2)
        print(f"  kd1={d1}, kd2={d2}: cosh ratio {np.cosh(d2)/np.cosh(d1):.6e}, tension formula {omega(t1,t2):.6e}")
    for d in [3, 10, 20, 28.8]:
        print(f"  kappa d = {d:5}: tension deficit 1 - t = {2*np.exp(-2*d):.1e}; d ln omega / d ln T = sinh^2 = {np.sinh(d)**2:.1e}")
    print("\n(3) dark energy from a slower, untuned neighbour (t2 = 1/2)")
    t2 = 0.5
    for name, M in [("Planck", 1.22e28), ("GUT 1e16 GeV", 1e25), ("TeV", 1e12), ("QCD 0.2 GeV", 2e8)]:
        w = L_OBS / M
        deficit = w**2 * (1 - t2**2)          # = 1 - t1^2
        print(f"  {name:13}: omega = {w:.1e}; our tension: 1 - t1^2 = {deficit:.1e}"
              f" (vs Lambda/M^4 = {w**4:.0e}); alpha1 = {w**3:.0e}")
