"""H41 test: gravitational waves from compact binaries on a neighbouring pair.

Their masses, in our units, are local masses times omega. Stellar and compact-
object masses are set by the Chandrasekhar scale M_Ch ~ m_p alpha_G^{-3/2}, with
alpha_G the local dimensionless gravitational coupling:
  regime A (light inter-pair graviton heavier than 1/(stellar size); zero mode
            only):   alpha_G,i = omega^2 alpha_G  ->  M_app = omega^{-2} M
  regime B (inter-pair graviton lighter; each pair feels its own localised
            gravity): alpha_G,i = alpha_G / omega ->  M_app = omega^{5/2} M
Compactness GM/Rc^2 is dimensionless and the same, so tidal deformabilities of
neighbour neutron stars equal ours; in regime A the waveform is a GR waveform
with rescaled masses, in regime B orbit (short-range G) and emission (zero mode)
use different couplings and the waveform departs from GR templates.
Bands: f_ISCO = 4400 Hz (M_sun / M_tot).
"""
import numpy as np

FEAT = {"NS 1.33": 1.33, "NS max 2.2": 2.2, "BH peak 10": 10.0, "BH peak 35": 35.0}


def scale(omega, regime):
    return omega**-2 if regime == "A" else omega**2.5


def band(f):
    if f > 15: return "LVK"
    if f > 2: return "ET/CE"
    if f > 1e-4: return "decihertz/LISA"
    return "below LISA"


if __name__ == "__main__":
    for reg in ("A", "B"):
        print(f"\nregime {reg}: apparent mass = {'omega^-2' if reg=='A' else 'omega^5/2'} x local")
        for w in [0.9, 0.7, 0.46, 0.2, 0.1, 0.01]:
            s = scale(w, reg)
            row = ", ".join(f"{k}->{v*s:.3g}" for k, v in FEAT.items())
            f35 = 4400 / (2 * 35 * s)
            print(f"  omega={w:<5} {row} Msun; equal-mass 35+35 copy: f_ISCO={f35:.3g} Hz ({band(f35)})")
    # omega that maps the 35 Msun peak onto the IMBH 100+100 bin (regime A)
    w100 = np.sqrt(35 / 100)
    print(f"\nregime A: 35 Msun peak -> 100 Msun components at omega = {w100:.2f}")
    print("  needs a cold neighbour: N_eff allows omega < 0.46/x  ->  x <", round(0.46 / w100, 2))
    # lower mass gap 2.5-5 Msun filled by neighbour NS (regime A)
    for lo, hi in [(1.2, 2.2)]:
        w_lo, w_hi = np.sqrt(lo / 5.0), np.sqrt(hi / 2.5)
        print(f"  neighbour NS ({lo}-{hi} Msun local) land in 2.5-5 Msun for omega ~ {w_lo:.2f}-{w_hi:.2f}")
    # rate bound: LVK O3 IMBH limit 0.056 Gpc^-3 yr^-1 (100+100, 90%), ours 14-26
    for R in (14, 26):
        print(f"  if a neighbour copy put all its mergers near 100+100: f < {0.056/R:.1e} (R_BBH={R})")
