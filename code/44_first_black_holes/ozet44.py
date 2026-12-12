"""Paper 44 - light-radion branch of H31 against 2026 data.
Reads gz44_pp_noomc.json (clean case: no omega_c prior, no SH0ES) and
gz44_des.json (DES-SN5YR with omega_c prior), produced by gz44.py, which is
the Paper 38 likelihood with the LBT helium value Yp = 0.2458 +- 0.0013
(Aver et al. 2026, arXiv:2601.22238).
Also: H31 window and mirror bounds from Delta N_eff < 0.107 (95%, Goldstein &
Hill 2026, arXiv:2603.13226), with Delta N_eff = 6.25 x^4 (Paper 26) and
x^2 = |q-2|/(q+2) (Paper 31, elastic collision); w_f = (q-1)/(q+1) (Paper 38).
"""
import json, os
import numpy as np
from scipy.interpolate import interp1d
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))

def window(dn):
    s = np.sqrt(dn/6.25)
    return 2*(1-s)/(1+s), 2*(1+s)/(1-s), (dn/6.25)**0.25

if __name__ == "__main__":
    lo, hi, x = window(0.107)
    print(f"Delta N_eff<0.107: x<{x:.3f}; H31 window q={lo:.3f}-{hi:.3f}; w_f={(lo-1)/(lo+1):.3f}-{(hi-1)/(hi+1):.3f}")
    for c in ("pp_noomc", "des"):
        d = json.load(open(os.path.join(HERE, f"gz44_{c}.json")))
        q = np.array([r["q"] for r in d]); c2 = np.array([r["chi2"] for r in d]); yp = np.array([r["Yp"] for r in d])
        f = interp1d(q, c2, kind="cubic"); qq = np.linspace(q[0], q[-1], 2001); cc = f(qq)
        i = np.argmin(cc); dc = lambda t: float(f(t)) - cc[i] - 3.84
        q95 = brentq(dc, qq[i], q[-1])
        print(f"{c}: best q={qq[i]:.3f} (dchi2 vs LCDM {cc[i]-c2[0]:+.2f}); q<{q95:.3f} (95%)")
        for t in (1.44, lo, 1.55):
            print(f"   q={t:.3f}: dchi2 = {float(f(t))-cc[i]:+.1f}, Yp = {float(interp1d(q, yp)(t)):.4f}")
