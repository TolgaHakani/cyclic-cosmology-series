import numpy as np
from oznitelik import sigma_A, A_pred
CAL_E = 1.3            # rescale to the Euclid Collaboration full forecast (sigma=0.0022 at A=0.01, w=10)
SIG_DR1 = 0.005        # DESI DR1: 95% upper limits ~1% for 5<w_log<10 (Chen et al. 2026)
VR = 3.0               # assumed V_eff(final)/V_eff(DR1)
om = np.linspace(0.7, 8, 147)
rows = []
for o in om:
    wl, A = A_pred(o)
    sE = CAL_E * sigma_A(wl)
    sD = SIG_DR1 / np.sqrt(VR) * sE / (CAL_E * sigma_A(10.0))   # DESI shape follows Euclid's w-dependence, normalised at w=10
    sC = 1 / np.sqrt(1 / sE**2 + 1 / sD**2)
    rows.append((o, wl, A, sE, sD, sC, A / sE, A / sD, A / sC))
R = np.array(rows); np.save('tespit.npy', R)
for thr in (2, 3, 5):
    for j, lab in ((6, 'Euclid'), (7, 'DESI'), (8, 'combined')):
        m = R[:, j] > thr
        print('%s >%dsigma: omega in %s' % (lab, thr, (R[m, 0].min().round(2), R[m, 0].max().round(2)) if m.any() else 'none'))
for o in (0.8, 1.0, 1.5, 2.0, 3.0, 5.0):
    i = np.argmin(abs(R[:, 0] - o)); print('omega=%.1f wlog=%.2f A=%.4f sigE=%.4f sigD=%.4f sigC=%.4f S_C=%.1f' % tuple(R[i, [0, 1, 2, 3, 4, 5, 8]]))
