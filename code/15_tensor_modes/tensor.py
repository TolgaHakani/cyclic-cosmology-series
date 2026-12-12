"""İlkel tensör modları: seyirci kanalında eğim, tutarlılık oranı ve kütleçekim dalgası arka planı.
Primordial tensor modes in the spectator channel: tilt, consistency ratio and GW background."""
import numpy as np, json
NS, SNS = 0.9682, 0.0032          # Balkenhol et al. 2025 (Planck+SPT+ACT+BICEP/Keck)
R95 = 0.034
AS = 2.1e-9
OMR_H2 = 4.18e-5                  # photons + 3 massless neutrinos
G_FAC = 0.39                      # approximate suppression from changes in g_* at high frequency (order of magnitude)
def eps_from_ns(ns):              # n_s - 1 = -6 eps / (4 - 3 eps)
    d = 1 - ns; return 4 * d / (6 + 3 * d)
def omega_log(om, eps): return 2 * om / (1 - 0.75 * eps)
eps = eps_from_ns(NS); seps = abs(eps_from_ns(NS + SNS) - eps)
nt = NS - 1; snt = SNS
out = dict(eps=eps, seps=seps, nt=nt, snt=snt, nt_inflation_max=R95 / 8,
           ratio_at={str(r): float(8 * (1 - NS) / r) for r in (0.034, 0.01, 0.003, 0.001)})
fcmb = 0.05 / 3.0857e22 * 2.99792458e8 / (2 * np.pi)       # Hz, k = 0.05/Mpc
def omgw(f, r, nt_): return OMR_H2 * r * AS / 24 * G_FAC * (f / fcmb)**nt_
out['f_cmb_Hz'] = fcmb
for lab, f in (('LISA_1mHz', 1e-3), ('DECIGO_0.1Hz', 0.1), ('PTA_3nHz', 3e-9)):
    out[lab] = dict(spectator=float(omgw(f, R95, nt)), inflation=float(omgw(f, R95, -R95 / 8)))
json.dump(out, open('tensor.json', 'w'), indent=1); print(json.dumps(out, indent=1))
