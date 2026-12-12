"""Sınırlar / limits: Omega_x (95%, tek yanlı Δχ²=2.71), r_max ve kararlı durumda κ_min / and steady-state κ_min."""
import json, numpy as np
from scipy.interpolate import interp1d
from scipy.optimize import brentq
D = json.load(open('ikilik.json')); G = np.array(D['grid'])
H = 0.678; OMG_R = 2.4728e-5 * (1 + 0.2271 * 3.044)
OR = OMG_R / H**2; OL = 0.69; OM = 0.31; OC = 0.1175 / H**2
AMP = np.sqrt(OL / OR)                                   # Omega_x = r * Omega_m * AMP
out = dict(Omega_r=OR, amp=AMP, factor=OM * AMP, Omega_c=OC, rows=[])
for ds in ('pp', 'des'):
    for g in (False, True):
        c = np.array([r[3] for r in D['results'] if r[0] == ds and r[1] == g]); d = c - c[0]
        f = interp1d(G, d - 2.71, kind='cubic'); lim = brentq(f, G[1], G[-1])
        rmax = lim / (OM * AMP); kmin = 1 / (1 + lim / (AMP * OC))
        out['rows'].append(dict(ds=ds, growth=g, dchi2=list(d), Ox95=lim, r_max=rmax, kappa_min=kmin))
        print('%s growth=%s  Ox<%.4f  r<%.2e  kappa>%.4f' % (ds, g, lim, rmax, kmin))
print('Omega_r=%.3e  sqrt(OL/OR)=%.1f  Omega_m*sqrt=%.1f' % (OR, AMP, OM * AMP))
json.dump(out, open('ozet22.json', 'w'), indent=1)
