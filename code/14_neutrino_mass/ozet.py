"""Profil özetleri / profile summaries."""
import json, numpy as np
from scipy.interpolate import interp1d
from scipy.optimize import brentq, minimize_scalar
R = json.load(open('profil.json')); out = {}
for ds in ('pp', 'des'):
    for m in ('lcdm', 'log'):
        P = sorted([(r[2], r[3], r[4]) for r in R if r[0] == m and r[1] == ds])
        S = np.array([p[0] for p in P]); c = np.array([p[1] for p in P])
        f = interp1d(S, c, kind='cubic')
        mn = minimize_scalar(f, bounds=(S.min(), S.max()), method='bounded')
        smin, cmin = mn.x, float(mn.fun)
        lo = brentq(lambda s: f(s) - cmin - 1, S.min(), smin) if f(S.min()) > cmin + 1 else None
        hi = brentq(lambda s: f(s) - cmin - 1, smin, S.max())
        # physical prior Σ >= 0: 95% one-sided upper limit, Δχ² = 2.71 from the Σ=0 value
        up = brentq(lambda s: f(s) - f(0.0) - 2.71, 0.0, S.max())
        d06 = float(f(0.06) - cmin); d10 = float(f(0.10) - cmin)
        out[f'{m}_{ds}'] = dict(Smin=float(smin), lo=lo, hi=float(hi), chi2min=cmin, up95_phys=float(up),
                                dchi2_NO=d06, dchi2_IO=d10, chi2_0=float(f(0.0)), chi2_006=float(f(0.06)),
                                curve=[[float(a), float(b)] for a, b in zip(S, c)])
        print(m, ds, 'Smin=%.3f (-%.3f +%.3f)' % (smin, smin - lo if lo else np.nan, hi - smin), 'up95(phys)=%.3f' % up,
              'dchi2(0.06)=%.2f -> %.1f sigma' % (d06, np.sqrt(d06)), 'dchi2(0.10)=%.2f' % d10, 'chi2(0)=%.2f chi2(0.06)=%.2f' % (f(0), f(0.06)))
for ds in ('pp', 'des'):
    print(ds, 'LP-LCDM at 0: %.2f, at 0.06: %.2f, at own minima: %.2f' % (
        out[f'log_{ds}']['chi2_0'] - out[f'lcdm_{ds}']['chi2_0'], out[f'log_{ds}']['chi2_006'] - out[f'lcdm_{ds}']['chi2_006'],
        out[f'log_{ds}']['chi2min'] - out[f'lcdm_{ds}']['chi2min']))
json.dump(out, open('ozet.json', 'w'), indent=1)
