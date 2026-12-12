"""Makale 38 ozet: her durum icin Delta chi2(q) = chi2(q) - chi2(LCDM), en iyi q ve %68/%95 araliklari (Delta chi2 = 1, 3.84)."""
import json, numpy as np
from scipy.interpolate import interp1d
from scipy.optimize import brentq, minimize_scalar
out = {}
for c in ('pp', 'pp_noomc', 'des', 'pp_shoes', 'pp_shoes_noomc'):
    R = json.load(open(f'gz_{c}.json')); q = np.array([r['q'] for r in R]); x2 = np.array([r['chi2'] for r in R])
    f = interp1d(q, x2, kind='cubic'); m = minimize_scalar(f, bounds=(1.0, 2.0), method='bounded')
    qb, xb = (m.x, float(m.fun)) if m.fun < x2[0] else (1.0, float(x2[0]))
    lim = {}
    for lvl, d in (('68', 1.0), ('95', 3.84)):
        g = lambda t: f(t) - xb - d
        lo = brentq(g, 1.0, qb) if qb > 1.0 and g(1.0) > 0 else 1.0
        hi = brentq(g, qb, 2.0)
        lim[lvl] = [float(lo), float(hi)]
    h = float(np.interp(qb, q, [r['x'][0] for r in R]))
    out[c] = dict(q_best=float(qb), dchi2_vs_LCDM=float(xb - x2[0]), h_best=h, araliklar=lim,
                  dchi2=dict(zip([str(v) for v in q], (x2 - x2[0]).tolist())))
    print(f'{c:15s}: en iyi q={qb:.3f} (Delta chi2 LCDM\'e gore {xb - x2[0]:+.2f}, h={h:.4f});  %68 q in [{lim["68"][0]:.3f}, {lim["68"][1]:.3f}],  %95 q in [{lim["95"][0]:.3f}, {lim["95"][1]:.3f}]')
w = lambda q: (q - 1)/(q + 1)
for c in ('pp_noomc',):
    qh = out[c]['araliklar']['95'][1]; print(f'\nTemiz durum (omega_c onselsiz, SH0ES yok): q < {qh:.3f} (%95)  ->  w_f < {w(qh):.3f}, G_BBN/G0-1 < {w(qh)**2/(1-w(qh)**2):.3f}')
    print(f'H31 penceresi (KMA): q >= 1.44  ->  kesisim q in [1.44, {qh:.2f}]')
    out['kesisim'] = [1.44, qh]
json.dump(out, open('ozet38.json', 'w'), indent=1)
