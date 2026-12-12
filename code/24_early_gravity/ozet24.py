"""Özet / summary: profil sınırları ve en iyi noktalar."""
import json, numpy as np
R = json.load(open('gtest.json')) + json.load(open('gtest_ek.json'))
def prof(sel):
    r = sorted([x for x in R if sel(x)], key=lambda x: x['delta'])
    d = np.array([x['delta'] for x in r]); c = np.array([x['chi2'] for x in r])
    p = np.polyfit(d, c, 4); dd = np.linspace(d.min(), d.max(), 4001); cc = np.polyval(p, dd)
    i = cc.argmin(); m = cc[i]; ok68 = dd[cc - m < 1]; ok95 = dd[cc - m < 4]
    best = r[int(np.argmin(c))]
    return dict(dmin=dd[i], dchi_vs0=float(m - c[d == 0][0]), s68=[ok68.min(), ok68.max()], s95=[ok95.min(), ok95.max()],
                H0_at_best=100 * best['x'][0], omc_best=best['x'][2], grid=list(d), chi2=list(c - c[d == 0][0]))
out = {}
for k, sel in {'pp_bbn': lambda x: x['ds'] == 'pp' and x['win'] == 'bbn',
               'pp_erken': lambda x: x['ds'] == 'pp' and x['win'] == 'erken' and not x['shoes'] and x.get('omc_prior', True),
               'des_erken': lambda x: x['ds'] == 'des' and x['win'] == 'erken' and not x['shoes'],
               'pp_erken_shoes': lambda x: x['ds'] == 'pp' and x['win'] == 'erken' and x['shoes'],
               'des_erken_shoes': lambda x: x['ds'] == 'des' and x['win'] == 'erken' and x['shoes'],
               'pp_erken_noomc': lambda x: x['ds'] == 'pp' and x['win'] == 'erken' and x.get('omc_prior', True) is False}.items():
    o = prof(sel); out[k] = o
    print('%-16s δ*=%+.4f  Δχ²(δ*−0)=%+.2f  68%%[%+.3f,%+.3f] 95%%[%+.3f,%+.3f]  H0=%.2f ω_c=%.4f' % (k, o['dmin'], o['dchi_vs0'], *o['s68'], *o['s95'], o['H0_at_best'], o['omc_best']))
# A okuması: Q = (H t_P)^2 ve konformal kütle / reading A: quantum-gravity strength and conformal mass across an aeon
TP = 5.391247e-44; H0 = 67.5 / 3.0856776e19; Om, Or = 0.31, 9.1e-5; OL = 1 - Om - Or
la = np.linspace(np.log(1e-32), np.log(1e4), 4000); a = np.exp(la)
Q = (H0 * TP)**2 * (Or / a**4 + Om / a**3 + OL)
out['Q'] = dict(lna=list(la[::20]), log10Q=list(np.log10(Q[::20])), today=float(np.log10((H0 * TP)**2)), future=float(np.log10((H0 * TP)**2 * OL)))
print('log10 Q today %.1f, de Sitter future %.1f, Q=1 at a=%.2e' % (out['Q']['today'], out['Q']['future'], a[np.argmin(abs(np.log10(Q)))]))
json.dump(out, open('ozet24.json', 'w'), indent=1, default=float)
