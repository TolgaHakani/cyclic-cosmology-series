"""Bilanço tablosu: Δχ², ΔAIC, ΔBIC / summary table."""
import json, numpy as np
d = json.load(open('bilanco.json')); R = d['results']; nsn = d['n_sn']
NB = 15 + 1                         # BAO(13)+BBN+theta* (N_DATA=15) + omega_c prior
extra = {'geo': 0, 'geo+growth': 7, 'geo+growth+SH0ES': 8, 'geo+growth+CCHP': 8}
rows = []
for ds in ('pp', 'des'):
    for case in extra:
        c = {m: next(r for r in R if r[0] == ds and r[1] == m and r[2] == case) for m in ('log', 'lcdm')}
        N = NB + nsn[ds] + extra[case]; dchi = c['log'][3] - c['lcdm'][3]
        rows.append(dict(ds=ds, case=case, N=N, chi_lcdm=c['lcdm'][3], chi_log=c['log'][3], dchi2=dchi, dAIC=dchi + 6, dBIC=dchi + 3 * np.log(N),
                         eps=c['log'][4][3], om=c['log'][4][4], H0_log=100 * c['log'][4][0], H0_lcdm=100 * c['lcdm'][4][0]))
for r in rows: print('%-4s %-18s N=%4d dchi2=%+6.2f dAIC=%+6.2f dBIC=%+6.2f eps=%.3f om=%.2f H0 %.2f/%.2f' % (r['ds'], r['case'], r['N'], r['dchi2'], r['dAIC'], r['dBIC'], r['eps'], r['om'], r['H0_log'], r['H0_lcdm']))
json.dump(rows, open('ozet.json', 'w'), indent=1)
