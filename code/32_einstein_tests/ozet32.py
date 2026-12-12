"""Makale 32 ozet: Higgs kanali icin q penceresinin onsel olasiligi ve kanallara gore Delta N_eff (= 6.14 N-/N+, Makale 26)."""
import json, numpy as np
rng = np.random.default_rng(1)
out = {}
for hi in (10, 100):
    q = 10**rng.uniform(0, np.log10(hi), 200000)          # log-duzgun q in [1, hi] (donma: q > 1)
    N = ((q-2)/(q+2))**2
    out[f'P_KMA_logq_1_{hi}'] = float(np.mean(N < 0.045))
B = json.load(open('b1_alanlar.json')); K = json.load(open('b1_kutle.json'))
dn = {}
for q, d in B.items():
    for ad, v in d.items(): dn.setdefault(ad, {})[q] = 6.14*v['enerji']
out['DeltaNeff_kanal'] = dn
out['DeltaNeff_q2_kutle'] = {k: {a: 6.14*v for a, v in d.items()} for k, d in K.items()}
print(json.dumps(out, indent=1, ensure_ascii=False))
json.dump(out, open('ozet32.json', 'w'), indent=1, ensure_ascii=False)
