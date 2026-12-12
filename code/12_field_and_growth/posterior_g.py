"""Büyüme gözlenebilirlerinin sonsal dağılımı / posterior of growth observables (chains of the acceleration paper)."""
import sys, numpy as np, json
from multiprocessing import Pool
from buyume import predict, chi2_growth
def one(th):
    p = predict(tuple(th)); c1, c2 = chi2_growth(p)
    return [p['s8'], p['S8'], *p['fs8'], c1, c2, p['H0'], p['Om'], th[3]]
if __name__ == '__main__':
    C = np.load(sys.argv[1] if len(sys.argv) > 1 else 'chains.npy', allow_pickle=True)
    L = np.load('lcdm_fit.npy', allow_pickle=True).item()
    rng = np.random.default_rng(5); res = {}
    for ds in ('pp', 'des'):
        S = np.vstack([r[2][35000:, :6] for r in C if r[0] == ds]); S = S[rng.choice(len(S), 1500, replace=False)]
        with Pool(2) as P: R = np.array(P.map(one, list(S)))
        np.save(f'postg_{ds}.npy', R)
        lc = one(np.r_[L[ds][0], 0, 1, 0][:3].tolist() + [0.0, 1.0, 0.0])
        q = np.percentile(R, [16, 50, 84], axis=0)
        res[ds] = dict(post={k: q[:, i].tolist() for i, k in enumerate(
            ['s8', 'S8', 'fs8_015', 'fs8_038', 'fs8_051', 'fs8_070', 'fs8_085', 'fs8_148', 'chi2_rsd', 'chi2_S8', 'H0', 'Om', 'eps'])},
            lcdm=dict(zip(['s8', 'S8', 'fs8_015', 'fs8_038', 'fs8_051', 'fs8_070', 'fs8_085', 'fs8_148', 'chi2_rsd', 'chi2_S8', 'H0', 'Om', 'eps'], lc)),
            ratio_s8=np.percentile(R[:, 0] / lc[0], [16, 50, 84]).tolist(),
            dchi2_growth=np.percentile(R[:, 8] + R[:, 9] - lc[8] - lc[9], [16, 50, 84]).tolist(),
            corr_eps_s8=float(np.corrcoef(R[:, -1], R[:, 0])[0, 1]))
    json.dump(res, open('posterior_g.json', 'w'), indent=1, default=float)
    for ds in res:
        r = res[ds]; print(ds, 'LCDM', {k: round(v, 4) for k, v in r['lcdm'].items()})
        print('  post', {k: [round(x, 4) for x in v] for k, v in r['post'].items()})
        print('  ratio s8', r['ratio_s8'], 'dchi2', r['dchi2_growth'], 'corr', r['corr_eps_s8'])
