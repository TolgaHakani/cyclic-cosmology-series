"""Ufuk büyüklüklerinin sonsal dağılımı / posterior of horizon quantities (chains of the acceleration paper)."""
import numpy as np, json
from multiprocessing import Pool
from ufuk import horizons, first_light, LCDM
def one(th):
    H = horizons(th); z, t = first_light(th, [45.0])
    return [H['EH'], H['chi_vis'], H['chi_max'], H['R'], z[0], t[0], th[3]]
if __name__ == '__main__':
    C = np.load(__import__('sys').argv[1] if len(__import__('sys').argv) > 1 else 'chains.npy', allow_pickle=True)
    rng = np.random.default_rng(3); out = {}
    for ds in ('pp', 'des'):
        S = np.vstack([r[2][35000::, :6] for r in C if r[0] == ds])
        S = S[rng.choice(len(S), 1500, replace=False)]
        with Pool(4) as P: R = np.array(P.map(one, list(S)))
        np.save(f'post_{ds}.npy', R)
        q = np.percentile(R, [2.5, 16, 50, 84, 97.5], axis=0)
        out[ds] = {k: list(q[:, i]) for i, k in enumerate(['EH', 'chi_vis', 'chi_max', 'R', 'z45', 't45', 'eps'])}
    H = horizons(LCDM); z, t = first_light(LCDM, [45.0]); out['lcdm'] = dict(H, z45=z[0], t45=t[0])
    json.dump(out, open('posterior.json', 'w'), indent=1, default=float)
    for k, v in out.items(): print(k, {a: (np.round(b, 3) if not isinstance(b, list) else np.round(b, 3).tolist()) for a, b in v.items()})
