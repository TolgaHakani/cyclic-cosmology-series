"""Makale 23 analizi / analysis: zincirler, gelecek dalı olasılıkları, fantom örneklerinde yırtılma nicelikleri,
klasik zamanın bittiği ölçekler (Planck donması, ufuk entropisi, DKK, konformal anomali), küçük yırtılma."""
import json, numpy as np
from scipy.integrate import quad
GYR = 3.15576e16; MPC = 3.0856776e19
R = {}
for tag in ('1', '2'):
    for ds, s, o, a in np.load('zincir_%s.npy' % tag, allow_pickle=True):
        R.setdefault(ds, []).append(o[len(o) // 3:])
OMG_R = 2.4728e-5 * (1 + 0.2271 * 3.044)
def rip_quant(h, omb, omc, w, rc=3 / (2 * np.pi)):
    Om = (omb + omc) / h**2; Od = 1 - Om - OMG_R / h**2; H0s = 100 * h / MPC * 1e3 / 1e3 * 1e3 / 1e3
    H0s = 100 * h * 1e3 / (MPC * 1e3)                         # 1/s
    k = 3 * abs(1 + w)
    trip = quad(lambda a: 1 / (a * H0s * np.sqrt(Om / a**3 + Od * a**(-3 * (1 + w)))), 1, np.inf, limit=400)[0] / GYR
    rde0 = Od * 3 * (H0s * 5.391247e-44)**2 / (8 * np.pi)
    efold = np.log(1 / rde0) / k
    patches = 3 * (np.log(rc / rde0) / k + np.log(np.sqrt(8 * np.pi * rc / 3) / 2 / (H0s * 5.391247e-44))) / np.log(10)
    return trip, efold, patches
out = {}
for ds, chs in R.items():
    w1, w2 = chs[0][:, 3], chs[1][:, 3]
    n = min(len(w1), len(w2)); W = (w1.var() * (n - 1) / n + 0) ; B_ = n * np.var([w1.mean(), w2.mean()], ddof=1)
    Wm = 0.5 * (w1.var(ddof=1) + w2.var(ddof=1)); Rhat = np.sqrt(((n - 1) / n * Wm + B_ / n) / Wm)
    C = np.vstack(chs); w = C[:, 3]
    ph = C[w < -1][::20]
    q = np.array([rip_quant(*p[:4]) for p in ph])
    r = dict(n=len(C), w_mean=w.mean(), w_std=w.std(), w_q=list(np.percentile(w, [2.5, 16, 50, 84, 97.5])),
             P_phantom=(w < -1).mean(), P_lt_105=(w < -1.05).mean(), P_gt_m095=(w > -0.95).mean(), Rhat=Rhat,
             trip_q=list(np.percentile(q[:, 0], [5, 16, 50])), efold_q=list(np.percentile(q[:, 1], [5, 50, 95])),
             patch_q=list(np.percentile(q[:, 2], [5, 50, 95])), chi2min=float(C[:, 4].min()))
    out[ds] = r
    print(ds, 'w=%.3f±%.3f  P(w<-1)=%.3f  P(w<-1.05)=%.4f  P(w>-0.95)=%.4f  Rhat=%.4f' % (r['w_mean'], r['w_std'], r['P_phantom'], r['P_lt_105'], r['P_gt_m095'], Rhat))
    print('   rip: 5%%=%.0f Gyr, 16%%=%.0f, median=%.0f   e-folds median %.0f   patches 10^%.0f (median)' % (*r['trip_q'], r['efold_q'][1], r['patch_q'][1]))
    np.save('trip_%s.npy' % ds, q)
# klasik zamanın bittiği ölçekler / scales where classical time ends (H t_P)
def a_anom(NS, NF, NV): return (NS + 11 * NF + 62 * NV) / 360
SC = {'freeze': 1.0, 'entropy_pi': 1.0, 'hypothesis': 1.0,
      'lqc_0.2375': np.sqrt(2 * np.pi * (np.sqrt(3) / (32 * np.pi**2 * 0.2375**3)) / 3),
      'lqc_0.274': np.sqrt(2 * np.pi * (np.sqrt(3) / (32 * np.pi**2 * 0.274**3)) / 3),
      'anom_SM': np.sqrt(np.pi / a_anom(4, 22.5, 12)), 'anom_SM+3nuR': np.sqrt(np.pi / a_anom(4, 24, 12)),
      'anom_SM_x2': np.sqrt(np.pi / (2 * a_anom(4, 22.5, 12)))}
print({k: round(v, 3) for k, v in SC.items()}, 'a_SM', a_anom(4, 22.5, 12))
out['scales'] = SC
# küçük yırtılma: rho = rho0 * exp(lam*(a^... )) örnek: Frampton-Ludwick-Scherrer rho ∝ (ln a)^2 ... t_freeze sonlu mu
# büyük/küçük yırtılmada donmaya kadar geçen öz zaman / proper time to freezing in a little rip: rho = rho0 exp(2 b (ln a))? use rho ∝ (1 + b ln a)^2
b = 0.1; Hs = lambda x: np.sqrt((1 + b * x)**2)           # H/H_DE0 vs x=ln a (rho ∝ (1+b x)^2)
x_f = (1 / (2.2e-18 * 5.391247e-44 * np.sqrt(0.69)) - 1) / b  # H reaches 1/t_P
t_f = quad(lambda x: 1 / Hs(x), 0, x_f, limit=500)[0] / (2.2e-18 * np.sqrt(0.69)) / GYR
print('little rip (rho ∝ (1+0.1 ln a)^2): ln a at freezing %.3e, time to freezing %.0f Gyr' % (x_f, t_f))
out['little_rip'] = dict(b=b, lna_freeze=x_f, t_freeze_Gyr=t_f)
json.dump(out, open('analiz.json', 'w'), indent=1, default=float)
