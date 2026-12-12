"""Log-periyodik modelde hızlanmanın geçmişi ve geleceği / past and future of acceleration."""
import sys, numpy as np
sys.path.insert(0, '/home/claude/out')
import veri_uyumu as V
from scipy.integrate import cumulative_trapezoid

def history(theta, lnamin=-np.log(1+5), lnamax=12.0, n=400001):
    h, omb, omc, eps, om, ph = theta
    x = np.linspace(lnamin, lnamax, n); a = np.exp(x)
    Om = (omb + omc) / h**2; Or = V.OMG_R / h**2; Od = 1 - Om - Or
    f = V.f_de(a, 'log', (eps, om, ph))
    rm, rr, rd = Om * a**-3, Or * a**-4, Od * f
    E2 = rm + rr + rd
    w = -1 + eps * np.sin(om * x + ph)**2
    q = 0.5 * (rm + 2 * rr + (1 + 3 * w) * rd) / E2
    tH = 977.8 / (100 * h)                       # 1/H0 in Gyr
    t = cumulative_trapezoid(1 / np.sqrt(E2), x, initial=0) * tH   # time since a=amin
    t -= np.interp(0.0, x, t)                    # t=0 today
    return x, a, q, t, w

def events(theta):
    x, a, q, t, w = history(theta)
    s = np.sign(q); idx = np.where(np.diff(s) != 0)[0]
    ev = [(x[i], t[i], 'acc_start' if q[i] > 0 else 'acc_end') for i in idx]
    q0 = np.interp(0.0, x, q)
    return q0, ev, t[-1]

if __name__ == '__main__':
    for fn, lab in [('/home/claude/out/sn_prof.npy', 'Pantheon+'), ('/home/claude/out/des_prof.npy', 'DES')]:
        P = np.load(fn, allow_pickle=True).item()
        cmin = min(v[0] for v in P.values())
        print(lab)
        for e in sorted(P):
            c, th = P[e]
            q0, ev, tmax = events(th)
            evs = '; '.join('%s z=%.3f t=%+.1f Gyr' % (k, np.exp(-xx) - 1, tt) for xx, tt, k in ev)
            print('  eps=%.2f om=%.2f dchi2=%.2f w0=%.3f q0=%+.3f | %s | (horizon +%.0f Gyr)' % (e, th[4], c - cmin, -1 + e*np.sin(th[5])**2, q0, evs, tmax))
