"""Büyük yırtılma, Planck donması ve üst boyut tepkisi / big rip, Planck freezing and higher-dimensional reaction.
Birimler: zaman saniye ve Gyr; Planck birimleri G=hbar=c=1."""
import numpy as np, json
from scipy.integrate import quad
GYR = 3.15576e16; TP = 5.391247e-44                      # s
H0 = 67.5; OM = 0.31; ODE = 1 - OM                        # km/s/Mpc
H0S = H0 / 3.0856776e19                                   # 1/s
RHO_DE0 = ODE * 3 * (H0S * TP)**2 / (8 * np.pi)           # rho_DE0 / rho_P
def t_rip(w):
    """bugünden yırtılmaya süre (Gyr), w sabit a>=1 / time from today to the rip, constant w for a>=1."""
    f = lambda a: 1 / (a * H0S * np.sqrt(OM / a**3 + ODE * a**(-3 * (1 + w))))
    return quad(f, 1, np.inf, limit=400)[0] / GYR
def t_approx(w): return 2 / (3 * abs(1 + w) * H0S * np.sqrt(ODE)) / GYR
# Caldwell-Kamionkowski-Weinberg: bağlı sistem yırtılmadan P*sqrt(2|1+3w|)/(6 pi |1+w|) önce dağılır
SYS = [('Samanyolu / Milky Way', 2.5e8 * 3.15576e7), ('Güneş sistemi (Dünya yörüngesi) / Solar system', 3.15576e7),
       ('Dünya / Earth', 5067.0), ('Hidrojen atomu / hydrogen atom', 1.52e-16), ('Nükleon / nucleon', 1.76e-23)]
def before(P, w): return P * np.sqrt(2 * abs(1 + 3 * w)) / (6 * np.pi * abs(1 + w))
def t_freeze(w): return 2 * TP / (3 * abs(1 + w))         # H = 1/t_P anı / moment H = 1/t_P (s before rip)
def efolds_to_planck(w): return np.log(1 / RHO_DE0) / (3 * abs(1 + w))   # rho_DE: bugünden rho_P'ye
# brane tepkisi / brane reaction: H^2 = (8 pi/3) rho (1 - rho/rho_c)
RHO_C_FREEZE = 3 / (2 * np.pi)                            # H_max = 1/t_P  <=>  rho_c = 3/(2 pi) rho_P
RHO_C_LQC = 0.41
def Hc(rc): return np.sqrt(8 * np.pi * rc / 3)            # 1/t_P
def H_of_x(x, rc): return Hc(rc) * np.sqrt(x * (1 - x))   # x = rho/rho_c
def time_to_turn(x, w, rc):
    """x'ten dönüşe süre (t_P) / time from x to turnaround in t_P."""
    k = 3 * abs(1 + w)
    return quad(lambda y: 1 / (k * Hc(rc) * y**1.5 * np.sqrt(1 - y)), x, 1, limit=200)[0]
def n_patches(w, rc):
    """dönüşte bağımsız nedensel hücre sayısı (log10) / number of causally independent patches at turnaround:
    (bugünkü Hubble hacmi a_T^3 kadar büyür)/(dönüşteki Hubble hacmi) ~ (a_T H_T/H0)^3, H_T ~ H_max."""
    lnaT = np.log(rc / RHO_DE0) / (3 * abs(1 + w))
    return 3 * (lnaT + np.log(Hc(rc) / 2 / (H0S * TP))) / np.log(10)
if __name__ == '__main__':
    out = {'rho_de0_over_rhoP': RHO_DE0, 'rho_c_freeze': RHO_C_FREEZE, 'rows': []}
    print('rho_DE0/rho_P = %.3e' % RHO_DE0, ' rho_c(freeze)=%.4f rho_P' % RHO_C_FREEZE)
    for w in (-1.05, -1.2, -1.5):
        r = dict(w=w, t_rip=t_rip(w), t_approx=t_approx(w), freeze_tP=t_freeze(w) / TP, efolds=efolds_to_planck(w),
                 systems={n: before(P, w) for n, P in SYS}, patches_log10=n_patches(w, RHO_C_FREEZE),
                 turn_from_rhoc_half_tP=time_to_turn(0.5, w, RHO_C_FREEZE), turn_from_1em3_tP=time_to_turn(1e-3, w, RHO_C_FREEZE))
        out['rows'].append(r)
        print('w=%.2f t_rip=%.1f Gyr (approx %.1f)  freeze %.2f t_P before  e-folds %.0f  patches 10^%.0f  turn from x=.5: %.2f t_P'
              % (w, r['t_rip'], r['t_approx'], r['freeze_tP'], r['efolds'], r['patches_log10'], r['turn_from_rhoc_half_tP']))
        for n, v in r['systems'].items(): print('   %-45s %.3e s  (%.3g yr)' % (n, v, v / 3.15576e7))
    # dualite / duality
    out['duality'] = [dict(w=w, p=2 / abs(1 + 3 * w), wt=-2 / 3 - w) for w in (-0.9, -0.95, -1.0, -1.05, -1.2, -1.5)]
    for d in out['duality']: print('w=%.2f  p=%.3f  w~=%.3f' % (d['w'], d['p'], d['wt']))
    json.dump(out, open('yirtilma.json', 'w'), indent=1)
