"""Gelecek BAO hata tahminleri / future BAO error forecasts.
DESI final: DR2 errors x S_DESI (assumption). Euclid: sigma_iso = 0.52% sqrt(18 Gpc^3 / V_eff) (calibrated on DESI DR1),
V_eff = V [nP/(1+nP)]^2 at k=0.14 h/Mpc, split into D_M and D_H with the DR2-average ratios."""
import sys, numpy as np
sys.path.insert(0, '/home/claude/out')
import veri_uyumu as V
from guc import Pm, f_growth, H
EUCLID = [(1.0, 7.94, 6.86e-4, 1.46), (1.2, 9.15, 5.58e-4, 1.61), (1.4, 10.05, 4.21e-4, 1.75), (1.65, 16.22, 2.61e-4, 1.90)]  # z, V[Gpc^3/h^3], n[h^3/Mpc^3], b

def dr2_ratios():
    kM, kH = [], []
    for z, dm, sdm, dh, sdh, r in V.ANI[:-1]:   # galaxies/QSO, exclude Ly-a
        fM, fH = sdm / dm, sdh / dh
        sV = np.sqrt(4/9 * fM**2 + 1/9 * fH**2 + 4/9 * r * fM * fH)
        kM.append(fM / sV); kH.append(fH / sV)
    return np.mean(kM), np.mean(kH)

def euclid_errors():
    kM, kH = dr2_ratios(); out = []
    for z, Vh, n, b in EUCLID:
        f = f_growth(z); beta = f / b
        P = b**2 * (1 + 2 * beta / 3 + beta**2 / 5) * Pm(0.14, z)
        Veff = Vh * (n * P / (1 + n * P))**2 / H**3          # Gpc^3
        siso = 0.0052 * np.sqrt(18.0 / Veff)
        out.append((z, kM * siso, kH * siso, -0.4, Veff, siso))
    return out

if __name__ == '__main__':
    kM, kH = dr2_ratios(); print('DR2 ratios sigma_M/sigma_iso=%.2f sigma_H/sigma_iso=%.2f' % (kM, kH))
    tot = 0
    for z, fM, fH, r, Veff, s in euclid_errors():
        tot += Veff; print('Euclid z=%.2f Veff=%.1f Gpc^3 sigma_iso=%.3f%% sigma_DM=%.3f%% sigma_DH=%.3f%%' % (z, Veff, 100*s, 100*fM, 100*fH))
    print('total Euclid Veff = %.1f Gpc^3; aggregate iso = %.3f%%' % (tot, 0.52*np.sqrt(18/tot)))
