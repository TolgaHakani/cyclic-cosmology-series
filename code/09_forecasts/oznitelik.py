"""Log-periyodik ilkel iz için Fisher öngörüsü / Fisher forecast for a log-periodic primordial imprint.
delta ln P = [A_c cos(w ln k) + A_s sin(w ln k)] D_NL(k); nuisance: cubic polynomial in ln k per bin.
F = sum_bins int dk k^2 V_eff(k) / (4 pi^2) d_i lnP d_j lnP   (monopole, linear Kaiser)."""
import numpy as np
from guc import Pm, D, f_growth
EUCLID = [(1.0, 7.94, 6.86e-4, 1.46), (1.2, 9.15, 5.58e-4, 1.61), (1.4, 10.05, 4.21e-4, 1.75), (1.65, 16.22, 2.61e-4, 1.90)]

def sigma_A(wlog, bins=EUCLID, kmin=0.01, kmax=0.25, sig0=10.0, npoly=4, nk=3000):
    k = np.linspace(kmin, kmax, nk); dk = k[1] - k[0]; lk = np.log(k)
    nb = len(bins); npar = 2 + npoly * nb
    F = np.zeros((npar, npar))
    for j, (z, Vh, n, b) in enumerate(bins):
        Dz = D(z); beta = f_growth(z) / b
        P = b**2 * (1 + 2 * beta / 3 + beta**2 / 5) * Pm(k, z)
        Veff = Vh * 1e9 * (n * P / (1 + n * P))**2
        w = Veff * k**2 * dk / (4 * np.pi**2)
        dnl = np.exp(-0.5 * (k * sig0 * Dz)**2)
        der = np.zeros((npar, nk))
        der[0] = np.cos(wlog * lk) * dnl; der[1] = np.sin(wlog * lk) * dnl
        x = (lk - lk.mean()) / (lk.max() - lk.min())
        for p in range(npoly): der[2 + npoly * j + p] = x**p
        F += (der * w) @ der.T
    C = np.linalg.inv(F)
    return np.sqrt(0.5 * (C[0, 0] + C[1, 1]))

def A_pred(om, eps=0.023):
    e = 0.75 * eps; wl = 2 * om / (1 - e)
    T = (1 + 4 * wl**2 / np.pi**2)**-0.25
    return wl, 3 * eps * T / (4 * om * (1 - e))

if __name__ == '__main__':
    for wl in (2, 5, 10, 20, 40):
        print('wlog=%5.1f  Euclid sigma(A)=%.2e  (recon Sigma/2: %.2e)  no-nuisance %.2e' % (wl, sigma_A(wl), sigma_A(wl, sig0=5.0), sigma_A(wl, npoly=0)))
