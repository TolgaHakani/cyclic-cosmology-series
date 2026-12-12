# -*- coding: utf-8 -*-
"""Makale 45 / Paper 45 — Kararlı radyonda Hubble tekmesi / Hubble kick of a stabilised radion.

Çarpışmadan sonra iki branlı RS1 (biz +, ayna -), Einstein çerçevesi, M^2 = 2 (H^2 = rho/6).
Radyon w: kinetik yoğunluk 6 wdot^2/F^2, F = 1 - w^2; V = (6/F0^2) m^2 (w - w0)^2.
Işıma konformal olduğundan w'ye bağlanmaz. Başlangıç: 5B mu_B = 0 -> Einstein kinetik kesri w^2/F^2
(uc_bran_4b.py). Salınım maddesi a ile büyüdüğünden 'başlangıç-eşdeğeri kesir' = (rho_osc/rho_r)/a.
Çıktı / output: kararli_tekme_cikti.txt
"""
import numpy as np
from scipy.integrate import solve_ivp

def sim(w0, m_over_H):
    F0 = 1 - w0**2; H0 = 1.0; rho0 = 6*H0**2
    KE0 = (w0**2/F0**2)*rho0
    wd0 = -np.sqrt(KE0*F0**2/6)
    rr0 = rho0 - KE0; m = m_over_H*H0
    def rhs(t, y):
        w, wd, lna = y; F = 1 - w**2
        rr = rr0*np.exp(-4*lna); V = (6/F0**2)*m**2*(w - w0)**2
        H = np.sqrt((rr + 6*wd**2/F**2 + V)/6)
        dV = (12/F0**2)*m**2*(w - w0)
        Z = 12/F**2; Zp = 48*w/F**3
        return [wd, (-3*H*Z*wd - 0.5*Zp*wd**2 - dV)/Z, H]
    s = solve_ivp(rhs, (0, max(200/m, 200.0)), [w0, wd0, 0.0], method='DOP853', rtol=1e-9, atol=1e-12)
    w, wd, lna = s.y[:, -1]; F = 1 - w**2
    rr = rr0*np.exp(-4*lna); osc = 6*wd**2/F**2 + (6/F0**2)*m**2*(w - w0)**2
    return (osc/rr)/np.exp(lna)

if __name__ == "__main__":
    out = ["w0     m/H_c   başlangıç-eşdeğeri salınım kesri   w0^2"]
    for w0 in (0.21, 0.30, 0.445):
        for mh in (0.1, 1, 10, 100):
            out.append(f"{w0:.3f}  {mh:6.1f}   {sim(w0, mh):.3e}                       {w0**2:.3f}")
    open("kararli_tekme_cikti.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))
