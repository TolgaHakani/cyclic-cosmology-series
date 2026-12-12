# -*- coding: utf-8 -*-
"""Makale 45 / Paper 45 — 5B çarpışma yasası / 5D collision law (Langlois, Maeda, Wands 2002).

Birimler l = 1, sigma_c = 1, kappa^2 = 6. Bölgeler düz dilimli AdS-Schwarzschild,
f_i(R) = R^2 - mu_i/R^2. Görünür sınır a (Z2, rho = -1), bulk bran b (rho = +1) ve görüntüsü,
gizli sınır h (Z2, rho = -1).
  Z2 bran:   Rdot^2 = (kappa^4/36) rho^2 R^2 - f
  bulk bran: Rdot^2 = (mu_A+mu_B)/(2R^2) + (mu_A-mu_B)^2/(4R^6)   (LMW Denk. 8)
  yutma:     rho_c = rho_a + 2 rho_b gamma_{b|a}  (LMW, Z2 + bulk bran ve görüntüsü)
(1) Çarpışmadan sonra c üzerindeki ışıma ve B bölgesinin karanlık ışıması.
(2) 4B Hubble kipi ile karşılaştırma: |d ln h/dT| = |Rdot_c| (mu_B = 0).
(3) Ekpirotik yönelim (biz negatif gerilimli): H^2 = (kappa^4/36) rho_r (rho_r - 2 sigma) + mu_B/R^4.
Çıktı / output: uc_bran_5b_cikti.txt
"""
import numpy as np

out = []
p = out.append

def collide(muA, muB, R=1.0):
    fA = R**2 - muA/R**2
    Ra = +np.sqrt(muA)/R
    Rb = -np.sqrt((muA+muB)/(2*R**2) + (muA-muB)**2/(4*R**6))
    ua, ub = Ra/np.sqrt(fA), Rb/np.sqrt(fA)
    gam = np.sqrt(1+ua**2)*np.sqrt(1+ub**2) - ua*ub
    rho_r = 2*(gam - 1)
    rho_c = 1 + rho_r
    Rc = np.sqrt(rho_c**2*R**2 - (R**2 - muB/R**2))   # c, B bölgesinde
    rho_D = muB/(2*R**4)
    return dict(Ra=Ra, Rb=Rb, gam=gam, rho_r=rho_r, Rc=Rc, rho_D=rho_D)

p("(1) mu_B = 0: çarpışma karanlık ışıma eklemez / no dark radiation added")
p(" muA      gamma        rho_r/sigma   rho_D   |dlnh/dT|_4B   Rdot_c(5B)   oran")
for muA in (1e-6, 1e-4, 1e-2):
    c = collide(muA, 0.0)
    hub4 = c['Ra'] - 2*c['Rb']           # 4B: d ln h/dT = -Ldot = Rdot_a - 2 Rdot_b (mu_B=0)
    p(f" {muA:7.0e}  {c['gam']:.8f}  {c['rho_r']:.4e}   {c['rho_D']:.1f}    {hub4:.6e}   {c['Rc']:.6e}   {hub4/c['Rc']:.4f}")
p(" (yavaş limitte oran -> 1: 4B dinamiği 5B Hubble kipini verir)")

p("\n(2) mu_B > 0: karanlık ışıma kesri rho_D/(rho_r+rho_D) çarpışmadan bağımsız, mu_B ile belirlenir")
for muA in (1e-4, 1e-2):
    for muB in (1e-7, 1e-6, 1e-5):
        c = collide(muA, muB)
        p(f" muA={muA:.0e} muB={muB:.0e}: rho_r={c['rho_r']:.3e}  rho_D={c['rho_D']:.3e}  kesir={c['rho_D']/(c['rho_r']+c['rho_D']):.3e}")

p("\n(3) Ekpirotik yönelim: H^2 kappa-birimlerinde = rho_r(rho_r - 2)/6 + mu_B/R^4 (sigma=1, kappa^4/36=1)")
for rr in (1e-4, 1e-2, 0.5, 1.9, 2.1):
    H2 = rr*(rr - 2)
    p(f" rho_r/sigma={rr:<6}: H^2 (mu_B=0) = {H2:+.3e}  -> {'yok (H^2<0)' if H2<0 else 'var'};  gereken rho_D/rho_r >= {max(0,-H2)/(2*rr) if rr>0 else 0:.3f}")

open("uc_bran_5b_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
