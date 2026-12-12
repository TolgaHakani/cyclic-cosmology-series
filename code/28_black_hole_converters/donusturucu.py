"""Makale 28: döngünün dönüştürücüleri olarak kara delikler.
1) Evrenden evrene sektör seçimi haritası: x = T_B/T_A, en ağır kara delik kütle oranı μ = M_B/M_A = x^β (β varsayım).
   Geçen ışınım oranı ln R = ln μ + K(μ^3 - 1), K = H_Λ t_⊙ (M_A/M_⊙)^3 ; x' = R^(1/4).
   Simetrik nokta x=1'in kararlılığı: d ln x'/d ln x = β(1+3K)/4.
2) JWST erken kara delikleri ile Eddington büyümesi: M(t) = M0 exp(t / t_Sal), t_Sal = 45 Myr (ε=0.1)."""
import numpy as np, json
from scipy.integrate import quad
H_L = 67.5e3 / 3.0856776e22 * np.sqrt(0.69) * 3.15576e7; t_sun = 2.1e67
out = {}
for M in (1e6, 1e9, 1e10):
    K = H_L * t_sun * M**3
    out['K_%g' % M] = K
    print('M_A=%.0e: K=%.2e, stability slope at x=1: β(1+3K)/4 = %.2e·β' % (M, K, (1 + 3 * K) / 4))
# örnek: x0 = 0.999, β = +1, M_A = 1e10
K = H_L * t_sun * 1e30; x0 = 0.999
lnR = np.log(x0) + K * (x0**3 - 1)
out['example'] = dict(x0=x0, beta=1, lnR=lnR, ln_x_next=lnR / 4)
print('x0=0.999, β=+1: ln R = %.2e → ln x_next = %.2e (mirror radiation erased)' % (lnR, lnR / 4))
# 2) yaş-kırmızıya kayma / age-redshift (ΛCDM)
h, Om, Or = 0.675, 0.31, 9.1e-5; OL = 1 - Om - Or; tH = 977.8 / (100 * h)          # Gyr
age = lambda z: quad(lambda a: 1 / (a * np.sqrt(Om / a**3 + Or / a**4 + OL)), 0, 1 / (1 + z))[0] * tH * 1e3   # Myr
t_sal = 45.0
JW = [('UHZ1', 10.07, 4e7), ('GN-z11', 10.6, 1.6e6)]
seeds = [(100, 30), (1e4, 20), (1e5, 15)]
res = []
for name, z, Mobs in JW:
    for M0, zs in seeds:
        dt = age(z) - age(zs); Mz = M0 * np.exp(dt / t_sal)
        res.append(dict(obj=name, z=z, M_obs=Mobs, seed=M0, z_seed=zs, dt_Myr=dt, M_edd=Mz))
        print('%s z=%.1f (M_obs=%.1e): seed %.0e at z=%d → Eddington %.2e  (Δt=%.0f Myr)' % (name, z, Mobs, M0, zs, Mz, dt))
out['jwst'] = res; out['age_z10'] = age(10.07); out['age_z30'] = age(30)
json.dump(out, open('donusturucu.json', 'w'), indent=1, default=float)
